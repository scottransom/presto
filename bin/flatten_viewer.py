#!/usr/bin/env python
"""Interactive viewer for the ``.flatten`` files that ``-flatten`` writes.

Plots each channel's mean, sigma, sigma/mean and weight against frequency,
with a strip showing why channels got zero weight, and (optionally) shaded
bands of known RFI from satellites, aircraft and terrestrial services.

Zoom and pan with the keyboard, the mouse wheel or the matplotlib toolbar.
Hover to see a channel's numbers in the toolbar; click to mark a channel and
print its numbers.  Press ``?`` for the list of keys.
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np

from presto.flatten import (
    FLAG_NAMES,
    FlattenInfo,
    RFIBand,
    default_rfi_bands,
    read_flatten,
    read_rfi_bands,
)

FLAG_COLORS = {
    "good": "#ffffff",
    "dead": "#7f7f7f",
    "masked": "#d62728",
    "ignored": "#9467bd",
    "ratio": "#ff7f0e",
    "variable": "#bcbd22",
    "high": "#e377c2",
    "low": "#17becf",
}

CATEGORY_COLORS = {
    "gnss": "#1f77b4",
    "satcom": "#d62728",
    "metsat": "#ff7f0e",
    "aero": "#9467bd",
    "terrestrial": "#8c564b",
    "astro": "#2ca02c",
}
OTHER_COLOR = "#7f7f7f"

# Font sizes (points) at a font scale of 1, and the font-scale keys
FONTS = {
    "tick": 9.0,
    "label": 10.0,
    "title": 10.0,
    "legend": 8.0,
    "band": 7.5,
    "mark": 9.0,
}
FONT_STEP, FONT_MIN, FONT_MAX = 1.15, 0.5, 4.0
FONT_UP = {"ctrl++", "ctrl+=", "ctrl+shift+=", "ctrl+plus", ">"}
FONT_DOWN = {"ctrl+-", "ctrl+_", "ctrl+minus", "<"}
FONT_RESET = {"ctrl+0"}

# RFI bands wider than this (MHz) are drawn as bars in the bottom WIDE_TIER
# (axes fraction) of the RFI strip, and not shaded in the data panels.
WIDE_MHZ = 50.0
WIDE_TIER = 0.22

KEYS_HELP = """\
Keys (with the mouse over the plot):
  left / right        pan by a quarter of the view (shift: a whole view)
  up / + / =          zoom in 2x about the center
  down / -            zoom out 2x about the center
  mouse wheel         zoom in or out about the cursor
  a                   rescale the y axes to the channels in view
  l                   toggle log / linear y axes
  i                   show / hide the RFI bands
  n                   show / hide the RFI band labels
  b                   show / hide the zero-weighted channels' points
  ctrl + / ctrl =     bigger fonts (also >)
  ctrl -              smaller fonts (also <)
  ctrl 0              default font size
  h / r / home        back to the first view
  left click          mark a channel and print its numbers
  right click         clear the mark
  ?                   print this help
  q                   quit
The toolbar's zoom (box) and pan modes also work."""


def set_yscale(ax, logy: bool) -> None:
    """Make ax's y axis log or linear, with plain (not 10^x) log tick labels."""
    from matplotlib.ticker import LogFormatter

    class PlainLogFormatter(LogFormatter):
        def _num_to_string(self, x, vmin, vmax):
            return f"{x:.3g}"

    ax.set_yscale("log" if logy else "linear")
    if logy:
        ax.yaxis.set_major_formatter(PlainLogFormatter())
        ax.yaxis.set_minor_formatter(PlainLogFormatter(minor_thresholds=(1, 0.4)))


def band_color(category: str) -> str:
    """The plot color for an RFI band category."""
    return CATEGORY_COLORS.get(category, OTHER_COLOR)


class FlattenViewer:
    """An interactive matplotlib plot of a `FlattenInfo`.

    Parameters
    ----------
    info : FlattenInfo
        The ``.flatten`` file to show.
    bands : list of RFIBand
        Known RFI bands to overlay (only those within the data's frequency
        range are drawn).
    show_bands : bool
        Whether the RFI bands start out visible.
    frange : tuple of float, optional
        The starting frequency range (MHz).  The whole band by default.
    logy : bool
        Whether the mean, sigma, sigma/mean and weight axes start out
        logarithmic.
    fontscale : float
        The starting font scale (1 is the default size).
    """

    def __init__(
        self,
        info: FlattenInfo,
        bands: list[RFIBand],
        show_bands: bool = True,
        frange: tuple[float, float] | None = None,
        logy: bool = True,
        fontscale: float = 1.0,
    ) -> None:
        import matplotlib.pyplot as plt

        self.info = info
        self.logy = logy
        self.show_bands = show_bands
        self.show_labels = True
        self.show_bad = True
        self.fontscale = min(max(fontscale, FONT_MIN), FONT_MAX)
        self.legends = []
        self.fmin, self.fmax = float(info.freq.min()), float(info.freq.max())
        self.df = abs(float(np.median(np.diff(info.freq)))) if info.numchan > 1 else 1.0
        span = self.fmax - self.fmin + self.df
        lo, hi = self.fmin - 0.5 * self.df, self.fmax + 0.5 * self.df
        self.bands = [b for b in bands if b.overlaps(lo, hi)]
        self.fullrange = (lo - 0.01 * span, hi + 0.01 * span)

        self.fig = plt.figure(figsize=(14, 9))
        # The margins are set in inches by _layout(), so they grow with the fonts
        gs = self.fig.add_gridspec(
            6, 1, height_ratios=[1.6, 3, 2, 2, 2, 0.4], hspace=0.08
        )
        self.gs = gs
        self.rfi_ax = self.fig.add_subplot(gs[0])
        self.data_axes = [
            self.fig.add_subplot(gs[i], sharex=self.rfi_ax) for i in range(1, 5)
        ]
        self.flag_ax = self.fig.add_subplot(gs[5], sharex=self.rfi_ax)
        self.all_axes = [self.rfi_ax, *self.data_axes, self.flag_ax]

        # The quantities for the four data panels
        self.series = [
            (info.mean, "Mean"),
            (info.sigma, "Sigma"),
            (info.ratio, "Sigma / Mean"),
            (info.weight, "Weight"),
        ]
        self._plot_data()
        self._plot_flags()
        self._plot_bands()
        self._decorate()

        self.marks = [
            ax.axvline(self.fmin, visible=False, color="k", lw=0.8, ls="--", zorder=5)
            for ax in self.all_axes
        ]
        self.mark_text = self.fig.text(0.08, 0.015, "", family="monospace")

        self.rfi_ax.callbacks.connect("xlim_changed", lambda ax: self._declutter())
        self.fig.canvas.mpl_connect("resize_event", self._on_resize)
        self.fig.canvas.mpl_connect("key_press_event", self._on_key)
        self.fig.canvas.mpl_connect("scroll_event", self._on_scroll)
        self.fig.canvas.mpl_connect("button_press_event", self._on_click)

        self.set_fontscale(self.fontscale)
        self.set_range(*(frange if frange else self.fullrange))

    # ----- drawing -----

    def _positive(self, y: np.ndarray) -> np.ndarray:
        """y with non-finite (and, on log axes, non-positive) values as NaN."""
        y = np.asarray(y, dtype=float)
        bad = ~np.isfinite(y)
        if self.logy:
            bad |= y <= 0
        return np.where(bad, np.nan, y)

    def _plot_data(self) -> None:
        info = self.info
        good = info.good
        self.good_lines = []
        self.bad_points = []
        for ax, (y, label) in zip(self.data_axes, self.series):
            yg = np.where(good, y, np.nan)
            (line,) = ax.plot(
                info.freq,
                self._positive(yg),
                "-",
                color="k",
                lw=0.8,
                drawstyle="steps-mid",
            )
            self.good_lines.append((line, yg))
            pts = []
            for name in FLAG_NAMES[1:]:
                sel = info.flag == name
                if not sel.any():
                    continue
                (p,) = ax.plot(
                    info.freq[sel],
                    self._positive(y[sel]),
                    ".",
                    ms=3,
                    color=FLAG_COLORS[name],
                    zorder=3,
                )
                pts.append((p, y[sel]))
            self.bad_points.append(pts)
            ax.set_ylabel(label)
            set_yscale(ax, self.logy)
            ax.grid(alpha=0.3)

    def _plot_flags(self) -> None:
        from matplotlib.colors import ListedColormap

        info = self.info
        order = np.argsort(info.freq)
        f = info.freq[order]
        edges = np.empty(len(f) + 1)
        edges[1:-1] = 0.5 * (f[1:] + f[:-1])
        edges[0] = f[0] - 0.5 * self.df
        edges[-1] = f[-1] + 0.5 * self.df
        codes = np.array(
            [FLAG_NAMES.index(x) if x in FLAG_NAMES else 0 for x in info.flag[order]]
        )
        cmap = ListedColormap([FLAG_COLORS[n] for n in FLAG_NAMES])
        self.flag_ax.pcolormesh(
            edges,
            [0, 1],
            codes[None, :],
            cmap=cmap,
            vmin=-0.5,
            vmax=len(FLAG_NAMES) - 0.5,
            shading="flat",
        )
        self.flag_ax.set_yticks([])
        self.flag_ax.set_ylabel("Flag", rotation=0, ha="right", va="center")
        self.flag_ax.set_xlabel("Frequency (MHz)")

    def _is_wide(self, b: RFIBand) -> bool:
        """Wide allocations go in the RFI strip's lower tier and are not
        shaded in the data panels, where they would cover everything."""
        return b.fmax - b.fmin > WIDE_MHZ

    def _plot_bands(self) -> None:
        from matplotlib.transforms import blended_transform_factory

        trans = blended_transform_factory(self.rfi_ax.transData, self.rfi_ax.transAxes)
        self.band_artists = []
        self.band_labels = []
        for b in self.bands:
            c = band_color(b.category)
            arts = []
            if self._is_wide(b):
                # A bar in the lower tier with a horizontal label
                arts.append(
                    self.rfi_ax.axvspan(
                        b.fmin,
                        b.fmax,
                        ymin=0.0,
                        ymax=WIDE_TIER,
                        fc=c,
                        ec="w",
                        lw=1.0,
                        alpha=0.45,
                    )
                )
                label = self.rfi_ax.text(
                    b.center,
                    0.5 * WIDE_TIER,
                    b.label,
                    ha="center",
                    va="center",
                    color="k",
                    transform=trans,
                    clip_on=True,
                )
            else:
                for ax in [self.rfi_ax, *self.data_axes]:
                    alpha = 0.35 if ax is self.rfi_ax else 0.08
                    kw = dict(ymin=WIDE_TIER, ymax=1.0) if ax is self.rfi_ax else {}
                    if b.fmax - b.fmin < 0.5 * self.df:
                        arts.append(
                            ax.axvline(
                                b.center,
                                color=c,
                                alpha=min(1.0, 3 * alpha),
                                lw=1.0,
                                zorder=0,
                                **kw,
                            )
                        )
                    else:
                        arts.append(
                            ax.axvspan(
                                b.fmin,
                                b.fmax,
                                color=c,
                                alpha=alpha,
                                lw=0,
                                zorder=0,
                                **kw,
                            )
                        )
                label = self.rfi_ax.text(
                    b.center,
                    WIDE_TIER + 0.03,
                    b.label,
                    rotation=90,
                    ha="center",
                    va="bottom",
                    color=c,
                    transform=trans,
                    clip_on=True,
                )
            self.band_artists.append(arts)
            self.band_labels.append(label)
        self.rfi_ax.axhline(WIDE_TIER, color="0.6", lw=0.5)
        self.rfi_ax.set_yticks([])
        self.rfi_ax.set_ylim(0, 1)
        self.rfi_ax.set_ylabel("RFI", rotation=0, ha="right", va="center")
        self._apply_band_visibility()

    def _decorate(self) -> None:

        info = self.info
        for ax in self.all_axes[:-1]:
            ax.tick_params(labelbottom=False)
        f0 = float(info.freq[0])
        dfc = float(info.freq[1] - info.freq[0]) if info.numchan > 1 else 1.0
        c0 = float(info.chan[0])
        self.sec = sec = self.rfi_ax.secondary_xaxis(
            "top",
            functions=(lambda f: c0 + (f - f0) / dfc, lambda c: f0 + (c - c0) * dfc),
        )
        sec.set_xlabel("Channel")

        counts = info.flag_counts()
        nzero = info.numchan - counts["good"]
        title = f"{os.path.basename(info.filename)}\nZero-weighted {nzero} of {info.numchan} channels ({100.0 * nzero / info.numchan:.1f}%)"
        if info.source:
            title += f";  statistics from {info.source}"
        if info.ratio_test is not None:
            title += f";  sigma/mean test {'used' if info.ratio_test else 'not used'}"
        self.title = self.fig.suptitle(title, x=0.08, ha="left")
        for ax in [self.rfi_ax, *self.data_axes, self.flag_ax]:
            ax.format_coord = self._format_coord

    def _make_legends(self) -> None:
        """(Re)make the flag and RFI-category legends at the current font size."""
        from matplotlib.patches import Patch

        for leg in self.legends:
            leg.remove()
        self.legends = []
        size = FONTS["legend"] * self.fontscale
        counts = self.info.flag_counts()

        flag_handles = [
            Patch(
                facecolor=FLAG_COLORS[n],
                edgecolor="k",
                lw=0.5,
                label=f"{n} ({counts[n]})",
            )
            for n in FLAG_NAMES
            if counts[n]
        ]
        self.flag_legend = leg = self.fig.legend(
            handles=flag_handles,
            loc="lower right",
            bbox_to_anchor=(0.98, 0.0),
            ncol=len(flag_handles),
            fontsize=size,
            frameon=False,
            title="Channel flags",
            title_fontsize=size,
        )
        self.legends.append(leg)
        cats = []
        for b in self.bands:
            if b.category not in cats:
                cats.append(b.category)
        if cats:
            leg = self.fig.legend(
                handles=[
                    Patch(facecolor=band_color(c), alpha=0.5, label=c) for c in cats
                ],
                loc="upper right",
                bbox_to_anchor=(0.98, 0.995),
                ncol=(len(cats) + 1) // 2,
                fontsize=size,
                frameon=False,
                title="RFI bands",
                title_fontsize=size,
            )
            self.legends.append(leg)

    def _layout(self) -> None:
        """Set the margins (in inches, so they scale with the fonts)."""
        w, h = self.fig.get_size_inches()
        s = self.fontscale
        left = min(1.1 * s / w, 0.3)
        bottom = min(1.3 * s / h, 0.35)
        top = max(1.0 - 1.08 * s / h, 0.6)
        right = 1.0 - 0.28 / w
        self.gs.update(left=left, right=right, bottom=bottom, top=top)
        self.title.set_x(left)
        # The marked channel's line along the bottom, the flag legend above it
        markline = 1.7 * FONTS["mark"] * s / 72.0 / h
        self.mark_text.set_x(left)
        self.mark_text.set_y(0.25 * markline)
        self.flag_legend.set_bbox_to_anchor(
            (right, markline), transform=self.fig.transFigure
        )

    def set_fontscale(self, scale: float) -> None:
        """Scale all of the plot's fonts by `scale` (1 is the default size)."""
        self.fontscale = s = min(max(scale, FONT_MIN), FONT_MAX)
        for ax in [*self.all_axes, self.sec]:
            ax.tick_params(axis="both", which="both", labelsize=FONTS["tick"] * s)
            ax.xaxis.label.set_fontsize(FONTS["label"] * s)
            ax.yaxis.label.set_fontsize(FONTS["label"] * s)
        self.title.set_fontsize(FONTS["title"] * s)
        self.mark_text.set_fontsize(FONTS["mark"] * s)
        for txt in self.band_labels:
            txt.set_fontsize(FONTS["band"] * s)
        self._make_legends()
        self._layout()
        self._declutter()
        self.fig.canvas.draw_idle()

    # ----- view handling -----

    def set_range(self, lo: float, hi: float, push: bool = False) -> None:
        """Show frequencies `lo` to `hi` (MHz) and rescale the y axes."""
        full = self.fullrange[1] - self.fullrange[0]
        width = min(max(hi - lo, 4 * self.df), 1.5 * full)
        mid = 0.5 * (lo + hi)
        self.rfi_ax.set_xlim(mid - 0.5 * width, mid + 0.5 * width)
        self.autoscale_y()
        if push and self.fig.canvas.toolbar is not None:
            self.fig.canvas.toolbar.push_current()
        self.fig.canvas.draw_idle()

    def autoscale_y(self) -> None:
        """Fit each data panel's y range to the channels in view."""
        lo, hi = self.rfi_ax.get_xlim()
        inview = (self.info.freq >= lo) & (self.info.freq <= hi)
        for ax, (y, _) in zip(self.data_axes, self.series):
            y = self._positive(y)
            vals = y[inview & self.info.good & np.isfinite(y)]
            if self.show_bad and vals.size == 0:
                vals = y[inview & np.isfinite(y)]
            if vals.size == 0:
                continue
            ymin, ymax = float(vals.min()), float(vals.max())
            if self.logy:
                if ymin == ymax:
                    ymin, ymax = ymin / 2, ymax * 2
                pad = (ymax / ymin) ** 0.05
                ax.set_ylim(ymin / pad, ymax * pad)
            else:
                pad = 0.05 * (ymax - ymin) if ymax > ymin else max(abs(ymax), 1.0) * 0.1
                ax.set_ylim(ymin - pad, ymax + pad)

    def _declutter(self) -> None:
        """Show the RFI labels that fit, narrowest bands first."""
        if not self.band_labels:
            return
        lo, hi = self.rfi_ax.get_xlim()
        pxper = self.rfi_ax.bbox.width / max(hi - lo, 1e-12)
        charpx = (
            FONTS["band"] * self.fontscale * self.fig.dpi / 72.0
        )  # font size in pixels
        order = sorted(
            range(len(self.bands)),
            key=lambda i: self.bands[i].fmax - self.bands[i].fmin,
        )
        placed = []
        for i in order:
            b, txt = self.bands[i], self.band_labels[i]
            show = self.show_bands and self.show_labels and b.overlaps(lo, hi)
            x = 0.5 * (max(b.fmin, lo) + min(b.fmax, hi))
            px = (x - lo) * pxper
            if show and self._is_wide(b):
                # Horizontal: it must fit inside the visible part of its bar
                barpx = (min(b.fmax, hi) - max(b.fmin, lo)) * pxper
                show = barpx > 0.6 * charpx * len(b.label) + 4
            elif show:
                show = not any(abs(px - p) < 1.3 * charpx for p in placed)
                if show:
                    placed.append(px)
            txt.set_visible(show)
            if show:
                txt.set_x(x)

    def _apply_band_visibility(self) -> None:
        for arts in self.band_artists:
            for a in arts:
                a.set_visible(self.show_bands)
        self._declutter()

    def _set_logy(self, logy: bool) -> None:
        self.logy = logy
        for ax, (line, yg), pts in zip(
            self.data_axes, self.good_lines, self.bad_points
        ):
            line.set_ydata(self._positive(yg))
            for p, y in pts:
                p.set_ydata(self._positive(y))
            set_yscale(ax, logy)
        self.autoscale_y()

    # ----- channel info -----

    def bands_at(self, freq: float) -> list[RFIBand]:
        """The RFI bands that contain `freq` (within half a channel)."""
        h = 0.5 * self.df
        return [b for b in self.bands if b.fmin - h <= freq <= b.fmax + h]

    def describe(self, freq: float) -> str:
        """A one-line summary of the channel nearest `freq` (MHz)."""
        info = self.info
        i = info.chan_at(freq)
        s = (
            f"chan {info.chan[i]}  {info.freq[i]:.4f} MHz  mean {info.mean[i]:.4g}  "
            f"sigma {info.sigma[i]:.4g}  sigma/mean {info.ratio[i]:.4g}  "
            f"weight {info.weight[i]:.4g}  [{info.flag[i]}]"
        )
        names = [b.label for b in self.bands_at(info.freq[i])]
        if names:
            s += "  RFI: " + ", ".join(names)
        return s

    def _format_coord(self, x: float, y: float) -> str:
        if not (self.fullrange[0] <= x <= self.fullrange[1]):
            return f"{x:.4f} MHz"
        return self.describe(x)

    def mark(self, freq: float | None) -> None:
        """Mark the channel nearest `freq` (or clear the mark if None)."""
        if freq is None:
            for m in self.marks:
                m.set_visible(False)
            self.mark_text.set_text("")
        else:
            i = self.info.chan_at(freq)
            f = self.info.freq[i]
            for m in self.marks:
                m.set_xdata([f, f])
                m.set_visible(True)
            text = self.describe(f)
            self.mark_text.set_text(text)
            print(text)
        self.fig.canvas.draw_idle()

    # ----- events -----

    def _on_resize(self, event) -> None:
        self._layout()
        self._declutter()
        self.fig.canvas.draw_idle()

    def _on_key(self, event) -> None:
        lo, hi = self.rfi_ax.get_xlim()
        w = hi - lo
        mid = 0.5 * (lo + hi)
        key = event.key
        if key in ("left", "right", "shift+left", "shift+right"):
            step = (1.0 if key.startswith("shift") else 0.25) * w
            step = -step if key.endswith("left") else step
            self.set_range(lo + step, hi + step, push=True)
        elif key in ("up", "+", "="):
            self.set_range(mid - w / 4, mid + w / 4, push=True)
        elif key in ("down", "-"):
            self.set_range(mid - w, mid + w, push=True)
        elif key == "a":
            self.autoscale_y()
            self.fig.canvas.draw_idle()
        elif key == "l":
            self._set_logy(not self.logy)
            self.fig.canvas.draw_idle()
        elif key == "i":
            self.show_bands = not self.show_bands
            self._apply_band_visibility()
            self.fig.canvas.draw_idle()
        elif key == "n":
            self.show_labels = not self.show_labels
            self._declutter()
            self.fig.canvas.draw_idle()
        elif key == "b":
            self.show_bad = not self.show_bad
            for pts in self.bad_points:
                for p, _ in pts:
                    p.set_visible(self.show_bad)
            self.fig.canvas.draw_idle()
        elif key in FONT_UP:
            self.set_fontscale(self.fontscale * FONT_STEP)
        elif key in FONT_DOWN:
            self.set_fontscale(self.fontscale / FONT_STEP)
        elif key in FONT_RESET:
            self.set_fontscale(1.0)
        elif key == "?":
            print(KEYS_HELP)

    def _on_scroll(self, event) -> None:
        if event.inaxes not in self.all_axes or event.xdata is None:
            return
        lo, hi = self.rfi_ax.get_xlim()
        scale = 1 / 1.5 if event.button == "up" else 1.5
        x = event.xdata
        self.set_range(x - (x - lo) * scale, x + (hi - x) * scale, push=True)

    def _on_click(self, event) -> None:
        tb = self.fig.canvas.toolbar
        if tb is not None and tb.mode:
            return  # the toolbar is zooming or panning
        if event.inaxes not in self.all_axes or event.xdata is None:
            return
        if event.button == 1:
            self.mark(event.xdata)
        elif event.button == 3:
            self.mark(None)


def free_keys() -> None:
    """Take the keys the viewer uses away from matplotlib's defaults."""
    import matplotlib as mpl

    used = {"left", "right", "l", "a", "i", "n", "b"} | FONT_UP | FONT_DOWN | FONT_RESET
    for name in list(mpl.rcParams):
        if name.startswith("keymap."):
            mpl.rcParams[name] = [k for k in mpl.rcParams[name] if k not in used]


def summarize(info: FlattenInfo, bands: list[RFIBand]) -> str:
    """A text summary of the file, for the terminal."""
    counts = info.flag_counts()
    nzero = info.numchan - counts["good"]
    lines = [
        f"{info.filename}: {info.numchan} channels, {info.freq.min():.3f} to {info.freq.max():.3f} MHz",
        f"  Zero-weighted {nzero} channels:  "
        + ", ".join(f"{n} {counts[n]}" for n in FLAG_NAMES[1:] if counts[n]),
    ]
    if info.ignorechan:
        lines.append(f"  -ignorechan {info.ignorechan}")
    if bands:
        lines.append(
            f"  {len(bands)} known RFI bands in range (press '?' in the plot for keys)"
        )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    """Run the viewer from the command line."""
    parser = argparse.ArgumentParser(
        description="Interactively plot the channel statistics in a .flatten file "
        "(written by -flatten in prepdata, prepsubband, prepfold, ...), "
        "with known RFI bands overlaid.",
        epilog=KEYS_HELP,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("flatfile", help="the .flatten file")
    parser.add_argument(
        "-f",
        "--freqs",
        nargs=2,
        type=float,
        metavar=("FLO", "FHI"),
        help="start zoomed in to FLO-FHI MHz",
    )
    parser.add_argument(
        "--rfi",
        action="append",
        default=[],
        metavar="FILE",
        help="more RFI bands, one per line as 'fmin fmax category label' (MHz); can repeat",
    )
    parser.add_argument(
        "--no-default-rfi",
        action="store_true",
        help="don't use PRESTO's list of common RFI bands (only those from --rfi)",
    )
    parser.add_argument(
        "--cats",
        help="comma-separated RFI categories to show (default all: "
        + ",".join(CATEGORY_COLORS)
        + ")",
    )
    parser.add_argument(
        "--hide-rfi", action="store_true", help="start with the RFI bands hidden"
    )
    parser.add_argument(
        "--linear", action="store_true", help="start with linear y axes"
    )
    parser.add_argument(
        "--fontscale",
        type=float,
        default=1.0,
        help="scale all fonts by this factor (default 1; ctrl +/- change it in the window)",
    )
    parser.add_argument(
        "--list-rfi",
        action="store_true",
        help="print the known RFI bands within the file's frequency range and exit",
    )
    parser.add_argument(
        "-o",
        "--output",
        metavar="FILE",
        help="save the plot to FILE (e.g. .png or .pdf) and exit, without the interactive window",
    )
    args = parser.parse_args(argv)

    info = read_flatten(args.flatfile)
    bands = [] if args.no_default_rfi else default_rfi_bands()
    for fn in args.rfi:
        bands += read_rfi_bands(fn)
    if args.cats:
        keep = {c.strip() for c in args.cats.split(",")}
        bands = [b for b in bands if b.category in keep]
    lo, hi = info.freq.min(), info.freq.max()
    inrange = [b for b in bands if b.overlaps(lo, hi)]

    if args.list_rfi:
        for b in inrange:
            print(f"{b.fmin:12.4f} {b.fmax:12.4f}  {b.category:12s} {b.label}")
        return 0

    import matplotlib as mpl

    if args.output:
        mpl.use("Agg")
    free_keys()
    import matplotlib.pyplot as plt

    print(summarize(info, inrange))
    viewer = FlattenViewer(
        info,
        inrange,
        show_bands=not args.hide_rfi,
        frange=tuple(sorted(args.freqs)) if args.freqs else None,
        logy=not args.linear,
        fontscale=args.fontscale,
    )
    if args.output:
        viewer.fig.savefig(args.output, dpi=100)
        print(f"Wrote '{args.output}'")
    else:
        plt.show()
    return 0


if __name__ == "__main__":
    sys.exit(main())
