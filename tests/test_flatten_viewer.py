"""Tests for presto.flatten (the .flatten reader and RFI band lists) and
bin/flatten_viewer.py, on a small synthetic .flatten file."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

from presto.flatten import (  # noqa: E402
    default_rfi_bands,
    read_flatten,
    read_rfi_bands,
)

HERE = Path(__file__).parent
SPEC = importlib.util.spec_from_file_location(
    "flatten_viewer", HERE.parent / "bin" / "flatten_viewer.py"
)
fv = importlib.util.module_from_spec(SPEC)
sys.modules["flatten_viewer"] = fv
SPEC.loader.exec_module(fv)

# 64 channels of 1 MHz from 1550 MHz: covers GPS L1 (1563-1588 MHz)
NCHAN, F0, DF = 64, 1550.0, 1.0
FLAGS = {0: "dead", 1: "dead", 20: "masked", 21: "masked", 40: "ratio", 63: "ignored"}


def write_flatten(path: Path) -> None:
    """Write a .flatten file in the format of src/flatten.c."""
    lines = [
        "# Bandpass flattening (-flatten) from a pre-pass through the data",
        "# sigma/mean (radiometer) test: used",
        f"# Zero-weighted {len(FLAGS)} of {NCHAN} channels",
        "# Zero-weighted channels (for -ignorechan): 0:1,20:21,40,63",
        "#%6s %14s %14s %14s %14s  %s"
        % ("chan", "freq(MHz)", "mean", "sigma", "weight", "flag"),
    ]
    for ii in range(NCHAN):
        flag = FLAGS.get(ii, "good")
        mean = 0.0 if flag == "dead" else 10.0 + ii
        sigma = 0.0 if flag == "dead" else 0.1 * mean * (1 + 0.01 * ii)
        weight = 1.0 / sigma if flag == "good" else 0.0
        lines.append(
            "%7d %14.6f %14.6g %14.6g %14.6g  %s"
            % (ii, F0 + ii * DF, mean, sigma, weight, flag)
        )
    path.write_text("\n".join(lines) + "\n")


@pytest.fixture
def flatfile(tmp_path: Path) -> Path:
    path = tmp_path / "test.flatten"
    write_flatten(path)
    return path


def test_read_flatten(flatfile: Path) -> None:
    info = read_flatten(flatfile)
    assert info.numchan == NCHAN
    assert np.allclose(info.freq, F0 + DF * np.arange(NCHAN))
    assert info.source == "a pre-pass through the data"
    assert info.ratio_test is True
    assert info.ignorechan == "0:1,20:21,40,63"
    counts = info.flag_counts()
    assert counts["good"] == NCHAN - len(FLAGS)
    assert counts["dead"] == 2 and counts["masked"] == 2
    assert np.all(info.weight[~info.good] == 0)
    assert np.isnan(info.ratio[0]) and info.ratio[5] == pytest.approx(0.105, rel=1e-5)
    assert info.chan_at(1570.2) == 20


def test_rfi_bands(tmp_path: Path) -> None:
    bands = default_rfi_bands()
    assert len(bands) > 30
    for b in bands:
        assert b.fmin <= b.fmax and b.label
        assert b.category in fv.CATEGORY_COLORS
    assert any("GPS L1" in b.label and b.fmin < 1575.42 < b.fmax for b in bands)

    path = tmp_path / "mine.txt"
    path.write_text("# my bands\n1600 1601.5 local  Site birdie\n1700 1700 local\n")
    mine = read_rfi_bands(path)
    assert [(b.fmin, b.fmax, b.category, b.label) for b in mine] == [
        (1600.0, 1601.5, "local", "Site birdie"),
        (1700.0, 1700.0, "local", "local"),
    ]
    path.write_text("1601 1600 local Backwards\n")
    with pytest.raises(ValueError):
        read_rfi_bands(path)


def key(name: str) -> SimpleNamespace:
    return SimpleNamespace(key=name)


def test_viewer(flatfile: Path, tmp_path: Path, capsys) -> None:
    info = read_flatten(flatfile)
    bands = [
        b for b in default_rfi_bands() if b.overlaps(info.freq.min(), info.freq.max())
    ]
    viewer = fv.FlattenViewer(info, bands)
    lo, hi = viewer.rfi_ax.get_xlim()
    assert lo < F0 and hi > F0 + (NCHAN - 1) * DF

    # Zoom in, pan, zoom out: the width halves, shifts, doubles
    viewer._on_key(key("up"))
    lo2, hi2 = viewer.rfi_ax.get_xlim()
    assert hi2 - lo2 == pytest.approx(0.5 * (hi - lo))
    viewer._on_key(key("right"))
    lo3, hi3 = viewer.rfi_ax.get_xlim()
    assert lo3 - lo2 == pytest.approx(0.25 * (hi2 - lo2))
    viewer._on_key(key("down"))
    assert viewer.rfi_ax.get_xlim()[1] - viewer.rfi_ax.get_xlim()[0] == pytest.approx(
        hi - lo
    )

    # The y axes fit the good channels in view
    viewer.set_range(1555.0, 1560.0)
    ymin, ymax = viewer.data_axes[0].get_ylim()
    assert ymin < 15.0 and ymax > 20.0 and ymax < 25.0

    # Toggles
    viewer._on_key(key("l"))
    assert viewer.data_axes[0].get_yscale() == "linear"
    viewer._on_key(key("i"))
    assert not any(a.get_visible() for arts in viewer.band_artists for a in arts)
    assert not any(t.get_visible() for t in viewer.band_labels)
    viewer._on_key(key("i"))
    viewer._on_key(key("b"))
    assert not any(p.get_visible() for pts in viewer.bad_points for p, _ in pts)

    # Font scaling: ctrl +/- (or > and <) scale every font; ctrl 0 resets
    size0 = viewer.title.get_fontsize()
    viewer._on_key(key("ctrl+="))
    viewer._on_key(key(">"))
    assert viewer.fontscale == pytest.approx(fv.FONT_STEP**2)
    assert viewer.title.get_fontsize() == pytest.approx(size0 * fv.FONT_STEP**2)
    assert viewer.band_labels[0].get_fontsize() == pytest.approx(
        fv.FONTS["band"] * fv.FONT_STEP**2
    )
    viewer._on_key(key("ctrl+-"))
    assert viewer.fontscale == pytest.approx(fv.FONT_STEP)
    viewer._on_key(key("ctrl+0"))
    assert viewer.fontscale == 1.0 and viewer.title.get_fontsize() == pytest.approx(
        size0
    )
    for _ in range(30):
        viewer._on_key(key("<"))
    assert viewer.fontscale == fv.FONT_MIN

    # Channel info names the GPS L1 band
    viewer.mark(1575.0)
    out = capsys.readouterr().out
    assert "chan 25" in out and "GPS L1" in out
    viewer.mark(None)
    assert viewer.mark_text.get_text() == ""

    outfile = tmp_path / "test.png"
    viewer.fig.savefig(outfile)
    assert outfile.stat().st_size > 0


def test_main(flatfile: Path, tmp_path: Path, capsys) -> None:
    outfile = tmp_path / "main.png"
    assert (
        fv.main(
            [
                str(flatfile),
                "-o",
                str(outfile),
                "-f",
                "1560",
                "1590",
                "--fontscale",
                "1.5",
            ]
        )
        == 0
    )
    assert outfile.stat().st_size > 0
    assert fv.main([str(flatfile), "--list-rfi", "--cats", "gnss"]) == 0
    out = capsys.readouterr().out
    assert "GPS L1" in out and "Iridium" not in out
