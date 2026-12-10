#!/usr/bin/env python3
"""
coherent_sift.py -- sift coherentsearch candidates across DMs and observations.

The analogue of ACCEL_sift.py for the ``.cohout`` candidate files written by
PRESTO's ``coherentsearch`` (or by CoherentSearch.jl, whose files are the same),
for a search run over many DMs and, optionally, many observations (epochs).

Each input file holds the candidates from ONE (observation, DM) pair, and its
name encodes both, e.g. ``NGC6624_03L_DM87.10_red.cohout`` -> obs="NGC6624_03L",
DM=87.10 (see ``--regex``).  Deep-pass files (``*_deep.cohout``, from
``coherentsearch -deep``) map to the same (observation, DM) pair and are read
too, unless ``--no-deep`` is given.  The columns are::

    rank   S/N   Frequency(Hz)   Period(ms)   #Harm   Ducy(%)   [Known PSR]

``Ducy(%)`` (the best-fitting boxcar's duty cycle) may be missing from old
files, and ``Known PSR`` is present only on rows that ``coherentsearch``
matched to a catalogue pulsar (``coherentsearch -rewrite`` adds it to files
CoherentSearch.jl wrote).

The sifting proceeds in three stages:

1. Per observation, collapse candidates across DM into "detections": groups of
   rows at (nearly) the same frequency but different DM.  For each detection we
   record the S/N-vs-DM behaviour: where it peaks, how many DMs it spans,
   whether the peak sits on the edge of the searched DM range, etc.  When the
   observation length T is known (see below) the grouping tolerance is in
   Fourier bins (``--within-bins``), otherwise fractional (``--within-tol``).
2. Across observations, link detections into "signals" (see below).
3. Collapse simple harmonic relations, score every signal for pulsar-likeness,
   and rank.

Nothing here is specific to any source or DM range: the DM grid, the
observation set and the frequency scale are all learned from the input files.

Pulsar-likeness rewards signals that (a) are strong, (b) peak at a *non-edge*
DM, (c) behave across DM the way dispersion predicts, and (d) recur in other
observations more closely than chance explains.  Broadband, edge-peaked and
single-DM detections are flagged and down-ranked, never silently dropped (use
``--min-score`` to trim the tail).  With a single observation, (d) says
nothing, and the ranking rests on S/N and the DM behaviour alone.

**Linking observations.**  A search over many DMs leaves tens of thousands of
noise detections per observation, so matches between two candidate lists are
common by chance, and being "seen twice" is no evidence by itself.  Frequency
matching therefore has two levels.  An isolated pulsar recurs at the same
barycentric frequency to a fraction of a Fourier bin, 1/T (``iso-link``,
within ``--iso-bins`` of the shorter observation); a binary's apparent
frequency moves by up to ~v/c ~ 1e-4 between epochs (``binary-link``, within
``--cross-tol``).  Both also need the peak DMs to agree, within the DM extent
of the two detections.  Each match is then scored by its chance probability:
the expected number of the other observation's detections at least as strong,
at an agreeing DM, and at least as close in frequency, with the density counted
from that observation's own detections around the frequency.  So a match to a
fraction of a bin is worth many decades, and one across the binary window
counts only where the list is sparse.  A signal's ``Nchance`` is the product
over its links times the number of detections that could have anchored it: how
many signals linked this well chance alone should give in the whole sift.
Links earn score only where ``Nchance`` < 1, and that is required for the
``PULSAR?`` class; each further observation multiplies the improbability.  A
match that chance explains easily (p > ``LINK_P_MAX``) is not linked at all.
Before linking, an observation's weaker detections within ``--harm-tol`` of a
stronger one are dropped as fragments of it.  The tests of DM behaviour are
weighted by S/N**2 across a signal's observations, so a weak partner cannot
dilute what its strongest detection shows.

**DM behaviour against dispersion.**  Counting DM trials is a poor test: with a
fine DM grid a millisecond pulsar legitimately spans only a few trials, while a
DM-independent (zero-DM-like) signal spans them all.  So when the observing
band is known, each detection's S/N-vs-DM curve is compared with dispersion
smearing.  A pulse of width W = duty x P loses S/N once the sweep across the
band, KDM * dDM * (nu_lo**-2 - nu_hi**-2), becomes comparable to W, roughly as
S/N(dDM) = S0 / sqrt(1 + (dDM / (s * dDM_W))**2) with dDM_W the offset whose
sweep equals W.  The fit leaves the width factor s free over 0.5-3 (the boxcar
duty is coarse) and treats a DM with no row as below the files' own threshold.
The misfit is a PENALTY only (``P_DMFIT``): for a faint fast signal, noise
decorrelates across DM on the same scale a pulsar does, so a consistent curve
is not evidence for a pulsar, but an inconsistent one is evidence against.  A
contiguous span more than ``RHO_BROAD`` times what dispersion allows is flagged
``DM-too-broad`` and penalised further: the signature of RFI.  When the
expected span exceeds the whole DM grid (slow pulsars on a narrow grid) the
test cannot reject anything and the signal is flagged ``DM-untested``.  The
band comes from the PRESTO ``.inf`` beside each candidate file (``<stem>.inf``
for ``<stem>.cohout`` or ``<stem>_deep.cohout``; ``rednoise`` writes
``<stem>_red.inf``), or from ``--band``.  Without it the trial-count terms
(``W_DMEXTENT``, ``P_BROADBAND``, ``P_SINGLEDM``) are used, as before.

The text report ends with a one-character-per-DM S/N trace of each signal's
strongest observation whenever there is more than one DM (fixed bands, see
``TRACE_BANDS``; ``|`` marks where the expected curve falls to threshold), on a
common DM grid with a ruler above it.
"""

from __future__ import annotations

import argparse
import bisect
import glob
import html
import math
import os
import re
import sys
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from typing import TextIO, TypeVar

T = TypeVar("T")

# ----------------------------------------------------------------------------
# Tunable scoring weights.  Edit these to change how the ranking is composed;
# every term is reported in the per-candidate breakdown (--verbose), so the
# ranking stays auditable.  (PRESTO's sifting module uses the same module-level
# convention.)
# ----------------------------------------------------------------------------
# fmt: off
W_STRENGTH = 3.0     # x log2(peak S/N of the strongest observation)
W_LINK = 4.0         # per decade by which chance fails to explain a signal's links
LINK_SLACK = 0.0     # credit starts where ~10**LINK_SLACK chance links this good are expected
LINK_CAP = 8.0       # decades credited at most (beyond the slack)
LINK_P_MAX = 0.1     # a cross-obs match is linked only if chance explains it this rarely
W_DMEXTENT = 2.0     # x min(median #DMs per obs, cap) -- being DM-extended
DMEXTENT_CAP = 6.0
P_EDGE = 4.0         # penalty x fraction of obs whose peak DM is at the grid edge
P_BROADBAND = 2.0    # extra penalty x frac of obs that are full-span AND edge-peaked
P_SINGLEDM = 5.0     # penalty x fraction of obs detected at a single DM (no neighbour)
# With the observing band known (from each file's .inf, or --band), the DM
# behaviour is scored against dispersion instead of by counting DM trials:
P_DMFIT = 12.0       # penalty x (1 - exp(-(chi2/DMFIT_CHI2)**2)): S/N-vs-DM curve vs smearing
DMFIT_CHI2 = 2.0     # mean squared misfit (noise units) that costs 63% of P_DMFIT
DMFIT_FRAC = 0.15    # fractional model error added in quadrature to the unit noise
DMFIT_SCALES = (0.5, 0.7, 1.0, 1.4, 2.0, 3.0)  # free pulse-width factor of the fit
RHO_BROAD = 4.0      # observed/expected span above this is wider than dispersion
P_TOOBROAD = 8.0     # allows: penalty x fraction of obs where it is (RFI-like)
# fmt: on

# Dispersion constant, s MHz^2 pc^-1 cm^3: a pulse at frequency nu (MHz) is
# delayed by KDM * DM / nu**2 seconds.
KDM = 4.148808e3

# Fixed S/N bands for the one-character-per-DM trace (text report).  A DM with
# no row, or a row below the first edge, is a blank.
TRACE_BANDS = ((5.0, "."), (6.0, ":"), (7.0, "+"), (8.0, "*"), (10.0, "#"))
TRACE_EXPECT = "|"   # where the expected S/N-vs-DM curve would fall to threshold

# Cross-observation frequency matching has two levels.  An isolated pulsar
# repeats at the same barycentric frequency to within its Fourier resolution,
# ~1/T; a binary's apparent frequency moves by up to ~v/c ~ 1e-4 between epochs.
# A match is credited by how rarely CHANCE would give one as good: the expected
# number of the other observation's detections that are at least as strong,
# agree in DM, and fall at least as close in frequency (see `_link_log10p`).  So
# a match to a fraction of a Fourier bin is worth many decades, and one across
# the whole binary window only counts when the candidate list is sparse there.
FREQ_FLOOR_BINS = 0.02   # frequency offsets below this many 1/T bins are not resolved
FREQ_FLOOR_FRAC = 1e-7   # the same floor, fractional, when T is unknown
ISO_FRAC = 1e-6          # the isolated level, fractional, when T is unknown
DENS_WIN_FRAC = 2e-3     # half-width (fraction of f) of the window the chance
DENS_WIN_BINS = 200.0    # density is counted over, but at least this many 1/T bins;
DENS_MIN_COUNT = 5       # widened (doubling) until it holds this many, or all of the obs

# Cap on how many of the strongest signals are cross-checked for harmonic
# relations.  Harmonics of the noise tail are irrelevant (only the top handful
# of signals are ever displayed), and an all-pairs check over every signal is
# O(N**2): ruinous when a tight tolerance yields tens of thousands of them.
HARMONIC_TOPK = 500

# A signal must peak in the interior (see edge test) unless its period exceeds
# this, in which case full-DM-span coverage is not held against it.  Long-period
# pulsars legitimately smear across a wide DM range.
DEFAULT_LONG_PERIOD_MS = 100.0

# Palette for per-observation SVG traces (colour-blind-friendly-ish, cycles).
# fmt: off
_PALETTE = [
    "#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#b07aa1", "#76b7b2",
    "#edc948", "#ff9da7", "#9c755f", "#bab0ac", "#1b9e77", "#d95f02",
]
# fmt: on

# What a bare directory is searched for.  Explicit file names and globs are
# taken as given.
CAND_GLOB = "*.cohout"
DEEP_SUFFIX = "_deep.cohout"
# A dips (negative-going boxcar) search tags its stem: ``<stem>_dips.cohout``
# and ``<stem>_dips_deep.cohout``.  Its S/N is the dip's, so a bare directory
# skips such files; name them explicitly to sift them.
DIPS_TAG = "_dips"


# ----------------------------------------------------------------------------
# Parsing
# ----------------------------------------------------------------------------
@dataclass
class Row:
    """A single candidate line at one (obs, DM).

    Attributes
    ----------
    snr : float
        The candidate's S/N.
    freq : float
        Spin frequency (Hz).
    period_ms : float
        Spin period (ms).
    numharm : int
        Number of harmonics summed.
    ducy : float or None
        Best-fitting boxcar duty cycle as a fraction (the file stores a
        percentage); None when the file has no such column or wrote ``-``.
    known : str or None
        The catalogue pulsar coherentsearch matched it to, if any.
    deep : bool
        Whether it came from a deep-pass (``*_deep.cohout``) file.
    """

    snr: float
    freq: float
    period_ms: float
    numharm: int
    ducy: float | None = None
    known: str | None = None
    deep: bool = False


def parse_name(path: str, regex: re.Pattern) -> tuple[str, float] | None:
    """Get the observation and DM from a file's basename.

    Parameters
    ----------
    path : str
        The candidate file.
    regex : re.Pattern
        A pattern with named groups ``obs`` and ``dm``.

    Returns
    -------
    tuple of (str, float) or None
        ``(obs, dm)``, or None if the name does not match.
    """
    m = regex.search(os.path.basename(path))
    if not m:
        return None
    gd = m.groupdict()
    try:
        return gd["obs"], float(gd["dm"])
    except (KeyError, ValueError):
        return None


def is_deep(path: str) -> bool:
    """Whether path is a deep-pass candidate file (``*_deep.cohout``)."""
    return os.path.basename(path).endswith(DEEP_SUFFIX)


def _cand_stem(path: str) -> str:
    """path without ``_deep.cohout`` or its extension."""
    return path[: -len(DEEP_SUFFIX)] if is_deep(path) else os.path.splitext(path)[0]


def is_dips(path: str) -> bool:
    """Whether path is from a dips search (``*_dips.cohout``, ``*_dips_deep.cohout``)."""
    return _cand_stem(path).endswith(DIPS_TAG)


@dataclass
class ObsInfo:
    """What the dispersion test needs about one observation.

    Attributes
    ----------
    T : float or None
        Observation length (s), from the ``.inf``; None if unknown.
    nu_lo, nu_hi : float or None
        Centre frequencies (MHz) of the lowest and highest channels.
    snr_floor : float
        The lowest S/N in its candidate files: the threshold they were cut at.
    """

    T: float | None = None
    nu_lo: float | None = None
    nu_hi: float | None = None
    snr_floor: float = float("inf")

    @property
    def sweep(self) -> float | None:
        """Dispersive delay across the band per unit DM (s), or None."""
        if not self.nu_lo or not self.nu_hi or self.nu_hi <= self.nu_lo:
            return None
        return KDM * (self.nu_lo**-2 - self.nu_hi**-2)


def inf_path_for(path: str) -> str:
    """The PRESTO ``.inf`` expected beside a candidate file."""
    stem = _cand_stem(path)
    if stem.endswith(DIPS_TAG):
        stem = stem[: -len(DIPS_TAG)]
    return stem + ".inf"


def read_inf(path: str) -> ObsInfo | None:
    """T and the band edges from a PRESTO ``.inf`` file, or None if unreadable.

    The band runs from the centre of the low channel to the centre of the high
    one: ``nu_hi = lofreq + (numchan - 1) * chan_bw``, falling back to
    ``lofreq + total_bw - chan_bw`` when the channel count is absent.
    """
    vals = {}
    keys = {
        "Number of bins in the time series": "N",
        "Width of each time series bin": "dt",
        "Central freq of low channel": "lofreq",
        "Total bandwidth": "bw",
        "Number of channels": "nchan",
        "Channel bandwidth": "chanbw",
    }
    try:
        with open(path) as fh:
            for line in fh:
                if "=" not in line:
                    continue
                k, v = line.split("=", 1)
                for key, name in keys.items():
                    if k.strip().startswith(key):
                        try:
                            vals[name] = float(v.split()[0])
                        except (ValueError, IndexError):
                            pass
    except OSError:
        return None
    info = ObsInfo()
    if "N" in vals and "dt" in vals:
        info.T = vals["N"] * vals["dt"]
    lo, chanbw = vals.get("lofreq"), vals.get("chanbw")
    if lo and chanbw:
        if vals.get("nchan"):
            info.nu_lo, info.nu_hi = lo, lo + (vals["nchan"] - 1) * chanbw
        elif vals.get("bw"):
            info.nu_lo, info.nu_hi = lo, lo + vals["bw"] - chanbw
    return info


def read_rows(path: str, min_snr: float) -> list[Row]:
    """Read the candidate rows from one file.

    Parameters
    ----------
    path : str
        A ``.cohout`` file.
    min_snr : float
        Rows with a lower S/N are skipped.

    Returns
    -------
    list of Row
        The candidates, in file order.
    """
    deep = is_deep(path)
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 5:
                continue
            try:
                snr = float(parts[1])
                freq = float(parts[2])
                period_ms = float(parts[3])
                numharm = int(float(parts[4]))
            except ValueError:
                continue
            # Optional 6th column: duty cycle in percent, or "-" when it was
            # never measured.  Files written before it existed lack it.
            ducy = None
            known = None
            if len(parts) >= 6:
                try:
                    ducy = float(parts[5]) / 100.0
                except ValueError:
                    ducy = None
                # Anything after it is the Known PSR label.
                if len(parts) >= 7:
                    known = " ".join(parts[6:])
            if freq <= 0.0 or snr < min_snr:
                continue
            rows.append(Row(snr, freq, period_ms, numharm, ducy, known, deep))
    return rows


# ----------------------------------------------------------------------------
# Fractional-frequency clustering
# ----------------------------------------------------------------------------
def cluster_by_freq(
    items: Iterable[T],
    freq_of: Callable[[T], float],
    tol: float,
    abs_tol: float | None = None,
) -> list[list[T]]:
    """Greedy 1-D clustering of items by frequency.

    Items are sorted by frequency; a new cluster starts whenever the gap to the
    running cluster mean exceeds ``tol`` (fractional), or ``abs_tol`` (Hz) when
    that is given.  Linkage to the centroid, not to the previous point, keeps a
    long chain of barely-touching points from drifting arbitrarily far apart.

    Parameters
    ----------
    items : iterable
        The things to cluster.
    freq_of : callable
        Gives an item's frequency.
    tol : float
        Fractional frequency tolerance.
    abs_tol : float, optional
        Absolute tolerance (Hz), used instead of ``tol``.  Within one
        observation, a fixed number of Fourier bins (``bins / T``) is the
        natural scale: a fractional tolerance is ~100 bins at 400 Hz for a
        7-hour observation and a small fraction of a bin at 0.1 Hz.

    Returns
    -------
    list of list
        The clusters, in increasing frequency.
    """
    ordered = sorted(items, key=freq_of)
    clusters = []
    cur, cur_sumf, cur_n = [], 0.0, 0
    for it in ordered:
        f = freq_of(it)
        lim = abs_tol if abs_tol is not None else tol * (cur_sumf / cur_n if cur_n else f)
        if cur and abs(f - cur_sumf / cur_n) > lim:
            clusters.append(cur)
            cur, cur_sumf, cur_n = [], 0.0, 0
        cur.append(it)
        cur_sumf += f
        cur_n += 1
    if cur:
        clusters.append(cur)
    return clusters


def _wmedian(xs: Sequence[float], ws: Sequence[float]) -> float:
    """Weighted median of xs (the plain median when the weights are equal)."""
    if len(set(ws)) <= 1:
        return _median(xs)
    pairs = sorted(zip(xs, ws))
    half = 0.5 * sum(ws)
    acc = 0.0
    for x, w in pairs:
        acc += w
        if acc >= half:
            return x
    return pairs[-1][0]


def _median(xs: Sequence[float]) -> float:
    """The median of xs (0 if it is empty)."""
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


# ----------------------------------------------------------------------------
# Stage 1: per-observation detections (collapse across DM)
# ----------------------------------------------------------------------------
@dataclass
class Detection:
    """One observation's view of a signal: its hits across the DM grid.

    The peak-S/N row sets ``freq``, ``period_ms``, ``numharm``, ``ducy`` and
    ``deep``; ``known`` is the label of the strongest labelled row, if any.
    The fields after ``hits`` are filled by `finalize`.
    """

    obs: str
    freq: float = 0.0
    period_ms: float = 0.0
    numharm: int = 0
    ducy: float | None = None
    deep: bool = False
    known: str | None = None
    best_snr: float = 0.0
    best_dm: float = 0.0
    known_snr: float = 0.0
    hits: dict = field(default_factory=dict)  # dm -> (snr, freq)
    dms: list = field(default_factory=list)
    ndms: int = 0
    dm_min: float = 0.0
    dm_max: float = 0.0
    peak_at_edge: bool = False
    has_neighbour: bool = False
    has_gaps: bool = False
    full_span: bool = False
    run_lo: int = 0  # grid indices of the contiguous run around the peak
    run_hi: int = 0
    span_dm: float = 0.0  # its extent in DM: (run_hi - run_lo + 1) * dm_step
    expected_span: float | None = None  # what dispersion predicts (DM units)
    rho: float | None = None  # span_dm / expected (clipped to the grid)
    dm_chi2: float | None = None  # misfit of the S/N-vs-DM trace (see _curve_misfit)
    grid_span: float = 0.0  # the whole searched DM range, len(grid) * dm_step

    def finalize(
        self,
        dm_index: dict[float, int],
        dm_grid: list[float],
        info: ObsInfo | None = None,
        dm_step: float = 1.0,
    ) -> None:
        """Derive the DM-behaviour fields from ``hits``.

        Parameters
        ----------
        dm_index : dict
            Each searched DM's index in the grid.
        dm_grid : list of float
            Every searched DM, in increasing order.
        info : ObsInfo, optional
            The observation's band and S/N floor; enables the dispersion test.
        dm_step : float, optional
            The (median) DM grid spacing.
        """
        self.dms = sorted(self.hits)
        self.ndms = len(self.dms)
        self.dm_min, self.dm_max = self.dms[0], self.dms[-1]
        self.peak_at_edge = self.best_dm in (dm_grid[0], dm_grid[-1])
        self.full_span = self.ndms == len(dm_grid)
        idx = [dm_index[d] for d in self.dms]
        diffs = [b - a for a, b in zip(idx[:-1], idx[1:])]
        self.has_neighbour = any(d == 1 for d in diffs)
        self.has_gaps = any(d > 1 for d in diffs)
        # The contiguous run of DMs around the peak, bridging single missing
        # trials (a dip just under threshold), but not longer gaps: scattered
        # same-frequency hits far from the peak are noise, not DM extent.
        have = set(idx)
        ip = dm_index[self.best_dm]
        lo = hi = ip
        while lo - 1 in have or (lo - 2 in have and lo - 1 >= 0):
            lo -= 1 if lo - 1 in have else 2
        while hi + 1 in have or (hi + 2 in have and hi + 1 < len(dm_grid)):
            hi += 1 if hi + 1 in have else 2
        self.run_lo, self.run_hi = lo, hi
        self.span_dm = (hi - lo + 1) * dm_step
        self.grid_span = len(dm_grid) * dm_step
        sweep = info.sweep if info else None
        if sweep and math.isfinite(info.snr_floor) and info.snr_floor > 0:
            ducy = self.ducy if self.ducy else 1.0 / (2.0 * max(self.numharm, 1))
            width_s = ducy * self.period_ms * 1e-3
            dm_w = width_s / sweep  # DM offset whose sweep equals the pulse width
            floor = info.snr_floor
            excess = max((self.best_snr / floor) ** 2 - 1.0, 0.0)
            self.expected_span = 2.0 * dm_w * math.sqrt(excess)
            ref = min(max(self.expected_span, dm_step), len(dm_grid) * dm_step)
            self.rho = self.span_dm / ref
            self.dm_chi2 = self._curve_misfit(dm_grid, ip, dm_w, floor)

    def _curve_misfit(
        self, dm_grid: list[float], ip: int, dm_w: float, floor: float
    ) -> float:
        """Mean squared S/N residual of the trace against dispersion smearing.

        The model is ``S0 / sqrt(1 + ((DM - DM0) / (s * dm_w))**2)`` centred on
        the peak, with the width factor ``s`` free over ``DMFIT_SCALES`` (the
        boxcar duty is coarse, and a pulse's effective width is not its
        boxcar's).  Inside the contiguous run a present DM contributes
        ``obs - model``; a DM the model puts above threshold but that has no
        row is censored and contributes ``model - floor``.  Hits outside the
        run are ignored.  Residuals are in S/N units, i.e. units of the noise.
        """
        best = float("inf")
        s0, dm0 = self.best_snr, dm_grid[ip]
        n = len(dm_grid)
        for s in DMFIT_SCALES:
            w = max(s * dm_w, 1e-12)
            reach = w * math.sqrt(max((s0 / floor) ** 2 - 1.0, 0.0))
            js = set(range(self.run_lo, self.run_hi + 1))
            for j in range(n):
                if abs(dm_grid[j] - dm0) < reach:
                    js.add(j)
            tot = 0.0
            for j in js:
                model = s0 / math.sqrt(1.0 + ((dm_grid[j] - dm0) / w) ** 2)
                hit = self.hits.get(dm_grid[j]) if self.run_lo <= j <= self.run_hi else None
                if hit is not None:
                    r = hit[0] - model
                else:
                    r = max(model - floor, 0.0)
                tot += r * r / (1.0 + (DMFIT_FRAC * model) ** 2)
            best = min(best, tot / max(len(js), 1))
        return best


def build_detections(
    obs: str,
    rows: list[tuple[float, Row]],
    within_tol: float,
    dm_index: dict[float, int],
    dm_grid: list[float],
    info: ObsInfo | None = None,
    within_bins: float | None = None,
    dm_step: float = 1.0,
) -> list[Detection]:
    """Collapse one observation's candidates into per-frequency detections.

    Rows are clustered by frequency; within a cluster the strongest hit per DM
    is kept, and the cluster's peak-S/N hit defines the detection's frequency,
    period and number of harmonics.

    Parameters
    ----------
    obs : str
        The observation's name.
    rows : list of (float, Row)
        Its candidates, each with its DM.
    within_tol : float
        Fractional frequency tolerance for grouping DMs (used when T is unknown).
    dm_index : dict
        Each searched DM's index in the grid.
    dm_grid : list of float
        Every searched DM, in increasing order.
    info : ObsInfo, optional
        T, band and S/N floor of the observation.
    within_bins : float, optional
        Grouping tolerance in Fourier bins, used when ``info.T`` is known.
    dm_step : float, optional
        The (median) DM grid spacing.

    Returns
    -------
    list of Detection
    """
    abs_tol = (
        within_bins / info.T
        if (within_bins is not None and info is not None and info.T)
        else None
    )
    clusters = cluster_by_freq(rows, lambda dr: dr[1].freq, within_tol, abs_tol)
    dets = []
    for cl in clusters:
        det = Detection(obs=obs)
        for dm, row in cl:
            prev = det.hits.get(dm)
            if prev is None or row.snr > prev[0]:
                det.hits[dm] = (row.snr, row.freq)
            if row.snr > det.best_snr:
                det.best_snr = row.snr
                det.best_dm = dm
                det.freq = row.freq
                det.period_ms = row.period_ms
                det.numharm = row.numharm
                det.ducy = row.ducy
                det.deep = row.deep
            if row.known and row.snr > det.known_snr:
                det.known = row.known
                det.known_snr = row.snr
        det.finalize(dm_index, dm_grid, info, dm_step)
        dets.append(det)
    return dets


# ----------------------------------------------------------------------------
# Stage 2: cross-observation signals
# ----------------------------------------------------------------------------
@dataclass
class Signal:
    """Detections at (nearly) the same frequency, at most one per observation.

    The fields after ``dets`` are filled by `Signal.finalize`, `mark_harmonics`
    and `score_signal`.
    """

    freq: float = 0.0
    period_ms: float = 0.0
    dets: dict = field(default_factory=dict)  # obs -> Detection (best per obs)
    n_obs: int = 0
    sum_snr: float = 0.0
    max_snr: float = 0.0
    freq_frac_spread: float = 0.0
    links: dict = field(default_factory=dict)  # obs -> (decades, |df| in bins or None)
    link_sig: float = 0.0  # summed decades of chance improbability over the links
    log_nchance: float = 0.0  # log10 expected number of chance signals linked this well
    link_iso: bool = False  # every link is within the isolated-pulsar level
    dm_med: float = 0.0
    dm_mad_steps: float = 0.0
    ducy_med: float | None = None  # median duty cycle across obs (fraction)
    median_ndms: float = 0.0
    frac_edge: float = 0.0
    frac_single: float = 0.0
    frac_broadband: float = 0.0
    rho_med: float | None = None  # median observed/expected DM span (band known)
    chi2_med: float | None = None  # median S/N-vs-DM curve misfit (band known)
    frac_untested: float = 0.0  # fraction of obs whose expected span exceeds the grid
    frac_toobroad: float = 0.0  # fraction of obs with rho > RHO_BROAD
    deep: bool = False  # its strongest detection came from a deep pass
    known: str | None = None
    score: float = 0.0
    components: dict = field(default_factory=dict)
    flags: list = field(default_factory=list)
    klass: str = ""
    harmonic_of: Signal | None = None
    harm_str: str = ""

    def finalize(self, dm_step: float, long_period_ms: float) -> None:
        """Summarise the detections.

        Parameters
        ----------
        dm_step : float
            The (median) DM grid spacing.
        long_period_ms : float
            Periods above this are exempt from the broadband test.
        """
        obs_dets = list(self.dets.values())
        self.n_obs = len(obs_dets)
        snrs = [d.best_snr for d in obs_dets]
        self.sum_snr = sum(snrs)
        self.max_snr = max(snrs)
        # Representative freq/period: the strongest observation.
        best = max(obs_dets, key=lambda d: d.best_snr)
        self.freq = best.freq
        self.period_ms = best.period_ms
        self.deep = best.deep
        labelled = [d for d in obs_dets if d.known]
        if labelled:
            self.known = max(labelled, key=lambda d: d.known_snr).known
        freqs = [d.freq for d in obs_dets]
        fmean = sum(freqs) / len(freqs)
        self.freq_frac_spread = (max(freqs) - min(freqs)) / fmean if fmean else 0.0
        peak_dms = sorted(d.best_dm for d in obs_dets)
        self.dm_med = peak_dms[len(peak_dms) // 2]
        mad = _median([abs(d - self.dm_med) for d in peak_dms])
        self.dm_mad_steps = mad / dm_step if dm_step else 0.0
        # The per-observation tests below are weighted by S/N**2, so a weak
        # partner (often a chance one) cannot dilute what the strong detection
        # shows; with comparable detections they are plain fractions/medians.
        wts = [d.best_snr**2 for d in obs_dets]
        wsum = sum(wts)

        def wfrac(flags: Iterable[bool]) -> float:
            return sum(w for w, f in zip(wts, flags) if f) / wsum

        self.median_ndms = _wmedian([d.ndms for d in obs_dets], wts)
        # A real pulsar's duty cycle should be consistent across epochs and DMs.
        ducys = [d.ducy for d in obs_dets if d.ducy is not None]
        self.ducy_med = _median(ducys) if ducys else None
        self.frac_edge = wfrac(d.peak_at_edge for d in obs_dets)
        self.frac_single = wfrac(not d.has_neighbour for d in obs_dets)
        self.frac_broadband = wfrac(
            d.full_span and d.peak_at_edge and d.period_ms < long_period_ms
            for d in obs_dets
        )
        fit = [(d, w) for d, w in zip(obs_dets, wts) if d.rho is not None]
        if fit:
            fw = [w for _, w in fit]
            self.rho_med = _wmedian([d.rho for d, _ in fit], fw)
            self.chi2_med = _wmedian([d.dm_chi2 for d, _ in fit], fw)
            self.frac_untested = wfrac(
                d.rho is not None and d.expected_span > d.grid_span for d in obs_dets
            )
            self.frac_toobroad = wfrac(
                d.rho is not None and d.rho > RHO_BROAD for d in obs_dets
            )


def _fmt_nchance(s: Signal) -> str:
    """Expected number of chance signals linked as well, or '-' if unlinked."""
    if not s.links:
        return "-"
    n = 10.0**s.log_nchance
    return "%.2g" % n if n >= 1e-3 else "1e%d" % math.floor(s.log_nchance)


def _fmt_ducy(d: float | None) -> str:
    """Duty cycle as a percentage string, or '-' when it was never reported."""
    return "-" if d is None else "%.2f" % (100.0 * d)


def _dm_tol(a: Detection, b: Detection, dm_step: float) -> float:
    """How far apart two detections' peak DMs may be and still be one source.

    Each peak is uncertain by about half the DM extent of its detection: the
    larger of its contiguous span and the span dispersion predicts.  The sum,
    plus one grid step, is the agreement window.
    """

    def half(d: Detection) -> float:
        ext = max(d.span_dm, d.expected_span or 0.0)
        return 0.5 * min(ext, d.grid_span or ext)

    return half(a) + half(b) + dm_step


def _link_log10p(
    a: Detection,
    b: Detection,
    pool: list[Detection],
    pool_freqs: list[float],
    dm_tol: float,
    t_short: float | None,
) -> tuple[float, float | None]:
    """log10 of the chance that obs B offers a match to `a` as good as `b`.

    "As good" means at least as strong as `b`, with a peak DM within `dm_tol`
    of `a`'s, and at least as close in frequency.  The local density of such
    detections is counted in `pool` (all of obs B's detections, sorted by
    frequency) over a window around `a`'s frequency, so it adapts to however
    crowded the candidate list is there; `b` itself is always in the count.
    The window is doubled until it holds ``DENS_MIN_COUNT`` such detections or
    the whole observation, so the density of rare, strong detections is not
    set by `b` alone in a narrow window.  The expected number inside +-|df| is then lam = density * 2|df|, and the
    chance of at least one is 1 - exp(-lam).  |df| is floored at
    ``FREQ_FLOOR_BINS`` / T (or ``FREQ_FLOOR_FRAC`` * f without T), below which
    the frequencies are not resolved.

    Returns
    -------
    (float, float or None)
        log10 of the chance probability, and |df| in Fourier bins of the
        shorter observation (None when T is unknown).
    """
    f = a.freq
    df_abs = abs(b.freq - f)
    if t_short:
        floor = FREQ_FLOOR_BINS / t_short
        win = max(DENS_WIN_FRAC * f, DENS_WIN_BINS / t_short)
        dbins = df_abs * t_short
    else:
        floor = FREQ_FLOOR_FRAC * f
        win = DENS_WIN_FRAC * f
        dbins = None
    lo_all, hi_all = pool_freqs[0], pool_freqs[-1]
    while True:
        lo, hi = max(f - win, lo_all), min(f + win, hi_all)
        i0 = bisect.bisect_left(pool_freqs, lo)
        i1 = bisect.bisect_right(pool_freqs, hi)
        count = 0
        for c in pool[i0:i1]:
            if c.best_snr >= b.best_snr and abs(c.best_dm - a.best_dm) <= dm_tol:
                count += 1
        if count >= DENS_MIN_COUNT or (lo <= lo_all and hi >= hi_all):
            break
        win *= 2.0
    width = max(hi - lo, 2.0 * floor)
    lam = max(count, 1) * 2.0 * max(df_abs, floor) / width
    p = -math.expm1(-lam)
    return (math.log10(p) if p > 0 else -300.0), dbins


def build_signals(
    detections: list[Detection],
    cross_tol: float,
    dm_step: float,
    long_period_ms: float,
    obs_info: dict[str, ObsInfo] | None = None,
    iso_bins: float = 1.0,
    merge_tol: float = 1e-5,
) -> list[Signal]:
    """Link per-observation detections into cross-observation signals.

    First each observation's detections within ``merge_tol`` of a stronger
    one are dropped.  Then detections are taken strongest first.  Each one not yet used anchors a
    signal, and from every other observation it takes the unused detection
    that (a) lies within ``cross_tol`` fractionally (the binary level), (b)
    peaks at an agreeing DM (`_dm_tol`), and (c) is least likely to be a chance
    match (`_link_log10p`), provided that chance is at most ``LINK_P_MAX``.
    A match that chance explains is not linked: both detections stay separate
    single-observation signals.

    Parameters
    ----------
    detections : list of Detection
        Every observation's detections.
    cross_tol : float
        Fractional frequency window for a match across observations.
    dm_step : float
        The (median) DM grid spacing.
    long_period_ms : float
        Periods above this are exempt from the broadband test.
    obs_info : dict, optional
        Each observation's `ObsInfo`, for T.
    iso_bins : float, optional
        A link whose frequencies agree within this many 1/T bins (of the
        shorter observation) is at the isolated-pulsar level.
    merge_tol : float, optional
        Fractional tolerance within which one observation's weaker detections
        are dropped as fragments of its strongest.

    Returns
    -------
    list of Signal
    """
    obs_info = obs_info or {}
    pools: dict[str, list[Detection]] = {}
    for d in detections:
        pools.setdefault(d.obs, []).append(d)
    # Within one observation, keep only the strongest of detections within
    # merge_tol of each other: the weaker are fragments of the same signal
    # (RFI that wanders over many bins, a pulsar split by the bin grouping).
    for o in pools:
        pools[o] = [
            max(cl, key=lambda d: d.best_snr)
            for cl in cluster_by_freq(pools[o], lambda d: d.freq, merge_tol)
        ]
    detections = [d for lst in pools.values() for d in lst]
    pool_freqs = {}
    for o, lst in pools.items():
        lst.sort(key=lambda d: d.freq)
        pool_freqs[o] = [d.freq for d in lst]
    log_pmax = math.log10(LINK_P_MAX)
    used: set[int] = set()
    signals = []
    for a in sorted(detections, key=lambda d: d.best_snr, reverse=True):
        if id(a) in used:
            continue
        used.add(id(a))
        sig = Signal()
        sig.dets[a.obs] = a
        ta = obs_info[a.obs].T if a.obs in obs_info else None
        iso = True
        for o, pool in pools.items():
            if o == a.obs:
                continue
            tb = obs_info[o].T if o in obs_info else None
            t_short = min(ta, tb) if (ta and tb) else None
            fr = pool_freqs[o]
            i0 = bisect.bisect_left(fr, a.freq * (1.0 - cross_tol))
            i1 = bisect.bisect_right(fr, a.freq * (1.0 + cross_tol))
            best = None
            for b in pool[i0:i1]:
                if id(b) in used:
                    continue
                tol = _dm_tol(a, b, dm_step)
                if abs(b.best_dm - a.best_dm) > tol:
                    continue
                lp, dbins = _link_log10p(a, b, pool, fr, tol, t_short)
                if best is None or lp < best[0]:
                    best = (lp, dbins, b)
            if best is not None and best[0] <= log_pmax:
                lp, dbins, b = best
                used.add(id(b))
                sig.dets[o] = b
                sig.links[o] = (-lp, dbins)
                if dbins is not None:
                    iso = iso and dbins <= iso_bins
                else:
                    iso = iso and abs(b.freq - a.freq) <= ISO_FRAC * a.freq
        sig.link_sig = sum(dec for dec, _ in sig.links.values())
        # Every detection in the anchor's observation had the same chance to
        # find partners, so that many trials were made.
        sig.log_nchance = math.log10(len(pools[a.obs])) - sig.link_sig if sig.links else 0.0
        sig.link_iso = bool(sig.links) and iso
        sig.finalize(dm_step, long_period_ms)
        signals.append(sig)
    return signals


# ----------------------------------------------------------------------------
# Stage 3: harmonic relations
# ----------------------------------------------------------------------------
_HARM_RATIOS = [(n, 1) for n in range(2, 17)] + [
    (1, 2),
    (3, 2),
    (5, 2),
    (2, 3),
    (4, 3),
    (5, 3),
    (3, 4),
    (5, 4),
]


def _harmonic_relation(f_fund: float, f_test: float, tol: float) -> str:
    """A label (``x3``, ``3/2``, ...) if f_test is a simple harmonic of f_fund."""
    for num, den in _HARM_RATIOS:
        ratio = num / den
        if abs(f_test - f_fund * ratio) < tol * f_fund * ratio:
            return "%d/%d" % (num, den) if den != 1 else "x%d" % num
    return ""


def mark_harmonics(signals: list[Signal], tol: float) -> None:
    """Flag weaker signals that are harmonically related to a stronger one.

    Signals are taken strongest first (by sum of S/N times observations); each
    is tested against every accepted fundamental for integer and small-ratio
    frequency relations.  Harmonics are annotated and later down-ranked, but
    kept in the output.

    Parameters
    ----------
    signals : list of Signal
        Modified in place (``harmonic_of`` and ``harm_str``).
    tol : float
        Fractional frequency tolerance.
    """
    order = sorted(signals, key=lambda s: s.sum_snr * s.n_obs, reverse=True)
    funds = []
    for sig in order[:HARMONIC_TOPK]:
        for f in funds:
            hs = _harmonic_relation(f.freq, sig.freq, tol)
            if hs:
                sig.harmonic_of = f
                sig.harm_str = hs
                break
        if sig.harmonic_of is None:
            funds.append(sig)


# ----------------------------------------------------------------------------
# Scoring & classification
# ----------------------------------------------------------------------------
def score_signal(sig: Signal, min_dms: int, single_obs: bool = False) -> None:
    """Score a signal for pulsar-likeness, flag it, and classify it.

    Parameters
    ----------
    sig : Signal
        Modified in place (``score``, ``components``, ``flags``, ``klass``).
    min_dms : int
        The median number of DMs per observation a good signal should span.
    single_obs : bool, optional
        Whether the whole input is one observation (then nothing is flagged
        ``single-obs``).
    """
    c = {}
    c["strength"] = W_STRENGTH * math.log2(max(sig.max_snr, 1.0))
    # Persistence: the links earn credit by how rarely chance would match them
    # (frequency, DM and strength together; see `build_signals`), counted
    # against the trials: how many chance signals linked this well the whole
    # sift should hold.  A match to a fraction of a Fourier bin at the same DM
    # is worth many decades, and each further observation multiplies the
    # improbability.  Being seen in more observations is worth nothing by
    # itself, so the thousands of chance pairings in a crowded list earn none.
    if sig.links:
        c["link"] = W_LINK * min(max(LINK_SLACK - sig.log_nchance, 0.0), LINK_CAP)
    if sig.rho_med is not None:
        # Band known: test the S/N-vs-DM curve against dispersion smearing.
        # This is a penalty only: for a faint fast signal noise decorrelates
        # across DM on the same scale a pulsar does, so a consistent curve is
        # not evidence FOR a pulsar -- an inconsistent one is evidence against.
        c["dm_fit"] = -P_DMFIT * (1.0 - math.exp(-((sig.chi2_med / DMFIT_CHI2) ** 2)))
        c["too_broad"] = -P_TOOBROAD * sig.frac_toobroad
    else:
        c["dm_extent"] = W_DMEXTENT * min(sig.median_ndms, DMEXTENT_CAP)
    c["edge"] = -P_EDGE * sig.frac_edge
    if sig.chi2_med is None:
        # Without the band, these stand in for the dispersion test.
        c["broadband"] = -P_BROADBAND * sig.frac_broadband
        c["single_dm"] = -P_SINGLEDM * sig.frac_single
    sig.components = c
    sig.score = sum(c.values())
    if sig.harmonic_of is not None:
        sig.score -= 100.0  # sink harmonics below genuine fundamentals

    # Human-readable flags.
    flags = []
    if sig.known:
        flags.append(sig.known)
    if sig.n_obs == 1 and not single_obs:
        flags.append("single-obs")
    if sig.links:
        # '?': chance alone should give a signal linked this well (Nchance > 1).
        flags.append(
            ("iso-link" if sig.link_iso else "binary-link")
            + ("?" if sig.log_nchance > 0.0 else "")
        )
    if sig.deep:
        flags.append("deep")
    if sig.frac_edge > 0.5:
        flags.append("edge-peaked")
    if sig.frac_broadband > 0.0:
        flags.append("broadband")
    if sig.frac_single > 0.5:
        flags.append("no-DM-neighbour")
    if sig.dm_mad_steps > 3.0 and sig.n_obs >= 2:
        flags.append("DM-inconsistent")
    if all(d.full_span for d in sig.dets.values()):
        flags.append("full-DM-span")
    if sig.frac_toobroad > 0.5:
        flags.append("DM-too-broad")
    elif sig.chi2_med is not None and sig.chi2_med > DMFIT_CHI2:
        flags.append("DM-misfit")
    if sig.frac_untested > 0.5:
        flags.append("DM-untested")
    if sig.harmonic_of is not None:
        flags.append("harm(%s of %.6fHz)" % (sig.harm_str, sig.harmonic_of.freq))
    sig.flags = flags

    # Coarse class.  With the band known, "DM behaviour OK" is the curve fit;
    # without it, spanning at least min_dms trials.
    if sig.chi2_med is not None:
        dm_ok = sig.chi2_med <= DMFIT_CHI2
    else:
        dm_ok = sig.median_ndms >= min_dms
    if sig.known:
        sig.klass = "known"
    elif sig.harmonic_of is not None:
        sig.klass = "harmonic"
    elif sig.frac_edge > 0.5 or sig.frac_broadband > 0.5 or sig.frac_toobroad > 0.5:
        sig.klass = "RFI-like"
    elif (
        sig.links
        and sig.log_nchance <= 0.0
        and sig.frac_edge == 0.0
        and dm_ok
        and sig.frac_untested <= 0.5
    ):
        sig.klass = "PULSAR?"
    elif sig.frac_edge < 0.5 and dm_ok:
        sig.klass = "candidate"
    else:
        sig.klass = "weak"


# ----------------------------------------------------------------------------
# Reporting -- text
# ----------------------------------------------------------------------------
def dm_trace(det: Detection, dm_grid: list[float], dm_step: float) -> str:
    """One character per searched DM: the detection's S/N in fixed bands.

    ``TRACE_EXPECT`` marks the first DM on each side of the peak beyond the
    range dispersion predicts it should stay above threshold (only where that
    DM is otherwise blank, and only when the band is known).
    """
    dm_index = {dm: i for i, dm in enumerate(dm_grid)}
    chars = [" "] * len(dm_grid)
    for dm, (snr, _f) in det.hits.items():
        ch = " "
        for edge, c in TRACE_BANDS:
            if snr >= edge:
                ch = c
        chars[dm_index[dm]] = ch
    if det.expected_span is not None and dm_step > 0:
        ip = dm_index[det.best_dm]
        k = int(math.floor(0.5 * det.expected_span / dm_step)) + 1
        for j in (ip - k, ip + k):
            if 0 <= j < len(chars) and chars[j] == " ":
                chars[j] = TRACE_EXPECT
    return "".join(chars)


def _trace_ruler(dm_grid: list[float], dd: int) -> tuple[str, str]:
    """Label and tick lines for the DM axis of `dm_trace` strings."""
    n = len(dm_grid)
    labw = max(len("%.*f" % (dd, dm)) for dm in (dm_grid[0], dm_grid[-1])) + 1
    step = next((k for k in (1, 2, 5, 10, 20, 25, 50, 100, 200, 500) if k >= labw), n)
    labels = [" "] * (n + labw)
    ticks = ["-"] * n
    for i in range(0, n, step):
        ticks[i] = "+"
        s = "%.*f" % (dd, dm_grid[i])
        labels[i : i + len(s)] = list(s)
    return "".join(labels).rstrip(), "".join(ticks)


def write_text(signals: list[Signal], opts: dict, out: TextIO) -> None:
    """Write the ranked signals as a text table.

    Parameters
    ----------
    signals : list of Signal
        The signals to report, in order.
    opts : dict
        Run settings and totals (see `main`).
    out : file
        Where to write.
    """

    def p(*a: object) -> None:
        print(*a, file=out)

    obs_all = sorted({o for s in signals for o in s.dets})
    dd = opts["dm_decimals"]
    p("# coherentsearch candidate sift")
    p(
        "# %d input files, %d observations, %d DMs (%.*f - %.*f)"
        % (
            opts["nfiles"],
            len(obs_all),
            len(opts["dm_grid"]),
            dd,
            opts["dm_grid"][0],
            dd,
            opts["dm_grid"][-1],
        )
    )
    p(
        "# within_tol=%.1e  cross_tol=%.1e  iso_bins=%g  min_snr=%.1f  min_dms=%d  "
        "min_obs=%d"
        % (
            opts["within_tol"],
            opts["cross_tol"],
            opts["iso_bins"],
            opts["min_snr"],
            opts["min_dms"],
            opts["min_obs"],
        )
    )
    p("# observations: %s" % ", ".join(obs_all))
    dm_grid, dm_step = opts["dm_grid"], opts.get("dm_step", 1.0)
    traces = len(dm_grid) > 1
    if opts.get("band_note"):
        p("# %s" % opts["band_note"])
    if traces:
        legend = ", ".join("'%s' >=%g" % (c, e) for e, c in TRACE_BANDS)
        p(
            "# S/N-vs-DM (last column): one character per searched DM, for the "
            "signal's strongest observation: ' ' no row or <%g, %s"
            % (TRACE_BANDS[0][0], legend)
            + (
                "; '%s' first DM past the span dispersion predicts" % TRACE_EXPECT
                if opts.get("have_band")
                else ""
            )
        )
    p("#")
    if len(obs_all) > 1:
        p(
            "# cross-obs links: Nchance = how many signals linked this well "
            "(frequency, DM and S/N together) chance alone should give in this "
            "sift ('-' if unlinked); 'iso-link' = within %g Fourier bin(s) of 1/T, "
            "'binary-link' = within cross_tol only; '?' = Nchance > 1, so chance "
            "explains the link"
            % opts["iso_bins"]
        )
    head = "# %-5s %-9s %14s %12s %5s %5s %7s %8s %8s %8s %9s %7s %7s  " % (
        "rank",
        "class",
        "freq(Hz)",
        "P(ms)",
        "#obs",
        "#har",
        "ducy%",
        "sumS/N",
        "maxS/N",
        "peakDM",
        "dMAD(st)",
        "dffrac",
        "Nchance",
    )
    flag_strs = [";".join(s.flags) for s in signals]
    fw = max([len("flags")] + [len(f) for f in flag_strs])
    if traces:
        lab, tick = _trace_ruler(dm_grid, dd)
        pad = " " * (len(head) + fw + 2 - 1)
        p("#" + pad + lab)
        p("#" + pad + tick)
        p(head + "%-*s  %s" % (fw, "flags", "S/N vs DM"))
    else:
        p(head + "flags")
    for i, s in enumerate(signals, 1):
        numharm = int(round(_median([d.numharm for d in s.dets.values()])))
        line = "%-7d %-9s %14.9f %12.4f %5d %5d %7s %8.1f %8.1f %8.*f %9.2f %7.1e %7s  " % (
            i,
            s.klass,
            s.freq,
            s.period_ms,
            s.n_obs,
            numharm,
            _fmt_ducy(s.ducy_med),
            s.sum_snr,
            s.max_snr,
            dd,
            s.dm_med,
            s.dm_mad_steps,
            s.freq_frac_spread,
            _fmt_nchance(s),
        )
        if traces:
            best = max(s.dets.values(), key=lambda d: d.best_snr)
            trace = dm_trace(best, dm_grid, dm_step)
            p((line + "%-*s  %s" % (fw, flag_strs[i - 1], trace)).rstrip())
        else:
            p((line + flag_strs[i - 1]).rstrip())
        if opts["verbose"]:
            comp = "  ".join("%s=%+.1f" % (k, v) for k, v in s.components.items())
            if s.links:
                comp += "  -log10P=%.1f" % s.link_sig
            p("        score=%.1f  [%s]" % (s.score, comp))
            for o in sorted(s.dets):
                d = s.dets[o]
                disp = (
                    "  span=%.*f expected=%.*f rho=%.2f chi2=%.2f"
                    % (dd, d.span_dm, dd, d.expected_span, d.rho, d.dm_chi2)
                    if d.rho is not None
                    else ""
                )
                lk = s.links.get(o)
                if lk is not None:
                    disp += "  link: -log10P=%.1f" % lk[0] + (
                        "  df=%.3g bins" % lk[1] if lk[1] is not None else ""
                    )
                p(
                    "        %-14s peakDM=%.*f  S/N=%.1f  #DM=%d  DMrange=[%.*f,%.*f]%s%s"
                    % (
                        o,
                        dd,
                        d.best_dm,
                        d.best_snr,
                        d.ndms,
                        dd,
                        d.dm_min,
                        dd,
                        d.dm_max,
                        disp,
                        "  EDGE" if d.peak_at_edge else "",
                    )
                )
                if traces and len(s.dets) > 1:
                    p("        %-14s [%s]" % ("", dm_trace(d, dm_grid, dm_step)))
    p("#")
    p(
        "# %d signals shown (of %d total; use --min-score / --top to adjust)."
        % (len(signals), opts["ntotal"])
    )


# ----------------------------------------------------------------------------
# Reporting -- HTML/SVG (self-contained, no external dependencies)
# ----------------------------------------------------------------------------
def _kcls(klass: str) -> str:
    """The CSS class suffix for a signal class."""
    return klass.replace("?", "").replace("-", "").lower()


def _svg_snr_vs_dm(
    sig: Signal,
    dm_grid: list[float],
    obs_colors: dict[str, str],
    width: int = 380,
    height: int = 200,
) -> str:
    """One S/N-vs-DM panel: a polyline per observation over the DM grid."""
    ml, mr, mt, mb = 42, 10, 14, 30
    pw, ph = width - ml - mr, height - mt - mb
    dmin, dmax = dm_grid[0], dm_grid[-1]
    smax = max(d.best_snr for d in sig.dets.values())
    smax = max(smax, 1.0) * 1.08
    smin = 0.0

    def X(dm: float) -> float:
        return ml + (dm - dmin) / (dmax - dmin or 1) * pw

    def Y(s: float) -> float:
        return mt + (1 - (s - smin) / (smax - smin)) * ph

    out = ['<svg viewBox="0 0 %d %d" class="snr">' % (width, height)]
    # Axes.
    out.append(
        '<line class="ax" x1="%g" y1="%g" x2="%g" y2="%g"/>'
        % (ml, mt + ph, ml + pw, mt + ph)
    )
    out.append(
        '<line class="ax" x1="%g" y1="%g" x2="%g" y2="%g"/>' % (ml, mt, ml, mt + ph)
    )
    # Y ticks.
    for frac in (0.0, 0.5, 1.0):
        yv = smin + frac * (smax - smin)
        y = Y(yv)
        out.append(
            '<line class="grid" x1="%g" y1="%g" x2="%g" y2="%g"/>' % (ml, y, ml + pw, y)
        )
        out.append(
            '<text class="tick" x="%g" y="%g" text-anchor="end">%.0f</text>'
            % (ml - 4, y + 3, yv)
        )
    # X ticks (ends and middle).
    for dm in (dmin, 0.5 * (dmin + dmax), dmax):
        out.append(
            '<text class="tick" x="%g" y="%g" text-anchor="middle">%.1f</text>'
            % (X(dm), mt + ph + 14, dm)
        )
    out.append(
        '<text class="axlab" x="%g" y="%g" text-anchor="middle">DM</text>'
        % (ml + pw / 2, height - 2)
    )
    # Traces, with the peak DM marked.
    for o in sorted(sig.dets):
        d = sig.dets[o]
        col = obs_colors[o]
        pts = " ".join("%g,%g" % (X(dm), Y(d.hits[dm][0])) for dm in d.dms)
        out.append('<polyline class="tr" points="%s" stroke="%s"/>' % (pts, col))
        out.append(
            '<circle cx="%g" cy="%g" r="2.6" fill="%s"/>'
            % (X(d.best_dm), Y(d.best_snr), col)
        )
    out.append("</svg>")
    return "".join(out)


def _legend(obs_colors: dict[str, str]) -> str:
    """The observation colour key."""
    items = []
    for o in sorted(obs_colors):
        items.append(
            '<span class="lg"><i style="background:%s"></i>%s</span>'
            % (obs_colors[o], html.escape(o))
        )
    return '<div class="legend">%s</div>' % "".join(items)


def build_html_body(signals: list[Signal], opts: dict) -> str:
    """The HTML report's body: a summary table and S/N-vs-DM panels."""
    obs_all = sorted({o for s in signals for o in s.dets})
    obs_colors = {o: _PALETTE[i % len(_PALETTE)] for i, o in enumerate(obs_all)}
    dm_grid = opts["dm_grid"]
    dd = opts["dm_decimals"]
    esc = html.escape
    parts = []
    parts.append("<h1>coherentsearch candidate sift</h1>")
    parts.append(
        '<p class="meta">%d files &middot; %d observations &middot; '
        "%d DMs (%.*f&ndash;%.*f) &middot; within_tol=%.0e "
        "cross_tol=%.0e &middot; min_snr=%.1f</p>"
        % (
            opts["nfiles"],
            len(obs_all),
            len(dm_grid),
            dd,
            dm_grid[0],
            dd,
            dm_grid[-1],
            opts["within_tol"],
            opts["cross_tol"],
            opts["min_snr"],
        )
    )
    parts.append(_legend(obs_colors))

    # Summary table.
    parts.append(
        '<div class="twrap"><table><thead><tr>'
        "<th>#</th><th>class</th><th>freq (Hz)</th><th>P (ms)</th>"
        "<th>#obs</th><th>ducy %</th><th>sum S/N</th><th>max S/N</th><th>peak DM</th>"
        "<th>DM MAD (steps)</th><th>&Delta;f/f</th><th>N<sub>chance</sub></th><th>flags</th>"
        "</tr></thead><tbody>"
    )
    for i, s in enumerate(signals, 1):
        parts.append(
            '<tr class="k-%s"><td>%d</td><td><b>%s</b></td>'
            '<td class="mono">%.9f</td><td class="mono">%.3f</td>'
            '<td>%d</td><td class="mono">%s</td><td>%.1f</td><td>%.1f</td>'
            '<td class="mono">%.*f</td><td>%.2f</td>'
            '<td class="mono">%.1e</td><td class="mono">%s</td><td class="fl">%s</td></tr>'
            % (
                _kcls(s.klass),
                i,
                esc(s.klass),
                s.freq,
                s.period_ms,
                s.n_obs,
                _fmt_ducy(s.ducy_med),
                s.sum_snr,
                s.max_snr,
                dd,
                s.dm_med,
                s.dm_mad_steps,
                s.freq_frac_spread,
                _fmt_nchance(s),
                esc("; ".join(s.flags)),
            )
        )
    parts.append("</tbody></table></div>")

    # Per-candidate S/N-vs-DM cards for the top signals.
    ntop = min(opts["html_top"], len(signals))
    parts.append("<h2>S/N vs DM for the top %d signals</h2>" % ntop)
    parts.append(
        '<p class="meta">Each line is one observation; the dot marks '
        "its peak DM. A real pulsar peaks at a consistent, interior DM "
        "across observations.</p>"
    )
    parts.append('<div class="cards">')
    for i, s in enumerate(signals[:ntop], 1):
        parts.append('<div class="card">')
        parts.append(
            '<div class="ctitle"><span class="rk">#%d</span> '
            '%.6f Hz &middot; %.3f ms<br><span class="ck k-%s">%s</span> '
            "&middot; %d obs &middot; peak DM %.*f</div>"
            % (
                i,
                s.freq,
                s.period_ms,
                _kcls(s.klass),
                esc(s.klass),
                s.n_obs,
                dd,
                s.dm_med,
            )
        )
        parts.append(_svg_snr_vs_dm(s, dm_grid, obs_colors))
        if s.flags:
            parts.append('<div class="cfl">%s</div>' % esc("; ".join(s.flags)))
        parts.append("</div>")
    parts.append("</div>")
    return "\n".join(parts)


_HTML_STYLE = """
:root {
  color-scheme: light dark;
  --bg: #ffffff; --fg: #1a1c22; --muted: #5b6472; --line: #e4e4ea;
  --panel: #fafafb; --head: #f3f4f7; --grid: #e8e8ee; --axis: #9aa0ad;
  --pulsar: #3a8a2f; --candidate: #3a6ea5; --known: #8a5a00; --dim: #7d8695;
  --flag: #a1455b; --pulsar-row: rgba(58,138,47,.15);
  --candidate-row: rgba(58,110,165,.10); --known-row: rgba(200,140,20,.12);
}
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    --bg: #16181d; --fg: #e6e6ea; --muted: #98a0ad; --line: #2c2f38;
    --panel: #1c1f26; --head: #23262e; --grid: #2c2f38; --axis: #565d6b;
    --pulsar: #6fce5f; --candidate: #6ea3d6; --known: #e0b050; --dim: #8a92a0;
    --flag: #d98098; --pulsar-row: rgba(58,138,47,.22);
    --candidate-row: rgba(58,110,165,.20); --known-row: rgba(200,140,20,.18);
  }
}
:root[data-theme="dark"] {
  --bg: #16181d; --fg: #e6e6ea; --muted: #98a0ad; --line: #2c2f38;
  --panel: #1c1f26; --head: #23262e; --grid: #2c2f38; --axis: #565d6b;
  --pulsar: #6fce5f; --candidate: #6ea3d6; --known: #e0b050; --dim: #8a92a0;
  --flag: #d98098; --pulsar-row: rgba(58,138,47,.22);
  --candidate-row: rgba(58,110,165,.20); --known-row: rgba(200,140,20,.18);
}
body { font-family: -apple-system, system-ui, "Segoe UI", Roboto, sans-serif;
       margin: 0 auto; max-width: 1150px; padding: 24px 16px; line-height: 1.4;
       color: var(--fg); background: var(--bg); }
h1 { font-size: 1.5rem; margin: 0 0 4px; text-wrap: balance; }
h2 { font-size: 1.15rem; margin: 28px 0 6px; }
.meta { color: var(--muted); font-size: .85rem; margin: 2px 0 12px; }
.mono, .snr text { font-variant-numeric: tabular-nums;
       font-family: ui-monospace, "SF Mono", Menlo, monospace; }
.legend { display: flex; flex-wrap: wrap; gap: 8px 14px; margin: 8px 0 4px;
          font-size: .8rem; }
.lg { display: inline-flex; align-items: center; gap: 5px; }
.lg i { width: 12px; height: 12px; border-radius: 2px; display: inline-block; }
.twrap { overflow-x: auto; }
table { border-collapse: collapse; width: 100%; font-size: .82rem; margin: 6px 0 4px; }
th, td { padding: 4px 8px; text-align: right; border-bottom: 1px solid var(--line);
         white-space: nowrap; }
th { position: sticky; top: 0; background: var(--head); font-weight: 600; }
th:nth-child(2), td:nth-child(2), .fl { text-align: left; }
.fl { color: var(--flag); font-size: .76rem; white-space: normal; }
tr.k-pulsar td { background: var(--pulsar-row); }
tr.k-candidate td { background: var(--candidate-row); }
tr.k-known td { background: var(--known-row); }
tr.k-rfilike td, tr.k-harmonic td, tr.k-weak td { color: var(--dim); }
.cards { display: grid; grid-template-columns: repeat(auto-fill, minmax(min(330px, 100%), 1fr));
         gap: 14px; }
.card { border: 1px solid var(--line); border-radius: 8px; padding: 10px 10px 4px;
        background: var(--panel); }
.ctitle { font-size: .82rem; margin-bottom: 4px; }
.rk { font-weight: 700; }
.ck { font-weight: 600; }
.cfl { color: var(--flag); font-size: .74rem; margin: 2px 2px 6px; }
.k-pulsar { color: var(--pulsar); } .k-candidate { color: var(--candidate); }
.k-known { color: var(--known); }
.k-rfilike, .k-harmonic, .k-weak { color: var(--dim); }
svg.snr { width: 100%; height: auto; display: block; }
.snr .ax { stroke: var(--axis); stroke-width: 1; }
.snr .grid { stroke: var(--grid); stroke-width: 1; }
.snr .tr { fill: none; stroke-width: 1.5; opacity: .9; }
.snr .tick, .snr .axlab { fill: var(--muted); font-size: 9px; }
"""


def write_html_standalone(signals: list[Signal], opts: dict, path: str) -> None:
    """Write a self-contained HTML report.

    Parameters
    ----------
    signals : list of Signal
        The signals to report, in order.
    opts : dict
        Run settings and totals (see `main`).
    path : str
        The output file.
    """
    body = build_html_body(signals, opts)
    doc = (
        '<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        "<title>Candidate sift</title>\n<style>%s</style></head>\n<body>\n%s\n"
        "</body></html>\n" % (_HTML_STYLE, body)
    )
    with open(path, "w") as fh:
        fh.write(doc)


# ----------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------
def gather_files(paths: Sequence[str], deep: bool = True) -> list[str]:
    """Expand directories and globs into a list of candidate files.

    Parameters
    ----------
    paths : sequence of str
        Files, globs and/or directories (searched for ``*.cohout``).
    deep : bool, optional
        Whether to keep deep-pass (``*_deep.cohout``) files.

    Returns
    -------
    list of str
        The files, without duplicates, in the order given.
    """
    files = []
    for p in paths:
        if os.path.isdir(p):
            files.extend(
                f for f in sorted(glob.glob(os.path.join(p, CAND_GLOB))) if not is_dips(f)
            )
        else:
            g = sorted(glob.glob(p))
            files.extend(g if g else [p])
    seen, out = set(), []
    for f in files:
        if f not in seen and (deep or not is_deep(f)):
            seen.add(f)
            out.append(f)
    return out


def main(argv: Sequence[str] | None = None) -> None:
    """Run the sift from the command line.

    Parameters
    ----------
    argv : sequence of str, optional
        The arguments (default: ``sys.argv[1:]``).
    """
    ap = argparse.ArgumentParser(
        description="Sift coherentsearch (.cohout) candidates across DMs and "
        "observations.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    ap.add_argument(
        "paths",
        nargs="+",
        help="candidate files, globs, and/or directories (a directory is searched "
        "for %s, skipping dips-search *_dips*.cohout files)" % CAND_GLOB,
    )
    ap.add_argument(
        "--regex",
        default=r"(?P<obs>.+?)_DM(?P<dm>[0-9]+(?:\.[0-9]+)?)",
        help="regex with named groups 'obs' and 'dm' matched against each file's "
        "basename",
    )
    ap.add_argument(
        "--within-tol",
        type=float,
        default=1e-5,
        help="fractional freq tolerance for grouping DMs within one obs, used "
        "when the observation length is unknown (no .inf)",
    )
    ap.add_argument(
        "--within-bins",
        type=float,
        default=2.0,
        help="tolerance in Fourier bins (1/T) for grouping DMs within one obs, "
        "used when T is known from the .inf beside the candidate files",
    )
    ap.add_argument(
        "--band",
        default=None,
        metavar="LO,HI",
        help="centre frequencies (MHz) of the lowest and highest channels, for "
        "the dispersion test; overrides the .inf files",
    )
    ap.add_argument(
        "--no-inf",
        action="store_true",
        help="do not read .inf files: fractional grouping and the trial-count "
        "DM term (the behaviour before the dispersion test), unless --band",
    )
    ap.add_argument(
        "--cross-tol",
        type=float,
        default=1e-4,
        help="fractional frequency window for matching detections across "
        "observations: the binary level, ~v/c for an orbit.  A match is linked "
        "only if chance would rarely give one as good (frequency, DM and S/N "
        "together), so widening this costs little",
    )
    ap.add_argument(
        "--iso-bins",
        type=float,
        default=1.0,
        help="a cross-obs match within this many Fourier bins (1/T of the "
        "shorter observation) is at the isolated-pulsar level ('iso-link')",
    )
    ap.add_argument(
        "--harm-tol",
        type=float,
        default=1e-5,
        help="fractional frequency tolerance for harmonic relations, and within "
        "which one observation's weaker detections are dropped as fragments of "
        "its strongest",
    )
    ap.add_argument(
        "--min-snr",
        type=float,
        default=0.0,
        help="ignore candidate rows below this S/N",
    )
    ap.add_argument(
        "--min-dms",
        type=int,
        default=2,
        help="min #DMs a good signal should span (per obs, median)",
    )
    ap.add_argument(
        "--min-obs",
        type=int,
        default=1,
        help="drop signals seen in fewer than this many observations",
    )
    ap.add_argument(
        "--long-period-ms",
        type=float,
        default=DEFAULT_LONG_PERIOD_MS,
        help="periods above this are exempt from the full-DM-span penalty",
    )
    ap.add_argument(
        "--min-score",
        type=float,
        default=None,
        help="only report signals scoring at least this",
    )
    ap.add_argument(
        "--no-deep",
        action="store_true",
        help="ignore deep-pass candidate files (*%s)" % DEEP_SUFFIX,
    )
    ap.add_argument(
        "--no-known",
        action="store_true",
        help="leave out signals matched to known pulsars",
    )
    ap.add_argument(
        "--top", type=int, default=60, help="report at most this many signals"
    )
    ap.add_argument(
        "--html-top",
        type=int,
        default=24,
        help="number of S/N-vs-DM panels in the HTML",
    )
    ap.add_argument("--dm-decimals", type=int, default=2)
    ap.add_argument(
        "-o", "--output", default=None, help="text report file (default stdout)"
    )
    ap.add_argument(
        "--html", default=None, help="write a self-contained HTML summary here"
    )
    ap.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="print per-observation detail and score breakdown",
    )
    args = ap.parse_args(argv)

    regex = re.compile(args.regex)
    files = gather_files(args.paths, deep=not args.no_deep)
    if not files:
        ap.error("no input files found")

    # Parse everything; collect the DM grid and per-obs (dm, row) lists.
    by_obs: dict[str, list[tuple[float, Row]]] = {}
    obs_info: dict[str, ObsInfo] = {}
    dm_set = set()
    nfiles = 0
    band = None
    if args.band:
        try:
            band = tuple(float(x) for x in args.band.split(","))
            assert len(band) == 2 and 0 < band[0] < band[1]
        except (ValueError, AssertionError):
            ap.error("--band wants LO,HI in MHz, LO < HI")
    for path in files:
        info = parse_name(path, regex)
        if info is None:
            print("# skipping (name did not match --regex): %s" % path, file=sys.stderr)
            continue
        obs, dm = info
        rows = read_rows(path, args.min_snr)
        if not rows:
            continue
        nfiles += 1
        dm_set.add(dm)
        by_obs.setdefault(obs, []).extend((dm, r) for r in rows)
        oi = obs_info.setdefault(obs, ObsInfo())
        oi.snr_floor = min(oi.snr_floor, min(r.snr for r in rows))
        if not args.no_inf and oi.T is None:
            got = read_inf(inf_path_for(path))
            if got is not None:
                oi.T, oi.nu_lo, oi.nu_hi = got.T, got.nu_lo, got.nu_hi
    for oi in obs_info.values():
        if band:
            oi.nu_lo, oi.nu_hi = band

    if not by_obs:
        ap.error("no candidates parsed from the input files")

    dm_grid = sorted(dm_set)
    dm_index = {dm: i for i, dm in enumerate(dm_grid)}
    dm_step = _median([b - a for a, b in zip(dm_grid[:-1], dm_grid[1:])]) or 1.0
    n_band = sum(oi.sweep is not None for oi in obs_info.values())
    n_T = sum(oi.T is not None for oi in obs_info.values())
    band_note = (
        "dispersion test: band known for %d of %d observations; DM grouping in "
        "Fourier bins (%g) for %d" % (n_band, len(obs_info), args.within_bins, n_T)
    )
    if n_band:
        b0 = next(oi for oi in obs_info.values() if oi.sweep is not None)
        band_note += "  [e.g. %.1f-%.1f MHz: %.2f ms per unit DM across the band]" % (
            b0.nu_lo,
            b0.nu_hi,
            1e3 * b0.sweep,
        )

    # Stage 1: detections per observation.
    detections = []
    for obs, rows in by_obs.items():
        detections.extend(
            build_detections(
                obs,
                rows,
                args.within_tol,
                dm_index,
                dm_grid,
                info=obs_info.get(obs),
                within_bins=None if args.no_inf else args.within_bins,
                dm_step=dm_step,
            )
        )

    # Stage 2: link across observations.
    signals = build_signals(
        detections,
        args.cross_tol,
        dm_step,
        args.long_period_ms,
        obs_info=obs_info,
        iso_bins=args.iso_bins,
        merge_tol=args.harm_tol,
    )

    # Stage 3: harmonics and scoring.
    mark_harmonics(signals, args.harm_tol)
    single_obs = len(by_obs) == 1
    for s in signals:
        score_signal(s, args.min_dms, single_obs)

    signals = [s for s in signals if s.n_obs >= args.min_obs]
    if args.no_known:
        signals = [s for s in signals if not s.known]
    if args.min_score is not None:
        signals = [s for s in signals if s.score >= args.min_score]
    signals.sort(key=lambda s: s.score, reverse=True)
    ntotal = len(signals)
    signals = signals[: args.top]

    opts = dict(
        nfiles=nfiles,
        dm_grid=dm_grid,
        dm_decimals=args.dm_decimals,
        within_tol=args.within_tol,
        cross_tol=args.cross_tol,
        iso_bins=args.iso_bins,
        min_snr=args.min_snr,
        min_dms=args.min_dms,
        min_obs=args.min_obs,
        verbose=args.verbose,
        ntotal=ntotal,
        html_top=args.html_top,
        dm_step=dm_step,
        have_band=n_band > 0,
        band_note=band_note,
    )

    if args.output:
        with open(args.output, "w") as fh:
            write_text(signals, opts, fh)
        print("# wrote text report to %s" % args.output, file=sys.stderr)
    else:
        write_text(signals, opts, sys.stdout)

    if args.html:
        write_html_standalone(signals, opts, args.html)
        print("# wrote HTML summary to %s" % args.html, file=sys.stderr)


if __name__ == "__main__":
    main()
