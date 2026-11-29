"""Read the ``.flatten`` files that ``-flatten`` writes, and lists of RFI bands.

``prepdata``, ``prepsubband``, ``mpiprepsubband``, ``prepfold`` and
``prepfold_multi`` write ``<outroot>.flatten`` when run with ``-flatten``
(see ``src/flatten.c``).  It holds a few ``#`` header lines, then one row per
channel: channel number, frequency (MHz), mean, sigma, weight and a flag
saying why a channel got zero weight (``good`` if it did not).

The RFI bands are a plain text table (``fmin fmax category label``, in MHz).
A list of common satellite, aircraft and terrestrial bands ships with the
package as ``rfi_bands.txt``.  ``bin/flatten_viewer.py`` plots both.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from importlib.resources import files
from pathlib import Path

import numpy as np

__all__ = [
    "FLAG_NAMES",
    "FlattenInfo",
    "RFIBand",
    "read_flatten",
    "read_rfi_bands",
    "default_rfi_bands",
]

# The same order as flag_names[] in src/flatten.c.
FLAG_NAMES = ("good", "dead", "masked", "ignored", "ratio", "variable", "high", "low")


@dataclass
class FlattenInfo:
    """The contents of a ``.flatten`` file.

    Attributes
    ----------
    filename : str
        The file that was read.
    chan : numpy.ndarray
        Channel numbers (int).
    freq : numpy.ndarray
        Channel frequencies in MHz.
    mean : numpy.ndarray
        Channel means, averaged over the observation.
    sigma : numpy.ndarray
        Channel standard deviations.
    weight : numpy.ndarray
        The weights ``-flatten`` applied (``1/sigma``, or 0 for bad channels).
    flag : numpy.ndarray
        Each channel's flag as a string (one of `FLAG_NAMES`).
    source : str
        Where the statistics came from (the rfifind ``.stats`` file or a
        pre-pass through the data).
    ratio_test : bool or None
        Whether the sigma/mean (radiometer) test was used.
    ignorechan : str
        The zero-weighted channels in ``-ignorechan`` format.
    header : list of str
        The raw header lines, without the leading ``#``.
    """

    filename: str
    chan: np.ndarray
    freq: np.ndarray
    mean: np.ndarray
    sigma: np.ndarray
    weight: np.ndarray
    flag: np.ndarray
    source: str = ""
    ratio_test: bool | None = None
    ignorechan: str = ""
    header: list[str] = field(default_factory=list)

    @property
    def numchan(self) -> int:
        """The number of channels."""
        return len(self.chan)

    @property
    def good(self) -> np.ndarray:
        """Boolean mask of the channels that kept a non-zero weight."""
        return self.flag == "good"

    @property
    def ratio(self) -> np.ndarray:
        """sigma/mean for each channel (NaN where the mean is not positive)."""
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(self.mean > 0, self.sigma / self.mean, np.nan)

    def flag_counts(self) -> dict[str, int]:
        """The number of channels with each flag, in `FLAG_NAMES` order."""
        return {name: int(np.sum(self.flag == name)) for name in FLAG_NAMES}

    def chan_at(self, freq: float) -> int:
        """The channel nearest to `freq` (MHz)."""
        return int(np.argmin(np.abs(self.freq - freq)))


def read_flatten(filename: str | Path) -> FlattenInfo:
    """Read a ``.flatten`` file.

    Parameters
    ----------
    filename : str or Path
        The file to read.

    Returns
    -------
    FlattenInfo
        The header information and per-channel statistics.

    Raises
    ------
    ValueError
        If the file holds no channel rows or a row is malformed.
    """
    header = []
    rows = []
    with open(filename) as infile:
        for line in infile:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                header.append(line[1:].strip())
                continue
            parts = line.split()
            if len(parts) != 6:
                raise ValueError(f"malformed line in '{filename}': {line}")
            rows.append(parts)
    if not rows:
        raise ValueError(f"no channel rows in '{filename}'")
    cols = list(zip(*rows))
    info = FlattenInfo(
        filename=str(filename),
        chan=np.array(cols[0], dtype=int),
        freq=np.array(cols[1], dtype=float),
        mean=np.array(cols[2], dtype=float),
        sigma=np.array(cols[3], dtype=float),
        weight=np.array(cols[4], dtype=float),
        flag=np.array(cols[5], dtype=str),
        header=header,
    )
    for line in header:
        if m := re.match(r"Bandpass flattening \(-flatten\) from (.*)", line):
            info.source = m.group(1)
        elif m := re.match(r"sigma/mean \(radiometer\) test:\s*(\S+)", line):
            info.ratio_test = m.group(1) == "used"
        elif m := re.match(r"Zero-weighted channels \(for -ignorechan\):\s*(.*)", line):
            info.ignorechan = m.group(1)
    return info


@dataclass
class RFIBand:
    """A frequency band (or single line, if ``fmin == fmax``) of known RFI.

    Attributes
    ----------
    fmin, fmax : float
        The band edges in MHz.
    category : str
        A short category name (e.g. ``gnss``, ``satcom``, ``aero``).
    label : str
        A short description, used as the plot label.
    """

    fmin: float
    fmax: float
    category: str
    label: str

    @property
    def center(self) -> float:
        """The band center in MHz."""
        return 0.5 * (self.fmin + self.fmax)

    def overlaps(self, lo: float, hi: float) -> bool:
        """True if the band overlaps the range `lo` to `hi` (MHz)."""
        return self.fmax >= lo and self.fmin <= hi


def read_rfi_bands(filename: str | Path) -> list[RFIBand]:
    """Read a list of RFI bands.

    Each non-comment line is ``fmin fmax category label``: the band edges in
    MHz, a one-word category and a label (the rest of the line).  Lines
    starting with ``#`` and blank lines are skipped.

    Parameters
    ----------
    filename : str or Path
        The file to read.

    Returns
    -------
    list of RFIBand
        The bands, in file order.

    Raises
    ------
    ValueError
        If a line is malformed or has ``fmin > fmax``.
    """
    return _parse_rfi_bands(Path(filename).read_text(), str(filename))


def default_rfi_bands() -> list[RFIBand]:
    """The list of common RFI bands that ships with PRESTO (``rfi_bands.txt``).

    Returns
    -------
    list of RFIBand
        The bands, in file order.
    """
    text = (files("presto") / "rfi_bands.txt").read_text()
    return _parse_rfi_bands(text, "rfi_bands.txt")


def _parse_rfi_bands(text: str, name: str) -> list[RFIBand]:
    bands = []
    for num, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 3)
        if len(parts) < 3:
            raise ValueError(f"{name}:{num}: need 'fmin fmax category [label]'")
        try:
            fmin, fmax = float(parts[0]), float(parts[1])
        except ValueError:
            raise ValueError(f"{name}:{num}: bad frequency in '{line}'") from None
        if fmin > fmax:
            raise ValueError(f"{name}:{num}: fmin > fmax in '{line}'")
        label = parts[3].strip() if len(parts) > 3 else parts[2]
        bands.append(RFIBand(fmin, fmax, parts[2], label))
    return bands
