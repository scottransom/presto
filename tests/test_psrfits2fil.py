"""psrfits2fil.py must write a filterbank file that PRESTO reads back sample by sample."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits


def run(cmd: str, cwd: Path) -> str:
    """Run a PRESTO tool, failing the test with its output if it exits non-zero."""
    res = subprocess.run(cmd.split(), cwd=cwd, capture_output=True, text=True)
    assert res.returncode == 0, (
        f"{cmd} exited {res.returncode}\n{res.stdout[-3000:]}\n{res.stderr[-3000:]}")
    return res.stdout


NCHAN, NSBLK, DT = 16, 1024, 1e-3


def write_psrfits(path: Path, npol: int, order: str, rows: int) -> None:
    """Search-mode PSRFITS file with a pulse in the first sample of every row."""
    tsub = NSBLK * DT
    data = np.zeros((rows, NSBLK, npol, NCHAN), np.uint8)
    data += np.array([100, 50, 10, 10], np.uint8)[:npol, None]
    data[:, 0] += 100
    prim = fits.PrimaryHDU()
    for key, val in dict(
            FITSTYPE="PSRFITS", OBS_MODE="SEARCH", TELESCOP="GBT", OBSERVER="x", SRC_NAME="x",
            FRONTEND="x", BACKEND="x", PROJID="x", FD_POLN="LIN", RA="00:00:00", DEC="00:00:00",
            OBSFREQ=1400.0, OBSNCHAN=NCHAN, OBSBW=float(NCHAN), BMIN=0.1, CHAN_DM=0.0,
            STT_IMJD=59000, STT_SMJD=1000, STT_OFFS=0.0, BE_DELAY=0.0, TRK_MODE="TRACK").items():
        prim.header[key] = val
    prim.header["DATE-OBS"] = "2020-05-31T00:16:40"

    def col(name: str, fmt: str, array: np.ndarray) -> fits.Column:
        return fits.Column(name=name, format=fmt, array=array)

    npc = NCHAN * npol
    sub = fits.BinTableHDU.from_columns([
        col("TSUBINT", "1D", np.full(rows, tsub)),
        col("OFFS_SUB", "1D", (np.arange(rows) + 0.5) * tsub),
        col("TEL_AZ", "1D", np.zeros(rows)),
        col("TEL_ZEN", "1D", np.zeros(rows)),
        col("DAT_FREQ", f"{NCHAN}D", np.tile(1392.5 + np.arange(NCHAN), (rows, 1))),
        col("DAT_WTS", f"{NCHAN}E", np.ones((rows, NCHAN))),
        col("DAT_OFFS", f"{npc}E", np.zeros((rows, npc))),
        col("DAT_SCL", f"{npc}E", np.ones((rows, npc))),
        fits.Column(name="DATA", format=f"{NSBLK * npc}B", dim=f"({NCHAN},{npol},{NSBLK})",
                    array=data),
    ], name="SUBINT")
    for key, val in dict(TBIN=DT, NCHAN=NCHAN, NPOL=npol, POL_TYPE=order, NCHNOFFS=0, NSBLK=NSBLK,
                         NBITS=8, NSUBOFFS=0, ZERO_OFF=0.0, CHAN_BW=1.0).items():
        sub.header[key] = val
    fits.HDUList([prim, sub]).writeto(path)


@pytest.mark.parametrize("npol, order", [(1, "AA+BB"), (2, "AABB"), (4, "AABBCRCI"), (4, "IQUV")])
def test_pulses_survive_conversion(tmp_path: Path, npol: int, order: str) -> None:
    """All the pulses are in the converted file, at the right samples."""
    rows = 40
    write_psrfits(tmp_path / "p.fits", npol, order, rows)
    run("psrfits2fil.py -o p.fil p.fits", tmp_path)
    run(f"prepdata -ncpus 1 -nobary -noclip -dm 0 -numout {rows * NSBLK} -o p p.fil", tmp_path)
    dat = np.fromfile(tmp_path / "p.dat", np.float32)
    pulses = np.flatnonzero(dat > 1.3 * np.median(dat[:2000]))
    np.testing.assert_array_equal(pulses, np.arange(rows) * NSBLK)
