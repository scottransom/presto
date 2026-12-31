"""prepfold -events must fold with respect to the epoch that it reports."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

INF = """ Data file name without suffix          =  {base}
 Telescope used                         =  GBT
 Instrument used                        =  Fake
 Object being observed                  =  Fake
 J2000 Right Ascension (hh:mm:ss.ssss)  =  12:00:00.0000
 J2000 Declination     (dd:mm:ss.ssss)  =  20:00:00.0000
 Data observed by                       =  Fake
 Epoch of observation (MJD)             =  {mjd:.9f}
 Barycentered?           (1=yes, 0=no)  =  1
 Number of bins in the time series      =  {N}
 Width of each time series bin (sec)    =  {dt}
 Any breaks in the data? (1=yes, 0=no)  =  0
 Type of observation (EM band)          =  Radio
 Beam diameter (arcsec)                 =  500
 Dispersion measure (cm-3 pc)           =  10
 Central freq of low channel (Mhz)      =  1400
 Total bandwidth (Mhz)                  =  100
 Number of channels                     =  100
 Channel bandwidth (Mhz)                =  1
 Data analyzed by                       =  Fake
 Any additional notes:
"""


def run(cmd: str, cwd: Path) -> str:
    """Run a PRESTO tool, failing the test with its output if it exits non-zero."""
    res = subprocess.run(cmd.split(), cwd=cwd, capture_output=True, text=True)
    assert res.returncode == 0, (
        f"{cmd} exited {res.returncode}\n{res.stdout[-3000:]}\n{res.stderr[-3000:]}")
    return res.stdout


P, TOBS, MJD0 = 0.5, 20000.0, 55000


def fold(events: np.ndarray, opts: str, cwd: Path) -> tuple[float, float, float, str]:
    """Fold event times; return the epoch (s after MJD0), pulse phase, strength, and output."""
    np.savetxt(cwd / "ev.events", events, fmt="%.12f")
    (cwd / "ev.inf").write_text(INF.format(base="ev", mjd=MJD0, N=round(TOBS / 1e-3), dt=1e-3))
    out = run(f"prepfold -noxwin -events -nosearch -n 32 -npart 8 {opts} -p {P} -o ev "
              "ev.events", cwd)
    txt = (cwd / re.search(r"Best profile is in +'(\S+)'", out).group(1)).read_text()
    epoch = re.search(r"Epoch_bary.*= *(\d+)(\.\d+)", txt)
    secs = (int(epoch.group(1)) - MJD0 + float(epoch.group(2))) * 86400
    prof = np.array([float(l.split()[1]) for l in txt.splitlines() if l and l[0] != "#"])
    z = (prof * np.exp(2j * np.pi * (np.arange(32) + 0.5) / 32)).sum() / prof.sum()
    return secs, np.angle(z) / (2 * np.pi), abs(z), out


@pytest.fixture
def times() -> np.ndarray:
    """Events at phase 0 (3% jitter) of a 0.5 s pulsar, in s since the .inf epoch."""
    rng = np.random.default_rng(3)
    return np.sort((rng.integers(1, int(TOBS / P) - 1, 4000) + rng.normal(0, 0.03, 4000)) * P)


FIRST = 37.317  # not a multiple of P


@pytest.mark.parametrize("opts, unit, zero", [
    ("", 1.0, 0.0), ("-days", 86400.0, 0.0), ("", 1.0, 86400.0 * 1000)])
def test_epoch_is_the_first_event(tmp_path: Path, times: np.ndarray, opts: str, unit: float,
                                  zero: float) -> None:
    """The profile and the reported epoch agree, also for e.g. mission elapsed times."""
    events = (np.r_[FIRST, times[times > FIRST]] + zero) / unit
    epoch, phase, strength, out = fold(events, opts, tmp_path)
    assert abs(epoch - (FIRST + zero)) < 1e-4
    assert strength > 0.9
    # The pulse is at phase 0 at the .inf epoch
    turns = phase + epoch / P
    assert abs(turns - round(turns)) < 0.01
    assert "epoch of the fold" in out
    assert ("not within the observation" in out) == (zero > 0)


def test_explicit_offset(tmp_path: Path, times: np.ndarray) -> None:
    """With -offset the times are measured from the .inf epoch, which does not change."""
    epoch, phase, strength, _ = fold(times + 3e8, "-offset -3e8", tmp_path)
    assert epoch == 0.0
    assert strength > 0.9
    assert abs(phase) < 0.01
