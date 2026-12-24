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


P, TOBS = 0.5, 20000.0


def fold(events: np.ndarray, opts: str, cwd: Path) -> tuple[float, float]:
    """Fold event times (s or days); return the pulse phase and the pulsed strength (0-1)."""
    np.savetxt(cwd / "ev.events", events, fmt="%.12f")
    (cwd / "ev.inf").write_text(INF.format(base="ev", mjd=55000, N=round(TOBS / 1e-3), dt=1e-3))
    out = run(f"prepfold -noxwin -events -nosearch -n 32 -npart 8 {opts} -p {P} -o ev "
              "ev.events", cwd)
    txt = (cwd / re.search(r"Best profile is in +'(\S+)'", out).group(1)).read_text()
    assert float(re.search(r"Epoch_bary.*= *(\S+)", txt).group(1)) == 55000.0
    prof = np.array([float(l.split()[1]) for l in txt.splitlines() if l and l[0] != "#"])
    z = (prof * np.exp(2j * np.pi * (np.arange(32) + 0.5) / 32)).sum() / prof.sum()
    return (np.angle(z) / (2 * np.pi) + 0.5) % 1 - 0.5, abs(z)


@pytest.fixture
def times() -> np.ndarray:
    """Events at phase 0 (3% jitter) of a 0.5 s pulsar, in s since the .inf epoch."""
    rng = np.random.default_rng(3)
    return np.sort((rng.integers(1, int(TOBS / P) - 1, 4000) + rng.normal(0, 0.03, 4000)) * P)


@pytest.mark.parametrize("opts, unit", [("", 1.0), ("-days", 86400.0)])
def test_first_event_does_not_set_the_phase(tmp_path: Path, times: np.ndarray,
                                            opts: str, unit: float) -> None:
    """The pulse is at phase 0 at the .inf epoch, whenever the first event comes."""
    first = 37.317  # not a multiple of P
    events = np.r_[first, times[times > first]] / unit
    phase, strength = fold(events, opts, tmp_path)
    assert strength > 0.9
    assert abs(phase) < 0.01


def test_other_zero_point(tmp_path: Path, times: np.ndarray) -> None:
    """Times with another zero point (e.g. MET) are still measured from the first event."""
    phase, strength = fold(times + 3e8, "", tmp_path)
    assert strength > 0.9
