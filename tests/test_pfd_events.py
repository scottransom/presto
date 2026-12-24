"""The pfd class must not apply the bin-correlation correction to folds of events."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto.prepfold import pfd

INF = """ Data file name without suffix          =  {base}
 Telescope used                         =  GBT
 Instrument used                        =  Fake
 Object being observed                  =  Fake
 J2000 Right Ascension (hh:mm:ss.ssss)  =  12:00:00.0000
 J2000 Declination     (dd:mm:ss.ssss)  =  20:00:00.0000
 Data observed by                       =  Fake
 Epoch of observation (MJD)             =  {mjd:.9f}
 Barycentered?           (1=yes, 0=no)  =  {bary}
 Number of bins in the time series      =  {N}
 Width of each time series bin (sec)    =  {dt:.15g}
 Any breaks in the data? (1=yes, 0=no)  =  0
 Type of observation (EM band)          =  Radio
 Beam diameter (arcsec)                 =  500
 Dispersion measure (cm-3 pc)           =  0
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


def fold(cmd: str, cwd: Path) -> tuple[pfd, float]:
    """Run prepfold; return the fold and the reduced chi^2 from the .bestprof file."""
    out = run(f"prepfold -noxwin -nosearch -p {P} -n 32 -npart 16 -o c {cmd}", cwd)
    best = re.search(r"Best profile is in +'(\S+)'", out).group(1)
    chi2 = float(re.search(r"Reduced chi-sqr *= *(\S+)", (cwd / best).read_text()).group(1))
    return pfd(str(cwd / best[: -len(".bestprof")])), chi2


def test_events(tmp_path: Path) -> None:
    """For events, chi^2 and sigma are those of a simple histogram of the phases."""
    rng = np.random.default_rng(8)
    t = np.sort(rng.uniform(0, TOBS, 6000))
    t = t[rng.uniform(size=len(t)) < 0.7 + 0.3 * np.cos(2 * np.pi * t / P)]
    np.savetxt(tmp_path / "c.events", t, fmt="%.9f")
    N = round(TOBS / 1e-3)
    (tmp_path / "c.inf").write_text(INF.format(base="c", mjd=55000, bary=1, N=N, dt=1e-3))
    p, chi2 = fold("-events c.events", tmp_path)
    assert p.calc_redchi2() == pytest.approx(chi2, rel=1e-3)
    assert p.DOFcor == p.DOFnom == 31.0


def test_time_series(tmp_path: Path) -> None:
    """The correction is still used for time series, also with one sample per bin."""
    N, dt = 2**18, P / 32
    x = np.random.default_rng(1).normal(100, 10, N).astype(np.float32)
    x.tofile(tmp_path / "c.dat")
    (tmp_path / "c.inf").write_text(INF.format(base="c", mjd=55000, bary=1, N=N, dt=dt))
    p, _ = fold("c.dat", tmp_path)
    assert p.DOFcor == pytest.approx(31.0 * 0.96 * 2 ** (-1 / 1.806))
