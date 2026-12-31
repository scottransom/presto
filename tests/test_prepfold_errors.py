"""The errors from prepfold must include those of the derivatives that were searched too."""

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


N, DT, F = 2**15, 0.002, 4.0
T = N * DT


def errors(bestprof: Path) -> tuple[float, float]:
    """Return the quoted errors of f (x T) and f-dot (x T^2)."""
    txt = bestprof.read_text()
    perr = float(re.search(r"P_bary \(ms\).*\+/- *(\S+)", txt).group(1)) / 1e3
    pderr = float(re.search(r"P'_bary \(s/s\).*\+/- *(\S+)", txt).group(1))
    return perr * F**2 * T, pderr * F**2 * T**2


@pytest.fixture
def data(tmp_path: Path) -> Path:
    """A sinusoid in white noise."""
    t = (np.arange(N) + 0.5) * DT
    x = 0.17 * np.cos(2 * np.pi * F * t) + np.random.default_rng(5).normal(size=N)
    x.astype(np.float32).tofile(tmp_path / "e.dat")
    (tmp_path / "e.inf").write_text(INF.format(base="e", mjd=55000, bary=1, N=N, dt=DT))
    return tmp_path


def fold(data: Path, opts: str) -> Path:
    """Fold at a slightly wrong period and return the name of the .bestprof file."""
    out = run(f"prepfold -noxwin -n 32 -npart 32 -f {F + 0.3 / T} -fd {1.0 / T**2} {opts} "
              "-o e e.dat", data)
    return data / re.search(r"Best profile is in +'(\S+)'", out).group(1)


# The Cramer-Rao limits for this signal (0.17 x a cosine in unit white noise)
AMP = 0.17 * np.sqrt(N / 4)  # sqrt(normalized power)
FERR_PONLY = np.sqrt(6) / (2 * np.pi) / AMP
FERR_BOTH = np.sqrt(96) / (2 * np.pi) / AMP


def test_p_and_pdot(data: Path) -> None:
    """With p-dot free, the error at the start is 4x the one at mid-observation."""
    best = fold(data, "")
    ferr, fderr = errors(best)
    assert ferr == pytest.approx(FERR_BOTH, rel=0.25)
    assert ferr > 0.5 * fderr
    # show_pfd rewrites the .bestprof from the .pfd file
    run(f"show_pfd -noxwin {best.name[:-len('.bestprof')]}", data)
    assert errors(best) == pytest.approx((ferr, fderr), rel=1e-3)


def test_p_pdot_and_pdotdot(data: Path) -> None:
    """With p-dotdot free too, the errors of f and f-dot are 10x and 6x those alone."""
    # The .pfd file shows that p-dotdot was searched only if that changed it
    best = fold(data, f"-searchpdd -fdd {3.0 / T**3}")
    ferr, fderr = errors(best)
    assert ferr == pytest.approx(10 * FERR_PONLY, rel=0.25)
    assert fderr == pytest.approx(6 * np.sqrt(360) / (2 * np.pi) / AMP, rel=0.25)
    run(f"show_pfd -noxwin {best.name[:-len('.bestprof')]}", data)
    assert errors(best) == pytest.approx((ferr, fderr), rel=1e-3)


@pytest.mark.parametrize("opts", ["-nopdsearch", "-nosearch"])
def test_fixed_pdot(data: Path, opts: str) -> None:
    """With p-dot fixed, the error is that of the mean frequency."""
    ferr, _ = errors(fold(data, opts))
    # The fold parameters are off by 0.8 turns, so without a search there is little signal
    if opts == "-nopdsearch":
        assert ferr == pytest.approx(FERR_PONLY, rel=0.4)
    assert ferr < 0.2 * errors(fold(data, opts))[1]
