"""TOAs from get_TOAs.py -c must not depend on the number of bins in the fold."""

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


P, N, DT = 0.5, 2**18, 0.001


@pytest.fixture(scope="module")
def folds(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Folds of a Gaussian pulse that peaks at phase 0 at the epoch, with 32 and 256 bins."""
    cwd = tmp_path_factory.mktemp("toas")
    ph = (np.arange(N) + 0.5) * DT / P  # samples cover [i*DT, (i+1)*DT)
    x = np.exp(-0.5 * (((ph + 0.5) % 1 - 0.5) * 2.35482 / 0.05) ** 2)
    x.astype(np.float32).tofile(cwd / "h.dat")
    (cwd / "h.inf").write_text(INF.format(base="h", mjd=55000, bary=1, N=N, dt=DT))
    for n in (32, 256):
        run(f"prepfold -noxwin -nosearch -p {P} -n {n} -npart 16 -o h{n} h.dat", cwd)
    return cwd


def pulse_offset(cwd: Path, n: int, opts: str) -> float:
    """Return the distance (in turns) of a TOA from the peak of a pulse."""
    out = run(f"get_TOAs.py -2 -n 1 {opts} h{n}_500.00ms_Cand.pfd", cwd)
    toa = re.search(r" 55000\.(\d+) ", out).group(1)
    turns = float("0." + toa) * 86400 / P
    return (turns + 0.5) % 1 - 0.5


@pytest.mark.parametrize("n", [32, 256])
@pytest.mark.parametrize("opts", ["-g 0.05", "-g 0.05 -r", "-t h{n}_500.00ms_Cand.pfd.bestprof",
                                  "-t h{n}_500.00ms_Cand.pfd.bestprof -r"])
def test_toa_is_at_the_peak(folds: Path, n: int, opts: str) -> None:
    """The reference point is the pulse peak (or, for -t -r, phase 0, which is the same)."""
    offset = pulse_offset(folds, n, "-c " + opts.format(n=n))
    assert abs(offset) < 1e-4  # half a bin is 0.016 and 0.002


@pytest.mark.parametrize("n", [32, 256])
@pytest.mark.parametrize("opts, early", [
    ("-g 0.05", True), ("-t h{n}_500.00ms_Cand.pfd.bestprof", True),
    ("-t h{n}_500.00ms_Cand.pfd.bestprof -r", False)])
def test_default_is_half_a_bin_early(folds: Path, n: int, opts: str, early: bool) -> None:
    """Without -c the TOAs stay as they always were, to agree with existing ones."""
    offset = pulse_offset(folds, n, opts.format(n=n))
    assert abs(offset + early * 0.5 / n) < 1e-4
