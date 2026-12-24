"""get_TOAs.py must also work if the number of bins is not a power of two."""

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


def fold(cwd: Path, n: int, phase: float) -> str:
    """Fold a Gaussian pulse at the given phase into n bins and return the .pfd name."""
    ph = (np.arange(N) + 0.5) * DT / P  # samples cover [i*DT, (i+1)*DT)
    x = np.exp(-0.5 * (((ph - phase + 0.5) % 1 - 0.5) * 2.35482 / 0.05) ** 2)
    name = f"p{phase}_{n}"
    x.astype(np.float32).tofile(cwd / f"{name}.dat")
    (cwd / f"{name}.inf").write_text(INF.format(base=name, mjd=55000, bary=1, N=N, dt=DT))
    run(f"prepfold -noxwin -nosearch -p {P} -n {n} -npart 16 -o {name} {name}.dat", cwd)
    return f"{name}_500.00ms_Cand.pfd"


def toa_phase(cwd: Path, opts: str, pfdfile: str) -> float:
    """Return the phase of the TOA (0 is the epoch)."""
    out = run(f"get_TOAs.py -2 -n 1 {opts} {pfdfile}", cwd)
    toa = re.search(r" 55000\.(\d+) ", out).group(1)
    return float("0." + toa) * 86400 / P % 1


@pytest.mark.parametrize("phase", [0.2, 0.7])
@pytest.mark.parametrize("opts", ["-g 0.05", "-t {tmpl}", "-t {tmpl} -r"])
def test_correlation_agrees_with_fftfit(tmp_path: Path, opts: str, phase: float) -> None:
    """100 bins (time-domain correlation) and 128 bins (FFTFIT) give the same TOA."""
    phases = []
    for n in (100, 128):
        pfdfile = fold(tmp_path, n, phase)
        tmpl = fold(tmp_path, n, 0.1) + ".bestprof"
        phases.append(toa_phase(tmp_path, opts.format(tmpl=tmpl), pfdfile))
    diff = (phases[0] - phases[1] + 0.5) % 1 - 0.5
    assert abs(diff) < 0.01, f"TOAs at phases {phases}"  # one bin of 100
