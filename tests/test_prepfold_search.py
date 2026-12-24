"""The period that prepfold finds must be right if its search also changes p-dot."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import numpy as np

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


N, DT, F, TURNS = 2**17, 0.004, 10.0, 4  # TURNS: phase drift from the f-dot
T = N * DT


def test_period_with_unknown_fdot(tmp_path: Path) -> None:
    """Folding without the f-dot of the pulsar gives the right frequency and profile."""
    t = (np.arange(N) + 0.5) * DT
    phi = F * t + TURNS * (t / T) ** 2
    x = np.exp(-0.5 * (((phi + 0.5) % 1 - 0.5) / 0.05) ** 2)
    x += np.random.default_rng(1).normal(0, 0.3, N)
    x.astype(np.float32).tofile(tmp_path / "b.dat")
    (tmp_path / "b.inf").write_text(INF.format(base="b", mjd=55000, bary=1, N=N, dt=DT))
    out = run(f"prepfold -noxwin -n 32 -npart 32 -pstep 1 -pdstep 2 -f {F} "
              f"-fd {(2 * TURNS - 4) / T**2} -o b b.dat", tmp_path)
    best = tmp_path / re.search(r"Best profile is in +'(\S+)'", out).group(1)
    txt = best.read_text()
    p = float(re.search(r"P_bary \(ms\) *= *(\S+)", txt).group(1)) / 1e3
    # The missing drift is 2 turns.  With the delays at the start of each part, the
    # offset is 2/32; the steps of the search are 1/32
    assert abs((1 / p - F) * T) < 1.1 / 32
    # The pfd class rotates the parts in the same way
    fold = pfd(str(best)[: -len(".bestprof")])
    fold.dedisperse()
    fold.adjust_period()
    prof = np.array([float(l.split()[1]) for l in txt.splitlines() if l and l[0] != "#"])
    np.testing.assert_allclose(fold.sumprof, prof, rtol=1e-5)
