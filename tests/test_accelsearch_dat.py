"""accelsearch on a .dat file must keep the power of accelerated signals.

accelsearch whitens the FFT of a .dat file with a running median.  If the median blocks are
about as long as the drift of a signal in Fourier bins (z), the signal raises the median that
it is divided by.  This test compares the power accelsearch reports for drifting tones with the
power that numpy finds in the same data with the exact template.
"""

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


@pytest.mark.parametrize("zmax", [50, 200])
def test_dat_whitening_keeps_accelerated_power(tmp_path: Path, zmax: int) -> None:
    """Tones with z up to zmax keep most of their power when accelsearch reads the .dat."""
    N, dt = 2**20, 128e-6
    zs = [0, 40, 80, 120, 200] if zmax == 200 else [0, 10, 20, 35, 50]
    rs = [50000 * (i + 1) for i in range(len(zs))]  # mean Fourier bins, far apart
    rng, u = np.random.default_rng(1), np.arange(N) / N
    x = rng.standard_normal(N)
    phases = [2 * np.pi * ((r - z / 2) * u + z * u * u / 2) for r, z in zip(rs, zs)]
    for p in phases:
        x += np.sqrt(4 * 100.0 / N) * np.cos(p + rng.uniform(0, 2 * np.pi))  # power 100
    ideal = [abs(np.sum(x * np.exp(-1j * p))) ** 2 / N for p in phases]
    (100 + 20 * x).astype(np.float32).tofile(tmp_path / "t.dat")
    (tmp_path / "t.inf").write_text(INF.format(base="t", mjd=58000, N=N, dt=dt))
    run(f"accelsearch -ncpus 1 -numharm 1 -zmax {zmax} -sigma 2 -noharmremove t.dat", tmp_path)

    found = []  # (r, summed power) from the first table
    for line in (tmp_path / f"t_ACCEL_{zmax}").read_text().splitlines():
        cols = line.split()
        if not cols and found:
            break
        if len(cols) > 9 and cols[0].isdigit():
            found.append((float(re.sub(r"\(.*", "", cols[7])), float(cols[2])))
    frac = [max((p for r, p in found if abs(r - r0) < 3), default=0.0) / i
            for r0, i in zip(rs, ideal)]
    # Measured: 1.02, 0.91, 0.83, 0.79, 0.88 (with the old 65-90 bin blocks: 1.01, 0.43, 0.68,
    # 0.53, 0.72)
    assert min(frac) > 0.7, dict(zip(zs, np.round(frac, 2)))
