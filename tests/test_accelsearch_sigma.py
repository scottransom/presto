"""The multi-trial sigma of accelsearch in pure noise, with and without harmonic summing."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import norm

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


@pytest.mark.parametrize("numharm", [1, 8, 16])
def test_noise_candidates(tmp_path: Path, numharm: int) -> None:
    """Noise spectra give about as many candidates above 2 sigma as chance allows."""
    N, nspec, sigma = 2**16, 60, 2.0
    rng = np.random.default_rng(10)
    (tmp_path / "n_red.inf").write_text(INF.format(base="n_red", mjd=58000, N=N, dt=1e-3))
    count = 0
    for _ in range(nspec):
        amps = (rng.standard_normal(N // 2) + 1j * rng.standard_normal(N // 2)) / np.sqrt(2)
        amps.astype(np.complex64).tofile(tmp_path / "n_red.fft")  # mean power 1
        (tmp_path / "n_red_ACCEL_0").unlink(missing_ok=True)
        run(f"accelsearch -ncpus 1 -nonorm -zmax 0 -numharm {numharm} -sigma {sigma} -rlo 200 "
            "n_red.fft", tmp_path)
        accel = tmp_path / "n_red_ACCEL_0"  # not written when nothing passes the cut
        count += accel.exists()
    # Each harmonic-summing stage is corrected only for its own trials
    stages = int(np.log2(numharm)) + 1
    expected = nspec * min(1.0, stages * norm.sf(sigma))
    # Measured for numharm = 1, 8, 16: 2, 7, 10 spectra (with trials divided by numharm: 2, 20,
    # 33); expected at most 1.4, 5.5, 6.8
    assert count < expected + 3 * np.sqrt(expected) + 1
