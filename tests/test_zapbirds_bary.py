"""simple_zapbirds.py must zap birdies at their frequency in the frame of the data."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import presto as pp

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


MJD, N, DT, FREQ = 57924.0, 720000, 5e-3, 90.0


def doppler() -> float:
    """f_bary / f_topo of the observation, from the barycentred time stamps."""
    topo = np.linspace(MJD, MJD + N * DT / 86400, 100)
    bary, vel = np.zeros(100), np.zeros(100)
    pp.barycenter(topo, bary, vel, "12:00:00.0", "20:00:00.0", "GB", "DE421")
    return (topo[-1] - topo[0]) / (bary[-1] - bary[0])


@pytest.mark.parametrize("databary", [0, 1])
@pytest.mark.parametrize("columns, birdbary",
                         [("", 0), (" 1", 0), (" 1 0", 0), (" 1 0 0", 0), (" 1 0 1", 1)])
def test_zapped_frequency(tmp_path: Path, databary: int, columns: str, birdbary: int) -> None:
    """The 'bary' column is optional and says in which frame the frequency is."""
    np.ones(N // 2, np.complex64).tofile(tmp_path / "obs_DM10.00.fft")
    (tmp_path / "obs_DM10.00.inf").write_text(
        INF.format(base="obs_DM10.00", mjd=MJD, bary=databary, N=N, dt=DT))
    (tmp_path / "rfi.birds").write_text(f"{FREQ} 0.005{columns}\n")
    run("simple_zapbirds.py rfi.birds obs_DM10.00.fft", tmp_path)
    bins = np.flatnonzero(np.fromfile(tmp_path / "obs_DM10.00.fft", np.complex64) != 1)
    want = FREQ * doppler() ** (databary - birdbary) * N * DT
    # The Doppler shift is 30 bins, the zapped range 19 bins
    assert abs(bins.mean() - want) < 1, f"off by {bins.mean() - want:.1f} bins"
