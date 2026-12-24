"""simple_zapbirds.py on observations whose names start in the same way."""

from __future__ import annotations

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


DT = 5e-3
FILES = {  # MJD and length.  The Doppler shifts differ by more than the zapped range.
    "obs_DM10.00": (57924.0, 720000),
    "obs2_DM10.00": (58108.0, 700000),
    "obs_b_DM10.00": (58108.0, 680000),
    "obs": (57924.0, 720000),  # a file without a DM
}


def zapped(cwd: Path, names: list[str], together: bool) -> dict[str, np.ndarray]:
    """Zap a topocentric 90 Hz tone in the spectra; return the changed bins of each."""
    for base in names:
        mjd, N = FILES[base]
        np.ones(N // 2, np.complex64).tofile(cwd / f"{base}.fft")
        (cwd / f"{base}.inf").write_text(INF.format(base=base, mjd=mjd, bary=1, N=N, dt=DT))
    (cwd / "rfi.birds").write_text("90.0 0.005 1 0 0\n")
    for group in [names] if together else [[n] for n in names]:
        run("simple_zapbirds.py rfi.birds " + " ".join(f"{n}.fft" for n in group), cwd)
    return {n: np.flatnonzero(np.fromfile(cwd / f"{n}.fft", np.complex64) != 1) for n in names}


@pytest.mark.parametrize("other", ["obs2_DM10.00", "obs_b_DM10.00", "obs"])
def test_name_is_prefix_of_another(tmp_path: Path, other: str) -> None:
    """Both files are zapped, in the same bins as when each is given alone."""
    names = ["obs_DM10.00", other]
    alone, together = zapped(tmp_path, names, False), zapped(tmp_path, names, True)
    for name in names:
        assert alone[name].size
        np.testing.assert_array_equal(together[name], alone[name], err_msg=name)
