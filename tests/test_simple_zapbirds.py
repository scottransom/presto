"""simple_zapbirds.py on several observations at once."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np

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


N, DT = 720000, 5e-3
FILES = {"obsA_DM10.00": 57924.0, "obsB_DM10.00": 58108.0}  # half a year apart, same length


def zapped(cwd: Path, together: bool) -> dict[str, np.ndarray]:
    """Zap a topocentric 90 Hz tone in two spectra; return the changed bins of each."""
    for base, mjd in FILES.items():
        np.ones(N // 2, np.complex64).tofile(cwd / f"{base}.fft")
        (cwd / f"{base}.inf").write_text(INF.format(base=base, mjd=mjd, N=N, dt=DT))
    (cwd / "rfi.birds").write_text("90.0 0.005 1 0 0\n")
    names = [f"{base}.fft" for base in FILES]
    for group in [names] if together else [[n] for n in names]:
        run(f"simple_zapbirds.py rfi.birds {' '.join(group)}", cwd)
    return {n: np.flatnonzero(np.fromfile(cwd / n, np.complex64) != 1) for n in names}


def test_same_bins_together_and_alone(tmp_path: Path) -> None:
    """Each spectrum is zapped at its own barycentric frequencies."""
    alone, together = zapped(tmp_path, False), zapped(tmp_path, True)
    a, b = alone.values()
    assert a.size and b.size and not np.intersect1d(a, b).size  # the Doppler shift differs
    for name in alone:
        np.testing.assert_array_equal(together[name], alone[name], err_msg=name)
