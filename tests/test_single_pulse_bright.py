"""single_pulse_search.py must find bright, wide pulses and still skip noisy blocks."""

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



def write(base: Path, x: np.ndarray) -> None:
    """Write a time series and its .inf file."""
    x.astype(np.float32).tofile(f"{base}.dat")
    Path(f"{base}.inf").write_text(
        INF.format(base=base.name, mjd=58000.0, bary=1, N=len(x), dt=1e-3))


CENTERS = np.arange(10) * 10000 + 5400


def search(tmp_path: Path, add) -> list[np.ndarray]:
    """Search four noise series of 100 blocks after 'add' changed them."""
    bases = [f"s{seed}_DM10.00" for seed in range(4)]
    for seed, base in enumerate(bases):
        x = np.random.default_rng(seed).standard_normal(100000)
        for center in CENTERS:
            add(x, center)
        write(tmp_path / base, x)
    run("single_pulse_search.py -p " + " ".join(f"{b}.dat" for b in bases), tmp_path)
    return [np.loadtxt(tmp_path / f"{b}.singlepulse", ndmin=2).reshape(-1, 5) for b in bases]


def test_bright_wide_pulses(tmp_path: Path) -> None:
    """Pulses of S/N 40, 30 samples wide, are found with their S/N."""
    def pulse(x: np.ndarray, center: int) -> None:
        x[center - 15:center + 15] += 40 / 30**0.5

    best = np.array([[c[np.abs(c[:, 3] - w) < 20, 1].max(initial=0) for w in CENTERS]
                     for c in search(tmp_path, pulse)])
    assert np.all(np.abs(best - 40) < 5), best


def test_noisy_blocks_are_still_skipped(tmp_path: Path) -> None:
    """Blocks with twice the noise are not searched."""
    def noise(x: np.ndarray, center: int) -> None:
        x[center - 400:center + 600] *= 2

    for c in search(tmp_path, noise):
        assert not np.any(np.isin(c[:, 3] // 1000, CENTERS // 1000))
