"""single_pulse_search.py must call noisy blocks bad, and normal ones not."""

from __future__ import annotations

import re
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



def bad_blocks(tmp_path: Path, numblocks: int, last: float) -> list[int]:
    """Bad blocks in each of 40 noise series whose last block is 'last' times as noisy."""
    bases = [f"s{seed}_DM10.00" for seed in range(40)]
    for seed, base in enumerate(bases):
        x = np.random.default_rng(seed).standard_normal(numblocks * 1000)
        x[-1000:] *= last
        write(tmp_path / base, x)
    out = run("single_pulse_search.py -p " + " ".join(f"{b}.dat" for b in bases), tmp_path)
    return [int(n) for n in re.findall(r"identified (\d+) bad blocks", out)]


def test_normal_blocks_are_kept(tmp_path: Path) -> None:
    """Almost no block of a short series of pure noise is bad."""
    for numblocks in (3, 6, 10, 20):
        bad = bad_blocks(tmp_path, numblocks, 1.0)
        assert len(bad) == 40
        assert sum(bad) <= 0.01 * 40 * numblocks, (numblocks, bad)


def test_noisy_block_is_bad(tmp_path: Path) -> None:
    """A block with 1.5 times the noise is bad, in short series too."""
    for numblocks in (3, 4, 6, 10, 20):
        assert min(bad_blocks(tmp_path, numblocks, 1.5)) >= 1, numblocks
