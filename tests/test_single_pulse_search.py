"""single_pulse_search.py must not lose pulses because of a bad block near them."""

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


N, WEAK = 56000, (43500, 44500, 45500, 46500)


def test_bright_pulse_after_dropout(tmp_path: Path) -> None:
    """A bright pulse beside a dropout does not change the detection of later pulses."""
    names = {bright: [f"b{bright}s{seed}_DM10.00" for seed in range(8)] for bright in (0, 1)}
    for bright, bases in names.items():
        for seed, base in enumerate(bases):
            x = np.random.default_rng(seed).standard_normal(N)
            x[41000:42000] = 0.0  # one dead block of 1000 samples
            for center in WEAK:  # S/N 8, 30 samples wide, in good blocks
                x[center - 15:center + 15] += 8 / 30**0.5
            if bright:  # S/N 30, at the start of the good block after the dead one
                x[42000:42010] += 30 / 10**0.5
            x.astype(np.float32).tofile(tmp_path / f"{base}.dat")
            (tmp_path / f"{base}.inf").write_text(
                INF.format(base=base, mjd=58000.0, bary=1, N=N, dt=1e-3))
    run("single_pulse_search.py -p " + " ".join(f"{b}.dat" for b in names[0] + names[1]),
        tmp_path)
    found = {}
    for bright, bases in names.items():
        cands = [np.loadtxt(tmp_path / f"{b}.singlepulse", ndmin=2) for b in bases]
        found[bright] = np.array([[c[np.abs(c[:, 3] - w) < 20, 1].max(initial=0)
                                   for w in WEAK] for c in cands])
    good = found[0] > 0
    assert good.mean() > 0.9
    # Not equal to the last digit: the bright pulse also changes the block statistics
    np.testing.assert_allclose(found[1][good], found[0][good], rtol=0.1)
