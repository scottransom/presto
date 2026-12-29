"""prepfold must remove a binary orbit with the delay at the emission time (BT model)."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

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


MJD, P, PB, X, E, OM = 55000, 0.01, 0.3, 2.3, 0.6, 292.5  # like B1913+16, but faster
TOBS, START = 7200.0, -3600.0  # start: s after periastron
PAR = f"""PSR J1200+2000
F0 {1 / P}
PEPOCH {MJD}
DM 0
BINARY BT
PB {PB}
A1 {X}
E {E}
OM {OM}
T0 {MJD - START / 86400:.14f}
"""


def roemer(te: np.ndarray) -> np.ndarray:
    """Roemer delay (s) of a pulse emitted te seconds after periastron."""
    ma = 2 * np.pi * te / (PB * 86400)
    ea = ma + E * np.sin(ma)
    for _ in range(6):
        ea -= (ea - E * np.sin(ea) - ma) / (1 - E * np.cos(ea))
    om = np.radians(OM)
    return X * (np.sin(om) * (np.cos(ea) - E) + np.cos(om) * np.sqrt(1 - E**2) * np.sin(ea))


def pulse_drift(out: str, cwd: Path) -> float:
    """Return the range (turns) of the pulse phase over the parts of a fold."""
    profs = pfd(str(cwd / re.search(r"Output data file is '(\S+)'", out).group(1))).profs.sum(1)
    z = (profs * np.exp(2j * np.pi * np.arange(profs.shape[1]) / profs.shape[1])).sum(1)
    return np.ptp(np.unwrap(np.angle(z))) / (2 * np.pi)


@pytest.mark.parametrize("events", [False, True])
def test_no_drift_in_a_correct_fold(tmp_path: Path, events: bool) -> None:
    """The pulse phase is constant if the fold uses the parameters of the pulsar."""
    (tmp_path / "o.par").write_text(PAR)
    dt = P / 8
    N = int(TOBS / dt)
    (tmp_path / "o.inf").write_text(INF.format(base="o", mjd=MJD, bary=1, N=N, dt=dt))
    if events:  # a pulse every 0.5 s
        te = START + np.arange(5, TOBS - 5, 50 * P) + 0.26 * P
        np.savetxt(tmp_path / "o.events", te + roemer(te) - START, fmt="%.12f")
        # With an -offset, the times are always relative to the epoch in the .inf file
        cmd = "prepfold -events o.events -offset 1e-9"
    else:
        ta = START + (np.arange(N) + 0.5) * dt
        te = ta.copy()
        for _ in range(5):
            te = ta - roemer(te)
        (1 + np.cos(2 * np.pi * (te - START) / P)).astype(np.float32).tofile(tmp_path / "o.dat")
        cmd = "prepfold o.dat"
    out = run(f"{cmd} -noxwin -nosearch -n 32 -npart 20 -par o.par -o o", tmp_path)
    # 0.14 turns if the delay is taken at the arrival time; one bin is 0.031
    assert pulse_drift(out, tmp_path) < 0.04
