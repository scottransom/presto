"""The orbital phase from a par file must include PBDOT."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from presto import presto

EPOCH, T0, PB = 60000.0, 52144.90097844, 0.322997448918
PAR = f"""PSRJ TEST
F0 16.94
PEPOCH {EPOCH}
DM 0
BINARY DD
A1 2.341776
E 0.617134
OM 292.5445
T0 {T0}
"""


def orbit(tmp_path: Path, extra: str) -> "presto.orbitparams":
    """Return the orbit at EPOCH from a par file with extra lines."""
    (tmp_path / "t.par").write_text(PAR + extra)
    return presto.psrepoch(str(tmp_path / "t.par"), EPOCH, verbose=False).orb


@pytest.mark.parametrize("pbdot", [-2.423, 0.0, 50.0])
def test_time_since_periastron(tmp_path: Path, pbdot: float) -> None:
    """orb.t agrees with a numerical integral of dt / PB(t) since T0."""
    orb = orbit(tmp_path, f"PB {PB}\nPBDOT {pbdot}\n")
    dt, pb0 = (EPOCH - T0) * 86400, PB * 86400
    pbnow = pb0 + pbdot * 1e-12 * dt
    t = np.linspace(0, dt, 100001)
    y = 1 / (pb0 + pbdot * 1e-12 * t) - 1 / pb0  # the part that is not dt / PB
    orbits = (dt / pb0) % 1 + ((y[1:] + y[:-1]) / 2 * np.diff(t)).sum()
    assert orb.p == pytest.approx(pbnow, rel=1e-14)
    # PBDOT = -2.423 changes the time since periastron by 20 s
    diff = (orb.t - (orbits % 1) * pbnow + pbnow / 2) % pbnow - pbnow / 2
    assert abs(diff) < 0.01
