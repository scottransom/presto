"""PBDOT, XDOT and EDOT in a par file can be in units of 1e-12 or without a unit."""

from __future__ import annotations

from pathlib import Path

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


@pytest.mark.parametrize("key, field", [("PBDOT", "p"), ("XDOT", "x"), ("EDOT", "e")])
@pytest.mark.parametrize("value", ["-2.423", "-2.423E-12", "-2.423D-12"])
def test_both_units(tmp_path: Path, key: str, field: str, value: str) -> None:
    """All ways to write the value give the same change since T0."""
    start = getattr(orbit(tmp_path, f"PB {PB}\n"), field)
    change = getattr(orbit(tmp_path, f"PB {PB}\n{key} {value}\n"), field) - start
    assert change == pytest.approx(-2.423e-12 * (EPOCH - T0) * 86400, rel=1e-6)
