"""A par file can give the orbital frequency FB0 instead of the period PB."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from presto import parfile, presto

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


@pytest.mark.parametrize("key", ["FB0", "FB"])
def test_fb0(tmp_path: Path, key: str) -> None:
    """FB0 gives the same orbit as PB."""
    expected = orbit(tmp_path, f"PB {PB}\n")
    orb = orbit(tmp_path, f"{key} {1 / (PB * 86400):.17E}\n".replace("E-", "D-"))
    assert orb.p == pytest.approx(expected.p, rel=1e-13)
    assert orb.t == pytest.approx(expected.t, abs=1e-3)
    assert (orb.x, orb.e, orb.w) == (expected.x, expected.e, expected.w)
    # The Python reader agrees
    assert parfile.psr_par(str(tmp_path / "t.par")).PB == pytest.approx(PB, rel=1e-13)


def test_unused_derivatives_warn(tmp_path: Path) -> None:
    """PRESTO says that it ignores the derivatives of the orbital frequency."""
    (tmp_path / "t.par").write_text(PAR + f"FB0 {1 / (PB * 86400):.17E}\nFB1 1.0E-20\n")
    code = f"from presto import presto; presto.psrepoch('t.par', {EPOCH}, verbose=False)"
    res = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, capture_output=True,
                         text=True)
    assert "'FB1' is currently unused" in res.stdout
