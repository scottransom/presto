"""orbellipsefit.py must find the right T0 whatever the orbital phase of the first file."""

from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

P0, PB, X, TASC = 0.005, 1.5, 3.0, 58000.123  # s, d, lt-s, MJD


@pytest.mark.parametrize("first", [0.05, 0.3, 0.45, 0.7, 0.95])
def test_t0(tmp_path: Path, first: float) -> None:
    """The fit gives back a circular orbit, since the periods have no noise."""
    w = 2 * np.pi / (PB * 86400)
    phases = [first, 0.03, 0.12, 0.21, 0.33, 0.42, 0.58, 0.66, 0.79, 0.91]
    names = []
    for i, phase in enumerate(phases):
        ma = 2 * np.pi * phase
        p, pd = P0 * (1 + X * w * np.cos(ma)), -P0 * X * w**2 * np.sin(ma)
        names.append(f"o{i}.par")
        (tmp_path / names[-1]).write_text(
            f"PSR J0000+00\nF0 {1 / p:.15f} 1 1e-9\n"
            f"F1 {-pd / p**2:.8e} 1 {abs(pd / p**2) * 1e-4:.3e}\n"
            f"PEPOCH {TASC + PB * (phase + 3 * i):.8f}\nDM 10\n")
    res = subprocess.run(["orbellipsefit.py", *names], cwd=tmp_path, capture_output=True,
                         text=True, env={**os.environ, "MPLBACKEND": "agg"})
    assert res.returncode == 0, res.stdout[-3000:] + res.stderr[-3000:]
    fit = {k: float(v) for k, v in re.findall(r"^(PB|A1|T0) (\S+)$", res.stdout, re.M)}
    assert fit["PB"] == pytest.approx(PB, rel=1e-3)  # measured: 6e-5 (~v/c)
    assert fit["A1"] == pytest.approx(X, rel=1e-3)  # measured: 8e-5
    offset = ((fit["T0"] - TASC) / fit["PB"] + 0.5) % 1 - 0.5
    assert abs(offset) < 1e-3  # the wrong quadrant gives 0.5
