"""Thresholds of any size in stacksearch.py and psr_utils.powersum_at_sigma()."""

from __future__ import annotations

import runpy
import sys
from pathlib import Path

import numpy as np
import pytest

from presto import presto
from presto import psr_utils as pu

STACKSEARCH = Path(__file__).resolve().parent.parent / "bin" / "stacksearch.py"

INF = """ Data file name without suffix          =  {base}
 Telescope used                         =  None (Artificial Data Set)
 Number of bins in the time series      =  {N}
 Width of each time series bin (sec)    =  {dt}
 Any breaks in the data? (1 yes, 0 no)  =  0
 Data analyzed by                       =  test
 Any additional notes:
    synthetic
"""


def test_high_threshold(tmp_path: Path, monkeypatch, capsys) -> None:
    """A strong signal is also found with -t above 8.3."""
    N, dt, freq = 2**17, 1e-3, 50.0
    for i in range(4):
        x = np.random.default_rng(i).normal(size=N)
        x += 0.2 * np.cos(2 * np.pi * freq * np.arange(N) * dt)
        (np.fft.rfft(x)[:-1] / np.sqrt(N)).astype(np.complex64).tofile(tmp_path / f"s{i}_red.fft")
        (tmp_path / f"s{i}_red.inf").write_text(INF.format(base=f"s{i}_red", N=N, dt=dt))
    monkeypatch.chdir(tmp_path)
    files = [f"s{i}_red.fft" for i in range(4)]
    for threshold in (8, 9, 20):
        args = ["stacksearch.py", "-n", "1", "-t", str(threshold), *files]
        monkeypatch.setattr(sys, "argv", args)
        runpy.run_path(str(STACKSEARCH), run_name="__main__")
        out = capsys.readouterr().out
        assert "cands)" in out
        assert "(0 cands)" not in out, f"-t {threshold}: nothing found"


@pytest.mark.parametrize("nsum", [1, 4, 32])
def test_powersum_at_sigma(nsum: int) -> None:
    """Converting the power back gives the same sigma."""
    for sigma in (2.0, 5.0, 8.0, 8.2, 9.0, 15.0, 30.0):
        power = pu.powersum_at_sigma(sigma, nsum)
        assert presto.candidate_sigma(power, nsum, 1) == pytest.approx(sigma, abs=2e-3)
