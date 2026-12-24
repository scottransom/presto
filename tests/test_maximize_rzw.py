"""max_rzw_arr_harmonics(), which optimizes the candidates of a jerk search."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import presto

INF = """ Data file name without suffix          =  {base}
 Telescope used                         =  None (Artificial Data Set)
 Number of bins in the time series      =  {N}
 Width of each time series bin (sec)    =  {dt}
 Any breaks in the data? (1 yes, 0 no)  =  0
 Data analyzed by                       =  test
 Any additional notes:
    synthetic
"""


@pytest.mark.parametrize("frac", [0.0625, 0.3125, 0.4375])
def test_peak_at_low_edge(frac: float) -> None:
    """A signal at the low end of the range that is searched is found."""
    # The search covers 3 bins of the 8th harmonic, starting 1 bin below the bin of the
    # initial guess.  Put the signal, mostly in the 7th harmonic, on the first point.
    N, r = 2**17, 1000 + frac
    rtrue = (np.floor(8 * r) - 1) / 8
    u = np.arange(N) / N
    x = np.random.default_rng(12).normal(size=N)
    for harm in range(1, 9):
        amp = 0.3 if harm == 7 else 0.02
        x += amp * np.cos(2 * np.pi * ((harm * rtrue * u) % 1))
    ft = presto.rfft(x)
    _, rmax, zmax, wmax, _ = presto.maximize_rzw_harmonics(ft, r, 0.0, 0.0, 8)
    assert abs(rmax - rtrue) < 0.6 / 8 / 8  # the grid has steps of 1/8 bin at harmonic 8
    assert abs(zmax) < 0.3


def test_jerk_search(tmp_path: Path) -> None:
    """A jerk search with 8 harmonics finds the signal (and stays in bounds under ASan)."""
    N, dt, r = 2**17, 1e-3, 1000.4375
    u = np.arange(N) / N
    x = np.random.default_rng(1).normal(size=N)
    for harm in range(1, 9):
        x += 0.03 * np.cos(2 * np.pi * harm * r * u)
    x.astype(np.float32).tofile(tmp_path / "j.dat")
    (tmp_path / "j.inf").write_text(INF.format(base="j", N=N, dt=dt))
    res = subprocess.run("accelsearch -ncpus 1 -numharm 8 -zmax 20 -wmax 40 -flo 10 -fhi 80 "
                         "j.dat".split(), cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode == 0, res.stdout[-1500:] + res.stderr[-3000:]
    cands = np.fromfile(tmp_path / "j_ACCEL_20_JERK_40.cand", np.float64).reshape(-1, 11)
    assert abs(cands[0, 0] - r) < 0.1  # the first member of a fourierprops is r
