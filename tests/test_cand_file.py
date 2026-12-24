"""The binary .cand file of accelsearch holds no uninitialized memory."""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import numpy as np

INF = """ Data file name without suffix          =  {base}
 Telescope used                         =  None (Artificial Data Set)
 Number of bins in the time series      =  {N}
 Width of each time series bin (sec)    =  {dt}
 Any breaks in the data? (1 yes, 0 no)  =  0
 Data analyzed by                       =  test
 Any additional notes:
    synthetic
"""


def test_cand_file_is_reproducible(tmp_path: Path) -> None:
    """The .cand file does not depend on what malloc() returns."""
    N, dt = 2**17, 1e-3
    x = np.random.default_rng(1).normal(size=N)
    for freq in 21.3 * np.arange(1, 21):  # enough candidates for a block that is not reused
        x += 0.1 * np.cos(2 * np.pi * freq * np.arange(N) * dt)
    x.astype(np.float32).tofile(tmp_path / "a.dat")
    (tmp_path / "a.inf").write_text(INF.format(base="a", N=N, dt=dt))
    cands = []
    for perturb in ("0", "85", "170"):  # glibc fills malloc()ed memory with this byte
        subprocess.run("accelsearch -ncpus 1 -numharm 1 -zmax 0 a.dat".split(), cwd=tmp_path,
                       env={**os.environ, "MALLOC_PERTURB_": perturb}, check=True,
                       capture_output=True)
        cands.append(np.fromfile(tmp_path / "a_ACCEL_0.cand", np.uint8).reshape(-1, 88))
    assert len(cands[0]) > 15
    for cand in cands[1:]:
        differ = np.flatnonzero((cand != cands[0]).any(axis=0))
        assert differ.size == 0, f"these bytes of the 88-byte records differ: {differ}"
