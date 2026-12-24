"""The prepsubband calls written by DDplan.py -w must cover the DM range without gaps."""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest


@pytest.mark.parametrize("numprocs", [1, 8, 16, 40])
def test_no_dm_gaps(tmp_path: Path, numprocs: int) -> None:
    """Consecutive trial DMs are never further apart than the largest DM step."""
    cmd = "DDplan.py -o plan -l 0 -d 500 -f 1400 -b 300 -n 1024 -t 64e-6 -s 64 -w".split()
    res = subprocess.run([*cmd, "-p", str(numprocs), "x.fil"], cwd=tmp_path,
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    # NumPy 2 writes "np.int64(1)" in the script.  x.fil does not exist, so every prepsubband
    # call exits at once, and only the printed commands are used.
    script = "import numpy as np\n" + (tmp_path / "dedisp_x.py").read_text()
    out = subprocess.run([sys.executable, "-c", script], cwd=tmp_path,
                         capture_output=True, text=True).stdout
    calls = re.findall(r"-lodm (\S+) -dmstep (\S+) -numdms (\d+)", out)
    dms = np.unique(np.concatenate(
        [float(lo) + float(ddm) * np.arange(int(num)) for lo, ddm, num in calls]).round(3))
    assert dms[0] == 0 and dms[-1] >= 499
    maxstep = max(float(ddm) for _, ddm, _ in calls)
    assert np.diff(dms).max() < 1.1 * maxstep
