"""toas2dat -text must read every event in the file, whatever the line layout."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest


def run(cmd: str, cwd: Path) -> str:
    """Run a PRESTO tool, failing the test with its output if it exits non-zero."""
    res = subprocess.run(cmd.split(), cwd=cwd, capture_output=True, text=True)
    assert res.returncode == 0, (
        f"{cmd} exited {res.returncode}\n{res.stdout[-3000:]}\n{res.stderr[-3000:]}")
    return res.stdout


def layouts(times: list[str]) -> dict[str, str]:
    """The same events in files with different layouts."""
    half = len(times) // 2
    return {
        "plain": "\n".join(times) + "\n",
        "no final newline": "\n".join(times),
        "empty line": "\n".join([*times[:half], "", *times[half:]]) + "\n",
        "comments": "# time\n" + "\n".join(times) + "\n# end\n",
        "long lines": "\n".join(f"{tt:<85} {ii % 7}" for ii, tt in enumerate(times)) + "\n",
    }


@pytest.mark.parametrize("layout", layouts(["0", "1"]))
def test_all_events_are_read(tmp_path: Path, layout: str) -> None:
    """Every event is in the time series once, in the right bin."""
    bins = np.sort(np.random.default_rng(1).integers(0, 10000, 500))
    times = [f"{(bb + 0.5) * 0.01:.6f}" for bb in bins]
    (tmp_path / "t.txt").write_text(layouts(times)[layout])
    run("toas2dat -n 10000 -dt 0.01 -t0 0 -text -sec -o t.dat t.txt", tmp_path)
    dat = np.fromfile(tmp_path / "t.dat", np.float32)
    np.testing.assert_array_equal(dat, np.bincount(bins, minlength=10000))
