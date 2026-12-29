"""The script written by DDplan.py -w must run."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest


@pytest.mark.parametrize("blocklen", [1024, 2400])  # different downsampling factors
def test_written_script_runs(tmp_path: Path, blocklen: int) -> None:
    """The script needs only the standard library, and prints prepsubband commands."""
    cmd = f"DDplan.py -o plan -l 0 -d 500 -f 1400 -b 300 -n 1024 -k {blocklen} -t 64e-6 -s 64 -w"
    res = subprocess.run([*cmd.split(), "x.fil"], cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    # x.fil does not exist, so every prepsubband call exits at once
    res = subprocess.run([sys.executable, "dedisp_x.py"], cwd=tmp_path,
                         capture_output=True, text=True)
    assert "NameError" not in res.stderr, res.stderr
    assert res.returncode == 0, res.stderr
    assert res.stdout.count("prepsubband -nsub 64 -lodm") > 10
