"""The average that fills a gap must come from all good data, and only from those."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc


def run(cmd: str, cwd: Path) -> str:
    """Run a PRESTO tool, failing the test with its output if it exits non-zero."""
    res = subprocess.run(cmd.split(), cwd=cwd, capture_output=True, text=True)
    assert res.returncode == 0, (
        f"{cmd} exited {res.returncode}\n{res.stdout[-3000:]}\n{res.stderr[-3000:]}")
    return res.stdout


def write_fil(path: Path, data: np.ndarray, dt: float, tstart: float = 59000.0,
              fch1: float = 1500.0, foff: float = -1.0, nifs: int = 1) -> None:
    """Write data[time, (IF,) channel] (0-255) as an 8-bit SIGPROC filterbank file."""
    hdr = {"telescope_id": 6, "machine_id": 0, "data_type": 1, "src_raj": 0.0, "src_dej": 0.0,
           "tstart": tstart, "tsamp": dt, "nbits": 8, "nifs": nifs, "fch1": fch1, "foff": foff,
           "nchans": data.shape[-1]}
    with open(path, "wb") as f:
        f.write(sigproc.addto_hdr("HEADER_START", None))
        for key, val in hdr.items():
            f.write(sigproc.addto_hdr(key, val))
        f.write(sigproc.addto_hdr("HEADER_END", None))
        np.clip(np.rint(data), 0, 255).astype(np.uint8).tofile(f)


DT, GAP, N2 = 1e-3, 24000, 96000


def fill_values(cwd: Path, n1: int, tool: str) -> tuple[float, float]:
    """Return the value in the gap and the mean of the good data, for a first file of n1."""
    rng = np.random.default_rng(1)
    write_fil(cwd / "a.fil", rng.normal(100, 5, (n1, 16)), DT)
    write_fil(cwd / "b.fil", rng.normal(110, 5, (N2, 16)), DT,
              tstart=59000 + (n1 + GAP) * DT / 86400)
    opts = {"prepdata": "-dm 0 -o ps_DM0.00",
            "prepsubband": "-lodm 0 -numdms 1 -nsub 16 -o ps"}[tool]
    run(f"{tool} -ncpus 1 -nobary -noclip -numout {n1 + GAP + N2} {opts} a.fil b.fil", cwd)
    dat = np.fromfile(cwd / "ps_DM0.00.dat", np.float32)
    good = np.r_[dat[:n1], dat[n1 + GAP:-8000]]  # the last 8 s can have other padding
    gap = dat[n1 + 10:n1 + GAP - 10]
    assert np.ptp(gap) == 0
    return float(gap[0]), float(good.mean())


def test_level_changes_after_the_gap(tmp_path: Path) -> None:
    """The gap is filled with the average of both files."""
    gap, mean = fill_values(tmp_path, 48000, "prepsubband")
    assert abs(gap - mean) < 10  # the levels are 1600 and 1760


@pytest.mark.parametrize("tool", ["prepdata", "prepsubband"])
def test_gap_ends_inside_a_block(tmp_path: Path, tool: str) -> None:
    """The first read has padding, and the last padding shares a block with good data."""
    gap, _ = fill_values(tmp_path, 2000, tool)
    assert abs(gap - 1760) < 10
