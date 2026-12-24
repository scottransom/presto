"""Downsampling data with a gap between files must pad only the gap."""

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
              src_raj: float = 0.0, src_dej: float = 0.0) -> None:
    """Write data[time, channel] (0-255) as an 8-bit SIGPROC filterbank file."""
    hdr = {"telescope_id": 6, "machine_id": 0, "data_type": 1, "src_raj": src_raj,
           "src_dej": src_dej, "tstart": tstart, "tsamp": dt, "nbits": 8, "nifs": 1,
           "fch1": 1500.0, "foff": -1.0, "nchans": data.shape[1]}
    with open(path, "wb") as f:
        f.write(sigproc.addto_hdr("HEADER_START", None))
        for key, val in hdr.items():
            f.write(sigproc.addto_hdr(key, val))
        f.write(sigproc.addto_hdr("HEADER_END", None))
        np.clip(np.rint(data), 0, 255).astype(np.uint8).tofile(f)


@pytest.mark.parametrize("downsamp", [1, 2, 4])
def test_only_the_gap_is_padded(tmp_path: Path, downsamp: int) -> None:
    """prepdata and prepsubband leave the good data on both sides of a gap alone."""
    dt, n1, gap, n2 = 1e-3, 24000, 12000, 96000  # file 1: 0-24 s, gap: 24-36 s, file 2: 36-132 s
    data = np.random.default_rng(1).normal(100, 5, (n1 + gap + n2, 16))
    write_fil(tmp_path / "a.fil", data[:n1], dt)
    write_fil(tmp_path / "b.fil", data[n1 + gap:], dt, tstart=59000 + (n1 + gap) * dt / 86400)
    run(f"prepdata -ncpus 1 -nobary -noclip -dm 0 -downsamp {downsamp} -o pd a.fil b.fil", tmp_path)
    run(f"prepsubband -ncpus 1 -nobary -noclip -lodm 0 -numdms 1 -nsub 16 -downsamp {downsamp} "
        "-o ps a.fil b.fil", tmp_path)
    for name in ("pd.dat", "ps_DM0.00.dat"):
        dat = np.fromfile(tmp_path / name, np.float32)
        step = round(1 / (dt * downsamp))
        # 1 s pieces; the end of the file has other padding
        dat = dat[:120 * step].reshape(-1, step)
        padded = np.flatnonzero(np.ptp(dat, axis=1) == 0)
        np.testing.assert_array_equal(padded, np.arange(24, 36), err_msg=name)
