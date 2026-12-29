"""The birdie tables that rfifind prints."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import numpy as np

from presto import sigproc


def run(cmd: str, cwd: Path) -> str:
    """Run a PRESTO tool, failing the test with its output if it exits non-zero."""
    res = subprocess.run(cmd.split(), cwd=cwd, capture_output=True, text=True)
    assert res.returncode == 0, (
        f"{cmd} exited {res.returncode}\n{res.stdout[-3000:]}\n{res.stderr[-3000:]}")
    return res.stdout


def write_fil(path: Path, data: np.ndarray, dt: float) -> None:
    """Write data[time, channel] (0-255) as an 8-bit SIGPROC filterbank file."""
    hdr = {"telescope_id": 6, "machine_id": 0, "data_type": 1, "src_raj": 0.0,
           "src_dej": 0.0, "tstart": 59000.0, "tsamp": dt, "nbits": 8, "nifs": 1,
           "fch1": 1500.0, "foff": -1.0, "nchans": data.shape[1]}
    with open(path, "wb") as f:
        f.write(sigproc.addto_hdr("HEADER_START", None))
        for key, val in hdr.items():
            f.write(sigproc.addto_hdr(key, val))
        f.write(sigproc.addto_hdr("HEADER_END", None))
        np.clip(np.rint(data), 0, 255).astype(np.uint8).tofile(f)


def test_most_significant_birdie(tmp_path: Path) -> None:
    """A pure tone is more significant than the sum of its power and an empty harmonic."""
    dt, nchan, freq = 1e-3, 16, 50.0
    nspec = 50 * 2400
    data = np.random.default_rng(20).normal(100, 10, (nspec, nchan))
    data[:, 5] += 2 * np.cos(2 * np.pi * freq * np.arange(nspec) * dt)
    write_fil(tmp_path / "t.fil", data, dt)
    out = run("rfifind -ncpus 1 -time 30 -noclip -o t t.fil", tmp_path)
    table = out.split("Ten most significant birdies:")[1].split("Ten most numerous")[0]
    rows = [line.split() for line in table.splitlines() if re.match(r"\d+ +\d", line)]
    top = float(rows[0][3].split("(")[0])
    # Measured: 17.9 sigma for the tone and 17.7 at 100 Hz (if the power of the tone is
    # added twice at 100 Hz: 17.9 and 22.9)
    assert abs(top - freq) < 0.2, f"most significant birdie at {top} Hz, tone at {freq} Hz"
