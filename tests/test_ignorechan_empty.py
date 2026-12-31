"""An empty -ignorechan file must give an error, not a program that never ends."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc


def write_fil(path: Path, data: np.ndarray, dt: float) -> None:
    """Write data[time, channel] (0-255) as an 8-bit SIGPROC filterbank file."""
    hdr = {"telescope_id": 6, "machine_id": 0, "data_type": 1, "src_raj": 0.0, "src_dej": 0.0,
           "tstart": 59000.0, "tsamp": dt, "nbits": 8, "nifs": 1, "fch1": 1500.0, "foff": -1.0,
           "nchans": data.shape[1]}
    with open(path, "wb") as f:
        f.write(sigproc.addto_hdr("HEADER_START", None))
        for key, val in hdr.items():
            f.write(sigproc.addto_hdr(key, val))
        f.write(sigproc.addto_hdr("HEADER_END", None))
        data.astype(np.uint8).tofile(f)


@pytest.mark.parametrize("tool", ["prepdata -nobary -dm 0", "rfifind -blocks 1",
                                  "prepsubband -nobary -lodm 0 -numdms 1 -nsub 16"])
def test_empty_file(tmp_path: Path, tool: str) -> None:
    """The program stops with a message that names the file."""
    write_fil(tmp_path / "x.fil", np.full((9600, 16), 100), 1e-3)
    (tmp_path / "none.txt").write_text("")
    cmd = f"{tool} -ncpus 1 -ignorechan none.txt -o out x.fil"
    res = subprocess.run(cmd.split(), cwd=tmp_path, capture_output=True, text=True, timeout=20)
    assert res.returncode == 1
    assert "'none.txt'" in res.stderr and "empty" in res.stderr
