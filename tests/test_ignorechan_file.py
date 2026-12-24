"""-ignorechan with a file must read the whole line, with or without a newline."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc


def run(cmd: str, cwd: Path) -> str:
    """Run a PRESTO tool, failing the test with its output if it exits non-zero."""
    res = subprocess.run(cmd.split(), cwd=cwd, capture_output=True, text=True, timeout=20)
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


NCHAN = 128


def ignored(d: Path, arg: str) -> list[int]:
    """Return the channels that 'prepdata -ignorechan arg' leaves out."""
    # In time sample c only channel c is not zero
    data = np.tile(np.diag(np.full(NCHAN, 100)), (75, 1))
    write_fil(d / "i.fil", data[:, ::-1], 1e-3)
    run(f"prepdata -ncpus 1 -nobary -noclip -dm 0 -ignorechan {arg} -o i i.fil", d)
    return np.flatnonzero(np.fromfile(d / "i.dat", np.float32)[:NCHAN] == 0).tolist()


@pytest.mark.parametrize("text", ["0:9,120:127\n", "0:9,120:127", "# bad\n0:9,120:127", "7"])
def test_all_channels_are_read(tmp_path: Path, text: str) -> None:
    """The last character counts, also if the file does not end with a newline."""
    (tmp_path / "i.txt").write_text(text)
    wanted = [7] if text == "7" else [*range(10), *range(120, 128)]
    assert ignored(tmp_path, "i.txt") == wanted
