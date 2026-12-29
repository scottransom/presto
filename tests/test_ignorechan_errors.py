"""A list of channels that cannot be read must stop the program."""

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


NCHAN = 128


def ignored(d: Path, arg: str) -> list[int]:
    """Return the channels that 'prepdata -ignorechan arg' leaves out."""
    # In time sample c only channel c is not zero
    data = np.tile(np.diag(np.full(NCHAN, 100)), (75, 1))
    write_fil(d / "i.fil", data[:, ::-1], 1e-3)
    run(f"prepdata -ncpus 1 -nobary -noclip -dm 0 -ignorechan {arg} -o i i.fil", d)
    return np.flatnonzero(np.fromfile(d / "i.dat", np.float32)[:NCHAN] == 0).tolist()


@pytest.mark.parametrize("arg", ["0:9,120:127", ":9,120:", "0:9:1,120:127:1"])
def test_good_lists(tmp_path: Path, arg: str) -> None:
    """Correct lists work as before."""
    assert ignored(tmp_path, arg) == [*range(10), *range(120, 128)]


@pytest.mark.parametrize("arg", ["0-9,120-127", "0:9 ,120:127", "0:9;120:127", "0:9,120:127x"])
@pytest.mark.parametrize("tool", ["prepdata -nobary -dm 0 -ignorechan",
                                  "rfifind -time 1 -ignorechan", "rfifind -time 1 -zapchan", "rfifind -time 1 -zapints"])
def test_bad_lists(tmp_path: Path, tool: str, arg: str) -> None:
    """Lists that cannot be read are an error, not an empty list."""
    write_fil(tmp_path / "i.fil", np.random.default_rng(1).normal(100, 5, (9600, NCHAN)), 1e-3)
    res = subprocess.run([*tool.split(), arg, "-ncpus", "1", "-noclip", "-o", "i", "i.fil"],
                         cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode != 0 and arg in res.stderr
    assert not (tmp_path / "i_rfifind.stats").exists()  # rfifind stops before the search


def test_windows_line_ending(tmp_path: Path) -> None:
    """The same for a file with a list that cannot be read."""
    write_fil(tmp_path / "i.fil", np.full((9600, NCHAN), 100), 1e-3)
    (tmp_path / "i.txt").write_bytes(b"0:9,120:127\r\n")
    res = subprocess.run("prepdata -ncpus 1 -nobary -noclip -dm 0 -ignorechan i.txt -o i i.fil"
                         .split(), cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode != 0 and "0:9,120:127" in res.stderr
