"""-numout must give the requested length, also if it ends in a gap between files."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc
from presto.infodata import infodata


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


DT, N, GAP = 1e-3, 24000, 12000  # three 24 s files with 12 s gaps between them


@pytest.fixture(scope="module")
def obs(tmp_path_factory) -> Path:
    """Three files with gaps between them."""
    d = tmp_path_factory.mktemp("gaps")
    data = np.random.default_rng(1).normal(100, 5, (N, 16))
    for ii, name in enumerate("abc"):
        write_fil(d / f"{name}.fil", data, DT, tstart=59000 + ii * (N + GAP) * DT / 86400)
    return d


@pytest.mark.parametrize("numout", [20000, 30000, 50000, 66000, 90000])
@pytest.mark.parametrize("tool", ["prepdata", "prepsubband"])
def test_length(obs: Path, tool: str, numout: int) -> None:
    """The .dat file has as many samples as the .inf file says."""
    opts = f"-ncpus 1 -nobary -noclip -numout {numout}"
    if tool == "prepdata":
        run(f"prepdata {opts} -dm 0 -o d{numout} a.fil b.fil c.fil", obs)
        root = obs / f"d{numout}"
    else:
        run(f"prepsubband {opts} -lodm 0 -numdms 1 -nsub 16 -o s{numout} a.fil b.fil c.fil", obs)
        root = obs / f"s{numout}_DM0.00"
    inf = infodata(f"{root}.inf")
    assert inf.N == numout
    assert Path(f"{root}.dat").stat().st_size == 4 * numout
    if inf.breaks:
        assert inf.onoff[-1][1] <= numout - 1
        assert all(on > off for (_, off), (on, _) in zip(inf.onoff, inf.onoff[1:]))
