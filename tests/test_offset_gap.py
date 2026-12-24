"""Starting later in data with a gap between files must pad only the gap."""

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


DT, N1, GAP, N2 = 1e-3, 48000, 24000, 96000  # file 1: 0-48 s, gap: 48-72 s, file 2: 72-168 s
STEP = 1000  # 1 s


@pytest.fixture(scope="module")
def obs(tmp_path_factory) -> Path:
    """Two files with a gap between them."""
    d = tmp_path_factory.mktemp("gap")
    data = np.random.default_rng(1).normal(100, 5, (N1 + GAP + N2, 16))
    write_fil(d / "a.fil", data[:N1], DT)
    write_fil(d / "b.fil", data[N1 + GAP:], DT, tstart=59000 + (N1 + GAP) * DT / 86400)
    return d


def check(datfile: Path, start: int) -> None:
    """Only the gap (counted from the start of the first file) is constant."""
    # The last 8 s can have other padding
    dat = np.fromfile(datfile, np.float32)[:(N1 + GAP + N2 - start) - 8 * STEP]
    padded = np.flatnonzero(np.ptp(dat.reshape(-1, STEP), axis=1) == 0) + start // STEP
    np.testing.assert_array_equal(padded, np.arange(max(48, start // STEP), 72))


@pytest.mark.parametrize("start", [0, 24000, 60000, 96000])
@pytest.mark.parametrize("tool", ["prepdata", "prepsubband"])
def test_only_the_gap_is_padded(obs: Path, tool: str, start: int) -> None:
    """Start before, in and after the gap."""
    opts = f"-ncpus 1 -nobary -noclip -offset {start} -numout {N1 + GAP + N2 - start}"
    if tool == "prepdata":
        run(f"prepdata {opts} -dm 0 -o pd{start} a.fil b.fil", obs)
        check(obs / f"pd{start}.dat", start)
        assert np.fromfile(obs / f"pd{start}.dat", np.float32).min() > 1000  # the mean is 1600
    else:
        run(f"prepsubband {opts} -lodm 0 -numdms 1 -nsub 16 -o ps{start} a.fil b.fil", obs)
        check(obs / f"ps{start}_DM0.00.dat", start)


def test_time_series_input(obs: Path) -> None:
    """The same for a .dat file whose .inf file lists the gap."""
    ntot = N1 + GAP + N2
    run(f"prepdata -ncpus 1 -nobary -noclip -dm 0 -numout {ntot} -o whole a.fil b.fil", obs)
    run(f"prepdata -ncpus 1 -nobary -offset 24000 -numout {ntot - 24000} -o cut whole.dat", obs)
    check(obs / "cut.dat", 24000)
