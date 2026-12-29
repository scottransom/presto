"""Barycentering across a sign change of the line-of-sight velocity.

The difference between barycentric and topocentric time then grows and shrinks again, so bins
have to be added first and removed later.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc
from presto.presto import barycenter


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


P, DT, MJD, T = 0.1, 5e-4, 59204.1875, 4 * 3600.0


@pytest.fixture(scope="module")
def obs(tmp_path_factory) -> Path:
    """4 h with the GBT on RA 6h, Dec +23:26; the velocity changes sign half way."""
    d = tmp_path_factory.mktemp("turnaround")
    grid = np.linspace(0, T, 481)
    topo = MJD + grid / 86400
    bary, voverc = np.zeros_like(topo), np.zeros_like(topo)
    barycenter(topo, bary, voverc, "06:00:00.0000", "23:26:00.0000", "GB", "DE440")
    assert voverc[0] * voverc[-1] < 0
    delay = ((bary - topo) - (bary[0] - topo[0])) * 86400
    assert delay.max() > 4 * DT and abs(delay[-1]) < DT  # goes up and comes back
    t = np.arange(round(T / DT)) * DT
    x = np.random.default_rng(1).normal(100, 10, t.size)
    # The pulse is periodic at the barycenter
    x[np.abs((t + np.interp(t, grid, delay)) / P % 1 - 0.5) < 0.03] += 60
    write_fil(d / "b.fil", np.stack([x, x], axis=1), DT, tstart=MJD,
              src_raj=60000.0, src_dej=232600.0)
    return d


@pytest.mark.parametrize("tool", ["prepdata", "prepsubband"])
def test_pulse_does_not_drift(obs: Path, tool: str) -> None:
    """The barycentered pulse keeps its phase to within one sample."""
    nspec = round(T / DT)
    if tool == "prepdata":
        run(f"prepdata -ncpus 1 -noclip -dm 0 -numout {nspec} -o pd b.fil", obs)
        dat = np.fromfile(obs / "pd.dat", np.float32)
    else:
        run(f"prepsubband -ncpus 1 -noclip -lodm 0 -numdms 1 -nsub 2 -numout {nspec} "
            "-o ps b.fil", obs)
        dat = np.fromfile(obs / "ps_DM0.00.dat", np.float32)
    n = round(P / DT)
    profs = dat[:nspec].reshape(8, -1, n).mean(axis=1)  # one profile per half hour
    profs -= np.median(profs, axis=1, keepdims=True)
    phase = np.angle((profs * np.exp(2j * np.pi * np.arange(n) / n)).sum(axis=1)) / (2 * np.pi)
    drift = ((phase - phase[0] + 0.5) % 1 - 0.5) * P
    # Measured: at most 0.28 ms (before: 2.2 ms of drift, or a crash from the heap overflow)
    assert np.abs(drift).max() < DT, np.round(drift * 1e3, 2)
