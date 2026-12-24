"""The birdies listed by rfifind must be at frequencies that carry power."""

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


DT, N, NCHAN = 1e-3, 120000, 16


def birdies(d: Path, data: np.ndarray, minsig: float) -> list[float]:
    """Run rfifind and return the frequencies (Hz) of the birdies above minsig sigma."""
    write_fil(d / "r.fil", data, DT)
    out = run("rfifind -ncpus 1 -time 30 -noclip -o r r.fil", d)
    table = out.split("Ten most significant birdies:")[1].split("Ten most numerous")[0]
    rows = [line.split() for line in table.splitlines() if line[:1].isdigit()]
    return [float(row[3].split("(")[0]) for row in rows if float(row[1]) > minsig]


@pytest.mark.parametrize("freq", [50.1, 50.113])  # in the middle of a Fourier bin, and not
def test_pure_tone(tmp_path: Path, freq: float) -> None:
    """A pure tone is one birdie, not also one at 2, 3 and 4 times its frequency."""
    data = np.random.default_rng(2).normal(100, 8, (N, NCHAN))
    data[:, 5] += 1.6 * np.sin(2 * np.pi * freq * np.arange(N) * DT)
    # The sidelobes of a tone between two bins can still give a few entries near 4 sigma
    found = birdies(tmp_path, data, minsig=5)
    assert found
    np.testing.assert_allclose(found, freq, atol=0.1)


def test_weak_harmonics(tmp_path: Path) -> None:
    """Harmonics that are only significant together are still found."""
    data = np.random.default_rng(2).normal(100, 8, (N, NCHAN))
    phase = 2 * np.pi * 50.1 * np.arange(N) * DT
    data[:, 5] += 0.33 * sum(np.sin(hh * phase + hh) for hh in (1, 2, 3, 4))
    assert birdies(tmp_path, data, minsig=5)
