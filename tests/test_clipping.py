"""Clipping of raw data whose first blocks are dead (constant) or at another level."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc

BLOCK, NBLOCK, NCHAN = 2400, 60, 32
WARNING = "does not look like random noise"


def write_fil(path: Path, data: np.ndarray) -> None:
    """Write data[time, channel] (0-255) as an 8-bit SIGPROC filterbank file."""
    hdr = {"telescope_id": 6, "machine_id": 0, "data_type": 1, "src_raj": 0.0,
           "src_dej": 0.0, "tstart": 59000.0, "tsamp": 1e-3, "nbits": 8, "nifs": 1,
           "fch1": 1500.0, "foff": -1.0, "nchans": data.shape[1]}
    with open(path, "wb") as f:
        f.write(sigproc.addto_hdr("HEADER_START", None))
        for key, val in hdr.items():
            f.write(sigproc.addto_hdr(key, val))
        f.write(sigproc.addto_hdr("HEADER_END", None))
        np.clip(np.rint(data), 0, 255).astype(np.uint8).tofile(f)


def zero_dm(d: Path, data: np.ndarray, opts: str = "") -> tuple[np.ndarray, str]:
    """Return the DM = 0 time series from prepdata, and its stderr."""
    write_fil(d / "x.fil", data)
    res = subprocess.run(f"prepdata -ncpus 1 -nobary -dm 0 {opts} -o x x.fil".split(), cwd=d,
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    return np.fromfile(d / "x.dat", np.float32), res.stderr


@pytest.fixture
def noise() -> np.ndarray:
    """Noise with a different level in each channel."""
    rng = np.random.default_rng(1)
    return rng.normal(100 + np.arange(NCHAN), 5, (BLOCK * NBLOCK, NCHAN))


def dead_start(noise: np.ndarray, kind: str) -> tuple[np.ndarray, int]:
    """Return the data with a dead start, and the first sample that must be untouched."""
    x = noise.copy()
    if kind == "zeros":
        x[: 5 * BLOCK] = 0
        return x, 5 * BLOCK
    if kind == "partial block":
        x[: 3 * BLOCK // 2] = 0
        return x, 3 * BLOCK // 2
    if kind == "steps":  # zeros, then another constant, not at the block boundaries
        x[: 5 * BLOCK] = 0
        x[7 * BLOCK // 3 : 5 * BLOCK] = 40
        return x, 5 * BLOCK
    x[: 5 * BLOCK] = np.random.default_rng(2).integers(0, 2, (5 * BLOCK, NCHAN))
    return x, 7 * BLOCK  # a little noise: two blocks are lost until the averages restart


@pytest.mark.parametrize("kind", ["zeros", "partial block", "steps", "low noise"])
def test_dead_start(tmp_path: Path, noise: np.ndarray, kind: str) -> None:
    """The good data after a dead start are not clipped, and there is a warning."""
    x, first = dead_start(noise, kind)
    out, err = zero_dm(tmp_path, x)
    wanted = np.clip(np.rint(x), 0, 255).sum(axis=1)
    np.testing.assert_allclose(out[first:], wanted[first : len(out)], rtol=1e-5)
    assert np.all((out >= 0) & (out < 1.1 * wanted.max()))  # no garbage
    assert err.count(WARNING) == 1


def test_normal_data(tmp_path: Path, noise: np.ndarray) -> None:
    """Without a dead start there is no warning, and pulses and dropouts are still clipped."""
    x = noise.copy()
    x[20 * BLOCK + 100 : 20 * BLOCK + 110] += 50  # broadband RFI
    x[30 * BLOCK : 35 * BLOCK] = 0
    out, err = zero_dm(tmp_path, x)
    level = noise.sum(axis=1).mean()
    assert abs(out[20 * BLOCK + 100 : 20 * BLOCK + 110] / level - 1).max() < 0.01
    assert abs(out[30 * BLOCK : 35 * BLOCK] / level - 1).max() < 0.01
    np.testing.assert_allclose(out[35 * BLOCK :], np.rint(x[35 * BLOCK : len(out)]).sum(axis=1),
                               rtol=1e-5)
    assert "arning" not in err


def test_level_change(tmp_path: Path, noise: np.ndarray) -> None:
    """After a lasting change of the level, the averages restart after 3 blocks."""
    x = noise.copy()
    x[30 * BLOCK :] += 60
    out, err = zero_dm(tmp_path, x)
    np.testing.assert_allclose(out[32 * BLOCK :], np.rint(x[32 * BLOCK : len(out)]).sum(axis=1),
                               rtol=1e-5)
    assert "level of the raw data changed" in err and WARNING not in err
