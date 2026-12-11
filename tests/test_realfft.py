"""The `realfft` program, in-core (-mem) and out-of-core (-disk), against numpy.

Both paths must give the standard (negative exponent) transform in the PRESTO
packing (DC in bin 0's real part, Nyquist in its imaginary part), including
the sign of bin N/4, which the out-of-core routines got wrong until 2026.  The
data have a large mean on purpose: the FFTs remove it first (and restore the
DC bin exactly), so it must not leak spurious power into the other bins.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

MEAN = 123456.0
SIGMA = 1.0

pytestmark = pytest.mark.skipif(
    shutil.which("realfft") is None, reason="realfft is not installed"
)


def run_realfft(*args: str) -> None:
    """Run `realfft` with the given arguments, failing on a non-zero exit."""
    subprocess.run(["realfft", *args], check=True, capture_output=True)


def forward(x: np.ndarray, datfile: Path, mode: str) -> np.ndarray:
    """Return the forward FFT of `x` from `realfft` in `mode` (-mem or -disk)."""
    x.tofile(datfile)
    run_realfft(mode, "-del", str(datfile))
    return np.fromfile(datfile.with_suffix(".fft"), dtype=np.complex64)


def inverse(ft: np.ndarray, fftfile: Path, mode: str) -> np.ndarray:
    """Return the inverse FFT of `ft` from `realfft` in `mode` (-mem or -disk)."""
    ft.tofile(fftfile)
    run_realfft(mode, "-del", str(fftfile))
    return np.fromfile(fftfile.with_suffix(".dat"), dtype=np.float32)


# 2^4 3^2 5^3 7 (a choose_good_N-style length, has a factor of 7) and 2^20
@pytest.mark.parametrize("N", [1008000, 1048576])
@pytest.mark.parametrize("mode", ["-mem", "-disk"])
def test_realfft_matches_numpy(tmp_path: Path, N: int, mode: str) -> None:
    """Forward and inverse transforms agree with a double-precision numpy FFT."""
    x = (MEAN + SIGMA * np.random.default_rng(N).standard_normal(N)).astype(np.float32)
    ref = np.fft.rfft(x.astype(np.float64))
    ft = forward(x, tmp_path / "a.dat", mode)
    assert ft.size == N // 2
    # Error power in units of the mean noise power.  Without removing the
    # mean first, the worst bins here are of order 1-10; now ~1e-12.
    errpow = np.abs(ft[1:] - ref[1 : N // 2]) ** 2 / (N * SIGMA**2)
    assert errpow.max() < 1e-6
    assert ft[0].real == pytest.approx(ref[0].real, rel=1e-7)  # DC
    assert ft[0].imag == pytest.approx(ref[N // 2].real, abs=0.01)  # Nyquist
    # Bin N/4, explicitly: its imaginary part's sign is the old bug
    assert abs(ft[N // 4] - ref[N // 4]) < 1e-3 * abs(ref[N // 4])
    # Inverse of the exact (numpy) spectrum, in the PRESTO packing
    packed = ref[: N // 2].astype(np.complex64)
    packed[0] = complex(ref[0].real, ref[N // 2].real)
    y = inverse(packed, tmp_path / "b.fft", mode)
    assert np.abs(y - x).max() < 0.02  # 0.0078 is 1 ulp at MEAN
