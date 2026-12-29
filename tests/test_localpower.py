"""The local power level near the ends of an FFT."""

from __future__ import annotations

import numpy as np
import pytest

from presto import presto

N = 2**12


@pytest.mark.parametrize("r", [3, 6, 10, 14, 1000, N - 14, N - 10, N - 3])
def test_local_power_of_noise(r: int) -> None:
    """In white noise with mean power 1, the local power is 1 at every frequency."""
    flat, accel = [], []
    for seed in range(300):
        rng = np.random.default_rng(seed)
        amps = ((rng.normal(size=N) + 1j * rng.normal(size=N)) / np.sqrt(2)).astype(np.complex64)
        flat.append(presto.get_localpower(amps, float(r)))
        accel.append(presto.get_localpower3d(amps, float(r), 0.0, 0.0))
    # At least 10 bins are averaged, so the standard error is at most 0.02
    assert np.mean(flat) == pytest.approx(1.0, abs=0.08)
    assert np.mean(accel) == pytest.approx(1.0, abs=0.08)
