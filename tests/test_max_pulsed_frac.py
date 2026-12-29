"""psr_utils.fft_max_pulsed_frac() against simulated photons."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import norm

from presto import psr_utils


@pytest.mark.parametrize("numphot", [500, 5000, 50000])
def test_signal_at_the_limit(numphot: int) -> None:
    """A sinusoid with the returned pulsed fraction has the power needed to detect it."""
    N, sigma = 2**15, 3.0
    power_required = -np.log(norm.sf(sigma) / N)  # 17.0, where noise has a mean of 1
    frac = psr_utils.fft_max_pulsed_frac(N, numphot, sigma)
    rng = np.random.default_rng(1)
    powers = []
    for _ in range(200):
        phs = rng.uniform(size=4 * numphot)  # draw from a rate of 1 + frac * cos(phase)
        phs = phs[2 * rng.uniform(size=phs.size) < 1 + frac * np.cos(2 * np.pi * phs)]
        phs = phs[:numphot]
        powers.append(np.abs(np.exp(2j * np.pi * phs).sum()) ** 2 / phs.size)
    # Signal plus noise.  The scatter of the mean is 0.4.
    assert np.mean(powers) == pytest.approx(power_required + 1, abs=2)
