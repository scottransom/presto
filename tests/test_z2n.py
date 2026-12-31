"""z2n() must return the Z^2_n statistic: chi^2 distributed with 2n DOF in noise."""

from __future__ import annotations

import numpy as np
import pytest

from presto import presto


@pytest.mark.parametrize("nharm", [1, 2, 10])
def test_z2n_of_photons(nharm: int) -> None:
    """z2n() of a histogram is 2/N times the summed |sum of exp(i k phase)|^2."""
    nbin, rng = 64, np.random.default_rng(16)
    phases = rng.random(20000)
    phases[:2000] = (0.3 + 0.05 * rng.normal(size=2000)) % 1
    bins = np.floor(phases * nbin)
    prof = np.bincount(bins.astype(int), minlength=nbin).astype(float)
    direct = 2 / phases.size * sum(
        abs(np.exp(2j * np.pi * k * bins / nbin).sum()) ** 2 for k in range(1, nharm + 1))
    assert presto.z2n(prof, prof.mean(), nharm) == pytest.approx(direct)
    assert presto.compute_Z2N(prof, nharm, prof.mean()) == pytest.approx(direct)


@pytest.mark.parametrize("nharm", [1, 4, 10])
def test_z2n_of_noise(nharm: int) -> None:
    """The mean is 2n and the variance 4n, as for chi^2 with 2n degrees of freedom."""
    rng = np.random.default_rng(17)
    z2 = [presto.z2n(rng.normal(0, 3.0, 64), 9.0, nharm) for _ in range(4000)]
    assert np.mean(z2) == pytest.approx(2 * nharm, rel=0.06)
    assert np.var(z2) == pytest.approx(4 * nharm, rel=0.2)
