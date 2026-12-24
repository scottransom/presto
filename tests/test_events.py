"""The weighted H-test in presto.events."""

from __future__ import annotations

import numpy as np
import pytest

from presto.events import Htest_exact


def weighted_h(phases: np.ndarray, weights: np.ndarray, maxharm: int = 20) -> float:
    """H statistic written directly from the definitions in Kerr (2011)."""
    args = 2 * np.pi * np.arange(1, maxharm + 1)[:, None] * phases
    z2 = 2 / (weights**2).sum() * (
        (weights * np.cos(args)).sum(axis=1) ** 2 + (weights * np.sin(args)).sum(axis=1) ** 2)
    return (np.cumsum(z2) - 4 * np.arange(1, maxharm + 1) + 4).max()


@pytest.mark.parametrize("kind", ["none", "random", "constant"])
def test_matches_definition(kind: str) -> None:
    """Htest_exact() agrees with the definition, with and without weights."""
    rng = np.random.default_rng(1)
    phases = np.r_[rng.normal(0.5, 0.05, 50) % 1, rng.uniform(size=950)]
    weights = {"none": None, "random": rng.uniform(size=1000), "constant": np.full(1000, 0.5)}[kind]
    ref = weighted_h(phases, np.ones(1000) if weights is None else weights)
    assert Htest_exact(phases, weights=weights)[0] == pytest.approx(ref)


def test_common_factor_has_no_effect() -> None:
    """Scaling all the weights does not change H."""
    rng = np.random.default_rng(2)
    phases, weights = rng.uniform(size=1000), rng.uniform(size=1000)
    assert Htest_exact(phases, weights=0.1 * weights)[0] == pytest.approx(
        Htest_exact(phases, weights=weights)[0])


def test_weights_belong_to_photons() -> None:
    """A pulsation in the high-weight photons is lost if the weights are shuffled."""
    rng = np.random.default_rng(3)
    phases = np.r_[rng.normal(0.5, 0.05, 300) % 1, rng.uniform(size=3000)]
    weights = np.r_[np.full(300, 0.9), np.full(3000, 0.1)]
    good = Htest_exact(phases, weights=weights)[0]
    assert Htest_exact(phases, weights=rng.permutation(weights))[0] < 0.1 * good
