"""Tests for the statistics, profile and phase helpers in presto.psr_utils."""

from __future__ import annotations

import subprocess
import sys

import numpy as np
import pytest
from scipy.special import log_ndtr, ndtri_exp

from presto import psr_utils


@pytest.mark.parametrize("sigma", [1.0, 3.0, 6.0, 8.0, 10.0])
def test_power_at_sigma(sigma: float) -> None:
    """The one-sided probability, exp(-power) = Q(sigma)."""
    assert psr_utils.power_at_sigma(sigma) == pytest.approx(-log_ndtr(-sigma), rel=1e-9)


@pytest.mark.parametrize("power", [5.0, 35.99, 36.01, 50.0, 300.0, 1000.0])
def test_sigma_power(power: float) -> None:
    """sigma_power() has no jump at 36 and agrees with sigma_sum_powers()."""
    exact = -ndtri_exp(-power)
    assert psr_utils.sigma_power(power) == pytest.approx(exact, abs=2e-3)
    assert psr_utils.sigma_sum_powers(power, 1) == pytest.approx(exact, abs=2e-3)


@pytest.mark.parametrize("power", [10.0, 20.0, 40.0, 45.0, 1000.0])
def test_cand_sigma(power: float) -> None:
    """Strong candidates have a finite sigma."""
    exact = -ndtri_exp(np.log(1000) - power)
    assert psr_utils.cand_sigma(1000, power) == pytest.approx(exact, rel=1e-9)


@pytest.mark.parametrize("phase", [0.0, 0.3, 0.5, 0.99, 0.999])
@pytest.mark.parametrize("fwhm", [0.015, 0.05])
def test_expcos_profile_wraps(fwhm: float, phase: float) -> None:
    """The profile has unit flux and the same shape at every phase."""
    N = 1000
    prof = psr_utils.expcos_profile(N, phase, fwhm)
    assert prof.mean() == pytest.approx(1, abs=2e-3)
    centered = psr_utils.expcos_profile(N, 0.5, fwhm)
    np.testing.assert_allclose(np.roll(prof, round((0.5 - phase) * N)), centered,
                               atol=1e-9 * centered.max())


def test_expcos_profile_widths() -> None:
    """Every width gives a profile (0.021 never returned)."""
    code = """
import numpy as np
from presto import psr_utils
for fwhm in np.arange(20, 500) / 1000:
    prof = psr_utils.expcos_profile(2000, 0.3, fwhm)
    assert abs(np.mean(prof > 0.5 * prof.max()) - fwhm) < 0.002, fwhm
"""
    res = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60)
    assert res.returncode == 0, res.stderr


@pytest.mark.parametrize("mjd", [55000.001, 54999.999])
def test_calc_t0_is_previous(mjd: float) -> None:
    """Phase zero is at most one period earlier, also before the reference MJD."""
    freq = 1.3
    assert 0 <= psr_utils.calc_phs(mjd, 55000.0, freq) < 1
    t0 = psr_utils.calc_t0(mjd, 55000.0, freq)
    assert 0 <= (mjd - t0) * 86400 < 1 / freq
    turns = (t0 - 55000.0) * 86400 * freq
    assert turns == pytest.approx(round(turns), abs=1e-5)
