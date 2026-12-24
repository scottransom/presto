"""Tests for presto.spectra."""

from __future__ import annotations

import numpy as np
import pytest

from presto.spectra import Spectra


@pytest.mark.parametrize("bins, first, last", [(0, 0, 10), (3, 0, 7), (-3, 3, 10), (-9, 9, 10)])
def test_trim(bins: int, first: int, last: int) -> None:
    """Positive bins are trimmed off the end, negative ones off the beginning."""
    data = np.arange(20.0).reshape(2, 10)
    spec = Spectra(np.array([1500.0, 1400.0]), 0.5, data.copy(), starttime=100.0)
    spec.trim(bins)
    np.testing.assert_array_equal(spec.data, data[:, first:last])
    assert spec.numspectra == last - first
    assert spec.starttime == 100.0 + 0.5 * first


@pytest.mark.parametrize("bins", [10, -10])
def test_trim_everything(bins: int) -> None:
    """Trimming all spectra is refused at both ends."""
    with pytest.raises(AssertionError):
        Spectra(np.array([1500.0]), 0.5, np.zeros((1, 10))).trim(bins)
