"""Tests for presto.sifting."""

import warnings

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def test_loglin_scale(tmp_path) -> None:
    """The 'loglin' axis scale registers and draws without warnings, and inverts exactly.

    It is log10(x) + 1 below the break at 1 and linear above it. It raised TypeError on
    matplotlib 3.10 and 3.11 before being fixed, and warned on import with 3.11.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        from presto import sifting  # noqa: F401  (registers the scale)

        fig, ax = plt.subplots()
        ax.plot([0.01, 0.1, 1.0, 10.0, 100.0], [1, 2, 3, 4, 5])
        ax.set_xscale("loglin")
        fig.savefig(tmp_path / "loglin.png")
    t = ax.xaxis.get_transform()
    x = np.array([0.01, 0.1, 0.5, 1.0, 2.0, 10.0])
    fwd = t.transform(x[:, None])[:, 0]
    np.testing.assert_allclose(fwd, [-1.0, 0.0, np.log10(0.5) + 1.0, 1.0, 2.0, 10.0])
    np.testing.assert_allclose(t.inverted().transform(fwd[:, None])[:, 0], x)
    plt.close(fig)


def test_known_bird_period_note() -> None:
    """The note of a candidate at a known birdie period gives its period in ms."""
    from presto import sifting

    T = 1000.0
    cand = sifting.Candidate(1, 10.0, 1, 60.0, 120.0, 50.0 * T, 0.0, "10.00",
                             "obs_DM10.00_ACCEL_0", T)  # 50 Hz, 20 ms
    cands = sifting.Candlist([cand], trackbad=True)
    cands.reject_knownbirds([], [(20.0, 0.05)])
    (bad,) = cands.badlists["knownbirds"]
    assert bad.note.startswith("Period (20.00 ms) is within 0.05 ms")
