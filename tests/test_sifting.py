"""Tests for presto.sifting."""

import subprocess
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


INF = """ Data file name without suffix          =  {base}
 Telescope used                         =  GBT
 Instrument used                        =  Fake
 Object being observed                  =  Fake
 J2000 Right Ascension (hh:mm:ss.ssss)  =  12:00:00.0000
 J2000 Declination     (dd:mm:ss.ssss)  =  20:00:00.0000
 Data observed by                       =  Fake
 Epoch of observation (MJD)             =  {mjd:.9f}
 Barycentered?           (1=yes, 0=no)  =  {bary}
 Number of bins in the time series      =  {N}
 Width of each time series bin (sec)    =  {dt}
 Any breaks in the data? (1=yes, 0=no)  =  0
 Type of observation (EM band)          =  Radio
 Beam diameter (arcsec)                 =  500
 Dispersion measure (cm-3 pc)           =  10
 Central freq of low channel (Mhz)      =  1400
 Total bandwidth (Mhz)                  =  100
 Number of channels                     =  100
 Channel bandwidth (Mhz)                =  1
 Data analyzed by                       =  Fake
 Any additional notes:
"""


def test_known_birds_are_used(tmp_path, monkeypatch) -> None:
    """read_candidates() rejects the birdies in known_birds_f and known_birds_p."""
    from presto import sifting

    N, dt = 2**17, 1e-3
    x = np.random.default_rng(1).standard_normal(N)
    for freq in (60.0, 50.0, 7.3):  # two birdies and a "pulsar"
        x += 0.15 * np.sin(2 * np.pi * freq * dt * np.arange(N))
    x.astype(np.float32).tofile(tmp_path / "obs_DM10.00.dat")
    (tmp_path / "obs_DM10.00.inf").write_text(
        INF.format(base="obs_DM10.00", mjd=58000.0, bary=1, N=N, dt=dt))
    subprocess.run("accelsearch -ncpus 1 -zmax 0 -numharm 1 obs_DM10.00.dat".split(),
                   cwd=tmp_path, check=True, capture_output=True)

    def freqs() -> list[float]:
        cands = sifting.read_candidates([str(tmp_path / "obs_DM10.00_ACCEL_0")])
        return sorted(round(cand.f, 1) for cand in cands.cands)

    assert freqs() == [7.3, 50.0, 60.0]
    monkeypatch.setattr(sifting, "known_birds_f", [(60.0, 0.1)])  # Hz
    monkeypatch.setattr(sifting, "known_birds_p", [(20.0, 0.05)])  # ms
    assert freqs() == [7.3]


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
