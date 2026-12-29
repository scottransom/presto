"""accelsearch must search the whole range that is asked for (issue #235)."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

N, DT, FREQ = 2**19, 1e-3, 20.0
INF = f""" Data file name without suffix          =  a
 Telescope used                         =  GBT
 Instrument used                        =  Fake
 Object being observed                  =  FAKE
 J2000 Right Ascension (hh:mm:ss.ssss)  =  06:00:00.0000
 J2000 Declination     (dd:mm:ss.ssss)  =  23:26:00.0000
 Data observed by                       =  x
 Epoch of observation (MJD)             =  59000.000000000000
 Barycentered?           (1=yes, 0=no)  =  1
 Number of bins in the time series      =  {N}
 Width of each time series bin (sec)    =  {DT}
 Any breaks in the data? (1=yes, 0=no)  =  0
 Type of observation (EM band)          =  Radio
 Beam diameter (arcsec)                 =  100
 Dispersion measure (cm-3 pc)           =  0
 Central freq of low channel (MHz)      =  1400
 Total bandwidth (MHz)                  =  100
 Number of channels                     =  1
 Channel bandwidth (MHz)                =  100
 Data analyzed by                       =  x
 Any additional notes:
    none
"""


@pytest.fixture(scope="module")
def tone(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A time series with a strong 20 Hz tone in white noise."""
    path = tmp_path_factory.mktemp("range")
    noise = np.random.default_rng(1).normal(0, 1, N)
    data = noise + 0.05 * np.cos(2 * np.pi * FREQ * np.arange(N) * DT)
    data.astype("f4").tofile(path / "a.dat")
    (path / "a.inf").write_text(INF)
    return path


def search(path: Path, flo: float, fhi: float, zmax: int, extra: str = "") -> list[float]:
    """Return the frequencies (Hz) of all the candidates of a search."""
    cand = path / f"a_ACCEL_{zmax}"
    cand.unlink(missing_ok=True)
    cmd = f"accelsearch -ncpus 1 -numharm 1 -zmax {zmax} -flo {flo} -fhi {fhi} {extra} a.dat"
    res = subprocess.run(cmd.split(), cwd=path, capture_output=True, text=True)
    assert res.returncode == 0, res.stdout[-2000:] + res.stderr[-2000:]
    if not cand.exists():
        return []
    freqs = []
    for line in cand.read_text().splitlines()[3:]:
        if not line.strip():
            break
        freqs.append(float(line.split()[6].split("(")[0]))
    return freqs


@pytest.mark.parametrize("zmax", [0, 200])
@pytest.mark.parametrize("flo, fhi", [(19.5, 20.5), (1.0, 20.1), (1.0, 40.0)])
def test_tone_is_found(tone: Path, flo: float, fhi: float, zmax: int) -> None:
    """The tone is the best candidate wherever it is in the range."""
    freqs = search(tone, flo, fhi, zmax)
    assert freqs and abs(freqs[0] - FREQ) < 0.01
    assert max(freqs) < fhi + 0.01


@pytest.mark.parametrize("zmax", [0, 200])
def test_nothing_above_the_range(tone: Path, zmax: int) -> None:
    """The last block does not add candidates from above -fhi."""
    freqs = search(tone, 1.0, 19.9, zmax, "-sigma 1")
    assert all(f < 19.91 for f in freqs)
