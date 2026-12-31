"""The errors of r, z and w that accelsearch quotes, against the real errors."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

INF = """ Data file name without suffix          =  {base}
 Telescope used                         =  None (Artificial Data Set)
 Number of bins in the time series      =  {N}
 Width of each time series bin (sec)    =  {dt}
 Any breaks in the data? (1 yes, 0 no)  =  0
 Data analyzed by                       =  test
 Any additional notes:
    synthetic
"""


def run(cmd: str, cwd: Path) -> str:
    """Run a PRESTO tool, failing the test with its output if it exits non-zero."""
    res = subprocess.run(cmd.split(), cwd=cwd, capture_output=True, text=True)
    assert res.returncode == 0, (
        f"{cmd} exited {res.returncode}\n{res.stdout[-3000:]}\n{res.stderr[-3000:]}")
    return res.stdout


def value_and_error(s: str) -> tuple[float, float]:
    """Convert e.g. "20000.326(26)", "0.14(2)x10^2" or "0.0(2.6)x10" to two floats."""
    v, e, x, p = re.match(r"(-?[\d.]+)\(([\d.]+)\)(x10(?:\^(-?\d+))?)?$", s).groups()
    scale = 10.0 ** int(p or 1) if x else 1.0
    decimals = len(v.split(".")[1]) if "." in v else 0
    return float(v) * scale, float(e) * scale * (1.0 if "." in e else 10.0**-decimals)


@pytest.mark.parametrize("jerk", [False, True])
def test_quoted_errors(tmp_path: Path, jerk: bool) -> None:
    """Tones in noise are found within about the quoted errors of the true r, z and w."""
    N, ntone, power = 2**18, 60, 100
    rng = np.random.default_rng(11)
    u = np.arange(N) / N
    x, true = rng.normal(size=N), []
    for k in range(ntone):  # r and z are averages over the observation, as in accelsearch
        r, z = 10000 + 1500 * k + rng.random(), rng.uniform(-15, 15)
        w = rng.uniform(-40, 40) if jerk else 0.0
        true.append((r, z, w))
        cycles = r * u + z * (u**2 - u) / 2 + w * (2 * u**3 - 3 * u**2 + u) / 12
        x += np.sqrt(4 * power / N) * np.cos(2 * np.pi * (cycles % 1 + rng.random()))
    amps = (np.fft.rfft(x) / np.sqrt(N))[:-1].astype(np.complex64)
    amps[0] = 1 + 1j
    amps.tofile(tmp_path / "e_red.fft")
    (tmp_path / "e_red.inf").write_text(INF.format(base="e_red", N=N, dt=1e-3))
    run("accelsearch -ncpus 1 -nonorm -numharm 1 -zmax 20 -sigma 3 -rlo 9500 -rhi 101000 "
        + ("-wmax 60 " if jerk else "") + "e_red.fft", tmp_path)
    lines = (tmp_path / ("e_red_ACCEL_20" + "_JERK_60" * jerk)).read_text().splitlines()
    start = [i for i, line in enumerate(lines) if "Harm" in line and "Cand" in line][-1]
    true, ratios = np.array(true), {}
    for line in lines[start + 2:]:
        cols = line.split()
        if len(cols) < 10 or not cols[0].isdigit():
            continue
        found = [value_and_error(cols[c]) for c in ((5, 7, 9) if jerk else (5, 7))]
        tone = int(np.argmin(abs(true[:, 0] - found[0][0])))
        if tone not in ratios and abs(true[tone, 0] - found[0][0]) < 1.5:
            ratios[tone] = [(v - t) / e for (v, e), t in zip(found, true[tone])]
    assert len(ratios) > 0.9 * ntone
    rms = np.sqrt(np.mean(np.square(list(ratios.values())), axis=0))
    # Measured: 0.9 and 1.0 without -wmax; 1.2, 1.3 and 1.4 with it (r and w: 2.3 and 2.6
    # if their correlation is ignored)
    assert np.all((rms > 0.7) & (rms < 1.7)), rms
