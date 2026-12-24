"""accelsearch must find the same signal whatever the fraction of -rlo."""

from __future__ import annotations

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


def best_cand(path: Path) -> tuple[float, float, int]:
    """The sigma, summed power and number of harmonics of the best candidate."""
    cols = path.read_text().splitlines()[3].split()
    return float(cols[1]), float(cols[2]), int(cols[4])


# -wmax 0 selects the standard search, otherwise the f-fdot plane is kept in memory
@pytest.mark.parametrize("opts", ["-wmax 0", ""])
def test_fractional_rlo(tmp_path: Path, opts: str) -> None:
    """A pulsar well inside the searched range has the same sigma and power."""
    N, nharm, bin0 = 2**19, 8, 6000
    rng = np.random.default_rng(14)
    amps = (rng.normal(size=N // 2) + 1j * rng.normal(size=N // 2)) / np.sqrt(2)
    amps[0] = 1 + 1j
    amps[bin0 * np.arange(1, nharm + 1)] += np.sqrt(20)
    amps.astype(np.complex64).tofile(tmp_path / "r_red.fft")
    (tmp_path / "r_red.inf").write_text(INF.format(base="r_red", N=N, dt=1e-3))
    found = {}
    for rlo in ("1000", "1000.3", "1000.5", "1000.7", "1000.9"):
        for old in tmp_path.glob("r_red_ACCEL*"):
            old.unlink()
        run(f"accelsearch -ncpus 1 -nonorm -zmax 0 {opts} -numharm {nharm} -rlo {rlo} "
            "-rhi 100000 r_red.fft", tmp_path)
        found[rlo] = best_cand(tmp_path / "r_red_ACCEL_0")
    assert found["1000"][2] == nharm
    for rlo, cand in found.items():
        assert cand == pytest.approx(found["1000"], abs=0.02), f"-rlo {rlo}: {cand}"
