"""Every birdie in a .birds file must be read, however the file ends."""

from __future__ import annotations

import ctypes
import subprocess
from pathlib import Path

import numpy as np
import pytest

import _presto  # the SWIG module, linked to libpresto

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


ENDINGS = {
    "newline": "\n",
    "no newline": "",
    "comment": "\n# end of list\n",
    "comment, no newline": "\n# end of list",
    "blank line": "\n\n",
    "spaces": "\n  ",
}


@pytest.mark.parametrize("ending", ENDINGS)
def test_zapbirds(tmp_path: Path, ending: str) -> None:
    """zapbirds -zap removes all the birdies in the list."""
    N, dt, freqs = 2**17, 1e-3, (20, 50, 60)
    rng = np.random.default_rng(19)
    amps = ((rng.normal(size=N // 2) + 1j * rng.normal(size=N // 2)) / np.sqrt(2))
    bins = [int(f * N * dt) for f in freqs]
    amps[bins] = 1000.0
    amps.astype(np.complex64).tofile(tmp_path / "b.fft")
    (tmp_path / "b.inf").write_text(INF.format(base="b", N=N, dt=dt))
    (tmp_path / "b.birds").write_text("# freq width\n20 0.1\n50 0.1\n60 0.1" + ENDINGS[ending])
    out = run("zapbirds -zap -zapfile b.birds b.fft", tmp_path)
    pows = np.abs(np.fromfile(tmp_path / "b.fft", np.complex64)[bins]) ** 2
    left = [f for f, p in zip(freqs, pows) if p > 100]
    assert not left, f"birdies left at {left} Hz"
    assert "Read 3 birdies" in out


@pytest.mark.parametrize("ending", ENDINGS)
def test_get_std_birds(tmp_path: Path, ending: str) -> None:
    """The list of frequencies and harmonics (zapbirds -in) is read the same way."""
    birds = tmp_path / "std.birds"
    birds.write_text("# freq numharm\n60 5\n50 3" + ENDINGS[ending])
    lib = ctypes.CDLL(_presto.__file__)
    lib.get_std_birds.argtypes = [
        ctypes.c_char_p, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.POINTER(ctypes.c_double)),
        ctypes.POINTER(ctypes.POINTER(ctypes.c_int))]
    basebins, numharms = ctypes.POINTER(ctypes.c_double)(), ctypes.POINTER(ctypes.c_int)()
    num = lib.get_std_birds(str(birds).encode(), 100.0, 0.0, basebins, numharms)
    assert [(basebins[i], numharms[i]) for i in range(num)] == [(5000.0, 3), (6000.0, 5)]
