"""accelsearch -gpu must find exactly the candidates of a search on the CPU.

The comparisons need a GPU (a software one, like Mesa's lavapipe, will do) and are
skipped without one.  GPU searches are never in-memory, and "-wmax 0" makes a search
on the CPU standard as well, without changing anything else that matters here.
"""

from __future__ import annotations

import shutil
import signal
import subprocess
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import pytest
from test_accelsearch_range import DT, INF, N

NOGPU = 31  # the CPU takes over


def run(path: Path, args: str) -> str:
    """Run accelsearch in path and return what it prints."""
    res = subprocess.run(["accelsearch", *args.split()], cwd=path, capture_output=True, text=True)
    assert res.returncode == 0, res.stdout[-2000:] + res.stderr[-2000:]
    return res.stdout


@pytest.fixture(scope="module", autouse=True)
def wisdom(tmp_path_factory: pytest.TempPathFactory) -> Iterator[None]:
    """Without wisdom, FFTW picks FFTs by timing them, and last digits vary between runs."""
    with pytest.MonkeyPatch.context() as patch:
        if subprocess.run(["makewisdom", "-check"], capture_output=True).returncode:
            path = tmp_path_factory.mktemp("presto")
            (path / "lib").mkdir()
            name = str(path / "lib" / "fftw_wisdom.txt")
            subprocess.run(["makewisdom", name], check=True, capture_output=True)
            patch.setenv("PRESTO", str(path))
        yield


@pytest.fixture(scope="module")
def data(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """White noise with a steady, an accelerated and a jerked pulsar, as .dat and .fft."""
    path = tmp_path_factory.mktemp("gpu")
    tt = np.arange(N) * DT / (N * DT)
    series = np.random.default_rng(2).normal(0, 1, N)
    for r0, zz, ww in [(3000.1, 0.0, 0.0), (7000.3, 42.0, 0.0), (21000.6, -20.0, 90.0)]:
        phase = r0 * tt + zz * tt**2 / 2 + ww * tt**3 / 6
        series += 0.08 * np.exp(-((phase % 1 - 0.5) ** 2) / (2 * 0.05**2))
    series.astype("f4").tofile(path / "a.dat")
    (path / "a.inf").write_text(INF)
    amps = np.fft.rfft(series) / np.sqrt(N)
    amps[0] = 1 + 1j * amps[-1].real  # -photon divides the powers by the 1
    amps[:-1].astype("c8").tofile(path / "b.fft")
    (path / "b.inf").write_text(INF.replace("=  a\n", "=  b\n", 1))
    return path


def candidates(
    path: Path, gpu: int | None, args: str, infile: str
) -> tuple[str, dict[str, bytes]]:
    """Search, with -gpu if gpu is not None.  Return the output and the candidate files."""
    here = path / f"gpu{gpu}"
    shutil.rmtree(here, ignore_errors=True)
    here.mkdir()
    for name in (infile, infile.split(".")[0] + ".inf"):
        (here / name).symlink_to(path / name)
    out = run(here, f"{args} {infile}" if gpu is None else f"-gpu {gpu} {args} {infile}")
    return out, {f.name: f.read_bytes() for f in here.glob("*_ACCEL_*")}


def need_gpu(path: Path) -> None:
    """Skip the test if there is no GPU, for one of the known reasons."""
    info = run(path, "-perfinfo")
    for reason in ("built without GPU support", "none found", "wgpu-native is too old"):
        if reason in info:
            pytest.skip(f"no GPU: {reason}")
    assert "-gpu 0:" in info


@pytest.mark.parametrize("infile", ["a.dat", "b.fft"])
@pytest.mark.parametrize(
    "args",
    [
        "-zmax 0 -wmax 0 -numharm 16",
        "-zmax 100 -wmax 0 -numharm 8",
        "-zmax 100 -wmax 0 -numharm 8 -ncpus 3 -sigma 1.5",
        "-zmax 60 -wmax 0 -numharm 1 -nonorm",
        "-zmax 200 -wmax 0 -numharm 32 -nonorm -flo 2 -fhi 30",
        "-zmax 50 -wmax 150 -numharm 4 -fhi 60",
        "-zmax 50 -wmax 150 -numharm 8 -fhi 60 -nonorm",
        "-zmax 100 -wmax 0 -numharm 2 -median",
        "-zmax 60 -wmax 0 -numharm 4 -locpow -fhi 300",
        "-zmax 60 -wmax 0 -numharm 4 -photon -sigma 1",
    ],
)
def test_same_files_as_on_the_cpu(data: Path, args: str, infile: str) -> None:
    """Every candidate file is the same, byte for byte."""
    need_gpu(data)
    out, gpu = candidates(data, 0, args, infile)
    assert "Searching on GPU 0" in out and "WARNING" not in out, out[-2000:]
    out, cpu = candidates(data, None, args, infile)
    assert "using in-memory" not in out
    assert cpu and len(next(iter(cpu.values()))) > 0
    assert gpu == cpu


def test_note_about_in_memory_searches(data: Path) -> None:
    """Only searches that would be in-memory without -gpu get the note."""
    note = "without -gpu this search would be in-memory"
    assert note in candidates(data, NOGPU, "-zmax 20 -numharm 2", "a.dat")[0]
    assert note not in candidates(data, NOGPU, "-zmax 20 -wmax 20 -numharm 2", "a.dat")[0]


def test_cpu_takes_over(data: Path) -> None:
    """Without the GPU that is asked for, the search runs on the CPU and says so."""
    args = "-zmax 50 -wmax 50 -numharm 4"
    out, files = candidates(data, NOGPU, args, "a.dat")
    assert "searching on the CPU" in out
    assert files == candidates(data, None, args, "a.dat")[1]


def test_cpu_starts_again_after_an_abort(data: Path) -> None:
    """wgpu-native aborts the program if the GPU is lost.  The CPU then does the whole search."""
    need_gpu(data)
    args = "-zmax 100 -wmax 300 -numharm 8 -fhi 200"
    cpu = candidates(data, None, args, "a.dat")[1]
    here = data / "gpuNone"
    for name in cpu:
        (here / name).unlink()
    cmd = ["accelsearch", "-gpu", "0", *args.split(), "a.dat"]
    with subprocess.Popen(cmd, cwd=here, stdout=subprocess.PIPE, text=True) as proc:
        assert proc.stdout
        for line in proc.stdout:
            if "Searching on GPU 0" in line:
                break
        proc.send_signal(signal.SIGABRT)
        out = proc.stdout.read()
    assert proc.returncode == 0 and "the search on the GPU was aborted" in out, out[-2000:]
    assert cpu == {f.name: f.read_bytes() for f in here.glob("*_ACCEL_*")}
