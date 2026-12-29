"""SIGPROC files with more than one IF: sum two IFs, or use the one chosen with -if."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc


def run(cmd: str, cwd: Path) -> str:
    """Run a PRESTO tool, failing the test with its output if it exits non-zero."""
    res = subprocess.run(cmd.split(), cwd=cwd, capture_output=True, text=True)
    assert res.returncode == 0, (
        f"{cmd} exited {res.returncode}\n{res.stdout[-3000:]}\n{res.stderr[-3000:]}")
    return res.stdout


def write_fil(path: Path, data: np.ndarray, dt: float, tstart: float = 59000.0,
              fch1: float = 1500.0, foff: float = -1.0, nifs: int = 1) -> None:
    """Write data[time, (IF,) channel] (0-255) as an 8-bit SIGPROC filterbank file."""
    hdr = {"telescope_id": 6, "machine_id": 0, "data_type": 1, "src_raj": 0.0, "src_dej": 0.0,
           "tstart": tstart, "tsamp": dt, "nbits": 8, "nifs": nifs, "fch1": fch1, "foff": foff,
           "nchans": data.shape[-1]}
    with open(path, "wb") as f:
        f.write(sigproc.addto_hdr("HEADER_START", None))
        for key, val in hdr.items():
            f.write(sigproc.addto_hdr(key, val))
        f.write(sigproc.addto_hdr("HEADER_END", None))
        np.clip(np.rint(data), 0, 255).astype(np.uint8).tofile(f)


DT, N, NCHAN, LEVELS = 1e-3, 24000, 16, (100, 50, 20, 10)


def write_ifs(path: Path, nifs: int) -> None:
    """Every IF has its own level and a pulse in every second."""
    data = np.zeros((N, nifs, NCHAN)) + np.array(LEVELS[:nifs])[:, None]
    data[500::1000] += 60
    write_fil(path, data, DT, nifs=nifs)


@pytest.mark.parametrize("nifs, opt, used", [
    (1, "", [0]), (2, "", [0, 1]), (2, "-if 0", [0]), (2, "-if 1", [1]), (4, "-if 1", [1])])
@pytest.mark.parametrize("offset", [0, 5000])
def test_time_series(tmp_path: Path, nifs: int, opt: str, used: list[int], offset: int) -> None:
    """The time series has the right length, level and pulses."""
    write_ifs(tmp_path / "n.fil", nifs)
    run(f"prepdata -ncpus 1 -nobary -noclip -dm 0 {opt} -offset {offset} -numout {N - offset} "
        "-o n n.fil", tmp_path)
    expected = np.full(N, NCHAN * sum(LEVELS[ii] for ii in used))
    expected[500::1000] += 60 * NCHAN * len(used)
    # (the last block is not complete if we start in the middle of one)
    num = (N - offset) // 2400 * 2400 - 2400
    dat = np.fromfile(tmp_path / "n.dat", np.float32)
    np.testing.assert_array_equal(dat[:num], expected[offset:offset + num])


def test_number_of_samples(tmp_path: Path) -> None:
    """The IFs do not count as time samples."""
    write_ifs(tmp_path / "n.fil", 2)
    assert f"Spectra per file = {N}\n" in run("readfile n.fil", tmp_path)


def test_four_ifs_need_a_choice(tmp_path: Path) -> None:
    """The header does not say what four IFs are, so prepdata asks for one."""
    write_ifs(tmp_path / "n.fil", 4)
    assert "Number of polns = 4\n" in run("readfile n.fil", tmp_path)
    res = subprocess.run("prepdata -ncpus 1 -nobary -noclip -dm 0 -o n n.fil".split(),
                         cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode != 0 and "choose one with -if" in res.stderr
