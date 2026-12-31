"""rfifind must not use intervals with padding as a reference for the good ones."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc
from presto.rfifind import rfifind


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


PER, DT, NCHAN = 9600, 1e-3, 64  # 9.6 s intervals


@pytest.mark.parametrize("nint", [4, 4.5, 8.5, 9.5, 12.5])
def test_partial_last_interval(tmp_path: Path, nint: float) -> None:
    """Bad channels are found, and the padding has the right level, for any length."""
    n = round(nint * PER)
    data = np.random.default_rng(1).normal(100, 10, (n, NCHAN))
    data[PER:2 * PER, 10] = np.random.default_rng(2).normal(100, 30, PER)  # 3x the noise
    data[2 * PER:3 * PER, 30] += 30  # level + 3 sigma
    write_fil(tmp_path / "s.fil", data[:, ::-1], DT)
    run("rfifind -ncpus 1 -time 9.6 -noclip -o s s.fil", tmp_path)
    mask = rfifind(str(tmp_path / "s_rfifind.mask"))
    found = [sorted(int(cc) for cc in chans) for chans in mask.mask_zap_chans_per_int[:4]]
    assert found == [[], [10], [30], []]
    # The Python version of the padding values and the bandpass
    good = np.delete(np.arange(NCHAN), 30)
    np.testing.assert_allclose(mask.padvals[good], 100, atol=1)
    np.testing.assert_allclose(mask.bandpass_avg[good], 100, atol=1)


def test_padding_level(tmp_path: Path) -> None:
    """Masked channels are replaced by their real level, so the mean does not change."""
    data = np.random.default_rng(1).normal(100, 10, (round(4.5 * PER), NCHAN))
    write_fil(tmp_path / "s.fil", data[:, ::-1], DT)
    run("rfifind -ncpus 1 -time 9.6 -noclip -zapchan 0:15 -o s s.fil", tmp_path)
    run("prepdata -ncpus 1 -nobary -noclip -dm 0 -mask s_rfifind.mask -o s s.fil", tmp_path)
    dat = np.fromfile(tmp_path / "s.dat", np.float32)[:4 * PER]
    assert abs(dat.mean() / (100 * NCHAN) - 1) < 0.005


@pytest.mark.parametrize("nint", [4, 4.5])
def test_padding_does_not_count_for_bad_channels(tmp_path: Path, nint: float) -> None:
    """A channel that is bad in 3 of 4 good intervals (more than 70%) is zapped completely."""
    data = np.random.default_rng(1).normal(100, 10, (round(nint * PER), NCHAN))
    data[:3 * PER, 10] += 40 * np.sin(2 * np.pi * 50.1 * np.arange(3 * PER) * DT)
    write_fil(tmp_path / "s.fil", data[:, ::-1], DT)
    run("rfifind -ncpus 1 -time 9.6 -noclip -o s s.fil", tmp_path)
    mask = rfifind(str(tmp_path / "s_rfifind.mask"))
    assert [int(chan) for chan in mask.mask_zap_chans] == [10]
