"""Channels in an rfifind mask must be masked in every block of a bad interval."""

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
              src_raj: float = 0.0, src_dej: float = 0.0) -> None:
    """Write data[time, channel] (0-255) as an 8-bit SIGPROC filterbank file."""
    hdr = {"telescope_id": 6, "machine_id": 0, "data_type": 1, "src_raj": src_raj,
           "src_dej": src_dej, "tstart": tstart, "tsamp": dt, "nbits": 8, "nifs": 1,
           "fch1": 1500.0, "foff": -1.0, "nchans": data.shape[1]}
    with open(path, "wb") as f:
        f.write(sigproc.addto_hdr("HEADER_START", None))
        for key, val in hdr.items():
            f.write(sigproc.addto_hdr(key, val))
        f.write(sigproc.addto_hdr("HEADER_END", None))
        np.clip(np.rint(data), 0, 255).astype(np.uint8).tofile(f)


@pytest.mark.parametrize("zapchan", ["", "-zapchan 5"])
def test_mask_covers_whole_interval(tmp_path: Path, zapchan: str) -> None:
    """RFI in single intervals is removed, also with no channel zapped for the whole file."""
    nchan, nint, nblocks, blocklen = 32, 12, 2, 2400  # 2400 spectra per block for SIGPROC
    per = nblocks * blocklen  # spectra per rfifind interval
    bad, badchan = (3, 7, 8), 20
    data = np.random.default_rng(4).normal(100, 5, (nint * per, nchan))
    tone = 60 * np.sign(np.sin(2 * np.pi * np.arange(per) / 7 + 0.1))
    for ii in bad:
        data[ii * per:(ii + 1) * per, badchan] += tone
    write_fil(tmp_path / "m.fil", data, 1e-3)
    run(f"rfifind -ncpus 1 -blocks {nblocks} -noclip {zapchan} -o m m.fil", tmp_path)
    run("prepdata -ncpus 1 -nobary -noclip -dm 0 -mask m_rfifind.mask -o pd m.fil", tmp_path)
    run("prepsubband -ncpus 1 -nobary -noclip -lodm 0 -numdms 1 -nsub 32 -mask m_rfifind.mask "
        "-o ps m.fil", tmp_path)
    for name in ("pd.dat", "ps_DM0.00.dat"):
        dat = np.fromfile(tmp_path / name, np.float32)[:nint * per]
        std = dat.reshape(-1, blocklen).std(axis=1)
        left = np.flatnonzero(std > 1.3 * np.median(std))
        where = [divmod(int(i), nblocks) for i in left]
        assert not where, f"{name}: RFI left in (interval, block) {where}"
