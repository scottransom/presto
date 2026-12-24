"""prepdata must apply the whole rfifind mask when the dispersion delay is long."""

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


@pytest.mark.parametrize("dm", [0, 150, 300, 600])
def test_no_rfi_left(tmp_path: Path, dm: int) -> None:
    """RFI in single intervals is removed when prepdata reads several of them at once."""
    nchan, nint, blocklen, dt = 32, 48, 2400, 1e-3  # 2400 spectra per block for SIGPROC
    bad, badchan = (14, 17, 21, 25, 28, 32, 36), 10
    data = np.random.default_rng(1).normal(100, 5, (nint * blocklen, nchan))
    for ii in bad:
        data[ii * blocklen:(ii + 1) * blocklen, badchan] += (
            60 * np.sign(np.sin(2 * np.pi * np.arange(blocklen) / 7 + 0.1)))
    write_fil(tmp_path / "m.fil", data, dt, fch1=394.5, foff=-3.0)  # 301.5 - 394.5 MHz
    # The channels zapped for the whole file only keep this test to one problem
    run("rfifind -ncpus 1 -blocks 1 -noclip -zapchan 5 -o m m.fil", tmp_path)
    opts = f"-ncpus 1 -nobary -noclip -mask m_rfifind.mask -numout {nint * blocklen}"
    run(f"prepdata {opts} -dm {dm} -o pd m.fil", tmp_path)
    run(f"prepsubband {opts} -lodm {dm} -numdms 1 -nsub {nchan} -o ps m.fil", tmp_path)
    fbad = 394.5 - 3.0 * badchan
    delay = round(dm / 2.41e-4 * (fbad**-2 - 394.5**-2) / dt)
    for name in ("pd.dat", f"ps_DM{dm}.00.dat"):
        dat = np.fromfile(tmp_path / name, np.float32)
        ref = dat[2 * blocklen:9 * blocklen].std()
        std = [dat[ii * blocklen - delay:(ii + 1) * blocklen - delay].std() for ii in bad]
        left = [ii for ii, ss in zip(bad, std) if ss > 1.3 * ref]
        assert not left, f"{name}: RFI left in intervals {left}"
