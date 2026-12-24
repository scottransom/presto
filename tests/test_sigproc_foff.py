"""SIGPROC files with ascending channels (foff > 0) must give the same results."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc
from presto.infodata import infodata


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


DT, N, NCHAN, DM = 1e-3, 48000, 64, 200
FREQS = 1200 + 4.0 * np.arange(NCHAN)


@pytest.fixture(scope="module")
def obs(tmp_path_factory) -> Path:
    """The same dispersed pulses in both channel orders, in one file and split into two."""
    d = tmp_path_factory.mktemp("foff")
    data = np.random.default_rng(1).normal(100, 5, (N, NCHAN))
    for cc, ff in enumerate(FREQS):
        ii = np.arange(2000, N, 2000) + round(DM / 2.41e-4 * (ff**-2 - FREQS[-1]**-2) / DT)
        data[ii[ii < N], cc] += 30
    half = N // 2
    for name, part, tstart in (("", data, 59000.0), ("1", data[:half], 59000.0),
                               ("2", data[half:], 59000 + half * DT / 86400)):
        write_fil(d / f"neg{name}.fil", part[:, ::-1], DT, tstart, fch1=FREQS[-1], foff=-4.0)
        write_fil(d / f"pos{name}.fil", part, DT, tstart, fch1=FREQS[0], foff=4.0)
    run(f"prepdata -ncpus 1 -nobary -noclip -dm {DM} -o neg neg.fil", d)
    return d


@pytest.mark.parametrize("files", ["pos.fil", "pos1.fil pos2.fil"])
def test_same_time_series(obs: Path, files: str) -> None:
    """The channel order in the file does not change the frequencies or the time series."""
    out = run(f"prepdata -ncpus 1 -nobary -noclip -dm {DM} -o pos {files}", obs)
    inf = infodata(str(obs / "pos.inf"))
    assert (inf.lofreq, inf.chan_width, inf.numchan) == (1200.0, 4.0, NCHAN)
    neg, pos = (np.fromfile(obs / f"{name}.dat", np.float32) for name in ("neg", "pos"))
    np.testing.assert_array_equal(pos[:N - 2400], neg[:N - 2400])
    assert "Invert the band? = True" in out


def test_mixed_order_is_refused(obs: Path) -> None:
    """Files with different channel orders cannot be read together."""
    # The same fch1 in both files, so only the sign of foff differs
    data = np.full((2400, NCHAN), 100)
    write_fil(obs / "up.fil", data, DT, 59000.0, fch1=1400.0, foff=4.0)
    write_fil(obs / "down.fil", data, DT, 59000 + 2400 * DT / 86400, fch1=1400.0, foff=-4.0)
    res = subprocess.run("prepdata -ncpus 1 -nobary -noclip -dm 0 -o mix up.fil down.fil".split(),
                         cwd=obs, capture_output=True, text=True)
    assert res.returncode != 0 and "channel order" in res.stderr
