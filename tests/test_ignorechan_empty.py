"""An empty -ignorechan file means that no channel is ignored."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from presto import sigproc


def write_fil(path: Path, data: np.ndarray, dt: float) -> None:
    """Write data[time, channel] (0-255) as an 8-bit SIGPROC filterbank file."""
    hdr = {"telescope_id": 6, "machine_id": 0, "data_type": 1, "src_raj": 0.0, "src_dej": 0.0,
           "tstart": 59000.0, "tsamp": dt, "nbits": 8, "nifs": 1, "fch1": 1500.0, "foff": -1.0,
           "nchans": data.shape[1]}
    with open(path, "wb") as f:
        f.write(sigproc.addto_hdr("HEADER_START", None))
        for key, val in hdr.items():
            f.write(sigproc.addto_hdr(key, val))
        f.write(sigproc.addto_hdr("HEADER_END", None))
        data.astype(np.uint8).tofile(f)


@pytest.mark.parametrize("tool", ["prepdata -nobary -dm 0", "rfifind -blocks 1",
                                  "prepsubband -nobary -lodm 0 -numdms 1 -nsub 16"])
def test_empty_file(tmp_path: Path, tool: str) -> None:
    """The output is the same as without the option (it used to run forever)."""
    write_fil(tmp_path / "x.fil", np.random.default_rng(1).normal(100, 5, (9600, 16)), 1e-3)
    (tmp_path / "none.txt").write_text("")
    results = []
    for opts in ("", "-ignorechan none.txt"):
        cmd = f"{tool} -ncpus 1 {opts} -o out x.fil"
        res = subprocess.run(cmd.split(), cwd=tmp_path, capture_output=True, text=True, timeout=20)
        assert res.returncode == 0, res.stderr
        outfile = next(p for p in sorted(tmp_path.glob("out*")) if p.suffix in (".dat", ".stats"))
        results.append(np.fromfile(outfile, np.float32))
        outfile.unlink()
    np.testing.assert_allclose(results[0], results[1], rtol=1e-5)


@pytest.mark.parametrize("bad, wanted", [([], ""), ([0], "0"), ([3, 4, 5, 9], "3:5,9")])
def test_weights_to_ignorechan(tmp_path: Path, bad: list[int], wanted: str) -> None:
    """weights_to_ignorechan.py writes an empty file if no channel is bad."""
    lines = [f"{chan} {0 if chan in bad else 1}" for chan in range(10)]
    (tmp_path / "x.weights").write_text("\n".join(lines) + "\n")
    res = subprocess.run("weights_to_ignorechan.py x.weights x.txt".split(), cwd=tmp_path,
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    assert (tmp_path / "x.txt").read_text() == wanted
