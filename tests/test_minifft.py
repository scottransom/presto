"""Harmonic summing in the short FFT searches of search_bin and rfifind."""

from __future__ import annotations

import ctypes
import subprocess
from ctypes import POINTER, byref, c_double, c_float, c_int, c_void_p
from pathlib import Path

import numpy as np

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


class RawBinCand(ctypes.Structure):
    """The rawbincand structure of presto.h."""

    _fields_ = [(name, c_double) for name in (
        "full_N", "full_T", "full_lo_r", "mini_N", "mini_r", "mini_power", "mini_numsum",
        "mini_sigma", "psr_p", "orb_p")]


def test_search_minifft_sums() -> None:
    """search_minifft() adds the powers at 1, 2, ..., n times the frequency it returns."""
    lib = ctypes.CDLL(_presto.__file__)
    lib.search_minifft.argtypes = [
        c_void_p, c_int, c_double, c_double, POINTER(RawBinCand), c_int, c_int, c_int,
        c_double, c_double, c_double, c_int, c_int]
    lib.search_minifft.restype = None
    n, ncand, numharm, interpolate, no_check_aliased = 1024, 50, 4, 1, 0
    rng = np.random.default_rng(15)
    amps = (rng.normal(size=n + 1) + 1j * rng.normal(size=n + 1)) / np.sqrt(2)
    amps[200 * np.arange(1, 5)] = 4.0
    amps = amps.astype(np.complex64)
    pows = np.abs(amps) ** 2
    cands = (RawBinCand * ncand)()
    # With T = 2n the "orbital period" is the bin number
    lib.search_minifft(amps.ctypes.data, n, 5.0, n - 5.0, cands, ncand, numharm, 1, 1e6,
                       2.0 * n, 0.0, interpolate, no_check_aliased)
    seen = set()
    for cand in cands:
        if cand.mini_sigma <= 0:  # not filled
            continue
        nsum = int(cand.mini_numsum)
        highest = round(cand.mini_r * nsum)
        bins = [(highest * k + nsum // 2) // nsum for k in range(1, nsum + 1)]
        assert abs(cand.mini_power - pows[bins].sum()) < 1e-3 * cand.mini_power, (
            f"{nsum} harmonics of bin {cand.mini_r:.2f}: {cand.mini_power:.2f}, "
            f"not {pows[bins].sum():.2f}")
        seen.add(nsum)
    assert {3, 4} <= seen
    assert (cands[0].mini_numsum, cands[0].mini_r) == (4, 200.0)


class FFTCand(ctypes.Structure):
    """The fftcand structure of presto.h."""

    _fields_ = [("nsum", c_int), ("p", c_double), ("r", c_double), ("sig", c_double)]


def test_search_fft_sums() -> None:
    """search_fft() (rfifind) adds the powers at 1/n, 2/n, ..., n/n of the bin it returns.

    Powers that are significant by themselves count as noise (1.0) in the sums.
    """
    lib = ctypes.CDLL(_presto.__file__)
    lib.search_fft.argtypes = [
        c_void_p, c_int, c_int, c_int, c_int, c_int, c_int, c_float, c_float,
        POINTER(c_int), POINTER(c_float), POINTER(c_float), POINTER(c_float)]
    lib.search_fft.restype = POINTER(FFTCand)
    n, numharm, interpolate = 1024, 4, 1
    rng = np.random.default_rng(15)
    amps = (rng.normal(size=n + 1) + 1j * rng.normal(size=n + 1)) / np.sqrt(2)
    amps[200 * np.arange(1, 5)] = 3.0  # not significant by themselves
    amps[333] = 10.0  # a strong tone
    amps = amps.astype(np.complex64)
    pows = np.abs(amps) ** 2
    pows[0] = 1.0
    ncand, avg, var, top = c_int(0), c_float(), c_float(), c_float()
    cands = lib.search_fft(amps.ctypes.data, n, 5, n, numharm, 1, interpolate, 1.0, 2.0,
                           byref(ncand), byref(avg), byref(var), byref(top))
    sumpows = pows.copy()
    sumpows[[round(c.r) for c in cands[: ncand.value] if c.nsum == 1]] = 1.0
    seen = set()
    for cand in cands[: ncand.value]:
        if cand.nsum == 1:
            continue
        highest = round(cand.r)
        bins = [(highest * k + cand.nsum // 2) // cand.nsum for k in range(1, cand.nsum + 1)]
        assert abs(cand.p - sumpows[bins].sum()) < 1e-3 * cand.p, (
            f"{cand.nsum} harmonics up to bin {highest}: {cand.p:.2f}, "
            f"not {sumpows[bins].sum():.2f}")
        seen.add(cand.nsum)
    assert {2, 3, 4} <= seen
    assert [(c.nsum, c.r) for c in cands[:2]] == [(1, 333.0), (4, 800.0)]


def test_search_bin_orbital_period(tmp_path: Path) -> None:
    """A binary with two strong harmonics gives no candidates at 2/3 of its period."""
    N, dt, porb = 2**20, 4e-3, 500.0
    t = np.arange(N) * dt
    x = np.random.default_rng(3).normal(size=N)
    x += 0.1 * np.cos(2 * np.pi * 50 * (t - 0.05 * np.sin(2 * np.pi * t / porb)))
    x.astype(np.float32).tofile(tmp_path / "s.dat")
    (tmp_path / "s.inf").write_text(INF.format(base="s", N=N, dt=dt))
    run("realfft s.dat", tmp_path)
    run("search_bin -ncand 10 -flo 49 -fhi 51 -minfft 64 -maxfft 512 s.fft", tmp_path)
    rows = [line.split() for line in (tmp_path / "s_bin3").read_text().splitlines()]
    periods = [float(row[2]) for row in rows if row and row[0].isdigit()]
    assert abs(periods[0] - porb) < 10
    wrong = [p for p in periods if abs(p - 2 * porb / 3) < 10]
    assert not wrong, f"candidates at {wrong} s; the orbital period is {porb} s"
