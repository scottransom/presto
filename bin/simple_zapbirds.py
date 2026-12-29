#!/usr/bin/env python

from __future__ import annotations

import argparse
import sys
import os
import numpy as np
import presto.infodata as pi
import presto.presto as pp
from presto.observatories import obscode

# The replacement noise is drawn from a fixed seed so that zapping the same
# files with the same birds always gives the same result.
ZAPSEED = 1


def mod_get_baryv(ra, dec, mjd, T, obs="PK", bary=True):
    """
    mod_get_baryv(ra, dec, mjd, T, obs="PK", bary=True):
      Determine the average barycentric velocity towards 'ra', 'dec'
      during an observation from 'obs'.  The RA and DEC are in the
      standard string format (i.e. 'hh:mm:ss.ssss' and 'dd:mm:ss.ssss').
      'T' is in sec and 'mjd' is (of course) in MJD.  The obs variable
      is the standard two character string from TEMPO:  PK, GB, AO, GM, JB, ...
      If bary is true, we will need to back out the topocentric times
    """
    if bary:
        tts = np.linspace(mjd, mjd + T / 86400.0, 200)
    else:
        tts = np.linspace(mjd - 500.0 / 86400.0, mjd + (T + 500) / 86400.0, 200)
    nn = len(tts)
    bts = np.zeros(nn, dtype=np.float64)
    vel = np.zeros(nn, dtype=np.float64)
    pp.barycenter(tts, bts, vel, ra, dec, obs, "DE421")
    if bary:
        ind0 = np.fabs(tts - mjd).argmin()
        ind1 = np.fabs(tts - (mjd + T / 86400.0)).argmin()
        # newtts = tts - (bts - tts)
        return vel[ind0:ind1].mean()
    else:
        return vel.mean()


def get_basename(infilenm):
    """Return the part of a file name before the last _DM, or before .fft"""
    ind = infilenm.rfind("_DM")
    return infilenm[:ind] if ind >= 0 else infilenm[: -len(".fft")]


def group_infiles(infilenms):
    """Find the common basenames of files, and sort each by numerical DM, if present

    Parameters
    ----------
    infilenms : list of strings
        These are the input filenames

    Returns
    -------
    sorted list of filenames
    """
    # Make sure that all the files are ".fft" files
    for infilenm in infilenms:
        assert infilenm.endswith(".fft")
    # Sort the filenames
    names = sorted(infilenms)
    basenames = []
    DMs = []
    for name in names:
        basename = get_basename(name)
        if basename not in basenames:
            basenames.append(basename)
        try:
            dm = float(name[len(basename) + len("_DM") : -len(".fft")])
        except ValueError:
            dm = None
        DMs.append(dm)
    if len(basenames) == 1:
        print(f"All files have the same basename '{basenames[0]}'")
    if len(DMs) > 1 and None in DMs:
        print("Not all input file names have DM values")
    # Now sort via basename first, then DM, then anything else
    outnames = []
    for basename in basenames:
        tmp = []
        nodms = []
        for ii, name in enumerate(names):
            if get_basename(name) == basename:
                if DMs[ii] is not None:
                    tmp.append((DMs[ii], name))
                else:
                    nodms.append(name)
        tmp = sorted(tmp)  # This sorts by DM, numerically
        for fn in tmp:  # These are the files with DMs
            outnames.append(fn[1])
        for fn in nodms:  # These are the files without DMs
            outnames.append(fn)
    assert len(outnames) == len(names)
    return basenames, outnames


def read_birds(birdsname):
    print(f"Reading the birds from '{birdsname}'")
    with open(birdsname, "r") as bfile:
        return bfile.readlines()


def process_birds(birdlines, T, baryv, info):
    psrs = 0
    freqs = 0
    trains = 0
    birds = []
    # PSRs get 40 bins minimum zapped (overkill for most,
    # but required for the _really_ bright ones
    min_psr_width = 40.0 / T
    for line in birdlines:
        line = line[:-1]
        if len(line) <= 3 or line[0] == "#":
            continue
        elif line[0] == "P":
            (tmp, psrname, numharm) = line.split()
            numharm = int(numharm)
            psr = pp.psrepoch(psrname, info.epoch)
            if psr.orb.p:
                (minv, maxv) = pp.binary_velocity(T, psr.orb)
            psrs += 1
            for harm in range(1, numharm + 1):
                if psr.orb.p:
                    midv = 0.5 * (maxv + minv)
                    midf = (1.0 + midv) * psr.f * harm
                    width = (maxv - minv) * psr.f * harm
                    if 0.1 * width < min_psr_width:
                        width = width + min_psr_width
                    else:
                        width = width * 1.1
                else:
                    midf = psr.f * harm
                    width = min_psr_width
                if info.bary == 0:
                    midf /= 1.0 + baryv
                birds.append((midf, width))
        else:
            words = line.split()
            increase_width = 0
            # Freqs are topocentric unless the 'bary' column says otherwise.
            # Convert them to the frame of the data:  f_bary = f_topo * (1 + v/c)
            bary = int(words[4]) if len(words) >= 5 else 0
            if info.bary:
                baryfact = 1.0 if bary else (1.0 + baryv)
            else:
                baryfact = 1.0 / (1.0 + baryv) if bary else 1.0
            if len(words) >= 3:
                freq = float(words[0])
                width = float(words[1])
                numharm = int(words[2])
                if len(words) >= 4:
                    increase_width = int(words[3])
                trains += 1
                if increase_width:
                    for harm in range(1, numharm + 1):
                        birds.append((freq * harm * baryfact, width * harm))
                else:
                    for harm in range(1, numharm + 1):
                        birds.append((freq * harm * baryfact, width))
            else:
                freqs += 1
                birds.append((float(words[0]) * baryfact, float(words[1])))
    print(
        "  Read %d freqs, %d pulsars, and %d harmonic series." % (freqs, psrs, trains)
    )
    print("  Total number of birdies = %d" % (len(birds)))
    return sorted(birds)


def zapfile(
    fftfile,
    zaplist,
    info,
    constamp: bool = False,
    rng: np.random.Generator | None = None,
) -> None:
    """Zap the frequencies and widths in zaplist from fftfile

    The zapped bins are replaced by noise that matches the local spectrum:
    powers drawn from a chi^2 distribution with 2 degrees of freedom (which
    is what pure noise powers follow), scaled so that their mean matches the
    mean power measured just outside the zapped region, and with uniformly
    random phases.  That leaves the zapped region statistically
    indistinguishable from its surroundings, which matters because the tools
    that read the .fft file afterwards normalize using the local power
    statistics.

    Parameters
    ----------
    fftfile : file oject
        The .fft file that will be zapped (opened in "rb+" mode)
    zaplist : list of tuples
        List of (freq, width)s (in Hz) to zap
    info : infodata object
        From the .inf file describing the .fft file
    constamp : bool, optional
        If True, set every zapped bin to a constant amplitude (the square
        root of the local mean power) and leave its phase alone, which is
        what this routine did through PRESTO 6.0.1.
    rng : numpy.random.Generator, optional
        The generator used to draw the replacement noise.  Defaults to one
        seeded with ZAPSEED, so that repeated runs give identical results.
    """
    if rng is None:
        rng = np.random.default_rng(ZAPSEED)
    # Use memory-mapping
    ft = np.memmap(fftfile, mode="r+", dtype="complex64")
    T = info.dt * info.N
    for f, w in zaplist:
        lor = int(np.round((f - 0.5 * w) * T))
        if lor < 1:
            lor = 1
        if lor > len(ft):
            break
        hir = int(np.round((f + 0.5 * w) * T)) + 1
        if hir > len(ft):
            hir = len(ft)
        # print(lor, hir, lor/T, hir/T)
        # Measure the local power level just outside the zap window, since
        # the window itself is contaminated (that is why we are zapping it).
        # Remember that median != mean in power spectra.
        winlol = int(np.round((f - 2 * w) * T))
        if winlol < 1:
            winlol = 1
        winhir = int(np.round((f + 2 * w) * T))
        if winhir > len(ft):
            winhir = len(ft)
        win = np.abs(np.concatenate((ft[winlol:lor], ft[hir:winhir])))
        if win.size == 0:
            print(
                f"\n  Warning:  no bins available to measure the power "
                f"level around {f} Hz.  Not zapping it."
            )
            continue
        meanpow = np.median(win**2) / np.log(2)  # the local mean power
        if constamp:
            # The old behavior:  set each zapped amplitude to the same value
            ft[lor:hir] *= np.sqrt(meanpow) / np.abs(ft[lor:hir])
        else:
            amps = np.sqrt(rng.exponential(meanpow, hir - lor))
            phases = rng.uniform(0.0, 2 * np.pi, hir - lor)
            ft[lor:hir] = amps * np.exp(1j * phases)
    ft.flush()
    fftfile.close()


BIRDS_FORMAT = """
The format of the .birds file is a simple text file as shown below.
Lines starting with '#' are comments and with 'P' are assumed to name a
pulsar in the ATNF catalog.  The only columns that are required are the
first (which specifies a freq, in Hz) and the second, which specifies
the width (or, if a pulsar, the number of harmonics zapped).  All others
are optional.

The 'grow' flag specifies if the width for each harmonic increases in size.
That is sometimes useful for some types of RFI or for binary pulsars.

The 'bary' column tells whether the specified freq is barycentric
or not (i.e. topocentric, like pure, local, RFI tones).  Without it, the
freq is topocentric.  Freqs are converted to match the .fft file.

Example .birds file:
#-------------------------------------
# Freq   Width #harm  grow?  bary?
#-------------------------------------
28.760   0.1   3      0      0
60.0     0.05  2      1      0
# Zaps 10 harmonics for PSR J1643-1224:
PSR J1643-1224 10
# Zap 100 Hz with a width of 0.2 Hz
100.0    0.2
"""


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Zap birdies from one or more .fft files.  This routine "
        "does what makezaplist.py and zapbirds do, but all in one "
        "command, and over multiple .fft files.  It also "
        "auto-determines the barycentric velocity.",
        epilog=BIRDS_FORMAT,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("birdsfile", help="The .birds file listing what to zap")
    parser.add_argument("fftfiles", nargs="+", help="The .fft file(s) to zap")
    parser.add_argument(
        "--constamp",
        action="store_true",
        help="Replace zapped bins with a constant amplitude, "
        "as PRESTO 6.0.1 and earlier did, instead of "
        "with noise that matches the local spectrum",
    )
    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(0)
    args = parser.parse_args()

    birds = read_birds(args.birdsfile)
    bases, infilenms = group_infiles(args.fftfiles)
    rng = np.random.default_rng(ZAPSEED)
    lastsize = 0
    lastT = 0
    lastbase = bases[0]
    baryv = 0
    for infilenm in infilenms:
        currsize = os.stat(infilenm).st_size
        with open(infilenm, "rb+") as infile:
            currbase = get_basename(infilenm)
            if (currsize != lastsize) or (currbase != lastbase):
                fn, ext = os.path.splitext(infilenm)
                print(f"Reading file info from '{fn}.inf'")
                info = pi.infodata(fn + ".inf")
                currT = info.dt * info.N
                # Only re-compute baryv if we need to
                if baryv == 0 or (currbase != lastbase):
                    baryv = mod_get_baryv(
                        info.RA,
                        info.DEC,
                        info.epoch,
                        currT,
                        obs=obscode(info.telescope),
                        bary=info.bary,
                    )
                # Only re-compute freqs to zap if the times or the observation
                # (and so baryv) are also different
                if currT != lastT or currbase != lastbase:
                    zaplist = process_birds(birds, currT, baryv, info)
                    # print(zaplist)
            # Now actually do the zapping
            print(f"Zapping '{infilenm}' ... ", end="")
            zapfile(infile, zaplist, info, constamp=args.constamp, rng=rng)
            print("done.")
            lastsize = currsize
            lastbase = currbase
            lastT = currT


if __name__ == "__main__":
    main()
