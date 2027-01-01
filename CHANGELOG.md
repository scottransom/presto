## Development (unreleased, since v6.5.0):
 * **`accelsearch` can search on a GPU**, with the new option `-gpu N`.  On an integrated
   GPU a search with `-zmax 200 -numharm 8` takes 1.3 s rather than 19.0 s with one thread
   of the CPU next to it, and one with `-zmax 50 -wmax 200 -numharm 8` takes 4.0 s rather
   than 75 s.  With 8 searches at once, on 8 cores or on that GPU, the GPU does about 3x as
   many per hour.
   The candidate files are the same as those of a standard (not in-memory) search on the
   CPU, byte for byte:  the GPU only points out where some power may be above the
   threshold, with a margin for its rounding errors, and the CPU searches those places
   again.  (As for any two searches, that takes FFTW wisdom from `makewisdom`.  Without it
   FFTW can choose other FFTs in every run, and last digits change.)  It needs the library
   wgpu-native (see `INSTALL.md`), which runs on NVIDIA, AMD, Intel and Apple GPUs.
   PRESTO still builds without it.
   `accelsearch -perfinfo` lists the GPUs.  Searches with `-gpu` are never in-memory, as
   short searches without `-wmax` are by default.  In-memory searches round the
   subharmonics' frequencies differently, so their sigmas can differ by several percent and
   weak candidates can come and go.  New `tests/test_accel_gpu.py`.

## Version 6.5.0:
 * **A bug-fix release**, with many fixes from GitHub user iWhyDuck.  Most of the bugs are
   minor and rarely hit.  The changes that most users will notice are the lower sigmas and
   the new default `-sigma 1.5` of `accelsearch`, the larger P, P-dot, and P-dotdot errors
   from `prepfold`, and the new default `-endwidth 500` of `rednoise` and `realfft
   -rednoise`.  Masked data from older versions can still contain
   RFI (see the `rfifind` mask entry below).
 * **Raw data that start with dead data are clipped correctly, with a big warning.**  If
   the first blocks were constant (e.g. zeros, because the backend was not working yet),
   the running averages for clipping started from zeros or uninitialized memory.  Then up
   to ~30 blocks of good data after them were replaced, sometimes by garbage.  The
   averages now start with the first block that looks like noise.  They also start again
   if most of 3 blocks in a row is rejected, i.e. if the level of the data changed.  New
   `tests/test_clipping.py`.
 * **`orbellipsefit.py` fits the ellipse accurately.**  It fitted a parabola directly in
   the pulse period, which differs by only ~1e-4 between observations, and lost most of
   its precision: the orbit was a few percent off even for perfect data, and depended on
   the platform.  It now fits scaled periods.
 * **`rfifind` sums the harmonics of periodic RFI correctly.**  `search_fft()` had the same
   mistake as `search_bin`: for the sum of 3 or 4 harmonics it added powers at the wrong
   frequencies, and some of them twice, so the significances in the birdie tables were
   often too high.  The tables change, and so does the `.rfi` file.  The masks do not
   depend on these sums.
 * **`toas2dat` no longer reads past the end of its list of TOAs.**
 * **Raw-data tools no longer crash for a user ID with no password entry.**  `rfifind`,
   `prepdata` and others put the user's login name in the `.inf` data without checking
   that there was one, so they segfaulted in containers run with the host's user ID
   (`docker run -u 5555:5555`).  Such a user is now recorded as `UID 5555` (issue #84).
 * **`accelsearch` searches all of the range up to `-fhi` or `-rhi`** (issue #235).  It
   stopped at the last whole block (thousands of Fourier bins with large `-zmax`), so
   the top of the range was skipped, or all of it if it was narrower than a block,
   without a warning.  Searches up to the end of the spectrum do not change.  New
   `tests/test_accelsearch_range.py`.
 * **`prepfold` no longer reads past the end of its table of orbital delays.**  For
   binaries folded without polycos, the table could stop just before the last samples
   of the data, so up to the last 0.25 s used whatever was in memory after it.
 * **`rfifind` masks now cover the last block of every interval.** When no channel was
   zapped for the whole observation, `check_mask()` used the empty list of zapped
   channels instead of the interval's own channels in any block that touched the next
   interval. That includes every block ending exactly on the boundary, so with one block
   per interval most masked channels were not masked at all. New `tests/test_mask.py`.
 * **Barycentering works when the line-of-sight velocity changes sign during the
   observation.** `prepdata`, `prepsubband` and `mpiprepsubband` chose between adding
   and removing bins by the sign of the total shift, not of its change, so the shift was
   not undone when it shrank again (2.2 ms of drift in a 4 h example). The list of bins
   was also sized from the final shift only, and `prepsubband` could write past its end
   and crash. New `tests/test_bary_turnaround.py`.
 * **`prepdata -mask` now uses every `rfifind` interval when the dispersion delay is
   long.** With a delay longer than one block it reads several blocks at once, and it
   only used the mask of the first and the last interval in them, so RFI in between was
   left in the time series. The mask is now applied block by block, as in `prepsubband`.
   New `tests/test_mask_long_delay.py`.
 * **`psrfits2fil.py` writes `nifs = 1` for total-intensity output.** It wrote the
   number of polarizations of the PSRFITS file, although the data are already summed, so
   PRESTO read only part of the converted file (19 of 80 pulses for 4 polarizations).
   New `tests/test_psrfits2fil.py`.
 * **SIGPROC files with `foff > 0` get the right channel frequencies.** `fch1` was
   always taken as the highest frequency, so the band was too low by almost its full
   width, and the data were dedispersed with wrong delays. Files with different channel
   orders can no longer be combined. New `tests/test_sigproc_foff.py`.
 * **SIGPROC files with more than one IF are read correctly.** The IFs were read as
   consecutive time samples, part of the data was skipped, and `-if` did nothing. Two
   IFs are now summed, or `-if` chooses one. With more than two IFs `-if` is required.
   New `tests/test_sigproc_ifs.py`.
 * **`psrfits2fil.py` writes the right start time for the later files of an
   observation.** It ignored `NSUBOFFS`, so each file got the start time of the first
   one. New `tests/test_psrfits2fil_tstart.py`.
 * **`prepfold` removes binary orbits with the delay at the emission time.**  The Roemer
   delay was evaluated at the arrival time of each sample or event, whereas in the BT
   and DD models it depends on the emission time.  So a fold with the correct orbit
   still had a drift along the orbit, e.g. 0.7 turns in 3 hours for J1807-2500B.  This
   affected folds where `prepfold` handles the orbit itself (`-par` with barycentered
   data, `-psr`, and `-bin`), but not those with polycos.  New
   `tests/test_prepfold_orbit.py`.
 * **The orbital phase from a par file with PBDOT is now right.**  The time since T0 was
   divided by the orbital period at the current epoch, as if all orbits since T0 had
   taken that long.  The error was as large as without PBDOT, with the opposite sign: 20
   s for B1913+16 after 21 years.  This affects `prepfold` folds that do not use polycos
   and `psrepoch()` in Python.  New `tests/test_readpar_pbdot.py`.
 * **Par files with the orbital frequency FB0 instead of PB are now read correctly.**
   The C code ignored FB0 without a warning, so `prepfold` folded the pulsar as if it
   were isolated (when not using polycos).  FB1 and FB2 are still not used, but there is
   now a warning.  New `tests/test_readpar_fb0.py`.
 * **PBDOT, XDOT, and EDOT in par files can be given without the factor of 10^-12.**
   They were always multiplied by 10^-12, so that `PBDOT -2.4E-12` was in effect 0.  As
   in tempo2 and PINT, only values above 10^-7 are now scaled.  New
   `tests/test_readpar_units.py`.
 * **`get_TOAs.py` gives the right TOAs if FFTFIT cannot be used.**  If the number of
   bins is not a power of two (or FFTFIT fails), the script uses a time-domain
   correlation.  Its phase had the wrong sign: a pulse at phase 0.2 gave a TOA at phase
   0.8.  With `-t` and without `-r` it also ignored that the template should be rotated.
   New `tests/test_get_toas_corr.py`.
 * **`DDplan.py -p N -w` no longer leaves gaps in DM.** Rounding the number of
   `prepsubband` calls up to a multiple of `N` reduces the number of DMs per call, but
   the calls kept their old spacing. For DM 0-500 at 1.4 GHz with `-p 8`, `16` and `40`,
   14%, 24% and 40% of the range was not searched. New `tests/test_ddplan.py`.
 * **The script written by `DDplan.py -w` runs again with NumPy 2.** It contained
   `np.int64(...)` without importing numpy. New `tests/test_ddplan_write.py`.
 * **`simple_zapbirds.py` zaps each observation at its own frequencies.** When several
   observations of equal length were given at once, the barycentric frequencies of the
   first one were used for all of them. New `tests/test_simple_zapbirds.py`.
 * **`simple_zapbirds.py` converts birdie frequencies to the frame of the data
   correctly.** In barycentered data, lines of the `.birds` file without the `bary`
   column were not converted, although an explicit `0` was. In topocentric data,
   barycentric frequencies were multiplied by (1 + v/c) instead of divided. New
   `tests/test_zapbirds_bary.py`.
 * **`simple_zapbirds.py` accepts observations whose names start in the same way.**
   Files like `obs_DM10.00.fft` and `obs2_DM10.00.fft` given together stopped it with an
   `AssertionError`. New `tests/test_zapbirds_names.py`.
 * **`prepdata -downsamp` no longer pads over good data when there is a gap between
   files.** The on/off bins were not divided by the downsampling factor, as
   `prepsubband` does, so the padding was written in the wrong place and the `.inf` file
   listed wrong on/off bins. New `tests/test_downsamp_gap.py`.
 * **`-offset` and `-start` work with a gap between files.** `prepdata`, `prepsubband`
   and `mpiprepsubband` changed the start time but not the on/off bins, so the padding
   was written too late in the time series, over good data, and the `.inf` file listed
   wrong on/off bins. New `offset_inf_onoff()` and `tests/test_offset_gap.py`.
 * **`-numout` gives the requested length if it ends in a gap between files.**
   `prepdata`, `prepsubband` and `mpiprepsubband` kept the on/off bins of the later
   files, so with more than two files the `.dat` file was padded far past the length in
   the `.inf` file. New `tests/test_numout_gap.py`.
 * **`prepsubband` also uses the data after a gap for the average that fills it.**  The
   statistics stopped for good at the first block with padding, so data starting in or
   just before a gap were padded with zeros.  `mpiprepsubband` did the same.  `prepdata`
   no longer averages the last block of the padding, and blocks of filterbank data that
   begin with the end of a gap are now marked as padded.  New
   `tests/test_prepsubband_gap_stats.py`.
 * **`events.Htest_exact()` applies the photon weights.** They were only used in the
   normalization, not in the sums over the photons, so the weighted H statistic was far
   too high (46 instead of 2.5 on average for uniform phases with random weights) and
   did not depend on which photon had which weight. New `tests/test_events.py`.
 * **`single_pulse_search.py` no longer drops good pulses that follow a bad block and a
   bright pulse.** The block numbers of the candidates were not updated when related
   candidates were removed, so the "bad" label moved to later pulses in the same chunk.
   New `tests/test_single_pulse_search.py`.
 * **`sifting.known_birds_f` and `sifting.known_birds_p` are used again.**
   `read_candidates()` and `default_rejection()` ignored both lists, because the
   defaults of `reject_knownbirds()` were empty lists. New test in
   `tests/test_sifting.py`.
 * **`psr_utils.fft_max_pulsed_frac()` returns the correct limit.** It divided by the
   number of FFT bins instead of the number of photons, so the limit was wrong by a
   factor of `numphot / N`. New `tests/test_max_pulsed_frac.py`.
 * **The sifting note for a known birdie period gives the period of the candidate.** It
   printed 1000 times the frequency instead. New test in `tests/test_sifting.py`.
 * **`Spectra.trim()` with a negative number trims the beginning, as documented.** It
   kept only that many spectra from the end, and set `numspectra` and `starttime`
   wrongly. New `tests/test_spectra.py`.
 * **The docstring of `psr_utils.gal_z_accel()` now gives the sign it returns.** The
   value is positive towards the Galactic plane, so it must be subtracted from
   `galactic_accel()`, not added. The returned value does not change.
 * **`stacksearch.py` works with thresholds above 8.29 sigma.**  The tail probability
   was computed as 1 - (a number that rounds to 1), so the threshold power was infinite
   and nothing was found, without a warning.  `psr_utils.powersum_at_sigma()` is now
   finite and accurate for strong signals.  New `tests/test_stacksearch.py`.
 * **Fixes to helper functions in `psr_utils`.** `sigma_power()` (above a power of 36)
   and `power_at_sigma()` use the one-sided probability, like the rest of the module.
   `cand_sigma()` no longer returns infinity for strong candidates. `expcos_profile()`
   wraps narrow pulses near phase 1 and returns for every width. `calc_phs()` is in 0-1,
   and `calc_t0()` gives the previous phase zero, also before the reference MJD. New
   `tests/test_psr_utils.py`.
 * **The `pfd` class gives the right chi^2 and sigma for folds of events.**  It applied
   the correction for correlated profile bins (`DOF_corr()`), which `prepfold` does not
   use for `-events`, so the reduced chi^2 was about 1.5 times too high.  Such folds are
   now recognized from their statistics (new attribute `events`).  New
   `tests/test_pfd_events.py`.
 * **`orbellipsefit.py` gives the right T0 for all orbital phases.**  It was wrong by
   half an orbit if the first file was from the half of the orbit where the observed
   period is shorter than the intrinsic one.  New `tests/test_orbellipsefit.py`.
 * **`-ignorechan` with a file no longer loses the last character** if the file does not
   end with a newline (e.g. those from `weights_to_ignorechan.py`), so `0:9,120:127` is
   not read as `0:9,120:12`. New `tests/test_ignorechan_file.py`.
 * **A list of channels or intervals that cannot be read is now an error.**
   `-ignorechan`, `-zapchan` and `-zapints` (and the lists in `show_pfd`) silently used
   an empty list if there was a typo, such as `0-9` instead of `0:9`. New
   `tests/test_ignorechan_errors.py`.
 * **`toas2dat -text` reads every event in the file.** It stopped at the first empty
   line, lost the last event if the file did not end with a newline, and could count
   lines longer than 79 characters more than once. New `tests/test_toas2dat.py`.
 * **`search_bin` adds the right bins when it sums 3 or more harmonics.**  The
   3-harmonic sum (the default) used the powers at f, f/2 and f/3 instead of f, 2f/3 and
   f/3, and the sums of 4 and more harmonics were wrong in the same way.  Signals with 3
   harmonics were found less often (24% instead of 56% in one simulation), and strong
   signals with 2 harmonics also gave candidates at 2/3 of their true orbital period.
   `-harmsum 1` and `2` give the same results as before.  New `tests/test_minifft.py`.
 * **The last birdie in a `.birds` file is no longer ignored.**  If the file had no
   newline at the end, or ended with a comment, `zapbirds`, `accelsearch -zaplist` and
   `explorefft` read one birdie too few and left it in the data.  Blank lines are now
   skipped; they used to repeat the previous birdie.  New `tests/test_birds_file.py`.
 * **`accelsearch -rlo` is rounded down to a whole bin, as `-flo` already was.**  In the
   standard (not in-memory) search, which every `-wmax` search uses, a fraction of about
   0.25-0.75 shifted the subharmonics against the highest harmonic, and candidates with
   several harmonics lost up to 0.9 sigma in a test at 8-9 sigma.  Whole numbers give
   the same results as before.  New `tests/test_accelsearch_rlo.py`.
 * **The local power is no longer too low within about 15 bins of the ends of an FFT.**
   `get_localpower()` and `get_localpower3d()` divided by 20 bins even when part of the
   window was outside the data, so the level could be half of the true one, and the
   optimized ("coherent") power of a slow candidate up to twice too high.  `sifting.py`
   computes its sigmas from those powers: for a 7.6-sigma signal at bin 6 it gave 11.5,
   and now gives 8.5.  Farther from the ends nothing changes.  New
   `tests/test_localpower.py`.
 * **`rfifind` no longer counts harmonic sums twice in its birdie tables.**  When the
   candidate list of `search_fft()` grew, an inner loop reused the variable of the
   search loop, so the search jumped back to a low bin and added the subharmonics
   again.  That gave duplicate candidates with sums that were too high: for a pure 50 Hz
   tone, the "most significant birdie" was at 100 Hz.  Masks do not change.  New
   `tests/test_rfifind_birdies.py`.
 * **The candidate optimizer of jerk searches no longer reads outside its array.**  With
   8 or more harmonics, `max_rzw_arr_harmonics()` started the volume of some harmonics
   one bin too high for some frequencies (1 in 8 with 8 harmonics), so its lowest points
   came from the previous row or from before the array.  A signal exactly at the low end
   of the optimized range was found up to 1/4 bin (of the highest harmonic) off.  The
   candidate files of 30 test searches did not change.  New
   `tests/test_maximize_rzw.py`.
 * **`accelsearch` no longer writes uninitialized bytes to the `.cand` file.**  Each
   `fourierprops` record has 8 bytes of padding, which held whatever was in memory, so
   two identical runs could give different files.  They are now zero.  The values and
   the file format are unchanged.  New `tests/test_cand_file.py`.
 * **`prepfold -polycos` uses the polycos of the right pulsar if the file has
   several.**  Only the first 4 characters of the names were compared, so in a file for
   1748-2446A and 1748-2446C the first one was always used.  Now the whole name is
   compared (up to the 10 characters that tempo2 writes).  If no name matches, the old
   rule still applies, with a warning.  New tests in `tests/test_polycos.py`.
 * **`single_pulse_search.py` no longer calls normal blocks bad in short time series.**
   The scatter of the block standard deviations was taken without the three highest normal
   blocks, and could be near zero when few blocks were left. It now includes them and is
   never below the scatter of pure noise. New `tests/test_single_pulse_blocks.py`.
 * **`get_TOAs.py -t -r` works with a template that has another number of bins.**  The
   first bins of the fold and the template are then centered on different phases, so the
   TOAs were off by half the difference of the bin widths.  New
   `tests/test_get_toas_bins.py`.
 * **Jerk searches quote larger errors for the frequency and for w.**  `calc_props()`
   gives the error of each parameter with the others known, but r and w are strongly
   correlated (coefficient -0.84), so fitting both makes their errors 1.83 times
   larger.  `accelsearch -wmax` now applies that factor to the errors of `FFT 'r'` and
   `FFT 'w'` in its table of optimized harmonics.  In simulations the true values were
   off by 2.1-2.2 times the quoted errors (rms); now by about 1.2.  z, and searches
   without `-wmax`, are unchanged.  New `tests/test_jerk_errors.py`.
 * **`z2n()` (and `compute_Z2N()` in Python) now return Z^2_n, not half of it.**  The
   factor 2 of the definition was missing, so in noise the mean was n instead of the 2n
   of a chi^2 distribution with 2n degrees of freedom, and significances computed from
   it were too low.  Scripts that multiplied the result by 2 themselves must stop doing
   so.  Nothing else in PRESTO calls it.  New `tests/test_z2n.py`.
 * **`accelsearch` no longer divides the number of independent trials by the number of
   harmonics summed.** The fundamental is searched in steps of 1/numharm bins, and each
   step brings in a new power at the highest harmonic, so summing harmonics does not
   reduce the trials. Sigmas of summed candidates were too high: with `-numharm 16 -zmax
   0`, 59 of 100 noise spectra had a candidate above 2 sigma, where at most 11 are
   expected; now 13 do. **Sigmas no longer compare directly with those of older
   versions, and candidate lists get shorter for the same `-sigma`.** A 6-sigma
   candidate becomes about 5.65 sigma with 8 harmonics and 5.5 with 16. **The default
   `-sigma` is now 1.5, not 2,** to make up for part of that (with 8 harmonics, the old
   `-sigma 2` is equivalent to 1 now). The number of trials is
   no longer the one given in Andersen & Ransom (2018). Jerk searches are still
   optimistic for another reason. New `tests/test_accelsearch_sigma.py`.
 * **The period error from `prepfold` includes the p-dot error if both were searched.**
   The period is quoted for the start of the observation, but its error was the one for
   the middle, at a fixed p-dot.  With a p-dot search the quoted period errors are now
   about 4 times larger.  With `-searchpdd` the errors of p, p-dot, and p-dotdot are
   about 10, 6, and 1.8 times larger than before.  Those of folds with a fixed p-dot
   (`-nopdsearch`, `-nosearch`, `-timing`) do not change.  `fold_errors()` has a new
   argument.  New `tests/test_prepfold_errors.py`.
 * **The `prepfold` search no longer shifts the period when it changes p-dot.**  The
   f-dot delay of each sub-integration was calculated for its start, but its profile
   belongs to its middle.  The search made up for that with a frequency offset of (drift
   in turns) / `npart` over the observation.  The f-dot and f-dotdot delays are now for
   the middle, also in `show_pfd` and in the `pfd` class.  Folds without a search do not
   change.  New `tests/test_prepfold_search.py`; two references in
   `tests/prepfold/goodfolds` were regenerated.
 * **`rfifind` no longer uses intervals with padding as a reference for the good ones.**
   Their averages and standard deviations are zeros, so in short observations with an
   incomplete last interval strong RFI was not masked, and the padding values from the
   `.stats` file (also in `rfifind.py`) were too low. They also no longer count in the
   fraction of bad intervals (`-intfrac`) for which a whole channel is zapped. New
   `tests/test_rfifind_padding.py`.
 * **`single_pulse_search.py` no longer drops bright, wide pulses together with their
   block.** Such a pulse makes the standard deviation of its block high, so the block was
   called bad and not searched. A block is now kept if it is normal without its strongest
   pulse. New `tests/test_single_pulse_bright.py`.
 * **An empty `-ignorechan` file means that no channel is ignored.**  The programs looped
   forever while looking for the first line.  `weights_to_ignorechan.py` now writes such
   a file if no channel is bad; it used to crash.  New `tests/test_ignorechan_empty.py`.
 * **`prepfold -events` reports the right epoch.**  Unless the events are MJDs or
   `-offset` is used, their times are shifted so that the first event is at time 0, but
   the epoch stayed the one in the `.inf` file.  So the absolute phase was wrong, and
   folds of binaries with `-par` could lose the pulsations.  The epoch of the fold is
   now that of the first event, and both epochs are printed.  This assumes that the
   times are measured from the epoch in the `.inf` file, as documented; there is a
   warning if the first event is then outside of the observation.  New
   `tests/test_prepfold_events.py`.
 * **`rfifind` no longer lists birdies at 2, 3 and 4 times the frequency of a strong
   tone.** The harmonic sums in `search_fft()` were significant there because of the
   tone alone. A power that is significant by itself is now left out of the sums. The
   mask does not change. New `tests/test_rfifind_harmonics.py`.
 * **New option `get_TOAs.py -c` (`--bincenter`)**, which corrects TOAs for the centers
   of the profile bins.  A rotated or Gaussian template has its peak in the center of
   the first bin, which is at phase 0.5/n and not 0, so TOAs are half a bin of the fold
   early, and those from folds with different numbers of bins do not agree.  The default
   does not change, so that new TOAs agree with existing ones.  We recommend the same
   number of bins for all folds and templates.  New `tests/test_get_toas.py`.
 * **`accelsearch` on a `.dat` file no longer whitens away accelerated signals.**  The
   running median used blocks of 6 ln(bin), about 65-90 Fourier bins, so a signal
   drifting by a similar number of bins raised the median and was divided by its own
   power.  Tones with z = 20-200 kept only 51-68% of a power of 100.  If there is a
   `-zmax` or `-wmax`, the blocks now grow by 6 Hz to 5 times the largest drift (at
   least 200 and at most 1000 bins).  Broadened mains harmonics are not suppressed
   either, so there can be more RFI candidates.  Searches with `-zmax 0`, and of `.fft`
   files, are unchanged.  New `tests/test_accelsearch_dat.py`.
 * **`rednoise` and `realfft -rednoise` use longer blocks: the default `-endwidth` is now
   500, not 100**, for the same reason, and it can be up to 5000 (was 500).  With 100, a
   signal with z = 50-100 and a power of 200 kept only about 40% of it; with 500, 80-90%.
   For `-zmax 200`, use `-endwidth 1000`.  See the FAQ.
 * **The out-of-core real FFTs now get the phase of bin N/4 right.**  `realfft -disk`
   (used automatically above 1e9 points) followed the Numerical Recipes convention, so
   bin N/4 came out as the complex conjugate of the correct value, and the inverse
   expected the same.  The in-core `realfft()` was fixed in 2014 (12e5c48), but the
   two-pass routines were missed.  Powers were unaffected, but `accelsearch` and
   `coherentsearch` use Fourier phases for interpolation and matched filtering.  The
   out-of-core inverse now also takes the DC term out and adds it back as a constant,
   as the in-core one does.  New `tests/test_realfft.py` checks both paths against
   numpy.
 * **`realfft()` removes the mean before FFTing, so a large mean no longer makes fake
   signals.**  In single precision the roundoff of a huge DC term is not random: it lands
   in a few bins at simple fractions of N.  The worst bin's spurious power, in units of
   the mean noise power, is about C eps^2 N (mean/sigma)^2, with eps = 2^-24 and C of
   0.1-0.5 for most N (~0.005 only when N has no prime factors above 5).  A
   100.8M-point series (a `choose_good_N` length) with mean/sigma = 1.2e5 had spurious
   powers of 341, 285 and 209 where noise peaks near 18.  Now the forward transform
   subtracts the mean, FFTs, and puts the exact sum (accumulated in double) back in the
   DC bin; the inverse handles the DC bin the same way.  A constant only changes the DC
   bin, so this is exact, and it costs one pass over the data.  Every user of `realfft()`
   gets it (`realfft`, `accelsearch` on `.dat` files, the Python `rfft`), as does the
   out-of-core forward FFT (`realfft -disk`, N > 1e9).  Thanks to Adam Dong for the
   report.
 * **`coherentsearch` no longer drops faint narrow pulsars as combs.**  The comb filter
   flagged a candidate when one high harmonic (7 or above) had over 8 times the power of
   each of harmonics 1-4.  A faint narrow pulse spreads its power thinly over many
   harmonics, so chance trips that test: in simulations it removed up to 3.4% of pulsars
   at 0.3% duty cycle and S/N 6, and 2.3% at S/N 10.  Now a flagged candidate is dropped
   only if, for some divisor d >= 5 of its strongest harmonic, refolding without the
   multiples of d leaves less than 0.7 of its S/N.  A d-peak comb has all its power at
   those multiples and falls to noise, while a pulse loses only one harmonic in d.
   Simulated pulse shapes (single, interpulse, multi-component and scattered, 0.3-30% duty)
   are now removed at most 0.3% of the time, and combs of 7-40 peaks exactly as often as
   before.  On a MeerKAT globular-cluster search with two bright slow pulsars unmasked,
   342 of the 344 old removals at S/N >= 6 still go.  Same change as CoherentSearch.jl.
 * **`coherent_sift.py` links observations by chance probability, not by count.**  A
   search over many DMs leaves tens of thousands of noise detections per observation, so
   matches between two candidate lists are common, and being "seen twice" used to earn
   credit regardless.  Now a match needs agreeing peak DMs and is scored by how many of
   the other observation's detections, at least as strong and at an agreeing DM, chance
   would put at least as close in frequency.  The report's `Nchance` is how many signals
   linked as well chance should give in the whole sift.  Only links with `Nchance` below
   1 earn score, and they are required for the `PULSAR?` class.  Matching has two levels:
   `iso-link` within `--iso-bins` (default 1) Fourier bins of 1/T, as for an isolated
   pulsar, and `binary-link` within `--cross-tol`, whose default rises from 1e-5 to 1e-4
   to allow for binary Doppler shifts between epochs.  A trailing `?` marks a link that
   chance explains.  The DM tests are weighted by S/N squared, so a weak partner cannot
   dilute a strong detection's RFI signature.  Results for a single observation are
   unchanged.  On two MeerKAT globular-cluster observations, 43,000 chance pairings had
   buried two known MSPs at ranks 9842 and 43103.  Now none of those pairings earns
   score, and a faint isolated MSP seen in both is the only `PULSAR?`.
 * **`coherent_sift.py` scores DM behaviour against dispersion, and prints S/N-vs-DM
   traces.**  When the observing band is known (from the `.inf` beside each `.cohout`, or
   `--band LO,HI`), each candidate's S/N-vs-DM curve is fit to dispersion smearing of a
   pulse of its period and duty cycle, and a poor fit is penalised.  A good fit earns
   nothing, because faint noise varies across DM on the same scale as a pulsar.  Spans
   more than 4x what dispersion allows are flagged `DM-too-broad` and classed RFI-like.
   Slow signals that would cover the whole DM grid even if real are flagged
   `DM-untested`.  Within one observation, DMs are grouped by a tolerance in Fourier
   bins (`--within-bins`, default 2) when T is known.  Without a band, or with
   `--no-inf`, the old trial-count scoring is used.  The text report gains a last
   column with one character per searched DM (`.:+*#` at S/N 5, 6, 7, 8 and 10, and
   `|` where dispersion predicts the S/N should fall to threshold) under a DM ruler,
   whenever there is more than one DM.  On a 60-DM MeerKAT globular-cluster search a
   known faint MSP moved from rank 3901 to 12, and two RFI signals in the top 20 fell
   to the bottom.
 * **`accelsearch`: a new rule for removing harmonically related candidates.**  It used to
   remove a weaker candidate within 1.5 bins of n or 1/n times a stronger one (n up to 16),
   or of one of 23 fixed fractions.  That merged unrelated candidates by chance at low
   Fourier frequency (65% of random pairs at 20 turns, 20% at 100, 2% at 1000), and missed
   about a fifth of genuine harmonics, whose ratio to the strongest family member (say
   7/4, between the 4th and 7th harmonics) was not in the list.  It now uses
   `coherentsearch`'s test: any ratio n/m, within 0.35 bins on the shared comb, with n and
   m capped at sqrt(r) of the lower candidate.  On injected pulsars from 20 to 8000 turns
   it removes 94% of genuine harmonics (was 80%), and its chance-merge rate is 4-6% below
   200 turns (was 10-65%).  Below about 50 turns it leaves more high-order harmonics as
   separate candidates.  The 0.35 bins allows for the candidates not yet being optimized:
   genuine harmonics sit within 0.2 bins of the exact ratio 90% of the time.
 * **`coherentsearch`: harmonic removal no longer merges unrelated slow candidates** (ported
   from CoherentSearch.jl, found while testing slow pulsars for its paper's referee).  Two
   candidates counted as one family if one was within 1 Fourier bin of an n/m multiple of
   the other, for any n, m up to `-numharm` (16).  At low turn counts (i.e. small Fourier
   bin r) those windows cover much of the band, so unrelated frequencies matched by chance:
   about 4% of random pairs at 1000 turns, 20% at 200, 36% at 100, and 76% at 20.  Real
   slow pulsars were removed as "harmonics" of stronger, unrelated candidates.  The
   tolerance is now 0.25 bins and n, m are capped at sqrt(r) of the lower candidate, which
   holds chance matches near 3% at every turn count.  Genuine harmonics of injected pulsars
   sit within about 0.13 bins of the exact multiple.  The cost is that a high-order
   harmonic of a slow pulsar (say 5f at 20 turns) is now reported as its own candidate.
   The `-deep` sift against the default search uses the same rule.  Results for fast
   pulsars (thousands of turns or more) are essentially unchanged.
 * **`coherentsearch`: every decimation now covers the whole band from `-lofreq`** (a fix
   ported from CoherentSearch.jl, found by the referee of its paper).  Decimation k folds at
   k times each trial fundamental, so it used to start at k·lofreq, and below
   maxdecim·lofreq only the shallow folds ran.  Those carry no wide boxcars (the pruned
   width bank leaves them to the deepest fold), so a broad slow pulse lost S/N there: a
   20%-duty pulse at 0.12 Hz with the default `-lofreq 0.1` scored 12.1 instead of 17.8.
   The fundamentals now extend down to lofreq/maxdecim, and the decimated folds of those
   extra trials report only frequencies inside the band.  Results above maxdecim·lofreq are
   unchanged, and the extra work is under 0.2% for a typical band.  A narrow band far from
   zero (hifreq < maxdecim·lofreq) costs more, at most about 1.45x the trials at
   `-maxdecim 6`.  Candidates match CoherentSearch.jl exactly on the injections and real
   data tried.  The test fixtures were regenerated (and the raw-candidate one now leaves out
   the comb filter, as `cs_dump` does).
 * **New `flatten_viewer.py`**: an interactive viewer for the `.flatten` files that
   `-flatten` writes.  It plots each channel's mean, sigma, sigma/mean and weight against
   frequency, with a strip showing why channels were zero-weighted, and overlays known RFI
   bands (GNSS, satellite communications, weather satellites, aircraft navigation and radar,
   cellular/TV, and the HI and OH lines).  Zoom and pan with the keys, mouse wheel or
   toolbar, and scale the fonts with ctrl +/- (or `--fontscale`).  Hover or click to see a
   channel's numbers and any RFI bands it falls in.  The band list ships as
   `presto/rfi_bands.txt`.  Use `--rfi` to add your own bands, `--cats` to choose categories
   and `-o` to save a plot without a window.  The reader is the new `presto.flatten` module.

## Version 6.4.0:
 * **Bandpass flattening with `-flatten`** in `prepdata`, `prepsubband`, `mpiprepsubband`,
   `prepfold` and `prepfold_multi`, for receivers with very uneven bandpasses such as the
   GBT's ultra-wideband receiver (UWBR). On a UWBR scan, `prepfold -flatten` detects
   J2215+5135 at 15.4 sigma vs 14.8 without it (13.3 vs 10.2 without a mask).  Also two
   timing fixes (`mpiprepsubband` dropped the start of the data; the mask was applied one
   block late in `prepsubband`/`prepfold`) and several smaller fixes.
 * **Fix `mpiprepsubband` dropping the start of the data**: for raw data, its nodes primed
   the dedispersion with a whole extra pass of reads, so the output skipped the first
   `blocksperread - 1` raw blocks while the `.inf` still gave the epoch of the first
   spectrum (0.17 s too early for the Ter5 test file at DM 242). Folds or TOAs from those
   `.dat` files were offset by that much. It now primes with one block, as `prepsubband`
   does, and the two write identical `.dat` files when their subband DMs agree.
   (`mpiprepsubband` makes subbands at each node's own average DM, so with a range of DMs
   the outputs still differ slightly by design.)
 * **Fix the mask timing in `prepsubband`, `prepfold` and `prepfold_multi`**: the raw-data
   reader didn't count its first (priming) block, so each block was masked with the mask
   entries of the block before it (`prepdata` was right). The data themselves were timed
   correctly. The masked Ter5A reference fold in `tests/prepfold/goodfolds/` changes
   slightly (reduced chi^2 1278.4 to 1279.3).
 * **New `-flatten` option for `prepdata`, `prepsubband`, `mpiprepsubband`, `prepfold`
   and `prepfold_multi`**: flattens the bandpass of raw data before dedispersion or
   folding. Each raw channel has its mean subtracted and is divided by its standard
   deviation, and bad channels get zero weight: dead channels
   (band edges, gaps), channels whose sigma/mean is off the radiometer value (checked only
   when the data look like total power), channels whose sigma wanders in time, channels
   far above or below their neighbours, and channels the mask zaps most of the time. The
   statistics come from the rfifind `.stats` file next to `-mask`, or else from a short
   pre-pass through the data. Weights are fixed per observation; the means follow slow
   drifts. With `-zerodm`, zero-DM removal runs on the flattened data. Each run writes
   `<outfile>.flatten` (per-channel means, sigmas, weights, flags, and an `-ignorechan`
   string). New `src/flatten.c`; `tests/synthpulsar.py` can now write per-channel gains
   and extra noise, and `tests/test_pipeline_synthetic.py` tests `-flatten`. prepfold's
   `-normalize` (per-part subband normalization after folding) is unchanged; its help text
   now says so.
 * **Fix polycos for MeerKAT**: tempo2 prints the polyco site name with `%5s`, so
   `meerkat` ran straight into the spin frequency (`11.188185028329meerkat`), and
   `presto.polycos` failed to parse it.  `prepfold` and `create_polycos()` now ask tempo2
   for its alias `m` instead, and the Python reader splits a fused name off F0, so it reads
   such files from elsewhere too (any name of 5+ characters, e.g. `lofar` or `chime`, is
   fused the same way).  `create_polycos()` now also accepts the other sites in TEMPO's
   `obsys.dat` that tempo2 knows: MeerKAT (`m`), Hobart (`4`), Princeton (`5`), GB 300ft
   (`9`), GB 85-3 (`b`), the VLA site (`c`), MOST (`e`), Jodrell MkII (`h`), SHAO (`s`),
   LOFAR (`t`), MWA (`u`), Pico Veleta (`v`) and SRT (`z`).  The ids stay TEMPO's: they
   are never passed to tempo2, whose one-character aliases often mean other sites.
   Reported by Colin Clark.
 * **Fix `prepfold` on short time series**: a `.dat` with fewer 1024-point blocks than
   `-npart` folded nothing, printed NaNs, and could crash with a buffer overflow.  It now
   reduces `-npart` to fit (as it already did for raw data), and exits with an error if
   there is less than one block.  `nice_output_1/2()` now print NaN/inf values plainly
   instead of overflowing, and the "Amount Complete" counter no longer runs past 100% for
   single-subband folds with `-nosearch`.
 * **RA/Dec and date strings no longer show 60 seconds**: `ra_dec_to_string()` (C) and
   `psr_utils.coord_to_string()` printed e.g. -0.999999999 deg as `-00:59:60.0000`.  They
   now round first and carry into the minutes and degrees (`-01:00:00.0000`).  Likewise
   `mjd_to_datestr()` (the SIGPROC "Obs Date String" in `readfile` and `.inf` notes), whose
   `%.6g` seconds also gave `010` for 9.9999999 s and `02e-05` for tiny ones: it now always
   prints `hh:mm:ss.ssss`, carrying into the next minute, hour or day.  New tests
   check the signs and strings of declinations between 0 and -1 deg through the SWIG
   routines, `psr_utils`, and the SIGPROC reader to `.inf` to C `.inf` parser to `.pfd`.
 * **Fix `ppgplot` exceptions under Python 3**: a failed `pgopen()` (or any other
   `ppgplot` error) raised `SystemError: ... is not a BaseException subclass` because the
   module's exceptions were plain strings.  `ioerror`, `typeerror` and `memerror` are now
   real exception classes, subclassing `OSError`, `TypeError` and `MemoryError`.  On
   aarch64 a failed `pgopen()` didn't raise at all: it stored the error code in a `char`,
   which is unsigned there.  CI's `-funsigned-char` job now builds the Python extensions
   with that flag too.
 * **Fix memory corruption reading SIGPROC files with no position** (e.g. from sigproc's
   `fake`).  The header reader left `src_raj`/`src_dej` uninitialized, and a large junk
   value overflowed the RA/Dec strings, causing intermittent `rfifind` crashes ("stack
   smashing detected", "Cannot allocate memory"), mostly on aarch64.  Thanks to Joseph Kania
   for finding and fixing it (#234).  As further hardening, `ra_dec_to_string()` now never
   writes more than 16 bytes, and out-of-range SIGPROC positions draw a warning and
   become 0.  A new test covers missing, normal and bad positions.

## Version 6.3.3:
 * **Another speed release for `accelsearch`**: with one thread it is ~1.25x faster than
   v6.3.2 (1.6x faster than v5.0.0, and ~8x faster than v5.3.1-v6.1.1), and with 8
   threads 7.7x faster than v5.0.0.  Candidates are unchanged except that rednoised
   input is now searched without block-median normalization (below).  **Rerun
   `makewisdom` after updating.**  The plot shows `accelsearch -zmax 200 -numharm 8` on
   a 100M-bin rednoised spectrum on a 16-core Sapphire Rapids Xeon, best of 3 runs, for
   each release built from its tag with the default options (no `-march`, as for the
   conda-forge packages) against the same FFTW 3.3.10; hatched bars are v6.3.3 with
   `-median` and dotted bars builds with `-march=native` (see `INSTALL.md`).  The
   v5.3.1-v6.1.1 slowdown was six out-of-line `fmaf()` calls in the inner loop of
   builds without FMA (fixed in v6.1.2).  Before v6.3.2, `meson setup` did not add
   `-ftree-vectorize`, so the conda-forge packages of v6.0.1-v6.3.0 (whose compiler
   flags include it) were somewhat faster than these default builds.  The scripts and
   raw timings are `tests/accelsearch/bench_releases.sh`, `plot_bench_releases.py` and
   `bench_releases_eiger.tsv`.

   ![accelsearch speed across PRESTO releases](docs/accel_speed_releases.png)

 * `INSTALL.md` now says when a `-march=native` build is worth it: ~8% faster
   `accelsearch` on a recent Xeon, and much more for old releases.
 * **`accelsearch` output changes for rednoised input.**  `*_red.fft` files (from
   `rednoise`) and `.dat` input (which `accelsearch` dereddens itself) whose powers pass
   the normalization check (noise scale within 10%) are now searched as with `-nonorm`:
   no per-block median normalization.  On 1000 pure-noise spectra this gave 6-11% fewer
   false candidates above sigma 2 (the same number above 3), and on real data (Terzan 5,
   a Parkes Multibeam spectrum) every pulsar was found with the same sigma, to ~1%.  It
   also allows the shorter, faster FFTs of `-nonorm` (except for `-zmax 0`, which keeps
   2048).  Use `-median` for the old behavior.  Other `.fft` files, and rednoised ones
   that fail the check, still use block medians (the latter with a note saying why).
 * New `-perfinfo` details: `accelsearch` and `coherentsearch` now also print the paths
   of the libpresto and FFTW libraries actually loaded, which shows an old install that
   wins on `LD_LIBRARY_PATH`, and `-perfinfo` no longer needs an input file (with none, it
   just reports and exits).  New `tests/accelsearch/bench_preflight.sh` checks, before a
   benchmark, that each binary loads its own libpresto and the expected FFTW, that the
   FFTW wisdom is current (`makewisdom -check`), and that the machine is quiet;
   `profile_accel.sh` now runs it first.
 * **Rerun `makewisdom` after updating.**  `accelsearch` now picks its correlation FFT
   lengths from a new, measured list (`next_good_fftlen()`): powers of 2, plus the
   7-smooth lengths that beat the next power of 2 on current Xeons.  With 1 thread it is
   0.3-3.5% faster for typical searches and 6-10% for long kernels (e.g. `-zmax 400`), with
   identical candidates.  `makewisdom` now plans exactly the transforms `accelsearch` makes
   for every one of those lengths (the out-of-place inverse had never had wisdom).  Without
   fresh wisdom, `accelsearch` re-measures each new length on every run, which costs more
   than the new lengths save.  The new `makewisdom -check` asks FFTW whether the existing
   wisdom covers them all (exit status 0 if so).
 * New `accelsearch -nonorm` option: for `.fft` files already normalized by `rednoise`,
   or for `.dat` input (which `accelsearch` FFTs and dereddens itself),
   the search skips its per-block median normalization and uses the powers as they are,
   which removes the scatter that the ~1000-bin block medians add to the powers and sigmas.
   Candidate optimization still uses its local-power normalization.  `accelsearch` checks
   the file as `coherentsearch` does.  The check is now shared, in libpresto
   (`check_fft_normalization`), and both programs now stop with an error, rather than
   warn, when the noise scale is off by more than 2x (nearly every trial would pass the
   threshold, so the search would be useless and could exhaust memory).  Between 10% and 2x
   they still warn.  With no block median to feed, `-nonorm` also lets searches with small
   kernels (roughly `-zmax` up to ~150) use 1280-point instead of 2048-point fundamental
   FFTs: 0-4.5% faster for acceleration searches, 4-17% for `-wmax 200` jerk searches
   (`-zmax 0` keeps 2048, which is ~3% faster there).
 * `accelsearch` is 15-23% faster with 1 thread, in the conda-forge packages too, with
   byte-identical ACCEL files.  Two changes to the harmonic sums: each stage now adds all
   of its subharmonics and runs the threshold scan row by row while the row is in cache
   (`add_search_ffdotpows`), and the gather that adds a subharmonic row uses a vector
   load plus a lane permute instead of a scalar loop (AVX2 or AVX-512, picked at run
   time on baseline x86-64 builds such as conda-forge's, and NEON on aarch64).  Measured
   on the Ter5 test data: `-zmax 200 -numharm 8` 20.6 to 17.6 s and `-zmax 50 -wmax 200
   -numharm 8` 103 to 86 s on a Sapphire Rapids Xeon (conda-forge-like `-march=nocona`
   build), and 44.0 to 37.1 s and 185 to 153 s on a Skylake-SP Xeon (`-march=native`:
   15-23% faster on both).  `-perfinfo` reports which gather kernel runs.  The runtime
   CPU dispatch that `coherentsearch` uses moved to `include/simd_dispatch.h`
   (`-DPRESTO_NO_DISPATCH`, or the old `-DCS_NO_DISPATCH`, turns it off), and the new
   test `tests/test_accel_gather.py` checks every gather kernel against the scalar one.
   The `-otheropt` flag now affects only in-memory searches.

## Version 6.3.2:
 * **A speed release for `accelsearch`**, following v6.3.1's for `coherentsearch`.  With
   one thread (the usual way to run it, one search per DM trial) it is 1.3-1.4x faster in
   the conda-forge packages, and multithreaded runs now scale (8 threads: ~5.5x faster
   than one).  Results are unchanged.
 * `accelsearch` now runs threads over blocks of the spectrum: each thread searches a whole
   block (fundamental, subharmonics, harmonic sums), and the blocks' candidates are added
   in order, so ACCEL files are byte-identical to before for any `-ncpus`.  Before, the
   threads split many small loops within each block, so 8 threads gave only ~1.4x.  Now,
   for `-zmax 200 -numharm 8` on a 16-core Sapphire Rapids Xeon (`-march=native`), 1, 2,
   4, 8 and 16 threads take 18.6, 9.9, 5.4, 3.4 and 4.6 s (before: 20.5, 16.7, 14.8, 14.0
   and 15.6 s).  It is also faster with 1 thread, because the FFTW plans and buffers are
   now made once instead of on every call: 9-11% for acceleration searches and 2% for
   jerk searches on that machine, and ~5% on a Skylake-SP Xeon.  `read_wisdom()` now
   does nothing after its first call, so tools no longer print its warnings twice.
 * `accelsearch` is 1.2-1.45x faster.  Its threshold scan (`search_ffdotpows`) took
   20-30% of a run and now takes 2-6%: a vectorized pass first counts the powers above
   the cutoff in each (w, z) row, in parallel over rows, and only rows with hits go
   through the scalar candidate code.  Measured with 1 thread on the Ter5 test data
   (`-zmax 200 -numharm 8`, and `-zmax 50 -wmax 200 -numharm 8`): 28.2 to 22.6 s and
   131 to 102 s on a Sapphire Rapids Xeon, and 57.8 to 46.7 s and 243 to 189 s on a
   Skylake-SP Xeon (`-march=native` builds: 26.5 to 20.5 s, 123 to 94 s, 57.5 to 40.7 s and
   254 to 174 s).  ACCEL files are unchanged.  Candidates are now also the same for any
   `-ncpus`; before, with more than one thread they depended on the order the threads
   found them in.
 * `accelsearch` is 1.3-1.5x faster when built with gcc outside a conda environment
   (e.g. with a system compiler).  gcc's `-O2` vectorizes only "very cheap" loops, which
   left the correlation loops in `subharm_fderivs_vol` scalar; `meson.build` now adds
   `-ftree-vectorize`.  conda and conda-forge builds already got it from conda's `CFLAGS`
   and are unchanged.  Measured with 1 thread on the Ter5 test data (`-zmax 200
   -numharm 8`): 39.9 to 27.1 s on a Sapphire Rapids Xeon, 73.6 to 57.4 s on a Skylake-SP
   Xeon.  ACCEL files are unchanged.

## Version 6.3.1:
 * **A speed release for the conda-forge packages.**  `coherentsearch` picks
   AVX2/FMA or AVX-512 versions of its hot kernels at run time, making it 1.2-1.35x faster
   on x86-64 Linux packages, and `accelsearch` and `coherentsearch` have a new `-perfinfo`
   flag.
 * `coherentsearch` is 1.2-1.35x faster in builds for a baseline x86-64 CPU, such as the
   conda-forge packages.  Its two hot kernels are now also compiled for x86-64-v3
   (AVX2+FMA) and x86-64-v4 (AVX-512), and the best version for the CPU is picked when the
   program starts.  The v4 kernels are used only on CPUs with AVX512_VBMI2 (Ice Lake,
   Sapphire Rapids, Zen 4 or newer): on Skylake-SP and Cascade Lake, 512-bit vectors lower
   the clock so much that they are slower than the baseline.  Measured on the Ter5 test
   data with 1 thread: 11.05 to 8.17 s on a Sapphire Rapids Xeon (v4), and 21.42 to 18.09 s
   on a Skylake-SP Xeon (v3).  Results are byte-identical.  This needs ifunc support, so
   it applies to Linux x86-64 builds; builds that already target AVX2 (e.g.
   `-march=native`) are unchanged, and `-DCS_NO_DISPATCH` turns it off.
 * New `-perfinfo` flag for `accelsearch` and `coherentsearch`.  It prints what decides
   their speed: the CPU, the SIMD kernels in use, the compiler and build target, OpenMP
   threads, `OPENBLAS_NUM_THREADS`, and the FFTW version and whether its wisdom was found
   and accepted.  This comes from a new libpresto function, `print_perfinfo()`.

## Version 6.3.0:
 * **The polyco-folding release.**  `prepfold` can fold long raw-data searches with tempo2
   polycos (`-usepoly`, automatic past 2 hr) instead of a cubic topocentric fit that
   drifts by turns over a day, and `prepfold_multi` can fold with polycos too, so one pass
   over the data gives TOAs for many pulsars (e.g. a whole globular cluster).
   `get_TOAs.py` can time searched folds (`-u`).  Also: `accelsearch` works on FFTs with
   2^31 or more bins (PR #233), `-rlo`/`-rhi` are honored, and known-pulsar matching
   works when the beam size is missing.
 * `prepfold_multi` can now fold with tempo2 polycos, so it can make TOAs for many
   pulsars (e.g. those in a globular cluster) in one pass over the raw data.  The
   candidate file takes a new `par` column: a candidate with a par file is folded with
   polycos made from it, exactly as `prepfold -par` would fold it, and is named
   `PSR_<name>` by default.  With a `par` column the `DM` and `p`/`f` columns become
   optional, and `-` in any column means "not given" (a par-file candidate with no DM
   uses the polyco DM).  New options: `-timing` (a flag here; it sets the same no-search
   flags as `prepfold -timing` and needs a par file for every candidate), `-usepoly`
   (and the automatic switch to polycos for folds longer than 2 hr, which replaces the
   old warning), `-absphase` and `-debug`.  Each candidate has its own polycos, so polyco
   and ordinary candidates can be mixed in one file, and the folds still run in parallel.
   On the Terzan 5 test data, one `-timing` run detects Ter5 A, C, N and O and matches
   the four single `prepfold -timing` folds field for field, in 67 s against 117 s for
   the four.  `prepfold_multi` now also refuses the single-candidate `prepfold` options
   (`-p`, `-dm`, `-par`, `-psr`, `-bin`, ...), which its parser accepted and the shared
   code then silently used.
 * The polyco routines (`polycos.c`) keep their polycos in a `polycoset` struct, used
   through new `getpoly_set()`/`phcalc_set()`/`free_polycoset()` (`getpoly()` and
   `phcalc()` still work, on a default set), so several pulsars' polycos can be used at
   once and from several threads.  There is no longer a limit of 500 polyco sets.
   `make_polycos()` no longer calls `chdir()` (which changes the directory of every
   thread) to run tempo2.  Also fixed a stack overflow when reading more than 30 binary
   polyco sets, and a buffer overflow for polycos with more than 15 coefficients.
 * Fixed `prepfold -phs` with polycos (`-par`, `-timing`, `-polycos`, `-usepoly`): the
   phase offset was applied only to the first block of data.
 * `prepfold` can now fold raw-data (filterbank, PSRFITS or subband) candidates with tempo2
   polycos rather than with `bary2topo()`, which converts the barycentric fold parameters
   to topocentric ones with a cubic fit.  The Earth's rotation makes that fit fail for long
   observations: for a 2-ms pulsar the phase error is ~0.002 turns at 2 hr, ~0.1 at 8 hr
   and ~3 turns at 20 hr.  The new `-usepoly` flag writes the candidate's barycentric
   F0/F1/F2 (plus a BT orbit for `-bin`), with PEPOCH at the barycentric start epoch, to
   `<outfile>.pfd.par`, makes `<outfile>.pfd.polycos` from it with tempo2, and folds with
   those as for `-par`.  This happens automatically for observations longer than 2 hours
   when `tempo2` is on the `PATH`.  The plot shows the topocentric period at the start of
   the observation and the best barycentric period (the search's topocentric offsets
   mapped back).  On the Terzan 5 test data, `-usepoly` and `bary2topo()` folds give
   TOAs that agree to < 0.35 us.  On a synthetic 20-hr MeerKAT observation of a 20-ms
   pulsar, the polyco fold's reduced chi^2 is 62.8, against 12.0 with `bary2topo()`.
 * `get_TOAs.py` has a new `-u`/`--unadjusted` option, which times a fold with the
   parameters it was folded with (or its polycos), ignoring any best-fit p/pdot from a
   `prepfold` search, so folds made without `-nosearch` can be timed.  It now uses a fold's
   `.polycos` file whenever it has one, so `-usepoly` candidate folds are timed with their
   polycos rather than (wrongly) with the topocentric period from the `.bestprof`.  It no
   longer fails on raw-data `-psr` folds, which have no polycos.
 * Fixed `get_psr_from_parfile()` leaving the pulsar name unterminated (printing as
   garbage) for par-file names of 12 or more characters, and crashing on a `PSRJ` line
   with no name.
 * Fixed `accelsearch` candidate optimization for FFTs with 2^31 or more bins (PR #233,
   thanks to Aaron Pearlman).  `corr_complex()` took the number of bins as an `int`, so
   jerk (`-wmax`) optimization exited with "'numdata' = 0 (out of bounds)", and
   `rz_interp()`/`rzw_interp()` truncated the integer frequency, which gave wrong
   (usually zero) powers at Fourier frequencies above 2^31 for all optimizations.  The
   bin indices in that path are now `long`.  The `nextbin` output of `corr_rz_plane()`,
   `corr_rz_interp()` and `corr_rzw_vol()` is now `long *` too (fixing `explorefft` and
   `quicklook` on such FFTs), and the Python `corr_rz_plane()`/`corr_rzw_vol()` wrappers
   accept a 64-bit `startbin`.  `corr_rz_plane()` and `corr_rzw_vol()` now exit with a clear
   error, rather than a failed allocation, if `fftlen` is too short for the kernel.  The
   unimplemented `corr_rzw_interp()` prototype is gone from `presto.h`.
 * Fixed known-pulsar matching (`accelsearch`, `coherentsearch`, etc.) never finding any
   pulsar when the `.inf` beam diameter is 0, as it is for data from PSRFITS files without
   `BMIN` (e.g. MeerKAT's).  The matching now uses a 1-degree radius (twice a default
   30-arcmin beam) when no beam is given.  Otherwise the radius drops from 10 to 4 beam
   diameters, so large beams no longer match pulsars many degrees away.  A faulty RA
   pre-check (no cos(dec) factor, no wrap at 0h) that hid pulsars inside the matching
   radius at high |dec| or near RA 0h is gone.  The PSRFITS reader
   also estimates a missing `BMIN` from the telescope's dish size and the observing
   frequency, falling back to 30 arcmin for unknown telescopes.
 * Fixed `accelsearch` and `search_bin` silently ignoring `-rlo` and `-rhi` (issue #232).
   Because `-flo` and `-fhi` have defaults, they always took precedence.  Now `-rlo`/`-rhi`,
   when given, override `-flo`/`-fhi`; searches that use only the Hz bounds are unchanged.

## Version 6.2.0:
 * **The coherent harmonic-summing search release.**  The new `coherentsearch` (with its
   sifter, `coherent_sift.py`) searches for slow pulsars with narrow pulses far more
   sensitively than incoherent harmonic summing.  Also: plots from `prepfold`, `rfifind`
   and `coherentsearch` work with long output names, Python >=3.12 is now required, and
   the build uses `pkgconf`.
 * **New program `coherentsearch`**: a coherent harmonic-summing search of normalised
   (e.g. `rednoise`d) `.fft` files, ported to C from CoherentSearch.jl (Ransom 2026,
   [arXiv:2610.11749](https://arxiv.org/abs/2610.11749)).  For every trial frequency it
   interpolates each harmonic's complex amplitude exactly, inverse-FFTs the harmonic
   stack into a pulse profile and scores it with boxcar matched filters, so it is far more
   sensitive than incoherent summing to slow pulsars whose power is spread over dozens of
   harmonics.  Harmonic decimation (`-maxdecim`) also folds fewer harmonics at multiples
   of each trial, for almost nothing extra.  It has no acceleration search.
   - Candidates go to `<input>.cohout` (the format CoherentSearch.jl writes), labelled
     when they match a known pulsar near the pointing (PRESTO's pulsar database, as in
     accelsearch).  Progress and a summary of the search and of each sifting step go to
     stdout, in accelsearch's style.
   - `-ncpus` searches in parallel, with output identical for any thread count.  It
     defaults to 1, so that many DMs can be searched at once instead.
   - `-plot` draws the candidates' pulse profiles to PostScript and, if Ghostscript is
     available, PNGs.  `-replot` redraws them from an existing `.cohout`, and `-rewrite`
     re-labels known pulsars in one in place (including files CoherentSearch.jl wrote)
     without searching, reading only the `.inf`.
   - Comb-like candidates, whose profile is dominated by one high harmonic (usually a
     bright pulsar landing on a high harmonic of a slow trial), are dropped and counted
     unless `-noperiodic` is given.
   - `-deep` runs the paper's deep pass for slow pulsars with very narrow pulses
     (`-nharms 120 -maxdecim 12 -hifreq 5`, any of which can still be given) into
     `<input>_deep.cohout`.  Run after a default search, it drops candidates harmonically
     related to stronger ones in that search's `.cohout`.
   - It warns if the input does not look normalised (from the median power of bins
     10000-19999).
   - `makewisdom` now plans its FFTs too, which makes them ~1.8x faster: **re-run
     `makewisdom` after upgrading.**
   On the synthetic test file its output is byte-identical to the Julia code's;
   `tests/test_coherentsearch.py` pins every stage to numbers from the Julia package, and
   the weekly real-data tests check it on Terzan 5 (Ter5A, C and N) and on the slow Parkes
   pulsar J1020-6026.
 * **New script `coherent_sift.py`** (ported from CoherentSearch.jl's
   `sift_candidates.py`): sifts `.cohout` files across DMs and, optionally, many
   observations.  It groups each signal's detections, flags harmonics, known pulsars,
   deep-pass signals and edge-peaked or broadband (RFI-like) ones, ranks the rest by
   pulsar-likeness, and can write a self-contained HTML summary.
 * **Python >=3.12 is now required** (`requires-python` in `python/pyproject.toml`, and
   the conda recipe).  NumPy, SciPy, astropy and matplotlib already follow SPEC 0, which
   retired 3.11 in October 2025.
 * **`prepfold` and `rfifind` plots work with long output names.**  PGPLOT keeps only
   the first 90 characters of a plot's file name and silently drops the rest, so a long
   `-o` path (or a deep output directory) wrote the `.ps` under a truncated name, or
   failed outright when the truncated name was a directory.  Such plots are now drawn to
   a short temporary file and moved into place (`pgplot_device()` in `misc_utils.c`),
   as are `coherentsearch`'s.  `cpgstart_ps()` (used by `window`, `psrorbit` and
   `plotbincand`) no longer overflows a 100-byte stack buffer on long names.
 * The build uses `pkgconf` instead of the deprecated `pkg-config` (pixi environment and
   conda recipe).
 * `README.md` now recommends `export OPENBLAS_NUM_THREADS=1` when running many PRESTO jobs
   at once: GSL loads OpenBLAS, which starts (and briefly spins) a thread per core in every
   process although PRESTO never uses it.  The pixi environment sets it.
 * `comp_psr_to_cand()` (the known-pulsar check behind accelsearch's candidate notes) no
   longer caches the observation's position keyed on the `infodata` pointer, which would
   have matched every file after the first against the first file's position whenever a
   caller reused one `infodata` for several files.  accelsearch was not affected (one file
   per run).

## Version 6.1.2:
 * **A performance and bug-fix release.**  `accelsearch` is ~2.4x faster on x86-64
   conda-forge builds.  An out-of-bounds read in the rfifind-mask code could change which
   channels were masked (most often on macOS), and `single_pulse_search.py` produced
   spurious events or blank chunks from zero-variance blocks.  `presto.filterbank` now
   handles 1/2/4-bit and signed 8-bit files, and CI gained sanitizer, unsigned-char and
   weekly real-data jobs.
 * **`accelsearch` is ~2.4x faster on x86-64 conda-forge builds** (and any build without
   hardware FMA, such as the default `-march=nocona`): `-zmax 200` on the Terzan 5 test
   data went from 73 to 30 s, and a jerk search (`-zmax 50 -wmax 200`) from 297 to 126 s.
   The inner loops of `subharm_fderivs_vol()` (`accel_utils.c`) called `fmaf()` explicitly;
   without FMA hardware each call is a slow, exact-rounding libm routine that also blocks
   vectorization, and they took ~70% of the run time.  They are now plain multiply-adds,
   which the compiler still fuses into FMA instructions where the CPU has them.  Results are
   byte-identical.  ARM builds (always FMA) and `-march=native` builds were not affected.
 * CI now also builds on linux-64 with **AddressSanitizer and UndefinedBehaviorSanitizer** and
   runs the test suite under them on every push.  Its first run found only that
   `chkfread()`/`chkfwrite()` passed NULL to `fread()`/`fwrite()` for zero-length transfers
   (e.g. prepfold's `.pfd` P-dot list with `-nopdsearch`); they now return early.  The
   real-data search and prepfold suites are also clean under the sanitizers (after making
   the `reader_equiv_check` test helper grow its buffer geometrically: growing it one
   block per `realloc()` was quadratic under ASan and took over 30 minutes).
 * Fixed an out-of-bounds read in the rfifind-mask code (`merge_no_dupes()` in `mask.c`)
   that could change **which channels get masked**.  When a mask zaps no channels for the
   whole observation (common), merging in each interval's channels read the int just before
   the output buffer, and that garbage value decided whether the interval's bad channels
   were masked.  Linux usually got the right answer by luck; macOS often did not, so masked
   folds and dedispersions of raw data differed run to run.  Every program that applies a
   `-mask` to raw data was affected (prepdata, prepsubband, prepfold, mpiprepsubband).
   Found by the new real-data CI, then located with valgrind.  Also fixed an uninitialized
   read of the binary-phase field when parsing tempo2 polycos (`getpoly()` in
   `polycos.c`), which did not affect results.
 * `single_pulse_search.py` now skips blocks with no variance (data dropouts, padding, or
   fully masked intervals), with or without `-b`.  It used to divide them by their ~zero
   standard deviation: exact zeros gave NaNs, which silently blanked the search of the whole
   surrounding 8000-sample chunk, and rounding residuals (more common on macOS) were
   amplified into many spurious wide pulses.  On the Terzan 5 test data (~6% dead blocks)
   macOS found ~8x as many events as Linux; now both find the same.  Found by the new
   real-data tests.
 * **Weekly real-data tests in CI** (`.github/workflows/realdata.yml`, `pixi run
   test-realdata`), on linux-64, linux-aarch64 and osx-arm64.  They use the 173 MB Terzan 5
   GBT PSRFITS file, which now lives on the repo's `test-data-v1` GitHub release rather
   than in git; `tests/prepfold/get_test_data.sh` fetches it and checks its SHA-256.  The
   new `tests/test_realdata_search.py` runs rfifind, prepsubband, realfft, rednoise,
   accelsearch, sifting, prepfold and single_pulse_search.py.  It checks Ter5A and Ter5N
   against the Doppler-shifted frequencies and accelerations their timing solutions
   predict, and checks that Ter5A's single pulses are phase-locked to its ephemeris at its
   DM.  The task then runs the existing prepfold and prepfold_multi regression suites.
 * `binary_psr` methods taking an MJD (`calc_anoms`, `most_recent_peri`, `calc_omega`,
   and so everything built on them) now accept NumPy scalars such as `np.float64`, which
   used to raise `TypeError`.
 * `presto.filterbank` now reads and writes **1-, 2- and 4-bit** SIGPROC filterbank files,
   such as the 4-bit `GBT_Lband_PSR.fil` from the tutorial.  Samples unpack to `uint8`, and
   new `pack_bits`/`unpack_bits` helpers use the SIGPROC order (first channel in the lowest
   bits) that PRESTO's C reader expects.  On `GBT_Lband_PSR.fil` the Python and C readers
   agree on every sample, and rewriting the file reproduces its data bytes exactly.  New
   tests check 1/2/4-bit files channel by channel against both readers and run the
   synthetic-pulsar search at each depth.
 * `presto.sifting`'s "loglin" plot axis scale works again.  It raised `TypeError` on
   current matplotlib (it called `ScaleBase.__init__` without its required `axis`, and its
   transforms overrode `transform()` instead of `transform_non_affine()`), and with
   matplotlib 3.11 importing `sifting` warned about the `axis` constructor parameter, which
   is removed in 3.15.  Now works and is warning-free on matplotlib 3.10 and 3.11.  Also
   replaced two `is "log"` string comparisons (a SyntaxWarning on Python 3.14) with `==`.
 * `presto.filterbank` now honors the SIGPROC `signed` header key: signed 8-bit files read
   (and write) as `int8` instead of being misread as `uint8`, matching PRESTO's C readers.
 * CI also builds and tests on linux-64 with `-funsigned-char`, so code that assumes plain
   `char` is signed (it is unsigned on aarch64) fails on x86 too.
 * Fix reading SIGPROC filterbank files whose header strings (`rawdatafile`, `source_name`)
   are longer than 80 characters.  The reader used to stop on such a string without
   consuming it, lose its place in the header, and exit with "unknown parameter: ERROR".  A
   long `rawdatafile` path is enough to trigger it.  Strings up to 4096 characters are now
   read in full and truncated to fit, and an 80-character string no longer writes one byte
   past the reader's buffer.  Found by the new pipeline tests on macOS CI.
 * New end-to-end pipeline tests (`tests/test_pipeline_synthetic.py`, run by CI): a
   synthetic dispersed pulsar (23.4567 Hz, 10% duty cycle, S/N 12, DM 50), written to a
   filterbank by the new `tests/synthpulsar.py`, must be found at the right frequency, DM and
   significance by prepdata/prepsubband, realfft, rednoise, accelsearch and prepfold. The same
   file checks that 8-bit, signed 8-bit, 16-bit and 32-bit-float filterbanks are read back
   exactly; the signed case is a permanent regression test for the aarch64 signed-char bug.
 * **Continuous integration is back**: GitHub Actions (`.github/workflows/ci.yml`) builds
   PRESTO in the pixi environment and runs `pixi run test` on linux-64, linux-aarch64 and
   osx-arm64 for every push and pull request.  `pixi.toml` gains linux-aarch64, takes ERFA
   from conda-forge's `liberfa`, installs `tempo2` on every platform, adds `hypothesis` (for
   the fftfit tests), and its `test` task now runs an explicit list of the known-good tests.
   `tests/test_binary_calcs.py`, previously a plotting demo, now checks the B1913+16
   velocity curve against its closed form and PRESTO's C orbit delays against `binary_psr`.
 * conda-forge now builds `presto-pulsar` natively for **linux-aarch64** and **osx-arm64**
   (starting with v6.1.1), alongside linux-64 and osx-64, so Apple Silicon no longer needs
   Rosetta 2.  `README.md`, `INSTALL.md`, `RELEASE.md` and `ROADMAP.md` updated to match.

## Version 6.1.1:
 * **A bug-fix release.**  `prepfold -accelcand` folded jerk (`-wmax`) candidates with the
   wrong frequency and f-dot whenever `-start` was nonzero, and signed 8-bit SIGPROC data
   would have been misread on aarch64 (ahead of adding linux-aarch64 and osx-arm64
   conda-forge builds).  Plus a few documentation corrections.
 * Bug fix (#231): `prepfold -accelcand` with a nonzero `-start` shifted the candidate's
   frequency to the new fold start using only `fd` (`f += fd*dt`), ignoring the jerk.  For
   `-wmax` candidates it now propagates both `f` and `fd` correctly
   (`f += fd*dt + fdd*dt^2/2`, `fd += fdd*dt`).  Candidates with `w = 0` are unaffected.
 * Bug fix: signed 8-bit SIGPROC filterbank data (`signed = 1` in the header) was read
   through a plain `char *`, which is *unsigned* on aarch64 (linux-aarch64 and Apple
   Silicon), so negative samples would have come back as 128-255.  It now uses
   `signed char`.  x86 builds were unaffected.
 * `INSTALL.md` said Python >=3.8 in one place while `python/pyproject.toml` requires >=3.9;
   corrected.  Raising the minimum properly (to 3.12, in step with SPEC 0 and the
   NumPy/SciPy/astropy stack) is now a `ROADMAP.md` item for the next release.
 * Doc fix: `README.md`, `INSTALL.md` and `RELEASE.md` claimed conda-forge builds for
   **osx-arm64**, which do not exist -- the feedstock currently renders only linux-64 and
   osx-64, so Apple Silicon runs the osx-64 package under Rosetta 2.  Every dependency
   (pgplot, tempo2, liberfa, ...) *is* available for osx-arm64, so this is a feedstock
   configuration gap rather than a real obstacle, and worth fixing there.  Also dropped two
   stale notes saying tempo2 has no osx-arm64 conda-forge build; it has had one since
   2026-08-19.

## Version 6.1.0:
 * **A changed default for how birdies are zapped, a long-standing f-fdot optimizer bug
   fixed, and the first release since PRESTO landed on conda-forge.**  Zapped Fourier bins are
   now replaced by noise rather than by a constant amplitude, which does change search results
   on any zapped data.  The f-fdot candidate optimizer has been sizing its interpolation
   kernel from a scaled coordinate since 2001 -- which turns out not to have cost anyone
   candidates, for the reasons spelled out below, but did mean `presto.maximize_rz()`,
   `explorefft` and `quicklook` under-reported power at high `|z|`.  Red noise removal became
   shared `libpresto` code, with new `rednoise -inplace` and `realfft -rednoise` modes.  And
   the docs now point most people at `conda install -c conda-forge presto-pulsar`.  See the
   bullets below for the individual changes.
 * `tests/test_presto_python.py` gained a "Fourier f-fdot (r, z) maximization" section
   covering `presto.maximize_rz()` and `presto.maximize_rz_harmonics()` at large `|z|`, so a
   future change that mis-sizes the interpolation kernel gets caught.  Verified to fail
   against the pre-fix code and to pass after it, with better than 10x headroom on every
   tolerance.
 * `README.md` and `INSTALL.md` now lead with **installing from conda-forge**
   (`conda install -c conda-forge presto-pulsar`, or `pixi add presto-pulsar`) as the
   recommended route for most people, with building from source presented as the alternative
   for developers and for anyone who needs MPI or a `-march=native` build.
 * `conda-recipe/` and `RELEASE.md` updated now that
   [`conda-forge/presto-pulsar-feedstock`](https://github.com/conda-forge/presto-pulsar-feedstock)
   exists: the feedstock's recipe is authoritative, the in-tree copy is explicitly just a
   reference, and version bumps now go through conda-forge's autotick bot (with a manual
   feedstock PR as the fallback).
 * `sifting.DM_re`, the regular expression that pulls the DM out of a candidate filename, now
   accepts **2 *or* 3 digits** after the decimal point, and requires the number to follow
   `_DM` and to be positive.  The old pattern accepted exactly 2 digits, so it silently
   truncated 3-decimal DMs.  `read_candidates()` now also gives a clear error rather than an
   `AttributeError` when a filename has no recognizable DM.
 * `examplescripts/ACCEL_sift.py` gets its DM list from `sifting.DM_re` instead of splitting
   filenames on `"DM"` and `"_"` at fixed positions.  The old approach needed a special case
   for short (segmented) searches, and still died with a `ValueError` on any naming it had not
   anticipated.  Also dropped the python-2 `from builtins import map` shim and an unused
   `itemgetter` import.
 * **`single_pulse_search.py` no longer skips samples at the end of a time series** (reported
   by Francesco Coti Zelati, issue #229).  It searched only whole `chunklen` chunks of a whole
   number of detrending blocks, so up to 7999 valid samples at the end of every `.dat` file
   went unsearched.  It now reads every valid sample, folds the leftover samples into the
   final detrending block (so every block stays at least `detrendlen` long and the block
   statistics remain just as reliable as before), and searches a final, partial chunk in a
   zero-padded work buffer.  Output for data whose length was already an exact multiple of
   `chunklen` is unchanged, bit for bit.  Time series shorter than three detrending blocks are
   now skipped with a message instead of dying in the block statistics.
 * `accelsearch` bug fix: the HIGHACC refinement in `max_rz_arr()` and
   `max_rz_arr_harmonics()` sized its interpolation kernel from the internal, `ZSCALE`-divided
   `z` rather than from the physical Fourier f-dot (reported by Francesco Coti Zelati, issue
   #230).  That left the kernel up to ~2.5x too narrow in half-width, truncating the
   acceleration response at large `|z|`.  The fraction of a signal's true power that the
   optimizer recovered, before and after the fix, on noiseless injected signals:

   ```
       |z|      50     100     125     150     175     200     300     400
       old   0.9994  0.9957  0.9858  0.9094  0.7171  0.5995  0.3691  0.2765
       new   0.9998  0.9996  0.9995  0.9995  0.9994  0.9994  0.9993  0.9993
   ```

   **Those numbers look alarming, but nobody's searches were less sensitive because of this,**
   which is worth spelling out.  The sigma and summed power that `accelsearch` reports come
   from the incoherent power of the f-fdot search plane, which `optimize_accelcand()` never
   recomputes; and `cand->pows`, the one array that does receive the optimizer's power, is
   written at every call site and never read anywhere.  Re-running a search on an injected
   z=200 candidate before and after the fix gives an identical sigma (11.77), an identical
   summed power (90.30) and an identical (r, z), with only the coherent power moving, from
   93.41 to 94.05.  Coherent power in turn only matters to `sifting`, as an alternative way
   for a `numharm = 1` candidate to survive the threshold cut.

   Where the bug *did* show through is the routines that hand the optimized power straight
   back to the caller: `presto.maximize_rz()` in python, and the interactive `explorefft` and
   `quicklook`, all of which reported far too little power above `|z|` of about 150.

   The bug is an old one.  It dates to 2001 (commit `a18cd94`, which switched the f-fdot
   optimizer from `solvopt` to the Numerical Recipes `amoeba`); the line it replaced used the
   physical `zin` and was correct, and the replacement substituted the simplex's internal
   `z/ZSCALE` coordinate for it.  `max_rz_arr_harmonics()` inherited the same pattern when it
   was added in 2017, and the v6.0.0 amoeba-to-GSL rewrite carried it over verbatim.
 * **SIGPROC filterbank bug fix: declinations between 0 and -1 degrees lost their sign**
   (reported by ShiJie Gao, issue #228).  A header `src_dej` of `-1214.966` (i.e.
   -00:12:14.966) was read as *+*00:12:14.966, because the sign was applied only to the
   degrees field, which is zero for such positions.  The sign now moves to the
   most-significant nonzero field, which is what `dms2rad()` and `ra_dec_to_string()` expect
   and what the rest of PRESTO (`deg2dms()`, `hours2hms()`, `ra_dec_from_string()`) already
   did.  This affected the position `readfile` printed *and* the barycentering of any SIGPROC
   file with such a declination.
 * **Changed default: zapped Fourier bins are now filled with noise, not a constant.**
   `zapbirds`, `simple_zapbirds.py`, and `accelsearch -zaplist` used to replace every bin of a
   zapped region with the same amplitude (the square root of the local mean power).  That gives
   the region *zero* scatter, which badly distorts the local power statistics that everything
   reading the FFT afterwards normalizes against -- harmful whenever the zapped region is not
   very small.  The zapped bins are now replaced by powers drawn from a chi-squared distribution
   with 2 degrees of freedom (what pure noise powers follow), scaled so their mean matches the
   local mean power, with uniformly random phases, leaving the region statistically
   indistinguishable from its surroundings.  **This changes search results on any data whose FFT
   is zapped.**  The replacement noise is drawn from a fixed seed, so zapping a given file with
   a given birdie list is still repeatable, but results will not match those from PRESTO 6.0.1
   or earlier.  Pass `-constamp` (`zapbirds`) or `--constamp` (`simple_zapbirds.py`) to get the
   old constant-amplitude behavior back.
 * `zapbirds` measures the local power level only *outside* the zapped region now.  Its
   high-side window used to start 100 bins *below* the top of the region, so up to half of it
   was contaminated by the very birdie being zapped.  Both windows now sit 100 bins clear of the
   region, and whichever side(s) fall inside the file are used.
 * `zapbirds` bug fix: birdies within ~300 bins of DC were silently not zapped at all (the
   routine gave up when it could not measure a power level *below* the region).  Such birdies
   are now zapped using the level measured above them.
 * `zapbirds` bug fix: `get_rawbins()` was declared as taking an `int *` in `zapbirds.c` but
   defined as taking a `long *`, so it wrote 8 bytes into a 4-byte stack variable on every call
   in the interactive mode.
 * New module **`presto.observatories`**, holding the telescope-name to two-character ITOA
   observatory code table that `barycenter()` needs, plus `telescope_to_tempocode()` and
   `obscode()` lookups.  It mirrors `telescope_to_tempocode()` in `misc_utils.c` (which is not
   wrapped for python) and replaces three separate hand-maintained copies of that mapping: the
   `scopes` dict in `simple_zapbirds.py` and the `if/elif` chain in
   `presto.presto.bary_to_topo()` (a third copy went away with `presto.singlepulse`, below).
   The `if/elif` copies knew about only 4-5 telescopes each and used `EB` for Effelsberg where
   the C code uses `EF`; the shared table covers all 22 names that PRESTO knows about.  Note that
   these are *not* the one-character TEMPO ids or tempo2 site names that `polycos.py` uses.
 * **Removed the `presto.singlepulse` subpackage** and the three scripts that depended on it
   (`make_spd.py`, `plot_spd.py`, `rrattrap.py`).  It turns out the subpackage was never
   actually installed (`python/presto/meson.build` listed individual files and never picked up
   the subdirectory), so those scripts have been dying with `ModuleNotFoundError` for some
   time, and the code behind them had bit-rotted further than that: stale `psr_utils` constant
   references and an out-of-date `barycenter()` call signature.  Rather than resurrect code
   that nobody appears to have been able to run, it is removed; if you want it back, please
   open an issue and it can be restored and fixed up.  Single-pulse *searching*
   (`single_pulse_search.py`) and plotting (`waterfaller.py`) are unaffected.
 * `presto.presto.bary_to_topo()` no longer passes a stale array-length argument to
   `barycenter()` (it still needs a rewrite for its `numpy.linalg.old` import).
 * `simple_zapbirds.py` now parses its command line with `argparse` (hence `--constamp` and a
   real `-h`); its positional arguments are unchanged.  The file was also `ruff format`ted and
   its py2 `builtins` imports dropped; its `scopes` table is kept as a readable grid (and is
   noted as a duplicate of `telescope_to_tempocode()` in `misc_utils.c`).
 * `INSTALL.md` and the top-level `meson.build` comments now document what the build flags
   actually buy: `buildtype=release` (`-O3`) is no faster than the default `debugoptimized`
   and loses the debug symbols, while `-Dc_args=-march=native` makes `accelsearch` roughly
   1.5-2x faster on a CPU with AVX2/FMA -- for local builds only, since such binaries will
   not run on older machines and their results differ at the roundoff level.
 * **Red noise removal is now a `libpresto` routine** rather than code living inside the
   `rednoise` program.  `deredden()` (in-core) and `deredden_file()` (streaming, and able to
   work in place) are declared in `misc_utils.h`.  The near-duplicate `deredden()` that lived
   in `accel_utils.c` was removed in favor of the shared one; `accelsearch` results on `.dat`
   input are unchanged.
 * `rednoise` gained **`-inplace`**, which whitens the input `.fft` in place and then renames
   it to `<root>_red.fft` (writing the usual `<root>_red.inf`).  That halves both the disk
   space and the I/O the operation needs, at the cost of destroying the original `.fft`.
 * `realfft` gained **`-rednoise`** (plus `-startwidth`, `-endwidth` and `-endfreq`), which
   removes red noise as part of the transform and writes `<root>_red.fft` and
   `<root>_red.inf` directly.  The un-whitened `.fft` is never written, so this saves a
   file-sized write and read compared to running `realfft` and then `rednoise`.  The results
   are bit-identical to running the two programs in sequence.  An input `.inf` file is
   required (the observation length is needed), and the option only applies to forward
   transforms.
 * `rednoise` bug fix: it opened `argv[1]` rather than the parsed filename, so any command
   line that put an option before the filename (e.g. `rednoise -startwidth 8 foo.fft`)
   tried to open the option instead.  Its output files now always land next to the input
   file, rather than in the current directory when the `.inf`'s recorded name has no path.
 * `realfft` now warns that `-outdir` is not honored for out-of-core (very large) transforms,
   which has always been the case.
 * conda-recipe: a round of packaging improvements from the conda-forge staged-recipes review
   (thanks to @eunos-1128, who packaged both of the new dependencies below):
   - **ERFA is no longer vendored.** A `liberfa` feedstock now exists on conda-forge, so the
     recipe just lists `liberfa` in `requirements.host` instead of fetching and building the
     ERFA tarball as a second source.  `--wrap-mode=nodownload` makes a missing `erfa.pc` a
     loud configure-time error rather than a silent fallback to the vendoring path.  PRESTO's
     `subprojects/erfa.wrap` is unchanged and still covers source builds with no system ERFA.
     The package is now plain GPL-2.0-only (no bundled BSD-3 ERFA license).
   - **`osx-arm64` builds are enabled**, now that `tempo2` is available for that platform;
     only Windows is skipped.
   - `meson setup` uses conda-forge's `${MESON_ARGS}`, which supplies the cross file needed
     for cross-compiled targets like `osx-arm64`, and `meson compile` builds in parallel with
     `-j ${CPU_COUNT}`.
   - Dropped the Fortran compiler from the build requirements: PRESTO's compiled code has been
     Fortran-free since v6.0.0, and PGPLOT supplies its own `libgfortran` runtime.
   - Added a `package_contents` test that checks the installed tools, `libpresto`, `presto.pc`,
     and the runtime data files.

## Version 6.0.1:
 * A small release cut mainly so that the first conda-forge package ships the CHIME support in
   `get_TOAs.py`, plus the conda-forge recipe updates requested during the staged-recipes review.
 * `get_TOAs.py` now knows about **CHIME** (telescope code `y` for TEMPO-style TOAs, observatory
   name `chime` for tempo2/Princeton-style output), so TOAs can be generated from CHIME folds
   without hand-editing the telescope tables.  The script was also re-formatted with ruff.
 * Converted the conda-forge recipe to the **v1 (rattler-build / CEP-13) recipe format**, at the
   request of the `conda-forge/staged-recipes` reviewer: `conda-recipe/meta.yaml` is now
   `conda-recipe/recipe.yaml` (`${{ }}` jinja, a `context:` block, `if:`/`then:` selectors, and a
   `tests:` list).  Also switched the `astropy` run dependency to `astropy-base` (PRESTO only uses
   core astropy), as the conda-forge linter suggested.
 * conda-recipe: request `gsl >=2.8` explicitly.  conda-forge's global pin is still gsl 2.7 while
   the gsl 2.8 migration is in flight, but tempo2 has already been rebuilt against 2.8, so a
   build against 2.7 produced a package that could not be co-installed with tempo2.  Remove the
   constraint once the global pin moves.

## Version 6.0.0:
 * **First conda-forge release, and a major dependency cleanup.** PRESTO v6 no longer
   requires the `$PRESTO` environment variable, no longer needs TEMPO at all (barycentering
   is done in-process with ERFA, and polycos come from tempo2), and its compiled code is now
   Fortran-free (FFTFIT is pure Python; the last Fortran least-squares solver moved to GSL).
   Runtime data and man pages install into the prefix, so `man rfifind` and the pulsar
   catalog work with no extra setup. Together these make PRESTO cleanly installable from
   conda-forge (`conda install -c conda-forge presto-pulsar` &mdash; the `presto` name is
   taken on bioconda by an unrelated tool).  See the bullets below for the individual changes.
 * Added release/packaging infrastructure: a `RELEASE.md` checklist, a `--set X.Y.Z` mode for
   `determine_version.py` (to stamp an explicit release version, not just the git-derived dev
   one), and an in-repo conda-forge recipe (`conda-recipe/meta.yaml` + `build.sh`) that builds
   both the C and Python halves and vendors ERFA (which has no conda-forge feedstock).
 * `prepfold` now prints a one-line hint when its optional Ghostscript-based `.png` conversion
   fails (previously it was skipped silently).  On recent Ubuntu the usual cause is the AppArmor
   `gs` profile, which blocks `gs` from reading/writing outside `$HOME`, `/tmp`, and `/var/tmp`
   (so folding in `/dev/shm` or a cluster scratch dir yields the `.ps` but no `.png`).  Added a
   FAQ entry explaining the cause and the fixes.
 * Fixed a `free(): invalid pointer` crash in `rfifind -nocompute` that occurred at exit, right
   after printing "Done."  The per-thread `tmprfi_arr` was `malloc`ed but only initialized to
   `NULL` inside the compute branch, so with `-nocompute` the cleanup loop's null-check ran on
   uninitialized pointers and freed garbage.  It is now `calloc`ed.
 * Fixed spurious "FFTW wisdom not up-to-date" warnings in conda/pixi environments.  The
   installed executables (and `libpresto`) now carry an RPATH to `<prefix>/<libdir>`, so they
   load the same FFTW that ships in the install prefix instead of falling through the loader
   cache to a possibly-different system `libfftw3f`.  Previously `makewisdom` could write wisdom
   with one FFTW build while the tools (and the Python `_presto` extension, loaded via the conda
   `python`'s own RPATH) read it with another; because FFTW's wisdom version cookie is
   per-build, the mismatched reader rejected the file.  The absolute RPATH is rewritten to a
   relocatable `$ORIGIN` form by conda-build on conda-forge.  Also reworded that FFTW-import
   warning in `fftcalls.c`, which previously mislabeled any rejected wisdom as merely "not
   up-to-date".
 * Removed the long-dead `python/binresponses/` directory (`monte_ffdot`, `monte_short`,
   `monte_sideb`, `montebinresp`).  Nothing referenced it, it was never part of the build, and
   the code relied on the Python-2-era `Numeric`, `mpi`, `miscutils`, and `Statistics` modules,
   so it could no longer even import.
 * Fixed the remaining NumPy 2.5 `DeprecationWarning`s about setting `array.shape` in place by
   switching to `np.reshape()` throughout the Python code (`rfifind`, `psr_utils`, `filterbank`,
   `injectpsr`, `mpfit`, the `presto_src` wrapper, `singlepulse/rrattrap`, and the `detrend_dat`,
   `downsample_filterbank`, `pulsestack`, `single_pulse_search`, and `jerk_example` scripts).
 * **Modernized the main `python/presto` modules** (per ROADMAP "Docstrings, typehints, and
   ruff"): added NumPy-style docstrings and type hints and ran `ruff format` on `psr_utils`,
   `events`, `bestprof`, `harmonic_sum`, `infodata`, `filterbank`, `polycos`, `spectra`,
   `sinc_interp`, `psrfits`, `simple_roots`, `prepfold`, `parfile`, `rfifind`, `binary_psr`,
   `cosine_rand`, `sigproc`, and the `presto_src` SWIG-wrapper layer.  Along the way, dropped the
   Python-2 `from builtins import ...` shims and the now-unused **`six`** dependency, renamed
   module-local `import numpy as Num/num` to `np`, and replaced a few `import *` wildcards with
   explicit imports.  Notable bug fixes uncovered during the pass:
   - `psr_utils`, `events`: fixed APIs so the modules run on modern NumPy/SciPy (`np.complex`,
     `np.array(copy=False)`, `scipy.optimize.zeros`, `np.outerproduct`, `np.float`, and a
     missing `scipy.integrate.quad` import — several `events` functions could not run before).
   - `spectra`: the `Spectra` constructor now stores its `dm` argument (was silently discarded).
   - `infodata.to_file()`: now writes the `waveband`/`beam_diam` fields (were lost on a
     read/write round-trip).
   - `parfile.ELL1_check()` and `sinc_interp.kaiser_window()`: fixed undefined-name bugs
     (`Num.sqrt`, a missing `i0` import) that stopped them running.
   - `rfifind.write_weights_and_offsets()`: `invertband=True` is no longer silently ignored.
   - `binary_psr`: `reflex_motion()` referenced an undefined `omega`, and `most_recent_peri()`
     raised on array input.
   - `psrfits`: fixed an invalid-escape `DATE-OBS` regex, a wrong multi-file `TELESCOP` check,
     and a misplaced `np.any()` parenthesis (all warning/display paths).
   - `cosine_rand`: load its shipped JSON table via `importlib.resources`.
 * Fixed the stale `__version__` in `python/presto/__init__.py` (was `'v5.0.2.dev22'`) to match
   the authoritative `5.3.1`, and taught `determine_version.py --write` to keep it in sync
   (adding `truncate()` so a shorter version string can't corrupt the rewritten files).
 * Removed the vendored **Starlink SLALIB** date/time routines (`src/cldj.c`,
   `src/djcl.c`, `include/slalib.h`, `include/slamac.h`) and replaced their use with
   **ERFA**, which is already a hard dependency (barycentering).  `slaCldj` (Gregorian
   calendar &rarr; MJD) is now `eraCal2jd`, reached through a new libpresto helper
   `cal_to_mjd()` in `misc_utils.c` (used by the PSRFITS/SPIGOT/BPP/WAPP readers and
   the `cal2mjd` tool); `slaDjcl` (MJD &rarr; calendar) is now `eraJd2cal` (in
   `mjd_to_datestr()` and the `mjd2cal` tool).  While in `misc_utils.c`,
   `sphere_ang_diff()` now wraps `eraSeps()` (results agree to ~4e-15 rad), and
   `dms2rad()`/`hms2rad()` now wrap `eraAf2a()`/`eraTf2a()` so ERFA owns the tricky
   sign conventions (e.g. negative declinations) — output is bit-identical to the old
   homegrown arithmetic.  No behavior change for any tool.
 * Removed the vendored **RANDLIB** random-number library (`src/randlib.c`,
   `src/com.c`, `include/randlib.h`) and replaced its use in `makedata` with GSL's
   generators (`gsl_rng` seeded from the clock/PID, `gsl_ran_gaussian` for Gaussian
   noise, `gsl_ran_poisson` for Poissonian noise).  GSL is already a hard dependency,
   so no new dependency is introduced.  RANDLIB was only used by `makedata` and the
   unbuilt legacy test `tests/test_ffts.c` (also ported to GSL).  `makedata` output is
   random by construction, so this changes the specific noise realizations but not
   their statistics.
 * Replaced the Numerical-Recipes-derived Quickselect in `src/median.c` with a thin
   wrapper around GSL's `gsl_stats_float_median()` (GSL is already a hard dependency).
   The `median()` API is unchanged, so all callers and the build files are untouched.
   Results are bit-identical for odd-length inputs; for even-length inputs the value
   is now the mean of the two central elements (GSL's interpolation) rather than the
   lower one — a statistically negligible change in the power-normalization contexts
   where `median()` is used.
 * `prepfold`'s `.pfd.ps` plots are now converted to anti-aliased `.png` images
   using **Ghostscript** (`gs`) called directly, replacing latex2html's `pstoimg`.
   latex2html is large and, crucially, not available on conda-forge; `pstoimg` was
   only a wrapper around `gs`, so the output is identical (`-dTextAlphaBits`/
   `-dGraphicsAlphaBits` give the anti-aliasing, `Orientation 3` reproduces the old
   `-flip cw`, and `-dEPSCrop` reproduces `-crop a`).  `prepfold` now skips the
   `.png` silently if `gs` is missing or fails — the all-important `.ps` is always
   written.  The helper scripts (`bin/pfd2png.sh`, the GBNCC/GBT350/PALFA survey
   scripts, `examplescripts/jerk_example.py`), the `INSTALL.md`/Dockerfile
   dependency lists, and `pixi.toml` were switched from `latex2html` to
   `ghostscript` to match.
 * General cleanup: removed many outdated and stray files, including obsolete
   standalone programs (`src/searchmultidms.c`, `src/showmulti.c`,
   `src/showmulti_dm.c`, `src/testtree.c`), a batch of legacy C test programs along
   with the old `tests/Makefile`, stale data tables (`lib/goodfactors.txt`,
   `lib/parkes_birds.txt`), and old documentation (`docs/presto.tex` and its
   figures).
 * `makewisdom` now defaults to a fast `FFTW_MEASURE` pass that skips the two
   largest FFT sizes in each of its size loops (a few seconds rather than
   ~10-20 min); pass `-patient` for the previous full `FFTW_PATIENT` sweep over
   all sizes for higher-quality wisdom.
 * Replaced the Numerical Recipes `amoeba.c` downhill-simplex with GSL's
   Nelder-Mead simplex (`gsl_multimin_fminimizer_nmsimplex2`) in the f-fdot
   optimizers `max_rz_arr()` and `max_rz_arr_harmonics()` (`src/maximize_rz.c`),
   and removed `src/amoeba.c`.  Validated with a before/after golden harness (now
   committed as `tests/test_maximize_rz.py`): the results match the old solver to
   well below the FFT-plan noise floor on 171/172 synthetic cases, and on the
   remaining case GSL finds the true peak where amoeba got stuck at its initial
   simplex vertex (a candidate started exactly on a harmonic peak).  The GSL
   objective also guards against non-finite values so the simplex is steered away
   from out-of-band harmonics rather than aborting.
 * **PRESTO no longer requires the `PRESTO` environment variable to be set** — a big
   change after ~26 years!  Shared runtime data (the pulsar catalog `pulsars.cat`,
   `psr_catalog.txt`, and `aliases.txt`) is now installed to `{prefix}/share/presto`,
   and both the C tools and the Python package locate it with the same search order:
   `$PRESTO/lib` (still honored as an optional override, e.g. for running from a
   source tree) -> the compiled-in `{prefix}/share/presto` -> a path derived from the
   running executable/module (so relocated conda/pixi environments still work).  This
   is implemented via `presto_data_path()` in the new `src/datadir.c` and
   `data_path()` in the new `python/presto/_datadir.py`.  The man pages (`docs/*.1`)
   now install to `{prefix}/share/man/man1`, so `man rfifind` (etc.) works with no
   extra setup (conda activation already puts that on `MANPATH`).
 * `makewisdom` is now installed and writes `fftw_wisdom.txt` directly into the
   PRESTO data directory (`{prefix}/share/presto`, or `$PRESTO/lib` if set) where the
   tools look for it at runtime, so no manual copying is needed.  An optional path
   argument overrides the destination.
 * Removed the long-obsolete `a2x` ASCII-to-PostScript helper (`bin/a2x.sh`,
   `lib/a2x.ps`, `lib/a2xshell.ps`) and the dead code that used it: the unused
   `src/cand_output.c` routines (`file_reg_candidates`/`file_bin_candidates`) and the
   already-broken legacy test `tests/test_apps.c` (plus its `.mak` files).
 * Polyco generation (e.g. `prepfold -timing`) now uses **tempo2** (which is on
   conda-forge) rather than TEMPO, via `tempo2 -tempo1 -polyco`, which writes
   TEMPO1-format polycos.  Together with the ERFA barycentering below, **PRESTO no
   longer needs TEMPO at all**.  Validated against TEMPO-generated polycos: constant
   phase offsets of only 0.001-0.023 microsec, differential drift <= 3e-6 turns,
   |df|/f <= 4e-11, and identical TOAs from `get_TOAs.py`; the comparison can be
   re-run anytime with `check_polycos_t2` (needs both tempo and tempo2).  The old
   generator is retained as `make_polycos_tempo1()`.  This also fixed two latent
   site-code bugs: ATA polycos were generated for SHAO 65m, and KAT-7 polycos for
   FAST (the tempo2 observatory names are unambiguous).
 * Barycentering no longer uses TEMPO!  `barycenter()` is now computed in-process
   with the [ERFA](https://github.com/liberfa/erfa) library (a new build requirement,
   downloaded and built automatically by meson if not installed), using ERFA's
   built-in analytical ephemeris, leap seconds, and a new internal observatory
   table (`src/observatories.c`).  Agreement with the old TEMPO-based code is at
   the ~10 microsec level (absolute; the ephemeris difference) and ~1 microsec
   differentially across an observation, with v/c matching to ~3e-9.  The `ephem`
   argument (e.g. "DE405") is now ignored.  The old implementation is retained as
   `barycenter_tempo()` for validation (see `src/check_bary_erfa.c` and
   `tests/test_barycenter.py`).  TEMPO is still used for polycos.
 * New program `prepfold_multi`: fold many candidates from a single raw-data pass
   (reads/dedisperses once, folds all candidates, OpenMP-parallelized), built on a
   large refactor of the prepfold internals into a shared pipeline
   (`prepfold_pipeline.c`).  Thanks to Ryan Lynch for the initial refactor work!
 * The compiled code is now completely Fortran-free:
   * FFTFIT was rewritten in pure Python (NumPy/SciPy), with two selectable methods:
     the faithful `classic` port (default) and Anne Archibald's independent
     `aarchiba` algorithm (`get_TOAs.py -A/--fftfit {classic,aarchiba}`).  Validated
     against a frozen golden dataset from the original Fortran.
   * The vendored LAPACK `dgels` least-squares solver used by `bary2topo()` was
     replaced with GSL (`gsl_multifit_linear`), and `fminbr.c` with GSL's Brent
     minimizer.
 * Command-line parsing specs (`clig/*.cli`) are now processed with the new `pyclig`
   generator (the old `clig` is unmaintained); removed the copies of old
   clig-generated man pages which lived in the `clig` directory.
 * Filled in `Description`/`Author`/`SeeAlso` content for the `clig/*.cli` files, so
   `man <tool>` is now real documentation instead of pyclig's placeholder text, with
   usage examples for the main routines (`rfifind`, `prepdata`, `prepsubband`,
   `mpiprepsubband`, `accelsearch`, `realfft`, `show_pfd`, `prepfold`). All CLIG-based
   files were regenerated except `prepfold_multi`, which keeps its existing
   hand-written man page. Removed the unused `dftfold` program, and copied
   `prepfold_multi`'s `-candfile` format into a new `FAQ.md` entry for discoverability.
 * Improved accuracy of chi-squared CDF / significance calculations via better
   transitions to asymptotic expansions in `chi2_logp()`.
 * Fixed `stacksearch.py` FFT-stacking bugs (FFTs shorter/longer than the stack) and
   added a simple sifting script for its outputs over multiple DMs.
 * Fixed prepdata/prepsubband output length when using `-start`/`-offset` without
   `-numout`, fixed the Geocenter observatory code for polycos (issue #221), and
   fixed several pre-existing prepfold memory leaks.
 * The prepfold regression-test suite moved to `tests/prepfold/` with a
   tolerance-based `.bestprof` comparator.
 * Many compiler warnings fixed (thanks Erum Vohra!), plus workarounds for spurious
   gcc 8.5 / gcc 14 warnings; updated Dockerfiles (thanks Wenke Xia!); removed the
   long-stale Travis CI setup.
 * Added `CLAUDE.md` and `ROADMAP.md` describing the codebase and development plans.

## Version 5.3.1:
 * Turned on OpenMP linking for rfifind! Oops.

## Version 5.3.0:
 * rfifind now gets speedup using multiple CPUs via OpenMP (Thanks to Erum Vohra!)
 * Speed and parallelization improvements to accelsearch (Thanks to Erum Vohra!)
 * Bug fix in reading of EPS2DOT in readpar()
 * Bug fix to accelsearch when searching datasets longer than 2^32 points that caused segfaults
 * Bug fix to prepdata, prepsubband, and mpiprepsubband when barycentering files longer than 2^31 points that caused segfaults
 * Bug fix in prepfold where wrong fdotdot falues were reported if folding with fdotdot
 * Turned off OpenMP in the dedispersion routines until I figure out how to handle that better (it works in prepfold, though!)

## Version 5.2.0:
 * Now require GSL (Gnu Scientific Library) to be installed. This library is thread-safe and allows us to more easily parallelize routines.
 * Large set of changes that updated K&R-style declarations so that they would compile with GCC v15. These changes were made by Claude Code(!) with the prompting by Paul Ray. Thanks, Paul and Claude!

## Version 5.1.0:
 * Updated ATNF Pulsar Catalog to v2.65
 * Three new and useful python programs / utilities:
   * `stacksearch.py` Read multiple PRESTO-style `*.fft` files and conduct a stack search for periodicities.
   * `fourier_fold.py` Use the complex amplitudes in a PRESTO `.fft` file (or in multiple FFT files) to generate pulse profiles without having to do time-domain folding.
   * `pfdzap.py` Perform simple time- and/or frequency domain zapping of `.pfd` files. Generate zap commands for `show_pfd`, `get_TOAs.py`, and `sum_profiles.py`.
 * Many small bug fixes and tweaks, including more correct handling of DM smearing in `DDplan.py`

## Version 5.0.3:
 * Updated ATNF Pulsar Catalog to v2.51
 * Added an experimental version of `fit_circular_orbit` using sliders in `examplescripts`
 * Added the ability to use `pygaussfit.py` without middle or right mouse buttons
 * Fixed a couple memory issues in `rednoise`, thanks to @bwmeyers
 * Explicitly set the random number seeds (for reproducibility) in `makedata`
 * Several other very minor tweaks and bug fixes

## Version 5.0.2:
 * Updated the C wrappers for PGPLOT for the Numpy 2.0 C API 
 * Python v3.9 or newer is now required.
 * Several minor bug fixes, including to `injectpsr.py`, thanks to @remsforian

## Version 5.0.1:
 * Minor improvements over v5.0.0
 * Some clarifications and improvements to the build process
 * Addition of new recipes for docker / singularity images (thanks Alessandro Ridolfi!)
 * Bugfix in `rednoise` having to do with absolute paths (thanks Alessandro Ridolfi!)
 * Bugfix that checks to see if the maskfile you intend to use matches the properties of the data you are using

## Version 5.0.0:
 * This is a major release since I've moved to a completely different and modern build system: [meson](https://mesonbuild.com/), along with the [meson-python](https://meson-python.readthedocs.io/en/latest/) backend. This was required since *Numpy* has deprecated `numpy.distutils` and this caused python builds to stop working with Python v3.12.
   * See the [INSTALL.md]()https://github.com/scottransom/presto/blob/master/INSTALL.md) for updated installation instructions.
   * You will need to install **meson**, **meson-python**, and **ninja**, but that is easily done via `pip`!
   * Python v3.8 or newer is now required.
 * All of the old Spigot-related codes have been removed. If you need to process Spigot data, please use the `classic` branch that is mentioned in the README.md.
 * All of the `slalib` codes (and the python interface to it) have been removed. If you need that stuff, you should transition to [ERFA](https://github.com/liberfa/erfa) and/or [Astropy](https://www.astropy.org/).
 * There are two nice new python utilities:
   * `binary_utils.py` reads a parfile of a binary pulsar and computes min/max observed barycentric spin periods or velocities as either a function of the orbit (default), or for a prescribed duration of time, and optionally plots those. It also shows basic information about the binary.
   * `compare_periods.py` compares candidate spin periods and their integer and fractional harmonics with one or more parfiles to a prescribed fractional tolerance. 

## Version 4.0:
 * This is a major release since it involves big changes to the Python portions of the codebase:
   * Python v3.7 or newer is now required.
   * A long-standing memory issue was fixed with Anaconda Python (running `python tests/test_presto_python.py` will tell you if you have that issue or not).
   * Swig v4 is used to generate the Python wrappers of the PRESTO C library.
   * Big thanks to **Shami Chatterjee** and **Bradley Meyers** who helped me get to the bottom of this!
 * There is a [FAQ](https://github.com/scottransom/presto/blob/master/FAQ.md) with lots of information!
 * PRESTO has a dockerfile that allows it to build on Docker Hub automatically. Thanks to **Nick Swainston** for this!  (more testing and improvements would be welcome)
 * `simple_zapbirds.py` makes it much easier to manually zap interference from simple searches (no need for copying ".inf" files and running both `makezaplist.py` and `zapbirds`).
 * `realfft` and `zapbirds` can now be called on many files at once on the command line. This benefits HPC systems which often don't like many programs running serially on many small files.
 * A new python interface to the internal `prepfold` folding code (`simplefold`), as well as wrappers of fast `C` implementations of $\chi^2$ and $Z^2_N$ (thanks to **Matteo Bachetti**).
 * Many bug fixes and minor improvements, including one that would cause segfaults with very large dispersion sweeps in `prepdata` and `prepsubband`, and a problem with `prepfold` significance calculations.

## Version 3.0.1:
 * This is a minor release which fixes several issues and adds some minor improvements:
   * Fix of long-standing `rfifind` bug that could cause the program to hang if channels had zero variance
   * Multiple Python3-related bug fixes
   * Added `-debug` flag to `prepfold` to allow debugging of TEMPO calls to make polycos
   * `DDplan.py` can now read observation parameters from filterbank or PSRFITS input files. And you can write a `dedisp_*.py` dedispersion script, based on the plan, using the `-w` option
   * The `rednoise` program now writes a corresponding *_red.inf file
   * Update of the Tutorial document, including a new slide on red noise

## Version 3.0:
 * This major release of PRESTO includes a massive restructuring of python code and capabilities. Things should work with Python versions 2.7 and Python 3.6 and 3.7 at least. The installation of the python code has changed and has become more "pythonic" so that `PYTHONPATH` is not needed, and all of the various modules are now under a top-level "presto" module. For example, to use the psr_utils module you would now do:
   
   `import presto.psr_utils as pu`
   
   rather than

   `import psr_utils as pu`

   All of these changes will likely lead to code breakage and bugs!

   Please check your code and processing carefully and post issues (and hopefully pull requests) if you find them.

   The installation instructions have been updated in the INSTALL file.

   Huge thanks thanks go to **Gijs Molenaar, Matteo Bachetti, and Paul Ray** for the work that they have done helping with this!

 * There is also a new `examplescripts` directory where you will find some example code to do a lot of important things, like
   * Fully dedispersing an observation: `dedisp.py`
   * Fully searching a dedispersed observation: `full_analysis.py`
   * Sifting the results of a full search: `ACCEL_sift.py`
   * Searching short chunks of a long time series: `short_analysis_simple.py`
   * Making a really nice P-Pdot plane: `ppdot_plane_plot.py`
   * and a few others.

## Version 2.2:
 * Version 2.2 was the last version of PRESTO to work with the old-style python interface which requires Python v2.7 or earlier and is "installed" in-place and used via having `$PRESTO/lib/python` in your `PYTHONPATH`. There will probably be occasional bug fixes for v2.2 in the `v2.2maint` branch of PRESTO. You can get it using: `git checkout -b v2.2maint origin/v2.2maint`, and then installing as per the INSTALL file.

## Version 2.1:
 * `accelsearch` now has a "jerk" search capability (thanks to (then) UVA undergrad **Bridget Andersen** for help with this!). This makes searches take a *lot* longer, but definitely improves sensitivity when the observation duration is 5-15% of the duration of the orbital period.  Typically `-wmax` should be set to 3-5x `-zmax` (and you probably never need to set `-zmax` to anything larger than 300).
 * Ability to ignore bad channels on the command line (-ignorechan) (see `rfifind_stats.py` and `weights_to_ignorechan.py`)
