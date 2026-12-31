# PRESTO Roadmap

Notes on significant planned changes. This is a living, aspirational document — items may
change, be reordered, or be dropped. For stable "how to work in this repo" guidance, see
[CLAUDE.md](CLAUDE.md); for what has already shipped, see [CHANGELOG.md](CHANGELOG.md) and the
git history; for tracked work, see GitHub issues.

## Where things stand (late 2026)

The 2026 goal — **PRESTO on conda-forge** — is done. The package is
[`presto-pulsar`](https://github.com/conda-forge/presto-pulsar-feedstock) (the plain `presto`
name is taken on bioconda by an unrelated tool). It shipped with v6.0.1 (2026-08-18) and is
built for linux-64, linux-aarch64, osx-64 and osx-arm64 (native arm runners since v6.1.1).
`RELEASE.md` is the release-to-conda-forge checklist.

The prerequisite work that made clean packaging possible is also complete:

- **No required environment variables.** Runtime data installs to `{prefix}/share/presto`;
  `PRESTO` is now only an optional override (`src/datadir.c`, `python/presto/_datadir.py`).
  `makewisdom` is installed and writes wisdom to the same place.
- **Fortran-free compiled code.** FFTFIT is pure Python (`classic` and `aarchiba` methods),
  and the last Fortran (`dgels`) was replaced with GSL. PGPLOT is still an external Fortran
  dependency.
- **No TEMPO.** Barycentering uses ERFA; polycos come from `tempo2 -tempo1`.
- **ERFA and GSL in place of vendored/NR code:** SLALIB date routines, `amoeba.c`, `median.c`,
  randlib, and several `misc_utils.c` helpers.
- **Man pages** for every clig-based tool, installed to `{prefix}/share/man/man1`.
- **Dead code removed:** `dftfold`, `a2x`, `cand_output.c`, `solvopt.c`/`apprgrdn.c`, the
  unbuildable legacy C tests.

The next big goal, a C port of CoherentSearch.jl, **shipped in v6.2.0** as `coherentsearch`
(plus `coherent_sift.py`), merged from the `coherent-search` branch on 2026-11-10. What is
left of it is optional: Highway kernels (phase 4's open items and phase 5 below). The C
version's additions (the comb filter, the file-based normalisation check, `-deep` and its sift
against the default `.cohout`, and the sifter improvements) were **backported to
CoherentSearch.jl** on 2026-11-11 (commit `398275f`). Its `bin/sift_candidates.py` is now a copy
of `bin/coherent_sift.py`, so change both. On Ter5 DM238.50 the two codes' default and deep
`.cohout` files agree to every printed digit.

**v6.3.0** (2026-11-14) added polyco folding for long raw-data searches (`prepfold
-usepoly`) and for `prepfold_multi` (par-file candidates and `-timing`, for many-pulsar
TOAs; see "Polyco folding in `prepfold_multi`" below), plus the 64-bit `accelsearch`
optimizer fix from PR #233. **v6.3.1** (2026-11-14) added runtime SIMD dispatch of
coherentsearch's kernels for the conda-forge packages (1.2-1.35x) and `-perfinfo`.

**v6.3.3** (2026-11-17) made `accelsearch` ~1.25x faster again with 1 thread (fused
harmonic-sum stages and a SIMD gather dispatched at run time, a measured FFT-length list with
`makewisdom -check`, and automatic `-nonorm` for rednoised input). Its README and CHANGELOG
entries carry a plot of `accelsearch` speed across every release since v5.0.0
(`docs/accel_speed_releases.png`): one search (`-zmax 200 -numharm 8`, a 100M-bin
spectrum), eiger only, 1/4/8 threads, default builds plus `-march=native` builds of v6.1.0
and v6.3.3. The scripts and raw timings are `tests/accelsearch/bench_releases.sh`,
`plot_bench_releases.py` and `bench_releases_eiger.tsv` (run dir
`eiger:/data1/simd_bench/releases/`). Not done from the original plan: fitzroy, the
`-zmax 0` and jerk searches, and the MC files.

## The coherent harmonic search in PRESTO (shipped in v6.2.0)

### What and why

[CoherentSearch.jl](https://github.com/scottransom/CoherentSearch.jl) (v1.0.0, 2026-10-08; the
version the submitted paper describes) is a periodicity search over PRESTO `.fft` files that
keeps the *phase* of every harmonic. At each trial frequency it Fourier-interpolates up to 60
harmonics (Eqn. 30 of Ransom, Eikenberry & Middleditch 2002), inverse-FFTs them into a pulse
profile, and matched-filters that profile against a boxcar bank. A decimation ladder reuses the
same amplitudes for shallower folds. In its injection Monte Carlo it detects 76% of white-noise
injections against `accelsearch -zmax 0`'s 42% and riptide's 50–71%, with a calculable
false-alarm rate. Single-threaded it is faster than riptide's `rseek`.

It belongs in PRESTO because its input *is* PRESTO's pipeline (`realfft` → `rednoise` →
normalized `_red.fft`; the analytic noise scale assumes exactly that), and its candidates go
to `prepfold`. Most PRESTO users will never install Julia. Porting also removes Julia's ~1 s
per-invocation start-up and the sysimage/precompile machinery.

**This is a reach and packaging play, not a speed play.** The Julia code is already near
LLVM-quality, and ~45% of its runtime is FFTW, which a C port calls identically. Expect speed
parity (roughly ±20%), not a win.

Julia stays the reference implementation, the research platform, and the home of the GPU
(CUDA.jl) path. The C port follows it; it does not replace it.

### Language: C, with the SIMD kernels in C++ (Highway)

Plain C for everything except the two or three hand-shaped SIMD kernels. Templates were the
main reason to consider C++, and the port only needs the production single-precision path
(the `Float64` path exists for Julia's equivalence pins, which stay in Julia). A fully
independent C++ code was considered and rejected: PRESTO already provides the file formats,
the `.inf` reader, FFTW/wisdom handling, clig/pyclig, PGPLOT, meson, and a conda-forge
package with the users.

### SIMD on conda-forge (benefits all of PRESTO, not just this)

conda-forge's x86-64 builds target a baseline CPU (no AVX2/FMA), whereas Julia JIT-compiles for
the host. FFTW dispatches at runtime, but only among the codelets it was built with:
conda-forge's single-precision FFTW has SSE/SSE2/AVX on x86 (no AVX2/FMA, no AVX-512) and
*none* on linux-aarch64 or osx-arm64, where the feedstock disables NEON. On x86 that costs
at most ~4% (measured below), so there our own loops are what matter. On Apple silicon,
NEON makes the FFTs 2–3x faster (measured below); on Linux aarch64 with GCC the gain
looked much smaller (one test, in a container).
Options, in the order to pursue them:

0. **Measure the ceiling first (free).** Build PRESTO at the default flags and again with
   `-march=x86-64-v3`, then time `accelsearch`, `prepsubband`, `rfifind` and `prepfold` on real
   data. That bounds what any SIMD work could buy the existing tools.
   - **accelsearch, measured 2026-11-09.** On the Ter5 test file (DM 242, downsampled ×2,
     5.28 M points, `_red.fft`), on an i7-10510U (Comet Lake, AVX2, no AVX-512), with
     conda-forge's flags (`-march=nocona -mtune=haswell -O2`), with and without
     `-march=x86-64-v3`, 1 thread, best of 2–3 runs (`hyperfine`):

     | search | baseline (6.1.1) | baseline + `fmaf` fix | x86-64-v3 + fix |
     |---|---|---|---|
     | `-zmax 200` | 73.2 s | 29.9 s (2.45×) | 26.4 s (2.8×) |
     | `-zmax 50 -wmax 200` | 297.1 s | 126.3 s (2.35×) | ≈124 s |

     **Most of the first-measured v3 gain was a bug, not the CPU level.** A gperftools profile
     (conda-forge `gperftools` via `LD_PRELOAD`, `go tool pprof`; no root needed) put ~70% of
     the baseline's time in `subharm_fderivs_vol` and libm: its inner loops called `fmaf()`
     explicitly, and on a target without hardware FMA (x86-64 baseline) each call is an
     exact-rounding libm routine that also blocks vectorization. Plain multiply-adds (which
     the compiler still fuses to FMA where available) fixed it in 6.1.2. ARM always has FMA,
     so it was never affected. All ACCEL files are byte-identical across the four builds.
   - **What v3 still buys accelsearch is ~10%.** With the fix, the profile at 1 thread
     (~27 s) is roughly: FFTW 8.5 s, `search_ffdotpows` 6.9 s, `add_ffdotpows` 5.6 s,
     `subharm_fderivs_vol` 5.9 s. `gcc -fopt-info-vec` shows that neither `add_ffdotpows`
     (the `rinds[kk]` gather in the harmonic sum) nor `search_ffdotpows` (the threshold scan,
     an `omp parallel for collapse(3)` that recomputes indices per element) vectorizes at
     any level. Those two (~45% of the remaining time) are the next targets; restructuring
     the scan's loop nest may be enough without explicit SIMD.
   - **The other tools gain little from v3** (same host and file, 1 thread): `rfifind -time 2`
     ~20.5 s both ways; `prepsubband` (64 DMs, masked) ~17 s both ways (I/O-bound);
     `prepfold` on the raw data with a DM/P search 96 → 85 s (1.13×). Outputs agree to float
     rounding (≤ 2e-7 relative; the rfifind mask is byte-identical).
   - Watch out when benchmarking: the tools use `DT_RPATH` with the conda env's `lib/` first,
     which overrides `LD_LIBRARY_PATH`, so install each build into its own prefix or both
     will silently load the same `libpresto`.
   - **coherentsearch, measured 2026-11-10** (v6.2.0; Ter5 DM 238.50 `_red.fft`, full
     0.1–125 Hz band, 1 thread; `tests/coherentsearch/bench_march.sh`, which recompiles only
     coherentsearch per `-march` against one libpresto/FFTW/wisdom; 1 warmup + 5 runs, both
     machines quiet). `.cohout` byte-identical across every build, FMA ones included:

     | build | foops (i7-10510U, gcc 15.2) | eiger (w5-3433, gcc 14.2) |
     |---|---|---|
     | conda-forge 6.2.0 package | 18.2 s | 11.47 s |
     | `-march=nocona -mtune=haswell` | 16.8 s | 11.05 s |
     | nocona + `-mavx2` (no FMA) | 15.8 s | 9.70 s |
     | `-march=x86-64-v3` | 13.3 s | 9.65 s |
     | `-march=x86-64-v4` | — | 9.34 s |
     | `-march=native` | 14.9 s | 9.72 s |

     So v3 is 1.37x (foops) and 1.19x (eiger) faster than the package users get today,
     and v4 1.23x on eiger. On foops, native ran right after v3 and probably throttled
     (it executes fewer instructions); treat v3 ≈ native. This gap is larger than phase 4's
     "~10%" (PM0063, foops) and "nothing" (0.1–30 Hz, eiger). The band or the file is the
     likely reason; not checked. Part of v4's gain is `CS_GROUP_V = 32`, which is set from
     `__AVX512F__` at compile time.
     callgrind, 120–125 Hz slice, foops: `cs_boxcar_batch` 3.58 G instructions at nocona vs
     1.79 G at v3 (it scales with vector width); `cs_fill_row` 2.67 G vs 1.54 G (FMA is
     most of it; AVX2 without FMA gives 1.65 G). FFTW's share is the same in all builds.
     valgrind cannot decode AVX-512, so there are no v4 counts.
   - **FFTW's SIMD codelets, measured 2026-11-10.** FFTW 3.3.11 rebuilt with the
     feedstock's linux-64 configure flags and CFLAGS (its `recipe/build_fftw.sh`), as-is
     and with `--enable-avx2` (+ `--enable-avx512`). Each build was swapped under the
     conda-forge 6.2.0 binaries with `LD_PRELOAD` (which beats their `DT_RPATH`), with fresh
     wisdom from `makewisdom` run against the same library. 1 thread, medians of 3:

     | eiger | stock | rebuilt as stock | + AVX2 | + AVX2 + AVX-512 |
     |---|---|---|---|---|
     | coherentsearch | 11.52 s | 11.53 s | 11.22 s | 11.26 s |
     | `accelsearch -zmax 200 -numharm 8` | 28.78 s | 28.04 s | 28.16 s | 27.39 s |
     | `-zmax 50 -wmax 150 -fhi 1000` | 9.87 s | 9.52 s | 9.79 s | 9.65 s |
     | `realfft`, 10.6 M points | 0.139 s | 0.140 s | 0.154 s | 0.152 s |

     At most ~2–4%: the stock and rebuilt-as-stock columns differ by as much. `realfft` is
     ~10% *slower* with AVX2. The `.cohout` and `ACCEL_200` files are byte-identical across
     FFTW builds.
     foops (AVX2 only; medians of 3, stock / rebuilt as stock / + AVX2): coherentsearch
     19.78 / 19.40 / 19.23 s, `-zmax 200` 58.27 / 57.39 / 57.29 s, jerk 22.26 / 20.92 /
     20.92 s. Against the like-for-like rebuild, AVX2 codelets buy ≤1%.
     The transforms here are small (8K points) and AVX is already 8 floats wide, so AVX2
     adds only FMA. This is **not** worth a feedstock request for x86. NEON on ARM is a
     separate question: the feedstock disables it (its build script cites feedstock issue
     #94 and FFTW/fftw3#129).
   - **Per transform, measured 2026-11-16** (FFTW's `tests/bench`, FFTW 3.3.11 built with
     the feedstock's flags and CFLAGS, pinned, best of 3; `fftw_avx_bench.sh`, results in
     `/data1/simd_bench/fftw_avx/` on eiger and fitzroy). Speedup over the feedstock's
     SSE/SSE2/AVX build: complex FFTs of 256–8192 points 1.04–1.15x with AVX2 on both
     hosts; with AVX-512 too, ~1.3x on eiger (Sapphire Rapids) but 0.98–1.12x on fitzroy
     (Skylake-SP: the 512-bit clock penalty). Batched 2048 x 240-point c2r 1.35x
     everywhere, 1M-point real FFT 1.06–1.16x. All builds pass `bench --verify`. With FFTW
     at ~1/4–1/3 of accelsearch, that is 2–3% of a search, as measured above.
   - **NEON, measured 2026-11-16** on an Apple M5 (macOS, Apple clang 21), FFTW 3.3.11
     single precision built with and without `--enable-neon`, FFTW's `tests/bench`, best
     of 3 (script: `fftw_neon_bench.sh`, kept by Scott). Every NEON transform passes
     `bench --verify` (relative errors ~2e-7, as on x86). Complex FFTs of 256–8192
     points are 2.4–3.2x faster, coherentsearch's batched 2048 x 48/120/240-point c2r
     transforms 1.3–1.8x, and a 1M-point real FFT 2.0x. An M5 Max matches it
     (2.6–3.3x). In a Linux aarch64 Docker container (Debian, GCC 12.2), apparently on
     the same kind of Apple-silicon host (its non-NEON times match the M5's), everything
     verifies but the gains are smaller (1.2–1.6x on complex FFTs, 1.9x on the larger
     c2r batches) and two cases are slower (2048 x 48-point c2r 0.81x, 1M real 0.96x):
     GCC seems to compile FFTW's NEON code much less well than Apple clang. Requested on the fftw
     feedstock 2026-11-16: conda-forge/fftw-feedstock#106 (enable NEON for single
     precision, at least on osx-arm64). Real Linux ARM server hardware is still untested.
   - **Thread scaling** (eiger, same file, `-ncpus N`; Julia `-t N`, wall time including
     its ~1 s start-up):

     | threads | C v4 | C conda-forge | Julia |
     |---|---|---|---|
     | 1 | 9.37 s | 11.49 s | 9.46 s |
     | 4 | 2.51 s | 3.02 s | 3.21 s |
     | 8 | 1.48 s | 1.72 s | 2.23 s |
     | 16 | **0.90 s** | **1.04 s** | **1.82 s** |
     | 24 | 1.43 s | 1.98 s | 2.48 s |
     | 32 | 1.81 s | 2.36 s | 2.78 s |

     The C code scales to 10.4x on the 16 physical cores. Hyperthreads make every code
     *slower*: 24 threads cost 1.6x over 16 for C. The docs should say to keep `-ncpus` at
     or below the physical core count. The conda-forge gap holds at every thread count.
1. **conda-forge microarchitecture variants — tried and dropped.** Adding the
   `x86_64-microarch-level` metapackage to the feedstock's build requirements would produce
   v1 and v3 builds, with the solver choosing via the `__archspec` virtual package
   (conda-forge/presto-pulsar-feedstock#7 did this). After the `fmaf` fix, v3 gains ~10% on
   accelsearch and less elsewhere, which does not justify doubling the x86 builds; conda-forge
   also prefers runtime dispatch to variants. Closed unmerged. Revisit only if a profile shows
   a large auto-vectorization gap that runtime-dispatched kernels (below) do not cover.
2. **Google Highway for hand-written kernels.** [Highway](https://github.com/google/highway) is
   portable explicit SIMD with built-in runtime dispatch (`HWY_DYNAMIC_DISPATCH`) across SSE4,
   AVX2, AVX3 (Skylake-X), AVX3_DL, AVX3_ZEN4, AVX3_SPR, NEON, SVE/SVE2 and RVV. On conda-forge
   as `libhwy` (1.4.0, all six platforms); also in Debian and Homebrew.
   - *Why it fits:* the CoherentSearch.jl optimization log is largely a record of the
     auto-vectorizer surprising us. The worst case was one `vscatterqps` in the boxcar tile
     transpose, which dropped Skylake-SP to AVX-512 licence level 2 for the *whole* search
     (2.84 → 2.06 GHz). With explicit `Load`/`MulAdd`/`Store`, a scatter appears only if
     written. Target selection can exclude plain AVX3 (Skylake-SP) while keeping the Zen 4 and
     Sapphire Rapids targets. SVE reaches Graviton/Grace cluster nodes, which neither the
     conda-forge baseline nor NEON-only code serves well. `contrib/` adds VQSort and vector
     math.
   - *Costs:* C++17. Confine it to a `src/simd/` directory of `.cc` files with `extern "C"`
     entry points so all data structures and libpresto's ABI stay C (libpresto would then
     link libstdc++, and meson needs `project(..., 'c', 'cpp')`). Highway code is verbose,
     each kernel compiles once per target, and scalable vectors (SVE/RVV) complicate the
     fixed 32-trial accumulator layout (use `FixedTag`/`CappedTag`, or unroll on `Lanes(d)`).
3. **Fallback if C++ proves unwelcome: plain-C dispatch.** Compile the kernel files two or
   three times in meson with different flags (baseline, `-mavx2 -mfma`) and pick function
   pointers once at startup via `__builtin_cpu_supports`. Works everywhere (including macOS,
   unlike `target_clones`, which needs ifunc), but each variant still relies on the
   auto-vectorizer.

**Plan** (revised 2026-11-10, after the measurements above): (0) is done and (1) dropped.
Cheapest first, and let measurements decide on Highway:

a. **[DONE 2026-11-14, in v6.3.1] Runtime dispatch of coherentsearch's two kernels.**
   Plain `target_clones` was tried first and dropped: its v4 clone made fitzroy
   (Skylake-SP) *slower* than the baseline (22.81 vs 21.37 s; a full `-march=x86-64-v4`
   build took 25.47 s), because 512-bit vectors lower that CPU's clock. (`-march=native`
   avoids it, since gcc's skylake-avx512 tuning keeps 256-bit vectors.) So
   `include/coherentsearch.h` has its own `ifunc` resolver (`CS_DISPATCHED`,
   `cs_simd_level()`): v4 only with AVX512_VBMI2 (Ice Lake, SPR, Zen 4+), else v3, else the
   baseline. `group_lanes` must be always-inline, or the v3/v4 versions call a baseline
   copy. Measured with `bench_march.sh` (`nocona` vs `dispatch`), 1 thread, Ter5 DM238.50,
   `.cohout` byte-identical: eiger 11.05 to 8.17 s (1.35x, faster than its native build's
   9.76 s), fitzroy 21.42 to 18.09 s (1.18x; native 17.77 s). foops (laptop) was too noisy
   to call. `CS_GROUP_V` stays 16 in every version; a v4 group of 32 might add a little on
   eiger. `-perfinfo` reports the version in use. The original plan follows.

   *Original plan:* **`target_clones` on coherentsearch's two kernels now**, as a stopgap
   ahead of any Highway work. `__attribute__((target_clones("arch=x86-64-v4", "arch=x86-64-v3",
   "default")))` on `cs_boxcar_batch` and `cs_fill_row` (its static helpers, such as
   `group_lanes`, inline into each clone). It sits behind a macro that is defined only for
   GCC/Clang on x86-64 ELF and is a no-op elsewhere. ARM baselines already have NEON, so
   they lose little. This should recover most of the measured 1.2–1.4x for conda-forge
   users with no packaging change. To check:
   - `test_coherentsearch.py`'s reference numbers with FMA in the dispatched clone. If
     bit-identical output across CPUs matters more, use AVX2 without FMA (no cost on
     eiger, ~15% on foops).
   - `CS_GROUP_V` is a compile-time `#ifdef __AVX512F__`, so a v4 clone would still use
     16-trial groups. The v4 clone needs a group size of its own, or it gets only part of
     v4's gain.
   - the gain in `bench_march.sh`, with an installed build of each kind.
b. **Restructure accelsearch's hot loops in plain C** (next subsection) and check
   `-fopt-info-vec`. Its targets don't vectorize at *any* `-march`, so dispatch alone can't
   help them.
c. **Highway (2) only on evidence.** Single-threaded, the v4 build already ties Julia on
   eiger (9.37 vs 9.46 s, Julia's start-up included), so explicit SIMD has no demonstrated headroom over gcc at
   `-march=native`. A time-boxed test that would settle it: a ~50-line Highway
   `cs_boxcar_batch` timed against the native build. Adopt Highway if a kernel resists
   vectorization after restructuring, if an SVE target matters to users (Graviton3's
   256-bit SVE; Grace's SVE is only 128 bits wide), or if that test shows real headroom.
   See also `fourier_interpolation_tradeoffs.md` §5 in CoherentSearch.jl.
d. **FFTW feedstock:** no request for x86 (≤4%). NEON on ARM is worth measuring first.
e. **Don't move to `-O3`.** Phase 4 found coherentsearch 1.65x slower at `-O3`, and
   callgrind at baseline flags shows `cs_fill_row` almost doubling its instructions (5.11
   vs 2.67 G; `cs_boxcar_batch` improves, 2.54 vs 3.58 G). The conda-forge package's counts
   match `-O2`: the feedstock's `-O2` follows meson's `-O3` and wins.

### Restructuring accelsearch's hot loops

**Profiles, 2026-11-14** (`tests/accelsearch/profile_accel.sh`, perf, 1 thread, Ter5
DM 238.50, conda-forge flags `-O2 -march=nocona -mtune=haswell -ftree-vectorize`; share of
the run):

| search | eiger (SPR) | fitzroy (SKX) | `subharm_fderivs_vol` | `search_ffdotpows` | `add_ffdotpows` | FFTW |
|---|---|---|---|---|---|---|
| `-zmax 200 -numharm 8`  | 28.6 s | 57.4 s | 22–24% | 21–24% | 17–19% | 30–31% |
| `-zmax 200 -numharm 16` | 49.6 s | 104.3 s | | | | |
| `-zmax 50 -wmax 200 -numharm 8` | 132 s | 241 s | 23–30% | 27% | 19–23% | 23–25% |

- **The jerk profile looks like the acceleration one**, so items 1–3 below matter for both.
- **gcc `-O2` without `-ftree-vectorize` leaves `subharm_fderivs_vol`'s loops scalar**
  (1.3–1.5x slower overall); fixed in `meson.build` (see CHANGELOG). Everything above was
  measured with it.
- **`-march=native`** (with `-ftree-vectorize`) gained 7% on eiger and nothing on fitzroy,
  where the old `search_ffdotpows` got *slower* (jerk: 64 → 94 s). The cause was the
  Skylake **JCC erratum** microcode, not that loop's instructions: the native and nocona
  loops were the same scalar code, but in the native binary the loop's back-edge `jmp`
  ended exactly on a 32-byte boundary, so the loop could not run from the uop cache. perf
  showed 40% of its uops from legacy decode (`idq.mite_uops`), against ~0% for nocona, and
  1.45x the cycles for the same instruction count. AVX-512 frequency licenses were ruled
  out: every build, nocona included, spends ~90% of its cycles in license level 1 (from
  FFTW's own kernels), none in level 2, and `-march=native -mno-avx512f` timed the same as
  native. Sapphire Rapids lacks the erratum. The restructured scan (item 1) removed that
  loop, and native is now 8–13% faster than nocona on fitzroy. Hot loops in other
  functions can land on a boundary by chance in the same way; if a fitzroy profile
  shows odd per-function slowdowns, check `idq.mite_uops` before anything else
  (`-Wa,-mbranches-within-32B-boundaries` is the general fix, at some code-size cost).
- **Thread scaling is poor**: 8 threads give 1.7–2.2x on eiger (16 is slower than 8), and
  16 give 2.1–2.4x on fitzroy. Measured again after item 1 (eiger, native, `-zmax 200
  -numharm 8`): 1/4/8/16 threads take 20.6/14.1/13.8/16.0 s wall, with 20/56/109/254 s of
  user CPU (idle threads spin at barriers). With `OMP_WAIT_POLICY=passive`, 4 threads take
  19.1 s, about as long as 1 thread, so a thread wake-up costs about as much as the work
  it gets. Two causes:
  - About 35–40% of a 1-thread run is serial: `add_ffdotpows` (~26%, no OpenMP at all),
    then the per-call FFTW planning (~5%), median (~2.5%), mallocs and forward FFT in
    `subharm_fderivs_vol`.
  - The parallel regions are tiny: about 12 per block, and blocks are small (below). The
    1/8 harmonic, for example, is 27 kernels of 384-point FFTs.
  See item 4 below.
- On a tiny frequency band, FFTW planning (`fftwf_plan_dft_1d` in `subharm_fderivs_vol`)
  was ~65% of the run, so planning per call is worth caching for short searches.

The earlier profile from item (0), `-zmax 200`, 1 thread, ~27 s with the `fmaf` fix:
FFTW 8.5 s, `search_ffdotpows` 6.9 s, `add_ffdotpows` 5.6 s, `subharm_fderivs_vol` 5.9 s.

**Code paths (from `accelsearch.c`, `accel_utils.c`):**
- **In-memory mode** (`obs.inmem`) is chosen only for `-zmax` searches, when the full f-fdot
  plane fits in `MAXRAMUSE` (2 GB) or `-inmem` is given. Subharmonics then come from the
  stored plane (`inmem_add_ffdotpows`) and need no FFTs.
- **Jerk searches (`-wmax`) never use it.** Long observations don't either: the Ter5
  benchmark file needs 7.91 GB for `-zmax 200` and 5.60 GB for the jerk volume, so both
  ran in standard mode. So standard mode is the one that matters for real searches.
- **Standard mode**, per block of `corr_uselen` interpolated bins:
  `subharm_fderivs_vol(1, 1)` builds the fundamental. Then, for each stage and each odd
  harmonic, `subharm_fderivs_vol` recomputes the subharmonic plane or volume: one complex
  multiply, inverse FFT and power conversion per (z, w) kernel. `add_ffdotpows` gathers it
  into the fundamental, and `search_ffdotpows` scans the fundamental after each stage.
- **Each add and each scan streams the whole fundamental.** With `-numharm 8` that is 7
  adds and 4 scans per block, and with `-numharm 16`, 15 and 5.
  - Blocks are small. For `-zmax 200`, `maxkernlen` is 504, so `fftlen` is 2048 and
    `corr_uselen` is 1544 interpolated bins (772 Fourier bins). The fundamental is 201 z
    rows × 1544 floats = 1.2 MB, which fits in eiger's 2 MB L2 but not fitzroy's 1 MB.
    All the kernels together are 12 MB. (An earlier version of this note said ~6 MB,
    which was wrong.)
  - For `-zmax 50 -wmax 200`, `fftlen` is 2048 (`fftlen_from_kernwidth` gives 1024, but
    `create_accelobs` raises anything below 2048 to 2048), so the fundamental is 21 w × 51 z = 1071 rows ×
    1804 floats = 7.7 MB.
  - So there are thousands of blocks per search, each doing ~12 small parallel loops.

**Shared by both searches:**
1. **[DONE] Threshold scan (`search_ffdotpows`).** Every element used to go through an
   `omp parallel for collapse(3)` that recomputed three indices and branched, though almost
   no element passes `powcut`. Now:
   - A first pass, parallel over (w, z) rows, counts `!(v <= powcut)` per row (NaNs count,
     as before). It vectorizes at baseline flags (16-byte vectors at nocona, 32 at native).
   - The scalar code (sigma, r/z/w, `insert_new_accelcand`) runs serially, only on rows
     with hits, in (w, z, r) order. So there is no critical section, and the candidates no
     longer depend on the thread count (before, they did).
   - Results (1 thread, `-ncpus 1`, Ter5 DM 238.50; nocona → new nocona, native → new
     native). ACCEL files are byte-identical:

     | search | eiger | fitzroy |
     |---|---|---|
     | `-zmax 200 -numharm 8` | 28.2 → 22.6 s, 26.5 → 20.5 s | 57.8 → 46.7 s, 57.5 → 40.7 s |
     | `-zmax 200 -numharm 16` | 49.9 → 42.2 s, 46.9 → 39.6 s | (not run) |
     | `-zmax 50 -wmax 200 -numharm 8` | 131.0 → 101.8 s, 122.8 → 94.2 s | 242.5 → 188.5 s, 253.5 → 173.8 s |

     `search_ffdotpows` drops from 17–32% of the profile to 2–6%; `add_ffdotpows` and
     `subharm_fderivs_vol` are now the top two. With 8 threads on eiger the gain is only
     4% (14.8 → 14.2 s), since the old scan was already parallel, and the serial work
     between the parallel loops still limits scaling.
   - `.txtcand` (the workfile this function writes) can differ in sigma's last printed
     digit between two runs of the *same* binary (FFTW planning, it seems), and `.cand`
     holds uninitialized struct padding, so compare the ACCEL files themselves.
     `profile_accel.sh`'s md5 check used to include both and reported "DIFFERS"
     spuriously; it now checks only the ACCEL files.
2. **[DONE] Harmonic-sum gather (`add_ffdotpows`, now `add_gathered_row` in
   `accel_gather.c`).** The subharmonic's r step is h/N < 1 of the fundamental's, so
   consecutive `rinds` differ by 0 or 1, and any V consecutive outputs read from V
   consecutive inputs. So no period tables are needed: per V outputs, load V inputs at
   `in + rinds[k]` and permute them with `rinds[k..k+V) - rinds[k]` (`vpermps` for
   AVX2, `vpermps zmm` for AVX-512, `tbl` with byte indices for NEON). The SIMD reads
   go up to V-1 floats past a row, so the slot buffers carry `ACCEL_ROWPAD` floats of
   padding. AVX2/AVX-512 sit behind the ifunc dispatch, now shared with coherentsearch
   in `include/simd_dispatch.h`; NEON needs none. Every kernel adds the same floats in
   the same order, so sums are bit-identical; `tests/test_accel_gather.py` checks every
   kernel the CPU has against the scalar loop for all harmonics up to `-numharm 32`.
   - The (r, z) period of 2N noted earlier (ties round to even) still holds, but the
     permute doesn't need it.
   - Not done: an SSE2 version for x86 builds without dispatch (macOS x86-64, or
     `-DPRESTO_NO_DISPATCH`). SSE2 has no variable float permute; it would need a
     switch over the 8 possible 0/1 step patterns per 4 outputs.
3. **[DONE, the row-wise part] Fusing.** `add_search_ffdotpows` computes all of a stage's
   subharmonics first (one slot each, `1 + harmnum/2`), then, per fundamental row, does
   every add and that row's threshold count while the row is in L1, so the fundamental
   is read and written once per stage instead of once per harmonic plus once for the
   scan. The extra memory is about the sum of (h/N)^2 (accel) or (h/N)^3 (jerk) times
   the fundamental per stage: 1.3x for the 8-harmonic stage, 2.7x for the 16-harmonic
   one. The earlier ~3% jerk penalty for separate subharmonic buffers is more than paid
   back.
   - Results (1 thread, `-ncpus 1`, Ter5 DM 238.50, 2 runs + warm-up; master → new).
     ACCEL files are byte-identical in every build, search and host:

     | search | eiger nocona | eiger native | fitzroy nocona | fitzroy native |
     |---|---|---|---|---|
     | `-zmax 200 -numharm 8` | 20.6 → 17.6 s | 18.6 → 15.0 s | 44.0 → 37.1 s | 38.4 → 31.2 s |
     | `-zmax 200 -numharm 16` | 39.4 → 33.2 s | 35.8 → 28.8 s | (not run) | (not run) |
     | `-zmax 50 -wmax 200 -numharm 8` | 102.7 → 86.3 s | 92.8 → 74.5 s | 185.0 → 152.7 s | 171.0 → 131.9 s |

     nocona runs pick v4 on eiger and v3 on fitzroy (no VBMI2). The fused plain-C path
     alone (nocona, `-DPRESTO_NO_DISPATCH`) gives 4-7% on eiger. `-march=x86-64-v3` on
     eiger is within 3% of native. The gather now takes 8-16% of a run (was 23-30%), and
     `subharm_fderivs_vol` plus FFTW are most of the rest.
   - Not done: tiling the fundamental by rows across stages, or computing subharmonic
     rows lazily per tile. With the fundamental already in L2 for accel searches, the
     gain left is small; for jerk (7.7 MB fundamental) it may still be worth a look.
4. **[DONE] Parallelize over blocks, not within them.** Done as described below, with
   two-pass in-memory mode. Every subharmonic shares one per-thread buffer: separate
   buffers made jerk searches ~3% slower on eiger (cache footprint). ACCEL files are
   byte-identical for any `-ncpus`. eiger, native, 1 thread: accel8 20.5 → 18.6 s,
   accel16 39.4 → 35.2 s, jerk 94.7 → 92.4 s. accel8 with 1/2/4/8/16 threads: 18.6, 9.9,
   5.4, 3.4, 4.6 s (was 20.5, 16.7, 14.8, 14.0, 15.6). Why 16 threads are slower than
   8 is still open: the serial kernel generation and candidate optimization (item 5),
   the `ordered` replay, all-core turbo, or shared L3. The original plan: Each thread does a whole block
   (fundamental, subharmonics, adds, scans) single-threaded, in its own buffers. Kernels
   and FFTW plans (made once, up front) are shared and read-only. Use a dynamic schedule
   over the thousands of blocks.
   - **Keep results byte-identical:** each block records its hits (pow, sigma, numharm,
     r, z, w) in scan order. The master feeds them to `insert_new_accelcand` and the
     workfile in block order, the same sequence as a 1-thread run. Results then don't
     depend on `-ncpus`.
   - To handle: `get_fourier_amplitudes`' non-mmap path reads a shared `FILE` (use
     `pread` or a lock); FFTW planning isn't thread-safe; and in-memory mode needs the
     lower-frequency plane first, so it takes two passes (fill the plane in parallel,
     then do the harmonic sums in parallel).
   - Memory per thread is ~2 MB for accel and ~15 MB for jerk. Expect near-linear
     scaling until the shared kernels stop fitting in L3 (12 MB for `-zmax 200`, against
     fitzroy's 13.75 MB).
   - **It must not slow the 1-thread path**, which is the main one: big searches run
     one single-threaded accelsearch per DM trial. Plan caching and buffer reuse come
     with it and help 1 thread (~7%).
5. **Smaller items.**
   - The candidate optimization loop after the search is serial, and each candidate is
     independent: `omp parallel for schedule(dynamic)`.
   - Batched inverse FFTs (`fftwf_plan_many_dft`): a few percent at 2048 points, mostly
     from lower per-call overhead.
   - **[Measured 2026-11-16, branch `accel-fftlen-tuning`] FFT lengths.**
     `tests/accelsearch/fftlen_bench.c` times multiply + inverse FFT for every 7-smooth
     length. The subharmonic lengths (`next_good_fftlen()`) now come from its lower
     envelope on eiger and fitzroy: within 0.3–1% of each host's own best, with FFTW
     3.3.5, 3.3.8 and 3.3.10. With `-nonorm` (identical ACCEL files), old vs new list:
     eiger −0.3/−1.6/−3.5/−10.4/−4.6%, fitzroy −3.0/−2.3/−1.7/−6.3/−3.9% (accel8,
     accel16, jerk, `-zmax 400`, big jerk). It needs fresh wisdom: `makewisdom` now plans
     accelsearch's exact transforms for every length, and `makewisdom -check` says if the
     wisdom is stale. Without it, every new length is re-measured on every run, which
     costs more than it saves.
   - **The fundamental (main) FFT length: 2048 floor kept in default mode.** Sweeping it
     (512–2048, via a temporary `PRESTO_ACCEL_FUNDLEN` override) gave 1280 as the only
     length that never loses much: 0–4.5% faster for `-zmax 50`/`100` on both hosts, ~3%
     slower for `-zmax 0` (which takes <0.5 s). `-zmax 50 -wmax 200` was 22% faster at
     768 on eiger but only 3.6% at 1280 on fitzroy. Too small to justify the change in
     default mode, where the block median would then span 640 bins instead of 1024
     (`numdata = fftlen/2` is the whole block; its scatter is ~1.44/sqrt(N) in power).
     **With `-nonorm`, which has no block median, the floor is now 1280** (2026-11-16),
     except for `-zmax 0`. Changing the fundamental length changes ACCEL files, even
     with `-nonorm` (see the next item).
   - **`-nonorm` is automatic for rednoised input** (`*_red.fft`, `.dat`) that passes
     the normalization check (2026-11-17); `-median` forces the block median. The
     false-alarm test that justified it (eiger, `/data1/simd_bench/falsealarm`):
     1000 pure-noise spectra (Ter5's N and dt, realfft + rednoise), searched both ways at
     `-zmax 0/50/200`. `-nonorm` gave 6–11% *fewer* candidates above sigma 2
     (1.72→1.61, 1.74→1.58, 1.63→1.46 per spectrum, 5–9 standard errors), the same
     number above 3, and statistically identical candidate sigmas (KS p = 0.5–0.85). On
     Ter5 DM 234–248 and the Parkes PM0063 spectrum, every known pulsar was found both
     ways with sigmas within ~1% (Ter5A up to 5% higher at z200 with `-nonorm`); the only
     extra candidates were Ter5A's own r–z sidelobes, which the block median hides by
     suppressing everything in a bright pulsar's block.
   - **The multi-trial sigma is optimistic for noise**, in both modes: the noise
     spectra above gave 0.10–0.13 candidates above sigma 3 per search, ~20x the
     (harmonic stages) x Q(3) that an exact `numindep` would give. The effective number
     of independent trials is probably underestimated. Partly fixed for v6.5.0 (#243): it
     is no longer divided by the number of harmonics summed. The true number probably
     also depends on the harmonic content of the signal, and jerk searches are still
     optimistic.
   - **Candidate merging is insertion-order dependent.** `insert_new_accelcand` keeps the
     higher-sigma of two hits within 15 bins, so in a crowded region which hit survives
     depends on arrival order, which depends on the blocking. Example: Ter5 DM 238.50,
     `-zmax 100 -numharm 8 -nonorm`, fundamental 1024 vs 2048. Both runs find the same
     40,823 hits near r = 149594 (powers within 0.01), but a weak sidelobe of Ter5A's
     2nd harmonic (sigma 3.91, z = 98) survives only at 2048. That is not an edge bug
     and only affects weak hits next to strong ones. An order-independent merge (keep
     each cluster's maximum) would make output independent of block size and thread
     count, which would make testing easier, but it is not needed for correctness.
   - Don't use `OMP_WAIT_POLICY=passive` as a workaround: it is much slower (8 threads:
     20.6 vs 13.8 s).

   Order (1-thread gains first): item 4 (done), then the fused adds and scan of item 3,
   then item 2's SIMD gather, then item 5. The fused adds need all of a stage's
   subharmonic planes at once, so they bring back separate buffers: measure the
   jerk footprint cost against the saved passes.

**Acceleration searches (`-zmax`, w = 0):**
- The work per row is light (one plane, no w loop), so the scan and gather (~45% of the
  profile) dominate after FFTW. Items 1–3 are the whole story.
- In-memory mode (`inmem_add_ffdotpows`, short observations) has the same periodic gather,
  but over rows of a multi-GB plane, so it is memory-bound. Blocking matters more there
  than SIMD.
- The `_trans` variants (`-otheropt`) already try a z-major layout. Benchmark them against
  the new loops before keeping either.

**Jerk searches (`-wmax`):**
- **Profile first.** The kernel count multiplies by the w dimension: (2·wmax/20 + 1) per z,
  so 867 correlations per block for the fundamental at `-zmax 50 -wmax 160`. Expect
  `subharm_fderivs_vol` (correlate, FFT, power) and FFTW to take a larger share than in
  acceleration searches. Note that `-wmax 150` is rounded up to 160.
- Candidate changes:
  - Batch the per-kernel inverse FFTs (`fftwf_plan_many_dft` over a group of kernels, with
    the multiply and power steps fused around it). That gives FFTW longer runs and
    removes per-call overhead.
  - Block the fundamental volume across w planes, as in item 3; it matters more here
    because the volume is ~4x larger.
  - Low harmonics reuse a few subharmonic w planes many times: `calc_required_w` rounds
    to `ACCEL_DW = 20`, so for h/N = 1/8 at `-wmax 160` only 3 subharmonic w planes
    exist. A gather ordered by subharmonic plane would keep each plane in cache.
- Items 1 and 2 still apply, now with a w loop outside.

Measure each change with A/B runs with `tests/accelsearch/profile_accel.sh` (one FFTW
and wisdom for all variants, hyperfine, perf profiles, and an ACCEL md5 comparison). Keep ACCEL files byte-identical, as the
`fmaf` fix did, or explain any change.

### Scope of the port

**In:** the production search from CoherentSearch.jl v1.0.0, single precision throughout:
- direct interpolation plans (`DirectPlan`, `build_group_table`) and the V=32 group kernel;
- base and stride-`k` decimated inverse FFTs (`fftwf_plan_many_dft_c2r` with `istride = k`);
- analytic σ (default), `--sigma measured` (quickselect MAD — the red-noise fallback), and the
  band-limited boxcar normalization (`_boxcar_shape!`) plus the σ sanity check;
- the `Float32` batched boxcar gate with exact rescore above `exactcut`, the ladder-pruned
  width bank, and chunk starts / Nyquist give-up;
- duplicate and harmonic collapse, a candidate output file, and multi-file invocations;
- OpenMP over whole chunks, round-robin (`schedule(static,1)`), one private workspace per
  thread, all FFTW planning before the parallel region;
- **PGPLOT candidate plots** (`/CPS`, `/PNG`), drawn per file as each search finishes, plus a
  small replot tool that reads a saved candidate file. Profile reconstruction
  (`candidate_profile`) is microseconds per candidate.
- `bin/sift_candidates.py` (pure stdlib) moves over unchanged.

**Out:** the metric-statistics/normalize histograms, the reference/oracle paths, the
`Float64` profile path, the toy search, and the GPU.

### Validation

The Julia correctness chain (Python oracle → Julia reference → Julia production) gets one more
link: Julia v1.0.0 production → C.

- **Not byte-identical to Julia, by design:** FMA contraction and summation order differ, and
  FFTW `MEASURE` plans differ between processes.
- **Pin:** per-trial metrics from Julia's `chunk_metrics` on fixed chunks, committed as small
  fixtures, against a C dump mode at about 1e-6 relative. Candidate sets must be identical
  above threshold plus the gate margin on a few real files (e.g. `PM0063`, NGC6624).
- **Within C,** keep the Julia standard: deterministic and chunk-invariant output, checked by
  `diff` on the candidate file.
- **Per kernel:** re-sweep the constants tuned under Julia/LLVM (`V = 32`, `_BC_BATCH = 128`,
  `BJ = 8`) on fitzroy (Skylake-SP), foops (Comet Lake) and an aarch64 host, and audit the
  disassembly of every hot kernel for scatters and 512-bit code.
- **Watch item:** FFTW's c2r overwrites its input by default, and every decimated pass reads
  `ftprofs` after the base pass. Use `FFTW_PRESERVE_INPUT` (supported for rank-1 c2r) or a
  separate buffer, and check what FFTW.jl does rather than assume.

### Prerequisite: CI and a real test suite (do this first, on `master`)

PRESTO has had no CI since the stale Travis setup was removed in 2026-07. The port needs a
harness anyway, and that harness is most of the CI. This work is independent of the port and
benefits everything, so it goes straight to `master`:

1. **[DONE]** GitHub Actions + pixi (`.github/workflows/ci.yml`, `prefix-dev/setup-pixi`)
   runs `pixi run test` on linux-64, linux-aarch64 and osx-arm64. The test list is explicit in
   `pixi.toml`: `test_barycenter.py`, `test_binary_calcs.py` (rewritten from a plotting demo
   into two real checks), `test_maximize_rz.py`, the fftfit suite, and
   `test_presto_python.py`.
   - Triage of the stale scripts in `tests/`: see "A more standard test suite" below.
2. **pytest as the single runner**, driving executables through `subprocess`. Mostly done;
   the rest is in the same section below.
3. **[DONE]** End-to-end tests on synthetic data generated in-test
   (`tests/test_pipeline_synthetic.py`, generator `tests/synthpulsar.py`): a 23.4567 Hz,
   10%-duty, S/N 12, DM 50 pulsar in a 64-channel 8-bit filterbank, through prepdata and
   prepsubband (4 DM trials), realfft, rednoise, `accelsearch -zmax 0` and prepfold (on the
   `.dat` and on the raw filterbank). Results are checked against the injected values with
   tolerances, not bytes. 1-, 2- and 4-bit files are checked channel by channel against both
   readers, and the pulsar must still be found at those depths. Runs in ~6 s. PSRFITS,
   rfifind and `accelsearch` with `-zmax > 0` are not covered here, but the real-data tests
   (item 5) cover all three.
4. **[DONE]** The aarch64 signed-8-bit check is a permanent test (the round-trip of every
   sample format through `prepdata -dm 0`), and CI also builds on linux-64 with
   `-funsigned-char`. With the pre-6.1.1 `char` code put back, that job fails exactly the
   signed test, so the bug class is caught on x86 too.
5. **[DONE] Scheduled real-data tests** (`.github/workflows/realdata.yml`, `pixi run
   test-realdata`, ~7 min): weekly and on demand, on linux-64, linux-aarch64 and osx-arm64.
   The 173 MB Terzan 5 PSRFITS file lives on the repo's `test-data-v1` release, not in git
   (`tests/prepfold/get_test_data.sh` fetches and checksums it; new data go under a new tag).
   `tests/test_realdata_search.py` runs rfifind → prepsubband → realfft → rednoise →
   accelsearch → sifting → prepfold and `single_pulse_search.py`, checked against the
   Ter5A/Ter5N timing solutions (Doppler-shifted f and z, DM, and Ter5A's single pulses
   phase-locked to its ephemeris). Then come the `prepfold_tests.sh` and
   `prepfold_multi_tests.sh` regression suites. Possible additions: a second
   dataset in another format (e.g. the 4-bit `GBT_Lband_PSR.fil` from the tutorial, on the
   same release), `-zmax > 0` folding of a `.dat` from an accelerated candidate, and the
   `-ncpus` determinism check from `tests/prepfold/determinism_check.sh`.

The feedstock's own tests remain the release-time check; CI catches problems before they get
there.

### Workflow: a long-lived feature branch

This departs from the usual direct-to-`master` workflow (see CLAUDE.md), because it is exactly
the "very large-scale change" that rule reserves branches for: a new executable, a new
dependency (Highway), and C++ in the build for the first time.

- CI (above) and the `-march=x86-64-v3` measurement went to `master` as usual (done, and
  the feedstock microarch change was dropped) — neither needed the port.
- The port lives on a branch, e.g. `coherent-search`, rebased on `master` periodically so it
  runs under CI from day one.
- Merge into `master` via a PR once phase 3 below passes its pins on all CI platforms; a
  release with the new tool follows. **Done:** fast-forwarded into `master` on 2026-11-10
  (0050861) once CI and the real-data tests passed on every platform, and released as
  v6.2.0.

### Phases

0. **[DONE] Reference numbers from Julia** (`tests/coherentsearch/`, `tests/test_coherentsearch.py`,
   in `pixi run test`). A committed 256 KB synthetic `.fft` with two pulsars;
   `gen_fixtures.jl` dumps CoherentSearch.jl's own numbers stage by stage for four 160-trial
   chunks at the CLI defaults: filled harmonics, interpolated stacks, profiles, and for each k
   = 1–6 the width banks, analytic and measured σ, shape factors and every per-trial metric
   (exact Float64 path, plus the Float32 production path, which is within 2.4e-6). It also
   dumps a full search's 295 chunk starts, its 1095 raw candidates above threshold 6 and the
   default `.cohout`. `cs_oracle.py`, a plain NumPy statement of the algorithm, reproduces
   all of it (metrics to 3e-14). It is the specification the C code follows, and the C
   dump mode will be checked against the same fixtures.
1. **[DONE] Single-threaded scalar C for one chunk** (`include/coherentsearch.h`,
   `src/cs_interp.c`, `src/cs_metric.c`, `src/cs_chunk.c`; for now linked into executables,
   not libpresto). It covers the exact-rational interpolation plans (and the non-rational
   fallback), the batched FFTW c2r with `FFTW_PRESERVE_INPUT`, and every decimation k with
   its pruned width bank. It computes the analytic and measured σ, the shape factors and the
   per-trial boxcar metric, all in float32 like Julia's production path. More than planned:
   the decimated passes, pruned widths and measured σ came along because they are only a
   strided view of the same stacks. The `cs_dump` test helper writes one chunk's stages;
   `tests/test_coherentsearch.py` checks them against the Julia fixtures. Integers, analytic
   σ and shapes match exactly; stacks match to 2.8e-7, measured σ to 2e-7 and metrics to
   2.9e-6 (Julia's own float32 path is 2.4e-6 from exact). Clean under valgrind.
   **Not done, deliberately:** the batched float32 *gate*. In scalar C it would be the same
   arithmetic as the exact rescore, so it only pays as a SIMD kernel and moves to phase 4.
   The plain per-trial interpolation loop also replaces Julia's trials-axis group kernel
   (`build_group_table`); that is a SIMD layout, likewise phase 4.
2. **[DONE] The full search** (`src/cs_search.c`, `src/coherentsearch.c`,
   `clig/coherentsearch_cmd.cli`, `docs/coherentsearch.1`, `src/Makefile`). It covers the
   chunk loop with `chunk_starts` (forced splits where a harmonic starts or stops fitting),
   the analytic-σ sanity check, and candidate collapse (duplicates, then harmonics, both
   with stable sorts as in Julia). Duty cycles come from an m = 64 refold (`measure_ducy`),
   and the output is the `.cohout` file. Candidates are a plain growable array, not
   accelsearch's `GSList`: the search collects them and then sorts and collapses them in
   passes, and phase 3's per-thread lists merge more simply. On the synthetic file the
   chunk starts are identical, so are the 1095 raw candidates above threshold 6
   (bit-identical r, metrics within 3.8e-6), and the default `.cohout` is
   **byte-identical** to the Julia CLI's. 1.3 s single-threaded (foops) for 491k trials ×
   6 folds. Clean under valgrind.
   Differences from the Julia CLI: it always writes `<input>.cohout` (beside the input, or
   in `-outdir`; `-o` for one file) instead of stdout for a single file, PRESTO-style
   single-dash options, `-measuredsigma` for `--sigma measured`, and `-lobin` takes effect
   whenever it is given rather than whenever it is not 100. Left out on purpose:
   `--precision f64`, `--metricstats`, `--normalize` and the GPU (see "Out" above).
   **Known-pulsar labels (added after phase 4's first round):** `cs_identify_known()`
   runs `comp_psr_to_cand()` on each reported candidate, with accelsearch's matching (a
   catalogue pulsar's harmonics 1–40 within 5 bins, or 0.1% for binaries, plus ±20-bin
   "SL" sidelobe matches, within 10 beam diameters of the pointing). A "Known PSR"
   column appears in the `.cohout` only when something matches (`sift_candidates.py`
   reads just the first six columns), and the plots show the name in bold red.
   On PM0063 the candidate is labelled PSR J1020-6026. On the Terzan 5 test
   observation (four DMs, 236–242) it labels Ter5A and its 2nd–6th harmonics, Ter5C
   and Ter5N. With short observations the sidelobe matches are loose (±20 bins is
   ±0.6 Hz at T = 33 s). That Ter5 data also trips the analytic-σ warning (a factor
   of 2.35 at 0.1 Hz), with spurious 0.11–0.12 Hz candidates. Julia reports the
   identical numbers, so it is the rednoised spectrum's lowest bins, not the port.
3. **[DONE] Throughput and plots.**
   - **OpenMP** (`-ncpus`) over whole chunks, round-robin, with one workspace per thread
     built up front. Each chunk keeps its own candidates and they are joined in chunk
     order, so output is byte-identical for any thread count (checked by a test).
   - **Multi-file runs** reuse the workspaces and FFTW plans.
   - **Wisdom:** the batched c2r plans come from FFTW wisdom when it exists, and
     `makewisdom` now stores them for the default `-nharms`/`-blocksize`, sharing
     `include/cs_fftplan.h`. Otherwise they use FFTW_ESTIMATE, never run-time MEASURE,
     whose timing-dependent choices would change results in the last bits from run to
     run. Wisdom makes the transforms 1.8x faster.
   - **Plots:** `-plot` draws PGPLOT pages of the candidates' profiles, refolded at full
     depth with an m = 64 kernel, 15 to a portrait page; this is `src/cs_plot.c`.
     When Ghostscript is available it also renders the PostScript into PNGs, as prepfold does,
     because PGPLOT's PNG driver draws poorly (and valgrind finds uninitialised reads
     inside it). `-replot` redraws from an existing `.cohout`, which stands in for a
     separate replot tool.
   - **Timings (foops):** on PM0063 (8.4 M points, 0.1–125 Hz), C and Julia give the
     same single candidate (S/N 11.65, 7.1185 Hz) from the same 108 trials. C takes
     **92.9 s on 1 thread and 40.6 s on 4**, against Julia's 35.2 s and 17.9 s. The C
     profile is 45% boxcar scan, 30% interpolation and 24% FFTW. Those are exactly the
     three places Julia uses SIMD layouts (the batched float32 gate, the trials-axis group
     kernel) and PATIENT wisdom, so phase 4 is where the C catches up.
   *Merge point* once phase 4 brings the speed to at least Julia's.
4. **SIMD.** *In progress, plain C first (Highway deferred to see how far that gets).*
   - **Done:** the two batched layouts from Julia, written as plain C loops that gcc
     auto-vectorizes at conda-forge's baseline flags (SSE). Both give results
     **bit-identical** to the scalar code, since each lane does the same float32 operations
     in the same order, so no gate or exact rescore is needed.
     - The boxcar scan transposes `CS_BC_BATCH = 64` profiles into a tile and runs the
       recurrence across them (2.5x on that kernel).
     - The interpolation uses trials-axis groups of `CS_GROUP_V = 16` (Julia's
       `build_group_table`): one contiguous matrix-vector product per group.
   - `makewisdom` now always plans these transforms with PATIENT. EXHAUSTIVE takes 20x
     longer to plan and is no faster.
   - **PM0063, full band (foops):** 92.9 → **41.2 s** on 1 thread (Julia 35.2 s), and
     40.6 → **19.6 s** on 4 (Julia 17.9 s). The `.cohout` is unchanged.
   - **Measured and rejected:**
     - V = 32 groups (slower with both SSE and AVX2);
     - a single V-float GCC vector type, or an array of 4-float vector types, for the
       group accumulators (slower; gcc lowers them badly);
     - phase-outer/width-inner boxcar loops;
     - `-O3` (1.65x *slower*).
     An `x86-64-v3` build is only ~10% faster, so these kernels are not mainly limited by
     vector width.
   - **Profile now:** boxcar ~37%, interpolation ~31%, FFTW ~29% (at PATIENT, so near
     its floor).
   - **eiger** (Xeon w5-3433, Sapphire Rapids, AVX-512; `-march=native` system gcc 14.2),
     PM0063 full band. Identical `.cohout` from both codes at every thread count:

     | threads | C | Julia |
     |---|---|---|
     | 1 | 20.2 s | 19.4 s |
     | 4 | 5.80 s | 5.74 s |
     | 8 | 3.25 s | 3.54 s |
     | 16 | 1.87 s | 2.54 s |

     Interleaved runs (0.1–30 Hz, 1 thread, ±1%) on that machine: baseline flags 6.43 s
     and native 6.44 s, with batch sizes 32 / 64 / 128 at 6.59 / 6.44 / 7.56 s, and
     `CS_GROUP_V = 32` at 5.72 s. So wider vectors alone buy nothing, but AVX-512's 32
     registers fit 32-trial groups. `CS_GROUP_V` is now 32 when `__AVX512F__` is
     defined and 16 otherwise; conda-forge's baseline builds keep 16.
   - **fitzroy** (Xeon Silver 4114, Skylake-SP, AVX-512; `-march=native` gcc 14.2; a
     RAID resync was running, so ±5%), 0.1–30 Hz, 1 thread: baseline flags 12.6 s;
     native 11.2 s with V = 16 and 10.9 s with V = 32; batch sizes 32 and 128 at 11.9
     and 12.2 s. So V = 32 under AVX-512 and a batch size of 64 hold here too. Full band
     against Julia, identical output:

     | threads | C | Julia |
     |---|---|---|
     | 1 | 38.6 s | 45.3 s |
     | 10 | 4.94 s | 6.38 s |
     | 20 | 2.81 s | 5.08 s |

   - Still open: an aarch64 host (NEON has 32 registers, so V = 32 may win there too),
     disassembly audits, and Highway only if a kernel still needs it.
5. **Afterwards, optional:** `accelsearch`. See "Restructuring accelsearch's hot loops"
   above: plain-C restructuring first, Highway only where that fails.

### Open questions

- The candidate-file format: `.cohout` for now (what CoherentSearch.jl and
  `sift_candidates.py` use); something `ACCEL_sift`/`prepfold`-friendly could follow. The
  tool's name is decided: **`coherentsearch`**.
- Whether to accept C++ in libpresto at all, or keep the Highway kernels in a separate small
  library linked only by the executables that use them.
- Whether `--sigma measured` should warn, or switch automatically, when the σ sanity check
  fires (Julia warns and does not switch).
- A cheaper alternative to rule out first: Julia 1.12's `juliac --trim` for a self-contained
  executable. Likely fragile with FFTW.jl and ArgParse, and it still does not slot into
  PRESTO's meson build or the feedstock, so it is not the plan.

## Other open items

### A more standard test suite (added 2026-12-31)

The tests are good, but how they are organized is not. As of v6.5.0 there are about 70
`tests/test_*.py` files, most of them small and from the bug-fix PRs of December 2026. They
are listed by hand in `pixi.toml`, since `tests/` also holds stale scripts that pytest must not
collect, so a new test that is not added to the list never runs. The helpers are copied from
file to file: about 40 files define their own `run()`, 25 their own `.inf` template, and 16
their own `write_fil()`. The aim is that a plain `pytest` does the right thing, as in most
Python projects. In this order, since each step makes the next one easier:

1. **Clear out what is not a test.** Item by item, convert to a real test, move to
   `examplescripts/`, or delete (each removal approved first): `tests/dedisp.py`,
   `tests/test_max_rzw_harmonics.py`, `tests/process_example_data.sh`, `tests/python/`, the
   old C programs and `.mak` files in `tests/`, and the f2py-era demo
   `python/fftfit_src/test_fftfit.py` (superseded by the real fftfit tests beside it).
2. **Shared helpers.** Put one `run()`, `.inf` writer, `write_fil()` and `.bestprof`/ACCEL
   reader in a helper module (`synthpulsar.py` is a start), with fixtures in `conftest.py`.
3. **Combine the small files by tool or topic**, on top of those helpers, e.g. `test_get_toas*`,
   `test_readpar_*`, `test_ignorechan_*`, `test_rfifind_*`, `test_single_pulse_*`,
   `test_zapbirds_*`, `test_prepfold_*`, `test_sigproc_*` and the `*_gap` tests. Maybe 20-25
   files in the end. Only move tests in these commits, and check that the number collected and
   passed stays the same.
4. **Standard configuration and automatic discovery.** Add a pytest configuration (`testpaths`,
   registered markers, strict markers) and replace the list in `pixi.toml` with `pytest`. Use
   markers such as `slow`, `realdata` and `tempo2` instead of separate lists, with the real-data
   tests skipped if the data are absent. Keep the `pixi run test` and `test-realdata` tasks, as
   CI uses them.
5. **Make `test_presto_python.py` real pytest tests.** It is one of the most important tests
   (the SWIG wrappings), but it is a script with top-level asserts, so it stops at the first
   failure and needs its own command. Keep every check.
6. **Bring the shell suites into pytest**: `tests/prepfold/prepfold_tests.sh` and
   `prepfold_multi_tests.sh`, one parametrized test per fold, writing to `tmp_path` and not
   into the source tree.
7. **Run in parallel** with `pytest-xdist`. The quick suite takes several minutes in one
   process, but ~100 s when split over 5 on a desktop. The tests must not share output files,
   and `OMP_NUM_THREADS=1` avoids oversubscribing the CPUs.

Possible later: coverage reports (`pytest-cov` for the Python, `gcov` for the C) to find what
is not tested at all, and C unit tests registered with `meson test` for routines that are hard
to reach from Python. Update the "Tests" section of `CLAUDE.md` with each step.

### Long-term improvements to candidate sifting (added 2026-12-06)

`coherent_sift.py` now tests each candidate's S/N against DM using dispersion smearing, and
links observations by chance probability (CHANGELOG, d0eccde and the commit after it).
`sifting.py` and `ACCEL_sift.py` do neither.  The motivating job: thousands of `accelsearch`
candidate files (with and without acceleration) from many dozens of Terzan 5 observations.

What `sifting.py` does now, and the problem with each step:
- **Duplicates across DM** (`remove_duplicate_candidates`) are merged within a fixed
  `r_err = 1.1` bins.  Acceleration was not considered when this was written.  A
  `zmax > 0` candidate's r and z covary, so the match should be in (r, z), with a
  tolerance of a few bins in z as well.
- **DM tests** (`remove_DM_problems`) require at least `min_num_DMs` hits, a peak above
  `low_DM_cutoff`, and no gaps between hits.  Counting DM trials is a poor test.  A
  millisecond pulsar on a fine DM grid spans only a few trials, and broadband RFI spans
  them all.  The curve fit in `coherent_sift.py` uses each candidate's period and duty
  cycle and the band from the `.inf`.  It would port almost unchanged.  `ACCEL` files do
  not store a duty cycle, so the fit would use the harmonic count, as `coherent_sift.py`
  does when the duty-cycle column is missing.
- **Rejection by hard thresholds** (sigma, harmonic power, period limits) throws
  candidates away silently.  `coherent_sift.py` flags and ranks instead, and keeps
  everything.  `--min-score` trims the tail.
- **Harmonic removal** (`remove_harmonics`) is the item in the next section.
- **No cross-observation stage.**  Each observation is sifted alone.  The lesson from
  `coherent_sift.py`: with ~1e5 noise detections per observation, two candidate lists
  match by chance constantly.  "Seen in N observations" is worthless without a chance
  probability.  For two MeerKAT NGC 6624 observations, a fixed 1e-5 window made 43,000
  chance pairs, which buried known MSPs.  The fix is to score each match against the
  other list's own density of candidates as strong as it, at the same DM, and as close in
  frequency, with a trials correction (`Nchance`).  Match frequencies on two levels:
  within ~1/T for isolated pulsars, and fractionally (~1e-4) for binaries.  For
  accelerated candidates, z (and so the line-of-sight acceleration) changes with orbital
  phase between epochs, while the frequency stays within v/c.  So a link should compare
  frequency, not z.

Plan: factor the parts that do not depend on the format out of `coherent_sift.py`
(dispersion fit, chance-probability linking, traces, HTML report).  Then put thin
readers in front of them for `ACCEL` and `.cohout` files, rather than patching
`sifting.py`'s pipeline of hard cuts.  Validate on the Terzan 5 set, where dozens of known
pulsars, many of them binaries, give the ranks to score against.  Keep `ACCEL_sift.py`'s
current behaviour available until the new path has been tested on real searches.

### Harmonic removal at low Fourier frequency (added 2026-12-05)

`coherentsearch` (2c32a49) and `accelsearch`'s `eliminate_harmonics` now use one rule:
`hi/lo ~ n/m` within `tol` bins on the shared comb (`|m*hi - n*lo| <= tol*m`), with n, m
capped at `min(16, floor(sqrt(lo)))`.  Unrelated pairs pass by chance with probability
~0.19 N^2 tol / lo, so the old fixed N = 16 merged a large fraction of all pairs at low
turn counts.  Measured chance-merge rates for random pairs (partner within 16x) against
the lower candidate's Fourier bin:

| turns | old accelsearch | `ACCEL_sift.py` | new accelsearch (0.35) | coherentsearch (0.25) |
|---|---|---|---|---|
| 20 | 65% | 31% | 3.7% | 2.6% |
| 100 | 20% | 6.7% | 3.8% | 2.8% |
| 1000 | 2.1% | 0.8% | 1.1% | 0.8% |

Open:
- **`sifting.py`'s `remove_harmonics`** (what `ACCEL_sift.py` runs) still uses integer
  ratios n and 1/n up to 16 with `r_err = 1.1` bins.  It is better than the old
  accelsearch rule (it skips fractional ratios) but would gain the same way below a few
  hundred turns.  Its candidates are optimized, so 0.25 bins (as in `coherentsearch`)
  probably suffices; measure first, since it also links candidates across DMs.
- **`ACCEL_CLOSEST_R = 15`** in `insert_new_accelcand` merges any two candidates within
  15 bins during the search, a +-30% window at 50 turns.  It exists to stop one signal's
  r-z response from producing many candidates, so it should probably scale with `zmax`
  and not exceed a fraction of r.  Not yet measured.
- **A tighter rule may be better still.**  The per-pair rate multiplies by the number of
  stronger candidates a weak pulsar is checked against.  The S1 Monte Carlo for the
  CoherentSearch.jl referee response will show whether 0.25 bins and sqrt(r) are tight
  enough.  Details and the measurements: the CoherentSearch.jl Claude memory note
  `referee-response-2026-12.md`.

### `-flatten` follow-ups (bandpass flattening, added 2026-11-28)

`-flatten` (`src/flatten.c`) for prepdata/prepsubband/mpiprepsubband. On the GBT UWBR scan
`~/data/UWBR/vegas_61355_83367_J2215+51_0007_0001.fits` (DM 69.2, folded at the
`..._2.61ms_Cand.pfd` ephemeris with no search), J2215+5135 came out at:

| | plain | `-flatten` |
|---|---|---|
| with the rfifind mask | 13.8σ | **15.1σ** |
| no mask | 8.6σ | 7.1σ |

To do, before or soon after committing:
- [DONE 2026-11-28] mpiprepsubband `-flatten` under MPI (`mpirun -np 4`, Ter5 file): its
  `.flatten` file is identical to prepsubband's, and Ter5A/N's accelsearch sigmas change
  the same way (Ter5A at DM 242: 89.59 -> 89.73σ; prepsubband 89.20 -> 89.33σ).
- **Find out why `-flatten` loses without a mask.** The suspected cause: flattening runs
  after `clip_times()` (read → clip → mask → ignorechan → flatten), so clipping sees the raw
  zero-DM sum, which the high-σ channels dominate. Impulsive RFI in low-gain channels gets
  past the clipping, and 1/σ then amplifies it. Check that first (e.g. look at which
  channels the clipped spectra come from). The likely fix is to flatten before clipping.
  That needs the reader padding, the mask fill values and `clip_times()`'s running channel
  levels (`s->padvals`) all in flattened units, which is why it wasn't done first.
  But note: prepfold on the same raw file (folded at the `.pfd` ephemeris with `-topo
  -nosearch`, 128 subbands, 64 parts) does *not* lose without a mask:

  | | plain | `-flatten` | `-normalize` | both |
  |---|---|---|---|---|
  | mask | 14.8σ | **15.4σ** | 13.9σ | 15.0σ |
  | no mask | 10.2σ | 13.3σ | 13.7σ | 14.7σ |

  So the loss is specific to the 1-D dedispersed series (prepdata) and its fold. prepfold's
  per-subband, per-part statistics probably soak up the RFI that hurts prepdata's series.
  Worth understanding before changing the clipping order.
- **Test clipping as the backup source of the statistics.** Without a `.stats` file, a
  pre-pass reads 32 stretches spread through the file and keeps only the spectra that pass
  `clip_times()`'s zero-DM cut. Compare that with taking the channel sigmas and means from
  `clip_times()`'s own running estimates (clipping is on by default). The weights must
  still be fixed for the whole observation, so this needs a warm-up or freeze step. Compare
  both against the rfifind-stats path on the same data.
- **A real-data test for `-flatten`.** The Ter5 test file (2-bit, 64 channels, a fairly flat
  band) barely changes with `-flatten` (Ter5A/C/N within ~1%), so it isn't worth adding
  there. Scott may make a downsampled (in time and/or frequency) raw file of GBT UWBR data,
  which has dramatic channel-to-channel differences (σ ranging over 100×, dead stretches,
  wide RFI bands), as a new `test-data-vN` release asset. Then test that `-flatten` zeroes
  the expected channels and beats a plain fold or search of a known pulsar.
- 2-bit data: in the Ter5 file, channel 57 (2318 MHz, SiriusXM band) has σ 3× below its
  neighbours, so it gets the largest weight (5.7). It is probably mostly zeros, not low
  gain. The σ/μ test that would catch it is off for 2-bit data. Consider a test suited to
  low-bit data (e.g. the fraction of samples at the mean level).
- [DONE 2026-11-28] `-flatten` for prepfold and prepfold_multi (hook in
  `identify_and_open_input()`; prepfold_multi's cmd files hand-edited to match).
  prepfold's `-normalize` is a different, post-fold operation and stays as it is.

### libpresto headers and soversion

`libpresto` installs as an unversioned `.so` with **no headers** (only `presto.pc`), so nothing
can link against it from the conda package, and the recipe declares no `run_exports`. To open
that up: install the headers under `include/presto/` (names like `mask.h`, `median.h`,
`vectors.h` are too generic for a shared `include/`), give the library a `soversion:`, and only
then add `run_exports` in the feedstock. Relevant to the C++/Highway question above.

### [DONE] mpiprepsubband output does not match prepsubband

Fixed 2026-11-28. Two bugs: mpiprepsubband's nodes primed `prep_subbands()` with a whole
extra pass of `blocksperread` blocks, dropping the first `blocksperread - 1` raw blocks (the
1024-sample lag on Ter5); and `read_subbands()` (prepsubband, prepfold) and prepfold_multi's
reader didn't count the priming block, so the mask was looked up one block early. Now the
two programs write byte-identical `.dat` files on Ter5 (mask, clipping, barycentering,
downsampling) when every DM trial is the same (`-dmstep 0`). With a DM range they still
differ slightly by design: mpiprepsubband makes subbands at each node's average DM, and
prepsubband at the global one. Still open: a test of that, which needs MPI in CI (or a
skip-if-no-`mpirun` test using `-dmstep 0`).

### Make the pulsar-database code more robust

`src/database.c` (`read_database`, `comp_psr_to_cand`, `comp_bin_to_cand`,
`comp_rawbin_to_cand`) is very handy for searches of fields with many known pulsars, such as
globular clusters, but it is old code. It keeps the whole catalogue in a static array of
fixed size `NP`, matches by pointer-keyed statics (one such cache was removed for
coherentsearch), writes into caller buffers of implied size, and exits if `pulsars.cat`
is missing. Worth a cleanup: a loaded-catalogue struct instead of statics, explicit
buffer lengths, an error return instead of `exit`, and perhaps an option to drop the
loose sidelobe matches.

### OpenBLAS threads spin in every PRESTO tool

libpresto links GSL, whose conda-forge build needs `libcblas.so.3`, which is OpenBLAS
(pthreads) by default. OpenBLAS starts one thread per core at load time, even though PRESTO
never calls BLAS, and each busy-waits about 0.1 s before sleeping. Measured 2026-11-10 on an
8-core machine: `coherentsearch` used ~0.7 s of extra CPU on both a 0.7 s and an 18 s run,
so it is a fixed cost per process, not continuous. It matters for many short runs, for one
job per core over many DMs (the reason `-ncpus` defaults to 1), and on many-core nodes,
where each process starts that many threads. `OPENBLAS_NUM_THREADS=1` removes it. The pixi
environment now sets it on activation, and README.md recommends it.

Still open, for the conda-forge package:
- An `etc/conda/activate.d` (and `deactivate.d`) script in the recipe could set it, but it
  would apply to the whole environment, making NumPy/SciPy linear algebra single-threaded
  for users who rely on it, and it does nothing for binaries run without activation.
- Better: stop loading OpenBLAS at all. libgsl itself needs a CBLAS, but conda-forge's gsl
  also ships its own `libgslcblas`; linking libpresto against that ahead of `libcblas` may
  not be enough, since libgsl's own NEEDED entry still pulls in `libcblas.so.3`. Check
  whether anything in libpresto needs a fast BLAS, and whether the GSL routines it uses
  touch BLAS at all.

### FFTFIT uncertainty calibration

Both FFTFIT methods under-cover their 1-sigma errors by ~5–15%, worst for broad profiles (e.g.
kappa = 1: aarchiba 0.656, classic 0.625 against 0.683). It is inherited from the Fortran, not a
regression. `aarchiba` is the better starting point: resolve Anne Archibald's
`std`-normalization `FIXME`, look at linearization bias for broad profiles, or validate an
empirical inflation factor against the coverage tests.

### Small issues found while writing the synthetic tests

- `sifting.candlist_from_candfile` requires `_DM<float>` in the filename (`_DM50.00`, not
  `_DM50`) and raises otherwise.
- Raw-data readers work in fixed blocks (2400 spectra for SIGPROC), and prepdata drops the
  final partial block, padding it with the mean and recording that in the `.inf`. For a file
  of only one block, the padding value is 0 instead of the mean. Harmless, but odd.

### `prepfold_multi` generated command-line files

`src/prepfold_multi_cmd.[ch]` need **manual** edits after `pyclig` generates them from
`clig/prepfold_multi_cmd.cli`. Fix the generator or the `.cli` so it regenerates cleanly like
every other tool. Until then, do not blindly overwrite the hand edits.

### [DONE] Polyco folding in `prepfold_multi`

Done 2026-11-14, mostly as planned here. The candidate file has a `par` column (rows with a
par file fold like `prepfold -par`), `-timing` is a flag that needs a par file on every row,
and `-usepoly` (plus the automatic > 2 hr switch) works per candidate. How it was done:

- `polycos.c` keeps its state in a `polycoset` (`getpoly_set()`/`phcalc_set()`; a NULL set
  is the static default that `getpoly()`/`phcalc()` use), and each `foldcand` has a
  `polycoset *polycos`.
- Instead of making `cmd->polycofileP` etc. per-candidate fields, each candidate gets its
  own copy of the `Cmdline`, in which `make_parfile_polycos()` (factored out of
  `resolve_fold_params()`) or `setup_usepoly_polycos()` sets `psrname`/`polycofile`. The
  shared code then needs no change.
- `make_polycos()` runs `cd tmpdir && tempo2 ...` rather than `chdir()`. Polyco generation
  is still serial (in the setup loop), at ~1 s per candidate.
- `polyco_block_phase()` holds the per-block phase/frequency step of `fold_timeseries()`,
  and `prepfold_multi` calls it per candidate in the parallel fold loop.
- Tests: `prepfold_multi_tests.sh` folds Ter5 A, C, N and O with `-timing` and checks A and O
  against single `prepfold -timing` runs, plus a `-usepoly` case.

Possible follow-ups: generate the polycos in parallel; `-polycos` (a user-supplied polyco
file holding several pulsars) as another candidate-file column.

### Python docstrings, type hints and ruff

Continue adding numpy-style docstrings and type hints across `python/presto`, especially
`psr_utils.py`, `prepfold.py`, `psrfits.py`, `spectra.py`, `filterbank.py` and `sifting.py`, and
ruff-format the files touched.

### Remaining replaceable code

- `python/presto/parfile.py` optionally imports the old `slalib` package (`sla_ecleq`/
  `sla_eqecl`/`sla_eqgal`). Move these to astropy (already required), minding TEMPO's
  ecliptic-obliquity conventions.
- Parts of `misc_utils.c` still originate in Numerical Recipes; replace them with GSL/ERFA
  where possible.
- Further dead-code removal stays item-by-item, with each removal approved first.

## Postponed, potentially indefinitely

### Drop support for retired pulsar backends

Remove the code for old backends (Spigot, BCPM, WAPP, and others), believed to affect only the
`readfile` code path. Postponed: the code compiles without warnings and is unlikely to be
touched again, and old files from those machines still turn up, where `readfile` is very useful.
