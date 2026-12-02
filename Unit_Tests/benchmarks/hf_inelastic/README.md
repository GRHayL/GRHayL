# Heavy-flavor inelastic scattering benchmark

This benchmark measures the per-cell cost of neutrino–electron and
neutrino–positron inelastic scattering in the M1 rate calculation. It
compares the branch with scattering enabled to two baselines. The public
NRPyLeakage implementation supplies the reference for the 30% complete-call
CPU overhead target. Running the same branch with scattering disabled
measures the incremental cost of the scattering calculation.

All three runs use the same radiation states, EOS table and hardware.
Both libraries compile `adapter.c` with the same optimization and linker
flags. The public build defines `BENCH_PUBLIC` to select its NRPyLeakage
entry point. The output directory contains the branch source snapshot, Git
status and compiler commands. [Public GRHayL reference](https://github.com/GRHayL/GRHayL/tree/862200fcdd659f74b806c2e3d9bf1fc64efdb34d)

## Files

| File | Purpose |
| --- | --- |
| `adapter.c` | Exposes thermodynamics, rates, source updates and batch timing to Python. |
| `eos_dispatch_public.c` | Supplies the EOS dispatch storage used by the standalone builds. |
| `build.py` | Builds the public and branch shared libraries. |
| `common.py` | Defines the probe grid, CPU affinity and ctypes signatures. |
| `driver.py` | Checks and times rate evaluations. |
| `source_driver.py` | Checks and times implicit M1 source updates. |
| `analyze.py` | Summarizes rate timings and compares overhead to the target. |
| `analyze_source.py` | Summarizes solver iterations, exchange errors and source timings. |
| `env_meta.py` | Records the hardware, compiler, clocks and EOS table used for the run. |

## Probe grid

13 thermodynamic cells (rho_cgs, T_MeV, Ye) x 3 eta_eq x 3 theta = 117
prescribed FD heavy-radiation states. Regimes: cold/dilute, cool/dilute,
hot/dilute, cold/moderate, hot/dense, very-hot/dense, hottest/postbounce,
hot/core, deeply-degenerate (expected material-provider tail failure for
branch off+on at rho=1e14, T=0.1, Ye=0.1, eta_e~1110), electron-rich
cold/hot. 108 probes run all three variants; 9 unsupported states retain
public-only timing and are reported, not dropped.

## Timing scope and contract

Every timed `hf_rate_batch` iteration performs the full matched work: EOS
lookup, provider assembly, ordinary NRPyLeakage rates, and (enabled only)
fresh NEPS equilibrium + coefficient evaluation (stateless; no solve-local
reuse inside the timed loop; production solve-local reuse is measured
separately by source_driver.py). Setup (EOS table load + sound-speed repair,
provider init, FD seeds, EOS dispatch init) happens once before timing and
is excluded. The C batch reports CPU (CLOCK_PROCESS_CPUTIME_ID) and wall
(CLOCK_MONOTONIC) seconds internally; ctypes call overhead is outside the
measured window.

Batch sizing: timeit.Timer.autorange() itself (stdlib floor constant 0.2 s
internally), per probe per variant on single batch calls; calibration
includes this process's ctypes overhead and is disclosed as such (measured
values do not). Repeat samples per (probe, variant):
timeit.default_repeat (=5 on Python 3.12.3; the stdlib default, not an
invented limit). Variant order rotates per repeat. Process pinned to the
lowest allowed CPU via os.sched_setaffinity before any work.
Citation: https://docs.python.org/3/library/timeit.html

## Reproduce

Run from the branch checkout with Python 3, GCC, and HDF5 available through
`pkg-config`. Set `HF_EOS_TABLE` to your local
`LS220_234r_136t_50y_analmu_20091212_SVNr26.h5` table. Both drivers also
accept the table path as their last argument.

```sh
out=$(mktemp -d)
bench=Unit_Tests/benchmarks/hf_inelastic
mkdir -p "$out/public" "$out/results"
git archive 862200fcdd659f74b806c2e3d9bf1fc64efdb34d GRHayL | tar -x -C "$out/public"

python3 "$bench/build.py" --public "$out/public" "$out/build"
python3 "$bench/driver.py" "$out/build/public.so" "$out/build/branch.so" "$out/results/rates"
python3 "$bench/source_driver.py" "$out/build/branch.so" "$out/results/source"

python3 "$bench/analyze.py" "$out/results/rates"
python3 "$bench/analyze_source.py" "$out/results"
python3 "$bench/env_meta.py" "$out/results/rates_env.json" "$out/build"
```

If the public revision is already checked out elsewhere, pass that directory
to `--public` or set `HF_PUBLIC_SRC`. To measure the Fermi-Dirac solver with
analytic initial guesses, add `--unseeded` to the build command. Each run
records the source snapshot used for both libraries in `build.json`.
