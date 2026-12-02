# hf_inelastic matched benchmark harness

Measures the complete per-cell cost of the optional heavy-flavor
electron/positron inelastic scattering (NEPS) in the neutrino M1 rate
pipeline, for the two contract comparisons:

1. branch **enabled** vs unchanged **public GRHayL NRPyLeakage** (requester
   target: complete-call CPU overhead <= +30%);
2. branch **enabled** vs branch **disabled** (increment isolated).

All three variants run on identical states, EOS table, compiler flags and
hardware. The same `adapter.c` (root-owned) is compiled twice with identical
`-std=c99 -O3 -fno-fast-math -fno-lto -fPIC -shared -Wl,-Bsymbolic
-Wl,--no-undefined -lm +(pkg-config hdf5)` flags; the public DSO adds
`-DBENCH_PUBLIC` against the pinned upstream snapshot
(https://github.com/GRHayL/GRHayL/tree/862200fcdd659f74b806c2e3d9bf1fc64efdb34d,
byte-identical copy at
/work/neutrino_interactions/transported_opacity_cost_validation/sources/public;
upstream has no GRHayL/Radiation). The branch DSO compiles the worktree
snapshot recorded at /tmp/hfbench/build/snapshot (source-identity evidence:
branch name + status + diffstat + byte-compare plan; no source hashes per
repo policy).

## Files and ownership

| File | Owner | Role |
| --- | --- | --- |
| adapter.c | root | primitive-array ABI DSO glue (hf_open/thermo/seed/rates/rate_batch/source/source_batch) |
| source_driver.py | root | separate M1 source/implicit-update campaign |
| build.py | benchmark worker | out-of-tree DSO builds (never touches repo Makefile/configure) |
| common.py | benchmark worker | ctypes ABI, probe grid, domain constants, CPU pinning |
| driver.py | benchmark worker | rate-correctness checks + timed rate campaign |
| analyze.py | benchmark worker | rate CSV -> summary + verdict vs requester +30% target |
| analyze_source.py | benchmark worker | root's source CSVs -> iteration/count/timing summary |
| env_meta.py | benchmark worker | hardware/platform/compiler/clock run record |
| eos_dispatch_public.c | benchmark worker | EOS dispatch storage shim for the public DSO only |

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

Interpreter used on this host (recovered stdlib; /usr tree partially
unreadable though directly readable paths resolve):

    export PYTHONPATH=/tmp/heavy-neps-validation/python-runtime/Python-3.12.3/Lib:/tmp/heavy-neps-validation/python-runtime/dynload
    PY=/usr/bin/python3.12

    # 1. build the two DSOs out-of-tree (snapshot + evidence recorded)
    $PY -S Unit_Tests/benchmarks/hf_inelastic/build.py /tmp/hfbench/build

    # 2. timed rate campaign (writes {rates_checks,rates_timing}.csv)
    $PY -S Unit_Tests/benchmarks/hf_inelastic/driver.py \
        /tmp/hfbench/build/public.so /tmp/hfbench/build/branch.so \
        tasks/heavy-flavor-inelastic/results/rates

    # 3. analysis (verdict + summary json)
    $PY -S Unit_Tests/benchmarks/hf_inelastic/analyze.py \
        tasks/heavy-flavor-inelastic/results/rates
    $PY -S Unit_Tests/benchmarks/hf_inelastic/analyze_source.py \
        tasks/heavy-flavor-inelastic/results

    # 4. environment record
    $PY -S Unit_Tests/benchmarks/hf_inelastic/env_meta.py \
        tasks/heavy-flavor-inelastic/results/rates_env.json

EOS table: /work/neutrino_interactions/references/eos/LS220_234r_136t_50y_analmu_20091212_SVNr26.h5
(LS220 234 x 136 x 50 stellar-collapse table; path overridable via
HF_EOS_TABLE). The table sound-speed repair warnings during load are the
standard LS220 table behavior, identical to earlier validation campaigns.
