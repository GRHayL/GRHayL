# Runner And Build Outputs

> How `configure`, `make tests`/`make datagen`, `.github/run_tests.sh`, and CI workflows select, download, run, filter, and clean `Unit_Tests` binaries and data. · Status: confirmed
> Up: [Tests](index.md)

## Summary

`configure` generates `tests` (`test/`) and `datagen` (`test/data_gen/`) targets from `Unit_Tests/unit_test_*.c` and `Unit_Tests/data_gen/unit_test_data_*.c`, filtered by `--disable-hdf5`. The default `.github/run_tests.sh all` suite runs the table-backed GRMHD and leakage replays, followed by the M1 tests. Use `.github/run_tests.sh m1` for the [M1 suite and its fixture options](../gems/radiation-m1/tests-and-fixtures.md#build-and-execution).

## Detail

### Build Targets, Output Classes, And Execution Stages

`make tests` and `make datagen` compile and link binaries against `<builddir>/lib/libghl*` (`<builddir>` defaults to `build`; see [Build And Configure](../architecture/build-and-configure.md#configure-options-and-floating-point-guards)); neither executes tests or generates reference data. Test binaries link `libghl` without `RPATH` or `RUNPATH`, so to run them locally on Linux, prepend the absolute path of `<builddir>/lib` to an exported `LD_LIBRARY_PATH` (for example `export LD_LIBRARY_PATH="$(pwd)/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"` after `./configure -r`). Distinguish `targeted` (in generated `Makefile`), `compiled`, `compiled-unrun`, `executed`, and `workflow-only` evidence.

| Output class | Location | Cleanup & provenance boundary |
| --- | --- | --- |
| Library & test binaries | `<builddir>/`, `<builddir>/lib/`, `test/`, `test/data_gen/` | `make clean` and `make realclean` scope: [Generated Boundaries](../architecture/generated-boundaries.md#build-cleanup-and-grhaylib-symlink-boundaries). |
| Downloaded root data | Repo root (`*.bin`, `*.h5`, `*.bz2`) | The `EXIT` trap removes files the runner downloaded or decompressed and private directories it created for error tests or M1 fixtures. (Ev: `run_tests.sh::cleanup_created_paths`) |
| Generation-mode outputs | Repo root (`*_unperturbed.bin`, `*_perturbed.bin`) | Written only when generators or key-`0` modes (`nrpyleakage_main.h`, `unit_test_con2prim_tabulated.c`) are invoked manually. (Ev: `nrpyleakage_main.h`) |
| Checked-in sample data | `Unit_Tests/sample_table/` | Tracked repository inputs, not `configure` outputs. (Ev: `generate_simple_table.py`) |

### `.github/run_tests.sh`, Reference Selectors, And Matrix Differences

Claim status: contested; contradiction: CONTR-0003. See [CONTR-0003](../contradictions.md#contr-0003).

Both modes forward configure arguments to `./configure -r` and prepend the configured build's `lib/` directory to `LD_LIBRARY_PATH` and `DYLD_LIBRARY_PATH`. The `all` mode runs `make tests datagen`. The `m1` mode runs `make tests`, executes the M1 group, and exits before the GRMHD and leakage table downloads.

Evidence (descriptive behavior): `run_tests.sh::configured_lib_dir`; corroboration: `run_tests.sh::run_m1_tests`.

The `all` runner reuses existing input files, downloads missing binaries, `simple_table.h5` and compressed EOS tables, and decompresses the tables. It runs `unit_test_code_error` over keys `0`–`90` in a private directory before running `pyghl append SLy4_3335_rho391_temp163_ye66.h5` and `./test/unit_test_con2prim_tabulated SLy4_3335_rho391_temp163_ye66.h5 1`. Use a disposable checkout for `all`. Key `85` requires an SLy4 table without `grhayl_nn_c2p`, and `pyghl append` later changes that table even if the caller supplied it. The optically thin gas test writes and removes a fixed marker in the current directory. The HDF5 version of `unit_test_c2p_nn_guess` manages its own temporary directory.

- **TestData reference selectors:** `.github/run_tests.sh` reads `.github/con2prim-testdata-ref` for shared hybrid Con2Prim/Core and tabulated Con2Prim data, and `.github/et-legacy-testdata-ref` for ET_Legacy, analytic EOS, Core, Flux_Source, PLM, Neutrinos, and Induction data. Workflows use those selectors for Con2Prim/ET_Legacy/Flux_Source while downloading standalone Core, analytic EOS, Reconstruction, Induction, and Neutrinos files from `TestData` `main`.
- **Additional executables.** CI selects `unit_test_WENOZ_reconstruction` in the `reconstruction` jobs and `unit_test_tabulated_eos_compose` in Ubuntu GCC's `compose-regularized-eos` job. Run `unit_test_con2prim_debug` manually. The [interaction replay script](../gems/radiation-m1/tests-and-fixtures.md#neutrino-interaction-reference-replays) runs the archived neutrino interaction tests against their own TestData revision.

Evidence (CI behavior): `run_tests.sh::con2prim-testdata-ref`; corroboration: `et-legacy-testdata-ref`.

### `--disable-hdf5` Test Filtering

Passing `./configure --disable-hdf5` applies the library-source, test, and data-generator filters defined in [Build And Configure](../architecture/build-and-configure.md#hdf5-detection-and---disable-hdf5-filtering). In that build, `test/unit_test_c2p_nn_guess` stays built with its HDF5 paths compiled out, and `test/unit_test_code_error` skips HDF5-only keys internally ([Expected Failure And Error Keys](expected-failure-and-error-keys.md)). Use `.github/run_tests.sh m1 --disable-hdf5` to run the M1 suite in this configuration. The `all` suite requires HDF5 for its table-backed tests.

Evidence (descriptive behavior): `configure::GHL_DISABLE_HDF5`; corroboration: `github-actions-Ubuntu-clang.yml::c2p_nn_guess`.

## Sources

- [configure](../../configure) - target discovery and `--disable-hdf5` filtering
- [.github/run_tests.sh](../../.github/run_tests.sh) - broad replay script, downloads, `code_error_workdir`, `pyghl append`, `EXIT` cleanup
- [.github/con2prim-testdata-ref](../../.github/con2prim-testdata-ref) - Con2Prim/Core TestData reference pin
- [.github/et-legacy-testdata-ref](../../.github/et-legacy-testdata-ref) - ET_Legacy/Flux_Source/runner TestData reference pin
- [.github/workflows/github-actions-Ubuntu-clang.yml](../../.github/workflows/github-actions-Ubuntu-clang.yml) - no-HDF5 `c2p_nn_guess` CI leg
- [Unit_Tests/nrpyleakage_main.h](../../Unit_Tests/nrpyleakage_main.h) - key `0`/`1` generation vs. replay
- [Unit_Tests/unit_test_con2prim_tabulated.c](../../Unit_Tests/unit_test_con2prim_tabulated.c) - generation vs. replay modes
- [Unit_Tests/unit_test_c2p_nn_guess.c](../../Unit_Tests/unit_test_c2p_nn_guess.c) - private temporary directory cleanup
- [Unit_Tests/sample_table/generate_simple_table.py](../../Unit_Tests/sample_table/generate_simple_table.py) - checked-in sample-table generator

## See Also

- Depends on: [Build And Configure](../architecture/build-and-configure.md)
- Depends on: [CI Workflows](../architecture/ci-workflows.md)
- See also: [Reference Data And Test Drivers](reference-data-and-test-drivers.md)
- See also: [Contradictions](../contradictions.md#contr-0003)
