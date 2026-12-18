# Runner And Build Outputs

> How `configure`, `make tests`/`make datagen`, `.github/run_tests.sh`, and CI workflows select, download, run, filter, and clean `Unit_Tests` binaries and data. · Status: confirmed
> Up: [Tests](index.md)

## Summary

`configure` generates `tests` (`test/`) and `datagen` (`test/data_gen/`) targets from `Unit_Tests/unit_test_*.c` and `Unit_Tests/data_gen/unit_test_data_*.c`, filtered by `--disable-hdf5`. `.github/run_tests.sh` downloads missing `GRHayL/TestData` files and StellarCollapse tables into the repository root, runs the replay tests, and removes its downloads on exit. The default invocation builds the tests first. The `--macos-ci` invocation uses a prebuilt library and test binaries.

## Detail

### Build Targets, Output Classes, And Execution Stages

`make tests` and `make datagen` compile and link binaries against `<builddir>/lib/libghl*` (`<builddir>` defaults to `build`; see [Build And Configure](../architecture/build-and-configure.md#configure-options-and-floating-point-guards)); neither executes tests or generates reference data. Test binaries link `libghl` without `RPATH` or `RUNPATH`, so to run them locally on Linux, prepend the absolute path of `<builddir>/lib` to an exported `LD_LIBRARY_PATH` (for example `export LD_LIBRARY_PATH="$(pwd)/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"` after `./configure -r`). Distinguish `targeted` (in generated `Makefile`), `compiled`, `compiled-unrun`, `executed`, and `workflow-only` evidence.

| Output class | Location | Cleanup & provenance boundary |
| --- | --- | --- |
| Library & test binaries | `<builddir>/`, `<builddir>/lib/`, `test/`, `test/data_gen/` | `make clean` and `make realclean` scope: [Generated Boundaries](../architecture/generated-boundaries.md#build-cleanup-and-grhaylib-symlink-boundaries). |
| Downloaded root data | Repo root (`*.bin`, `*.h5`, `*.bz2`) | `.github/run_tests.sh` removes files it downloads or decompresses on exit. The error runner removes its private directory. (Ev: `run_tests.sh::cleanup_created_paths`, `run_tests.sh::run_code_error_tests.sh`) |
| Generation-mode outputs | Repo root (`*_unperturbed.bin`, `*_perturbed.bin`) | Written only when generators or key-`0` modes (`nrpyleakage_main.h`, `unit_test_con2prim_tabulated.c`) are invoked manually. (Ev: `nrpyleakage_main.h`) |
| Checked-in sample data | `Unit_Tests/sample_table/` | Tracked repository inputs, not `configure` outputs. (Ev: `generate_simple_table.py`) |

### `.github/run_tests.sh`, Reference Selectors, And Matrix Differences

Install `pyghl==0.4.0` and put its executable on `PATH` before running the broad replay. The runner uses it to prepare the SLy4 input for the tabulated Con2Prim test.

Claim status: contested; contradiction: CONTR-0003. See [CONTR-0003](../contradictions.md#contr-0003).

Run `.github/run_tests.sh` in a disposable checkout. The script reuses existing inputs. It verifies the luminosity files but assumes the other SLy4 inputs are correct. Error key `85` requires an SLy4 table without `grhayl_nn_c2p`. After the error tests, `pyghl append SLy4_3335_rho391_temp163_ye66.h5` modifies that table for `unit_test_con2prim_tabulated`. The optically thin gas test creates and removes a fixed marker file in the working directory.

- By default, the script runs `./configure -r` and `make tests datagen`. It calls the [focused NRPyLeakage runner](../../.github/run_nrpyleakage_tests.sh) before the SLy4 replays. See [focused reference data and checksum checks](../gems/neutrinos/tests-and-reference-data.md#testdata-reference-files-and-replay) for local and downloaded inputs.
- With `--macos-ci`, the script uses the existing build and runs the NRPyLeakage physics, classifier fallback and interaction tests before the SLy4 replays. This mode also runs `unit_test_WENOZ_reconstruction`.
- Both modes export `LD_LIBRARY_PATH` and `DYLD_LIBRARY_PATH`, decompress missing tables and run `unit_test_c2p_nn_guess`. In HDF5 builds this test removes its own temporary directory. The [shared error runner](../../.github/run_code_error_tests.sh) executes `unit_test_code_error` keys `0`–`90` in a private directory so the malformed EOS table cases cannot overwrite a repository-root `test.h5`. The [NRPyLeakage error runner](../../.github/run_nrpyleakage_error_tests.sh) checks the exit codes and diagnostics for keys `91`–`94`.

Evidence (descriptive behavior): `run_tests.sh::run_code_error_tests.sh`, `unit_test_code_error.c::read_table_error_test`.

The runner reads `.github/con2prim-testdata-ref` for shared hybrid Con2Prim/Core and tabulated Con2Prim data. It uses `.github/et-legacy-testdata-ref` for ET_Legacy and Flux_Source in both modes. For standalone Core, analytic EOS, Reconstruction, Induction, optically thin gas and constant-density sphere replays, the default invocation uses the ET_Legacy pin and `--macos-ci` uses `TestData` `main`.

Both modes and the Ubuntu neutrino jobs use [the SLy4 download script](../../.github/download_nrpyleakage_data.sh). For luminosities it overrides any supplied TestData revision with the [luminosity revision](../../.github/nrpyleakage-luminosities-testdata-ref) for the dilute scattering limit. It checks the Git blob IDs of both luminosity files, including copies already present in the working directory.

Evidence (CI behavior): `download_nrpyleakage_data.sh::testdata_ref`; corroboration: `nrpyleakage-luminosities-testdata-ref`.

Both modes omit `unit_test_tabulated_eos_compose` (run in Ubuntu-GCC `compose-regularized-eos`) and `unit_test_con2prim_debug` (manual only). The default invocation also skips WENOZ reconstruction, which runs in CI `reconstruction` jobs.

Evidence (CI behavior): `run_tests.sh::con2prim-testdata-ref`; corroboration: `et-legacy-testdata-ref`.

### `--disable-hdf5` Test Filtering

Passing `./configure --disable-hdf5` applies the library-source, test, and data-generator filters defined in [Build And Configure](../architecture/build-and-configure.md#hdf5-detection-and---disable-hdf5-filtering). In that build, `test/unit_test_c2p_nn_guess` stays built with its HDF5 paths compiled out, and `test/unit_test_code_error` skips HDF5-only keys internally ([Expected Failure And Error Keys](expected-failure-and-error-keys.md)). `.github/run_tests.sh` uses default HDF5 `./configure -r` and is not a no-HDF5 driver.

Evidence (descriptive behavior): `configure::GHL_DISABLE_HDF5`; corroboration: `github-actions-Ubuntu-clang.yml::c2p_nn_guess`.

## Sources

- [unit_test_code_error.c](../../Unit_Tests/unit_test_code_error.c) - EOS table read errors
- [NRPyLeakage error checks](../../.github/run_nrpyleakage_error_tests.sh)
- [configure](../../configure) - target discovery and `--disable-hdf5` filtering
- [.github/run_tests.sh](../../.github/run_tests.sh) - broad replay script, downloads, `pyghl append`, `EXIT` cleanup
- [.github/run_code_error_tests.sh](../../.github/run_code_error_tests.sh) - private directory for the error tests
- [Luminosity reference revision](../../.github/nrpyleakage-luminosities-testdata-ref)
- [.github/download_nrpyleakage_data.sh](../../.github/download_nrpyleakage_data.sh) - SLy4 reference files and luminosity checks
- [.github/con2prim-testdata-ref](../../.github/con2prim-testdata-ref) - Con2Prim/Core TestData reference pin
- [.github/et-legacy-testdata-ref](../../.github/et-legacy-testdata-ref) - ET_Legacy/Flux_Source/runner TestData reference pin
- [.github/workflows/github-actions-Ubuntu-clang.yml](../../.github/workflows/github-actions-Ubuntu-clang.yml) - no-HDF5 `c2p_nn_guess` CI leg
- [Unit_Tests/nrpyleakage_main.h](../../Unit_Tests/nrpyleakage_main.h) - key `0`/`1` generation vs. replay
- [Unit_Tests/unit_test_con2prim_tabulated.c](../../Unit_Tests/unit_test_con2prim_tabulated.c) - generation vs. replay modes
- [Unit_Tests/unit_test_c2p_nn_guess.c](../../Unit_Tests/unit_test_c2p_nn_guess.c) - private temporary directory cleanup
- [Unit_Tests/sample_table/generate_simple_table.py](../../Unit_Tests/sample_table/generate_simple_table.py) - checked-in sample-table generator
- [focused NRPyLeakage runner](../../.github/run_nrpyleakage_tests.sh)

## See Also

- Depends on: [Build And Configure](../architecture/build-and-configure.md)
- Depends on: [CI Workflows](../architecture/ci-workflows.md)
- See also: [Reference Data And Test Drivers](reference-data-and-test-drivers.md)
- See also: [Contradictions](../contradictions.md#contr-0003)
