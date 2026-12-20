# Runner And Build Outputs

> How `configure`, `make tests`/`make datagen`, `.github/run_tests.sh`, and CI workflows select, download, run, filter, and clean `Unit_Tests` binaries and data. · Status: confirmed
> Up: [Tests](index.md)

## Summary

`configure` generates `tests` (`test/`) and `datagen` (`test/data_gen/`) targets from `Unit_Tests/unit_test_*.c` and `Unit_Tests/data_gen/unit_test_data_*.c`, filtered by `--disable-hdf5`. `.github/run_tests.sh` runs a broad local replay pass (downloading missing `GRHayL/TestData` files and StellarCollapse tables into repo root and cleaning tracked downloads on `EXIT`), but omits WENO-z reconstruction, the CompOSE integration test, and manual Con2Prim debug binaries.

## Detail

### Build Targets, Output Classes, And Execution Stages

`make tests` and `make datagen` compile and link binaries against `<builddir>/lib/libghl*` (`<builddir>` defaults to `build`; see [Build And Configure](../architecture/build-and-configure.md#configure-options-and-floating-point-guards)); neither executes tests or generates reference data. Test binaries link `libghl` without `RPATH` or `RUNPATH`, so to run them locally on Linux, prepend the absolute path of `<builddir>/lib` to an exported `LD_LIBRARY_PATH` (for example `export LD_LIBRARY_PATH="$(pwd)/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"` after `./configure -r`). Distinguish `targeted` (in generated `Makefile`), `compiled`, `compiled-unrun`, `executed`, and `workflow-only` evidence.

| Output class | Location | Cleanup & provenance boundary |
| --- | --- | --- |
| Library & test binaries | `<builddir>/`, `<builddir>/lib/`, `test/`, `test/data_gen/` | `make clean` and `make realclean` scope: [Generated Boundaries](../architecture/generated-boundaries.md#build-cleanup-and-grhaylib-symlink-boundaries). |
| Downloaded root data | Repo root (`*.bin`, `*.h5`, `*.bz2`) | The local script tracks its downloads, decompressed files and private neural-network directory for cleanup. (Ev: `run_tests.sh::nn_workdir`) |
| Generation-mode outputs | Repo root (`*_unperturbed.bin`, `*_perturbed.bin`) | Written only when generators or key-`0` modes (`nrpyleakage_main.h`, `unit_test_con2prim_tabulated.c`) are invoked manually. (Ev: `nrpyleakage_main.h`) |
| Checked-in sample data | `Unit_Tests/sample_table/` | Tracked repository inputs, not `configure` outputs. (Ev: `generate_simple_table.py`) |

### `.github/run_tests.sh`, Reference Selectors, And Matrix Differences

The local driver builds tests and generators, sets the platform library path and runs the selected binaries. The [error driver](expected-failure-and-error-keys.md) uses SLy4 without `grhayl_nn_c2p` for key `85`. Only a disposable copy receives `pyghl append` before neural-network replay. Run in a disposable checkout because the leakage test writes and removes a fixed marker file.

- Local and hosted runs use `.github/fetch_test_data.sh` to verify new and existing TestData files. Separate revision files select ET_Legacy, Con2Prim, flux and neutrino data. The standalone selector covers the analytic EOS, Core, reconstruction and induction. The StellarCollapse archives come from a separate source.
- **Omissions from `run_tests.sh`:** Default `make tests` builds every `Unit_Tests/unit_test_*.c`, whereas `.github/run_tests.sh` skips `unit_test_WENOZ_reconstruction` (run in CI `reconstruction` jobs), `unit_test_tabulated_eos_compose` (run in Ubuntu-GCC `compose-regularized-eos`), and `unit_test_con2prim_debug` (manual-only).

Evidence (CI behavior): `run_tests.sh::fetch_test_data`; corroboration: `run_tests.sh::nn_workdir`.

### `--disable-hdf5` Test Filtering

Passing `./configure --disable-hdf5` applies the library-source, test, and data-generator filters defined in [Build And Configure](../architecture/build-and-configure.md#hdf5-detection-and---disable-hdf5-filtering). In that build, `test/unit_test_c2p_nn_guess` stays built with its HDF5 paths compiled out, and `test/unit_test_code_error` skips HDF5-only keys internally ([Expected Failure And Error Keys](expected-failure-and-error-keys.md)). `.github/run_tests.sh` uses default HDF5 `./configure -r` and is not a no-HDF5 driver.

Evidence (descriptive behavior): `configure::GHL_DISABLE_HDF5`; corroboration: `github-actions-Ubuntu-clang.yml::c2p_nn_guess`.

## Sources

- [configure](../../configure) - target discovery and `--disable-hdf5` filtering
- [.github/run_tests.sh](../../.github/run_tests.sh) - broad replay script, downloads, `nn_workdir`, `pyghl append`, `EXIT` cleanup
- [.github/con2prim-testdata-ref](../../.github/con2prim-testdata-ref) - Con2Prim/Core TestData reference pin
- [.github/et-legacy-testdata-ref](../../.github/et-legacy-testdata-ref) - ET_Legacy TestData reference pin
- [.github/fetch_test_data.sh](../../.github/fetch_test_data.sh) - shared TestData selection and validation
- [.github/workflows/github-actions-Ubuntu-clang.yml](../../.github/workflows/github-actions-Ubuntu-clang.yml) - no-HDF5 `c2p_nn_guess` CI leg
- [Unit_Tests/nrpyleakage_main.h](../../Unit_Tests/nrpyleakage_main.h) - key `0`/`1` generation vs. replay
- [Unit_Tests/unit_test_con2prim_tabulated.c](../../Unit_Tests/unit_test_con2prim_tabulated.c) - generation vs. replay modes
- [Unit_Tests/unit_test_c2p_nn_guess.c](../../Unit_Tests/unit_test_c2p_nn_guess.c) - private temporary directory cleanup
- [Unit_Tests/sample_table/generate_simple_table.py](../../Unit_Tests/sample_table/generate_simple_table.py) - checked-in sample-table generator

## See Also

- Depends on: [Build And Configure](../architecture/build-and-configure.md)
- Depends on: [CI Workflows](../architecture/ci-workflows.md)
- See also: [Reference Data And Test Drivers](reference-data-and-test-drivers.md)
