# Expected Failure And Error Keys

> Inverted exit-code protocol, `GHL_DISABLE_HDF5` skip sets, and subsystem key ranges (`0`–`94`) in `Unit_Tests/unit_test_code_error.c`. · Status: confirmed
> Up: [Tests](index.md)

## Summary

`Unit_Tests/unit_test_code_error.c` covers keys `0`–`94`. For keys 0–90 the main loop requires a pass marker matching the key and the reported error code as exit status. Successful skips and other `pass_test` cases exit 1. A separate script checks exact exits and diagnostics for keys 91–94.

## Detail

### Inverted Exit Protocol And `GHL_DISABLE_HDF5` Skips

Claim status: contested; contradiction: CONTR-0010. See [CONTR-0010](../contradictions.md#contr-0010).

The Ubuntu `code-failure` jobs and the broad runner use [the same script](../../.github/run_code_error_tests.sh) for `unit_test_code_error`. It runs keys `0..90` in a private directory with a link to the unmodified SLy4 table and removes that directory on exit. On macOS the script sets `DYLD_LIBRARY_PATH` before changing directories so the test can load `libghl`.

Inside `unit_test_code_error.c`:
- `expect_error_code(...)` compares the produced `ghl_error_codes_t` against the expected code, then invokes `ghl_abort_if_error(error)` for nonzero termination (the test does not assert emitted message strings).
- `pass_test(...)` exits 1 for intended expected-error or skip outcomes; `fail_test(...)` exits `0` on unexpected internal setup failures (such as common hybrid setup failure, key `33` returning non-`NULL`, or key `80` prerequisite failure) so the outer runner fails the key.
- Keys `86`–`88` pass enum values directly (`ghl_abort_if_error` coverage for NRPyLeakage blocking/nonfinite errors and `ghl_error_invalid_hlle_wavespeeds`) rather than invoking the producing physics routines.
- Under `GHL_DISABLE_HDF5`, keys `6..32`, `34..60`, `63`, `66`, `69..85`, and `89..90` take expected-skip exits.

Evidence (descriptive behavior): `unit_test_code_error.c::expect_error_code`; corroboration: `unit_test_code_error.c::fail_test` and `run_tests.sh::run_code_error_tests.sh`.

The runner then invokes [the NRPyLeakage error script](../../.github/run_nrpyleakage_error_tests.sh). Keys 91–94 call `ghl_abort_if_error` directly before the HDF5 skip logic. The script checks exit codes 53–56 respectively and a diagnostic substring for each key. The focused no-HDF5 runner also executes these checks.

Evidence (CI behavior): `run_nrpyleakage_error_tests.sh::check_diagnostic`; corroboration: `unit_test_code_error.c::main`, `run_nrpyleakage_tests.sh::run_nrpyleakage_error_tests.sh`.

### Error-Key Ranges By Subsystem

| Key range | Subsystem & behavior checked | Defining route |
| --- | --- | --- |
| `0`, `1`, `61`, `62`, `64`, `65`, `67`, `68` | Invalid simple/hybrid EOS density and pressure setup. | [EOS Dispatch](../core/eos-dispatch.md) |
| `2`, `3` | Invalid `NRPyLeakage_Fermi_Dirac_integrals` keys across the small-`z` split. | [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |
| `4`, `5`, `32`, `33` | Core `ghl_limit_v_and_compute_u0` singular `u0` (`4`); invalid Con2Prim routine selection (`5`, `32`) and `NULL` routine-name lookup (`33`). | [Velocity And `u0`](../core/velocity-u0.md), [Recovery Flow](../gems/con2prim/recovery-flow.md) |
| `6..11`, `63`, `66`, `69..72` | Invalid tabulated `rho`, `Y_e`, `T` atmosphere/min/max bounds (`SLy4` table). | [Tabulated Table Layout](../gems/eos/tabulated-table-layout.md) |
| `12..31` | Too-many-variable helper calls and out-of-table `rho`/`Y_e`/`T` bounds in direct and root-finding interpolators. | [Tabulated Interpolation And Bounds](../gems/eos/tabulated-interpolation-and-bounds.md) |
| `34..60`, `73`, `74` | Missing (`34`) and malformed temporary `test.h5` HDF5 open/rank/read failures (standalone invocations can leave `test.h5` in cwd). | [HDF5 Sample Tables](hdf5-sample-tables.md) |
| `75..77` | Null `ghl_eos_parameters`, non-tabulated EOS type, and invalid `ghl_eos_table_t`. | [EOS Initialization And Dispatch](../gems/eos/initialization-and-dispatch.md) |
| `78..82` | Beta-equilibrium out-of-range density/pressure `root not bracketed` errors. | [Tabulated Interpolator Catalog](../gems/eos/tabulated-interpolator-catalog.md#beta-equilibrium-rho-map-caches-derived-enthalpy-and-test-coverage) |
| `83..85` | `ghl_c2p_nn_load_hdf5` null EOS (`83`), empty path (`84`), and `enable_neural_net_c2p` on `SLy4` lacking `grhayl_nn_c2p` (`85`). | [Neural-Network Primitive Guess](../gems/con2prim/neural-network-primitive-guess.md) |
| `86..88` | Direct enum abort checks for NRPyLeakage blocking/nonfinite errors (`86`, `87`) and `ghl_error_invalid_hlle_wavespeeds` (`88`). | [Errors, IO, Debug, And Utilities](../core/errors-io-debug-utilities.md) |
| `89`, `90` | Tabulated `ghl_tabulated_Newman1D_energy` (`89`) and `ghl_tabulated_Palenzuela1D_energy` (`90`) returning `ghl_error_table_bisection` on over-range `tau`. | [Recovery Flow](../gems/con2prim/recovery-flow.md) |
| `91..94` | Missing composition, invalid medium, invalid pair data and pair number overflow. | [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |

## Sources

- [run_tests.sh](../../.github/run_tests.sh) - Runs the error-code tests
- [NRPyLeakage error checks](../../.github/run_nrpyleakage_error_tests.sh)
- [Focused runner](../../.github/run_nrpyleakage_tests.sh)
- [Unit_Tests/unit_test_code_error.c](../../Unit_Tests/unit_test_code_error.c) - keys `0`–`94`, `expect_error_code`, `pass_test`, `fail_test`, `GHL_DISABLE_HDF5` skips
- [.github/run_code_error_tests.sh](../../.github/run_code_error_tests.sh) - `code_error_workdir` loop and `BASH_REMATCH` check

## See Also

- Depends on: [Errors, IO, Debug, And Utilities](../core/errors-io-debug-utilities.md)
- Depends on: [Runner And Build Outputs](runner-and-build-outputs.md)
- See also: [HDF5 Sample Tables](hdf5-sample-tables.md)
- See also: [Contradictions](../contradictions.md#contr-0010)
