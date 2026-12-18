# Neutrinos Tests And Reference Data

> Focused kernel and interaction tests, SLy4 regression replays, reference data provenance, and CI routes. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

The focused tests check numerical kernels, enabled and disabled interaction paths, the public material-rate interface and units, and reference panels. The inherited SLy4 replays exercise the full leakage path with tabulated EOS data.

## Detail

### Shared Driver And Binary Reference Pairs

The inherited optically thin gas, constant-density sphere, and luminosity tests use `nrpyleakage_main.h`. Pass the SLy4 HDF5 table path and key `1` to replay the unperturbed/perturbed binary pairs. Key `0` generates local regression data from the library. The replays check optically thin evolution and EOS failure propagation, sphere opacities and optical depths, and pointwise luminosities. Sphere and luminosity comparisons retain a relative roundoff allowance and zero absolute tolerance.

Evidence (descriptive behavior): `nrpyleakage_main.h::main`; corroboration: `run_tests.sh::nrpyleakage_optically_thin_gas`.

### Focused Tests

| Executable suffix after `unit_test_nrpyleakage_` | Main checks |
| --- | --- |
| `physics` | Fermi fits and seams, blocking and shifted-beta limits, spectral detailed balance, diffusion and the optical-depth stencil. Accepts an optional alpha reference. EOS-enabled cases also exercise lookups and writeback. (Ev: `unit_test_nrpyleakage_physics.c::main`) |
| `classifier_fallback` | Portable floating-point classification. (Ev: `unit_test_nrpyleakage_classifier_fallback.c::main`) |
| `interactions` | Configuration and composition selection, legacy defaults, coherent opacity additions, pair extraction and cold irradiation. (Ev: `unit_test_nrpyleakage_interactions.c::main`) |
| `legacy_rates` | Historical channel-rate compatibility and failure handling. (Ev: `unit_test_nrpyleakage_legacy_rates.c::main`) |
| `material_rates` | Number and energy coefficients, capture eligibility, scattering groups, pair packet, and unchanged outputs on failure. Decay checks compare joint and separate quadrature, exercise wide-window log moments, and verify subnormal opacities. (Ev: `unit_test_nrpyleakage_material_rates.c::main`) |
| `nc_recoil` | Number and energy factors, target and species selections, domain limits, and disabled-build behavior. (Ev: `unit_test_nrpyleakage_nc_recoil.c::main`) |
| `archived_kernels` | Independent angular, WeakRates, NuLib, pair, and nucleon decay reference panels, including supported historical reference data file versions. (Ev: `unit_test_nrpyleakage_archived_kernels.c::main`) |

`unit_test_code_error` checks invalid Fermi keys and leakage error handling. The [error-key guide](../../tests/expected-failure-and-error-keys.md) covers the dedicated checks for 91–94. Without HDF5, the focused suite checks table-free calculations and disabled-EOS behavior. The inherited SLy4 executables require HDF5.

Evidence (descriptive behavior): `configure::unit_test_nrpyleakage_optically_thin_gas`; corroboration: `unit_test_nrpyleakage_classifier_fallback.c::main`.

### Standalone Test Commands

From the repository root on Linux with HDF5 installed, start with a clean build. The runner takes the HDF5 setting first and the recoil setting second. Use `disabled` for each feature switched off at configure time.

```bash
./configure --noomp --enable-nc-grey-recoil-form-factors
make tests
LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" bash .github/run_nrpyleakage_tests.sh enabled enabled
```

Evidence (CI behavior): `run_nrpyleakage_tests.sh::unit_test_nrpyleakage_interactions`; corroboration: `configure::enable-nc-grey-recoil-form-factors`.

For individual runs, export the same library path and use the executables in `./test/`. No external EOS table is needed. The [supplemental comparisons](../../../Unit_Tests/nrpyleakage_reference/README.md#supplemental-comparisons) and [additional channel tests](../../../Unit_Tests/nrpyleakage_reference/README.md#additional-channel-tests) require more reference files than the focused runner downloads.

- `unit_test_nrpyleakage_interactions` runs without arguments in every build. Only HDF5 builds accept reference files. Pass `DEFAULT_REFERENCE.bin` optionally followed by `COLD_PAIR_REFERENCE.bin`, or use `--cold-pair-reference REFERENCE.bin` for the cold comparison alone. Omitting the filename after this option gives usage status 2.
- `unit_test_nrpyleakage_archived_kernels REFERENCE_DIR` accepts at most one option. Use `--nucleon-decay` in any build. The `--comparisons` and `--channels` modes require HDF5. Omitting the directory gives usage status 2.
- `unit_test_nrpyleakage_nc_recoil` accepts `[REFERENCE.bin [COLD.bin [WARM.bin]]]` with recoil enabled. With recoil disabled, run it without arguments to test the unsupported query.

Evidence (descriptive behavior): `unit_test_nrpyleakage_interactions.c::main`; corroboration: `unit_test_nrpyleakage_archived_kernels.c::main`, `unit_test_nrpyleakage_nc_recoil.c::main`.

### Agreement With Independent References

An analytical check tests the implemented approximation. A provider comparison also needs matching units, species multiplicity, weak charges, phase space, and spectral averages. The historical leakage regressions check compatibility with an earlier implementation. These three checks answer different questions about the rates.

Evidence (descriptive behavior): `unit_test_nrpyleakage_archived_kernels.c::main`.

| Interaction | Analytical or independent numerical reference | External code comparison and scope |
| --- | --- | --- |
| Coherent heavy-nucleus scattering | Independent angular integral and exact Fermi–Dirac number and energy means. The sampled grey replay uses a relative tolerance of $2.05\times10^{-6}$. (Ev: `unit_test_nrpyleakage_archived_kernels.c::heavy_nucleus_grey`) | The matched WeakRates column converts its neutron-only charge and total cross section to GRHayL's weak charge and transport conventions. The roundoff check compares this column with the historical GRHayL result using the same archived spectral fit. The replay reports the current and exact Fermi–Dirac results against matched WeakRates separately so the spectral-fit difference is visible. (Ev: `unit_test_nrpyleakage_archived_kernels.c::heavy_nucleus_grey`) |
| Coherent alpha scattering | Independent point-alpha normalization and linear density response. (Ev: `unit_test_nrpyleakage_physics.c::check_point_alpha_state`) | The canonical replay compares the current point-alpha opacity to NuLib with matched constants. The native NuLib result uses its own constants. (Ev: `unit_test_nrpyleakage_archived_kernels.c::alpha_scattering`) |
| Free-nucleon recoil and weak magnetism | Independent invariant cross section with Sachs form factors and angular and energy quadrature. The warm, cold and extended recoil comparisons use $3.836\times10^{-5}$ relative for interpolation. (Ev: `unit_test_nrpyleakage_nc_recoil.c::check_reference`) | The replay uses the independent stationary-target calculation described in the reference data index. (Ev: `nrpyleakage_reference/README.md::nc_recoil_independent`) |
| Free-nucleon scattering and static blocking | Reference free-gas populations and the identity $Y_{np}-Y_{pn}=X_n-X_p$. (Ev: `unit_test_nrpyleakage_physics.c::check_blocking_state`) | The free-gas calculation supplies active target populations to the elastic opacity. Comparing absolute opacities also requires matching elastic coefficients. (Ev: `NRPyLeakage_nucleon_blocking.h::nrpyl_prepare_nucleon_targets`) |
| Shifted charged-current capture and absorption | Reference shifted number and energy moments for both flavors and spectral detailed balance. (Ev: `unit_test_nrpyleakage_physics.c::check_beta_moment_references`, `unit_test_nrpyleakage_physics.c::check_spectral_detailed_balance`) | Comparing with an energy-resolved rate requires matching target populations, the signed threshold and final-state blocking. The source evaluator uses a representative-energy vacancy. (Ev: `NRPyLeakage_nucleon_blocking.h::nrpyl_compute_beta_absorption_moments_with_fermi`) |
| Nucleon beta decay and inverse decay | Independent number and energy quadrature and paired public leakage checks of opacity, signed matter exchange, luminosity, threshold, and diffusion at subnormal rates. (Ev: `unit_test_nrpyleakage_archived_kernels.c::run_decay_leakage`) | The archived NuRates moments use the same reaction gap, charged-lepton blocking and grey normalization. (Ev: `unit_test_nrpyleakage_archived_kernels.c::nucleon_decay_moments`) |
| Electron–positron emission and explicit grey pair sources | Archived forward gains and checks of forward vacancy, reciprocal terms, extinction and equilibrium limits. (Ev: `unit_test_nrpyleakage_archived_kernels.c::pairs`, `unit_test_nrpyleakage_interactions.c::check_pair_sources`) | The archived NuRates irradiation cases supply microscopic inverse loss and illustrate where the forward-only annihilation model cannot reproduce the signed net rate. (Ev: `unit_test_nrpyleakage_archived_kernels.c::degenerate_pair_annihilation`) |
| Plasmon decay and nucleon bremsstrahlung | Thermal number and energy weights and reciprocal grey expressions. (Ev: `unit_test_nrpyleakage_material_rates.c::check_thermal_range`, `unit_test_nrpyleakage_interactions.c::check_pair_sources`) | The reciprocal grey terms use the partner number density. A forward-rate comparison requires matching species multiplicity. (Ev: `docs/raw/NRPyLeakage_pair_rates.md`) |

The separate NuLib comparison supplies nuX NuRates form factors to the NuLib differential expression at matched momentum transfer. The nuX NuRates source used in that comparison is unavailable from its public repository. [NuLib recoil expression](https://github.com/evanoconnor/NuLib/blob/master/src/weak_magnetism_correction.F90) · [Recoil test](../../../Unit_Tests/unit_test_nrpyleakage_nc_recoil.c)

Evidence (descriptive behavior): `unit_test_nrpyleakage_nc_recoil.c::check_reference`; corroboration: `nrpyleakage_reference/README.md::nc_recoil_independent`.

The supplemental LS220 and grey pair comparisons use separate reference data files. Agreement with the matching grey equations supports the numerical implementation over the sampled domain. Native provider differences and comparisons with energy-resolved rates describe the approximation's limits. [Reference data and provider provenance](../../../Unit_Tests/nrpyleakage_reference/README.md) · [Coherent model](optional-interaction-physics.md#coherent-nuclear-and-alpha-scattering) · [Recoil model](optional-interaction-physics.md#free-nucleon-recoil-and-weak-magnetism) · [Pair model](../../../docs/raw/NRPyLeakage_pair_rates.md)

### TestData Reference Files And Replay

TestData stores the canonical binary reference data under `Neutrinos/`. The files cover independent quadrature, provider comparisons, grey pair approximations and historical leakage results. V1 normally stores one endpoint per case, except that the LS220 capture file (`GHLCCT01`) stores two. V2 pairs baseline and perturbed endpoints. V3 NuLib and WeakRates panels retain one copy of each distinct complete pair. [Reference files, formats, and build commands](../../../Unit_Tests/nrpyleakage_reference/README.md)

Evidence (descriptive behavior): `neutrino_fixture_io.h::neutrino_fixture_layout`; corroboration: `nrpyleakage_reference_replay.h::run`, `nrpyleakage_reference/README.md`.

For quantities read through `channel_value`, the channel tests compare the computed grey value with the archived grey result at relative tolerance `1.e-10`. They report the relative difference from the independent calculation or rate identity separately.

Evidence (descriptive behavior): `nrpyleakage_channel_comparisons.h::channel_value`.

The interaction test requires exact equality among the current legacy, explicit default and NULL configuration calls. For optically thin states, it also compares the outputs with archived values. The allowed absolute difference is `4096 * DBL_EPSILON * max(abs(actual), abs(reference))`.

Evidence (descriptive behavior): `unit_test_nrpyleakage_interactions.c::check_defaults`; corroboration: `unit_test_nrpyleakage_interactions.c::close_value`.

With recoil enabled, the focused runner passes `nc_recoil_independent.bin` and `nc_recoil_cold_reference.bin` to the recoil test. The [additional channel tests](../../../Unit_Tests/nrpyleakage_reference/README.md#additional-channel-tests) also pass `nc_recoil_warm_independent.bin` as the third file. The recoil test compares the extended grids with direct angular and energy quadrature across interpolation boundaries.

Evidence (descriptive behavior): `run_nrpyleakage_tests.sh::nc_recoil_cold_reference.bin`; corroboration: `unit_test_nrpyleakage_nc_recoil.c::main`, `nrpyleakage_reference/README.md::nc_recoil_warm_independent.bin`.

The focused runner verifies downloaded files against the manifest from the [pinned TestData revision](../../../.github/neutrino-replay-testdata-ref). Set `NEUTRINO_FIXTURE_DIR` to use local binaries. The runner verifies local checksums when the directory includes `SHA256SUMS`. The SLy4 replays use separate legacy reference data files.

Evidence (scientific/interface requirement): `.github/run_nrpyleakage_tests.sh::NEUTRINO_FIXTURE_DIR`.

### CI Workflow Selection

The aggregate runner and the Ubuntu GCC optically thin gas job run the focused suite. Ubuntu 24.04 Clang combines coverage from the luminosity job (both features enabled), optically thin gas (recoil disabled), `c2p_nn_guess` (both disabled) and `code-failure` (error cases).

Evidence (CI behavior): `github-actions-Ubuntu-clang.yml::nrpyleakage-configuration`; corroboration: `github-actions-Ubuntu-gcc.yml::run_nrpyleakage_tests.sh`.

For pull requests, the Clang check requires 100% coverage of changed executable lines and branch outcomes in the NRPyLeakage source directory, public `ghl_nrpyleakage*` headers and `abort_if_error.c`. [Codecov](../../../codecov.yml) separately targets 100% patch coverage and excludes `Unit_Tests/`. See [CI workflows](../../architecture/ci-workflows.md) for report generation.

Evidence (CI behavior): `check_nrpyleakage_branches.py::in_scope`; corroboration: `github-actions-Ubuntu-clang.yml::nrpyleakage-patch-coverage`, `codecov.yml::patch`.

## Sources

- [Binary layouts](../../../Unit_Tests/neutrino_fixture_io.h)
- [Archived reference replay](../../../Unit_Tests/nrpyleakage_reference_replay.h)
- [Channel comparisons](../../../Unit_Tests/nrpyleakage_channel_comparisons.h)
- [Unit_Tests/nrpyleakage_main.h](../../../Unit_Tests/nrpyleakage_main.h) - `main`, key `0`/`1` dispatch, StellarCollapse setup
- [Unit_Tests/unit_test_nrpyleakage_physics.c](../../../Unit_Tests/unit_test_nrpyleakage_physics.c) - table-free blocking, analytic, subnormal, and no-HDF5 tests
- [Unit_Tests/unit_test_nrpyleakage_classifier_fallback.c](../../../Unit_Tests/unit_test_nrpyleakage_classifier_fallback.c) - fallback classifier checks
- [Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c](../../../Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c) - optically thin RK4 replay and lookup-failure injection
- [Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c](../../../Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c) - `check_sphere_caller_neighbor_order`, sphere replay
- [Unit_Tests/unit_test_nrpyleakage_luminosities.c](../../../Unit_Tests/unit_test_nrpyleakage_luminosities.c) - `luminosity_pert_test_fail`, luminosity replay
- [Unit_Tests/unit_test_code_error.c](../../../Unit_Tests/unit_test_code_error.c) - Fermi-Dirac invalid keys `2`/`3`, blocking/nonfinite keys `86`/`87`, medium and pair errors `91`–`94`
- [GRHayL/GRHayL_Core/initialize_eos.c](../../../GRHayL/GRHayL_Core/initialize_eos.c) - `ghl_initialize_tabulated_eos_functions_and_params`
- [configure](../../../configure) - `--disable-hdf5` test exclusions
- [.github/run_tests.sh](../../../.github/run_tests.sh) - local aggregate SLy4/reference download and invocation
- [.github/et-legacy-testdata-ref](../../../.github/et-legacy-testdata-ref) - pinned TestData reference for aggregate runner
- [.github/workflows/github-actions-Ubuntu-gcc.yml](../../../.github/workflows/github-actions-Ubuntu-gcc.yml) - `neutrinos` CI matrix job
- [NuLib recoil expression](https://github.com/evanoconnor/NuLib/blob/master/src/weak_magnetism_correction.F90)
- [Archived kernel comparisons](../../../Unit_Tests/unit_test_nrpyleakage_archived_kernels.c)
- [Pair interaction tests](../../../Unit_Tests/unit_test_nrpyleakage_interactions.c)
- [Legacy raw-rate tests](../../../Unit_Tests/unit_test_nrpyleakage_legacy_rates.c)
- [Thermal material-rate tests](../../../Unit_Tests/unit_test_nrpyleakage_material_rates.c)
- [Nucleon blocking and capture](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h)
- [Ubuntu Clang workflow](../../../.github/workflows/github-actions-Ubuntu-clang.yml)
- [Recoil test](../../../Unit_Tests/unit_test_nrpyleakage_nc_recoil.c)
- [Reference data and provider provenance](../../../Unit_Tests/nrpyleakage_reference/README.md)
- [Pair model](../../../docs/raw/NRPyLeakage_pair_rates.md)
- [pinned TestData revision](../../../.github/neutrino-replay-testdata-ref)
- [Focused runner](../../../.github/run_nrpyleakage_tests.sh)
- [Coverage action](../../../.github/actions/code-coverage/action.yml)
- [Codecov policy](../../../codecov.yml)
- [Patch coverage check](../../../.github/actions/code-coverage/check_nrpyleakage_branches.py)

## See Also

- Depends on: [Nucleon Blocking And EOS Conventions](nucleon-blocking-and-eos-conventions.md)
- Depends on: [Implementation Flow](implementation-flow.md)
- See also: [Runner And Build Outputs](../../tests/runner-and-build-outputs.md)
- See also: [CI Workflows](../../architecture/ci-workflows.md)
- See also: [Unit Test Catalog](../../tests/unit-test-catalog.md)
