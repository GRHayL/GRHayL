# Neutrinos Tests And Reference Data

> Focused kernel and interaction tests, SLy4 regression replays, reference data provenance, and CI routes. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

The focused tests check numerical kernels, enabled and disabled interaction paths, the public material-rate interface and units, and reference panels. Three inherited SLy4 replays exercise the full leakage path with tabulated EOS data.

## Detail

### Shared Driver And Binary Reference Pairs

The inherited optically thin gas, constant-density sphere, and luminosity tests use `nrpyleakage_main.h`. Pass the SLy4 HDF5 table path and key `1` to replay the unperturbed/perturbed binary pairs. Key `0` generates local regression data from the library. The three replays check optically thin evolution and EOS failure propagation, sphere opacities and optical depths, and pointwise luminosities. Sphere and luminosity comparisons retain a relative roundoff allowance and zero absolute tolerance.

Evidence (descriptive behavior): `nrpyleakage_main.h::main`; corroboration: `run_tests.sh::nrpyleakage_optically_thin_gas`.

### Focused Tests

| Executable suffix after `unit_test_nrpyleakage_` | Main checks |
| --- | --- |
| `physics` | Fermi fits and seams, blocking and shifted-beta limits, spectral detailed balance, diffusion and the optical-depth stencil. Accepts an optional alpha reference. EOS-enabled cases also exercise lookups and writeback. |
| `classifier_fallback` | Portable floating-point classification. |
| `interactions` | Configuration and composition selection, legacy defaults, coherent opacity additions, pair extraction and cold irradiation. |
| `legacy_rates` | Historical channel-rate compatibility and failure handling. |
| `material_rates` | Number and energy coefficients, capture eligibility, scattering groups, pair packet, subnormal limits, and unchanged outputs on failure. |
| `nc_recoil` | Number and energy factors, target and species selections, domain limits, and disabled-build behavior. |
| `archived_kernels` | Independent angular, WeakRates, NuLib, and pair reference panels, including supported historical reference data file versions. |

`unit_test_code_error` separately exercises invalid Fermi keys and abort handling for leakage error codes. `--disable-hdf5` omits the inherited SLy4 replay executables. The focused suite still checks table-free calculations and disabled-EOS statuses. The recoil build option independently selects the table-backed or unsupported-query path.

Evidence (descriptive behavior): `configure::unit_test_nrpyleakage_optically_thin_gas`; corroboration: `unit_test_nrpyleakage_classifier_fallback.c::main`.

### Agreement With Independent References

An analytical check tests the implemented approximation. A provider comparison also needs matching units, species multiplicity, weak charges, phase space, and spectral averages. The historical leakage regressions check compatibility with an earlier implementation. These three checks answer different questions about the rates.

Evidence (descriptive behavior): `unit_test_nrpyleakage_archived_kernels.c::main`.

| Interaction | Analytical or independent numerical reference | External code comparison and scope |
| --- | --- | --- |
| Coherent heavy-nucleus scattering | Independent angular integral and exact Fermi–Dirac number and energy means. The sampled grey replay uses a relative tolerance of $2.05\times10^{-6}$. | The matched WeakRates column converts its neutron-only charge and total cross section to GRHayL's weak charge and transport conventions. The roundoff check compares this column with the historical GRHayL result using the same archived spectral fit. The replay reports the current and exact Fermi–Dirac results against matched WeakRates separately so the spectral-fit difference is visible. |
| Coherent alpha scattering | Independent point-alpha normalization, linear density response, and exact FD grey means in the supplemental panel. | The canonical replay compares the current point-alpha opacity to NuLib with matched constants. The native NuLib result uses its own constants. |
| Free-nucleon recoil and weak magnetism | Independent invariant cross section with Sachs form factors and angular and energy quadrature. The warm and supplemental cold replays use $3.836\times10^{-5}$ relative for interpolation. | The documented external comparison integrates NuLib's recoil expression with nuX NuRates form factors at matched momentum transfer. It validates a grey transport correction for stationary targets. |
| Free-nucleon scattering and static blocking | High-precision free-gas inversion, occupation and transition identities, and blocked-to-free opacity ratios at supplemental LS220 states. | Native WeakRates uses different elastic coefficients and target populations. Compare the absolute scattering model and the blocking ratio separately. ILEAS gives the free-gas blocking prescription. |
| Shifted charged-current capture and absorption | High-precision shifted moments, spectral detailed balance, and independent integration of shifted and zero-shift absorption on supplemental LS220 states. The latter uses a sampled 1% relative allowance for the inherited FD fits and representative-energy vacancy. | Native WeakRates uses different transition populations and beta kinematics. Energy-resolved NuRates also changes the underlying dense-matter model. The scalar-model checks qualify that approximation in sampled states. |
| Electron–positron emission and explicit grey pair sources | Archived forward gains, independent FD moments, and a supplemental grey reference for forward vacancy, reciprocal plasmon and bremsstrahlung terms, extinction, and equilibrium limits. | WeakRates can be compared to the inherited thermal forward rates after matching heavy-flavor multiplicity. The archived NuRates irradiation cases supply microscopic inverse loss and illustrate where the forward-only annihilation model cannot reproduce the signed net rate. |
| Plasmon decay and nucleon bremsstrahlung | Independent grey thermal and reciprocal expressions, including number and energy weights and analytic scaling limits. | Isolate each forward channel before comparing to WeakRates and convert its grouped heavy output to one species. Native bremsstrahlung kernels with a different nuclear response test model sensitivity. |

The recoil provider adapter evaluates nuX NuRates' `NucFrmFac` at the actual momentum transfer by inverting its incident-energy mapping. It then supplies the matched form factors to the NuLib differential expression. In the archived warm-table comparison, both this calculation and the separate Sachs-form-factor quadrature gave maximum relative interpolation errors of $7.59\times10^{-6}$ on the expanded panel and $7.98\times10^{-6}$ on the separate reference data file panel. The references agreed within $3.82\times10^{-14}$ across both panels. The specific nuX NuRates source used for this comparison is unavailable from its public repository. [NuLib recoil expression](https://github.com/evanoconnor/NuLib/blob/master/src/weak_magnetism_correction.F90) · [Recoil test](../../../Unit_Tests/unit_test_nrpyleakage_nc_recoil.c)

The focused runner exercises the canonical panels. The supplemental LS220, cold recoil, and grey pair panels require their own readers and reference data files. Agreement with the matching grey equations supports the numerical implementation over the sampled domain. Native provider differences and comparisons with energy-resolved rates describe the approximation's limits. [Fixture and provider provenance](../../../Unit_Tests/nrpyleakage_reference/README.md) · [Coherent model](optional-interaction-physics.md#coherent-nuclear-and-alpha-scattering) · [Recoil model](optional-interaction-physics.md#free-nucleon-recoil-and-weak-magnetism) · [Pair model](../../../docs/raw/NRPyLeakage_pair_rates.md)

### TestData Reference Files And Replay

TestData stores the canonical reference data files and their provenance and SHA-256 manifest under `Neutrinos/`. The panels include independent quadrature and provider comparisons, approximate pair-model comparisons, and an exact historical default regression. The reference data file inventory identifies the provider and conventions for each panel. V1 readers support historical single-endpoint records where applicable. V2 pairs baseline and perturbed endpoints. V3 NuLib and WeakRates panels retain one copy of each distinct complete pair. [Fixture inventory, formats, and build commands](../../../Unit_Tests/nrpyleakage_reference/README.md)

Evidence (descriptive behavior): `.github/run_nrpyleakage_tests.sh`.

The focused runner takes the configured HDF5 and recoil modes in that order. It verifies required checksums before replay. Set `NEUTRINO_FIXTURE_DIR` to a local canonical reference data file directory with its manifest. The download path retrieves the manifest and required reference data files from `Neutrinos/` at the [pinned TestData revision](../../../.github/neutrino-replay-testdata-ref). The SLy4 replays use separate legacy reference data files.

### CI Workflow Selection

The aggregate runner and selected Ubuntu GCC and Clang jobs run the focused suite. Ubuntu Clang also exercises disabled-feature configurations. Instrumented Linux jobs collect GCC coverage with gcovr and Clang coverage with LLVM tools. The coverage action preserves raw reports for focused jobs and qualifies the reports it uploads. Codecov targets 100% patch line coverage. The Ubuntu Clang pull-request job combines the three feature configurations, requires coverage records for changed source files and headers with function definitions, and fails on uncovered changed source-level branch outcomes after qualification. The hosted patch result depends on the Codecov upload. [Focused runner](../../../.github/run_nrpyleakage_tests.sh) · [Coverage action](../../../.github/actions/code-coverage/action.yml) · [Codecov policy](../../../codecov.yml)

Use both reports when reviewing coverage. The raw report retains the compiler's line mappings. The upload copy removes specified non-executable mapping rows and unreachable outcomes backed by numerical bounds. The unreachable-outcome checks apply only to the audited source and table contents. A change to those inputs requires reviewing the applicable bound before updating its digest. Report the raw and qualified counts together. [Coverage qualification](../../../.github/actions/code-coverage/qualify_nrpyleakage.py)

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::neutrinos`; corroboration: `github-actions-Ubuntu-clang.yml::neutrinos`.

## Sources

- [Unit_Tests/nrpyleakage_main.h](../../../Unit_Tests/nrpyleakage_main.h) - `main`, key `0`/`1` dispatch, StellarCollapse setup
- [Unit_Tests/unit_test_nrpyleakage_physics.c](../../../Unit_Tests/unit_test_nrpyleakage_physics.c) - table-free blocking, analytic, subnormal, and no-HDF5 tests
- [Unit_Tests/unit_test_nrpyleakage_classifier_fallback.c](../../../Unit_Tests/unit_test_nrpyleakage_classifier_fallback.c) - fallback classifier checks
- [Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c](../../../Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c) - optically thin RK4 replay and lookup-failure injection
- [Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c](../../../Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c) - `check_sphere_caller_neighbor_order`, sphere replay
- [Unit_Tests/unit_test_nrpyleakage_luminosities.c](../../../Unit_Tests/unit_test_nrpyleakage_luminosities.c) - `luminosity_pert_test_fail`, luminosity replay
- [Unit_Tests/unit_test_code_error.c](../../../Unit_Tests/unit_test_code_error.c) - Fermi-Dirac invalid keys `2`/`3`, blocking/nonfinite keys `86`/`87`
- [GRHayL/GRHayL_Core/initialize_eos.c](../../../GRHayL/GRHayL_Core/initialize_eos.c) - `ghl_initialize_tabulated_eos_functions_and_params`
- [configure](../../../configure) - `--disable-hdf5` test exclusions
- [.github/run_tests.sh](../../../.github/run_tests.sh) - local aggregate SLy4/reference download and invocation
- [.github/et-legacy-testdata-ref](../../../.github/et-legacy-testdata-ref) - pinned TestData reference for aggregate runner
- [.github/workflows/github-actions-Ubuntu-gcc.yml](../../../.github/workflows/github-actions-Ubuntu-gcc.yml) - `neutrinos` CI matrix job
- [NuLib recoil expression](https://github.com/evanoconnor/NuLib/blob/master/src/weak_magnetism_correction.F90)
- [Recoil test](../../../Unit_Tests/unit_test_nrpyleakage_nc_recoil.c)
- [Fixture and provider provenance](../../../Unit_Tests/nrpyleakage_reference/README.md)
- [Pair model](../../../docs/raw/NRPyLeakage_pair_rates.md)
- [pinned TestData revision](../../../.github/neutrino-replay-testdata-ref)
- [Focused runner](../../../.github/run_nrpyleakage_tests.sh)
- [Coverage action](../../../.github/actions/code-coverage/action.yml)
- [Codecov policy](../../../codecov.yml)
- [Coverage qualification](../../../.github/actions/code-coverage/qualify_nrpyleakage.py)

## See Also

- Depends on: [Nucleon Blocking And EOS Conventions](nucleon-blocking-and-eos-conventions.md)
- Depends on: [Implementation Flow](implementation-flow.md)
- See also: [Runner And Build Outputs](../../tests/runner-and-build-outputs.md)
- See also: [CI Workflows](../../architecture/ci-workflows.md)
- See also: [Unit Test Catalog](../../tests/unit-test-catalog.md)
