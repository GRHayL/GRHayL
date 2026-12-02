# Unit Test Catalog

> Compact index of every `Unit_Tests/unit_test_*.c` and `Unit_Tests/compose/*.py` test mapped to module test leaves. · Status: confirmed
> Up: [Tests](index.md)

## Summary

Every standalone C unit-test driver (`Unit_Tests/unit_test_*.c`) and CompOSE Python test (`Unit_Tests/compose/*.py`) is listed below with its subsystem, HDF5/runner mode, and defining module test leaf. Search with `rg -n -i -F '<name>' wiki/tests/unit-test-catalog.md`.

## Detail

### Core, Con2Prim, EOS, Flux, And Induction Tests

| Test | Subsystem & scope | Mode & defining route |
| --- | --- | --- |
| `unit_test_grhayl_core_test_suite.c` | Core EOS bounds, constant atm, 4D metric helpers, ADM det, C2P names. | Default; [Core Tests](../core/tests-and-reference-data.md) |
| `unit_test_compute_conservs_and_Tmunu.c` | Conservative vars and covariant `T_{\mu\nu}` replay. | Default; [Core Tests](../core/tests-and-reference-data.md) |
| `unit_test_code_error.c` | Expected-failure error keys `0`–`90` (`ghl_abort_if_error`). | Default (no-HDF5 skips); [Error Keys](expected-failure-and-error-keys.md) |
| `unit_test_apply_conservative_limits.c` | Con2Prim conservative floors (`tau_fix`, limits). | Default; [Con2Prim Tests](../gems/con2prim/tests-and-reference-data.md) |
| `unit_test_enforce_primitive_limits_and_compute_u0.c` | Primitive floors/ceilings and direct `u0` limiter cases. | Default; [Con2Prim Tests](../gems/con2prim/tests-and-reference-data.md) |
| `unit_test_con2prim_multi_method_hybrid.c` | Hybrid multi-method C2P and `ghl_guess_primitives` replay. | Default; [Con2Prim Tests](../gems/con2prim/tests-and-reference-data.md) |
| `unit_test_hybrid_failure.c` | Hybrid C2P failure codes, backups, `Noble1D_entropy2` checks. | Default, no data; [Con2Prim Tests](../gems/con2prim/tests-and-reference-data.md) |
| `unit_test_con2prim_tabulated.c` | Tabulated C2P replay (NN disabled/enabled, SLy4 + `pyghl`). | HDF5; [Con2Prim Tests](../gems/con2prim/tests-and-reference-data.md) |
| `unit_test_c2p_nn_guess.c` | NN layout, overflow-safe inference, HDF5/fallback checks. | Default + no-HDF5; [Con2Prim Tests](../gems/con2prim/tests-and-reference-data.md) |
| `unit_test_con2prim_debug.c` | Hard-coded tabulated C2P stderr debug dump. | HDF5 manual-only; [Con2Prim Tests](../gems/con2prim/tests-and-reference-data.md) |
| `unit_test_piecewise_polytrope.c` | Piecewise-polytrope `K_ppoly`, `eps_integ_const`, transitions. | Default, no data; [EOS Tests](../gems/eos/tests-and-reference-data.md) |
| `unit_test_tabulated_eos.c` | `simple_table.h5` read, interpolators, bounds, beta-eq. | HDF5; [EOS Tests](../gems/eos/tests-and-reference-data.md) |
| `unit_test_tabulated_eos_compose.c` | Converted CompOSE table EOS/C2P/flux/leakage integration. | HDF5 (CLI table; synthetic in CI); [CompOSE Callback](../gems/neutrinos/compose-eos-leakage-callback.md) |
| `compose/test_compose_to_grhayl.py` | Python CompOSE conversion, regularization, and metadata. | Python CI; [CompOSE Conversion](../gems/neutrinos/compose-eos-conversion-and-regularization.md) |
| `compose/test_compose_failure_coverage.py` | Python CompOSE error-branch tests (CI 100% check). | Python CI; [CompOSE Conversion](../gems/neutrinos/compose-eos-conversion-and-regularization.md) |
| `unit_test_hybrid_flux.c` | Hybrid and hybrid-entropy directional HLLE fluxes. | Default; [Flux_Source Tests](../gems/flux-source/tests-and-reference-data.md) |
| `unit_test_tabulated_flux.c` | Tabulated and tabulated-entropy HLLE fluxes (LS220). | HDF5; [Flux_Source Tests](../gems/flux-source/tests-and-reference-data.md) |
| `unit_test_HLL_flux.c` | Induction vector-potential HLL flux (`B` and `Btilde`). | Default; [Induction Tests](../gems/induction/tests-and-reference-data.md) |
| `unit_test_induction_ccc_ADM.c` | Cell-centered ADM induction interpolation. | Default; [Induction Tests](../gems/induction/tests-and-reference-data.md) |
| `unit_test_induction_ccc_BSSN.c` | Cell-centered BSSN induction interpolation. | Default; [Induction Tests](../gems/induction/tests-and-reference-data.md) |
| `unit_test_induction_vvv_ADM.c` | Vertex-centered ADM induction interpolation. | Default; [Induction Tests](../gems/induction/tests-and-reference-data.md) |

### Neutrinos, Reconstruction, And ET_Legacy Tests

| Test | Subsystem & scope | Mode & defining route |
| --- | --- | --- |
| `unit_test_nrpyleakage_physics.c` | Table-free blocking, Fermi, detailed-balance, stencil checks. | Default + no-HDF5; [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |
| `unit_test_nrpyleakage_interactions.c` | Pair emission and inverse rates, nucleon decay and scattering. | `all` and interaction CI, with extra HDF5 replays. [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |
| `unit_test_nrpyleakage_failure_propagation.c` | Decay windows, rate failures and accumulator updates. | `all`, plus interaction CI with and without HDF5. [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |
| `unit_test_nrpyleakage_nc_recoil.c` | Neutral-current recoil factors and species dependence. | Interaction CI, with reference replay when recoil is enabled. [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |
| `unit_test_nrpyleakage_classifier_fallback.c` | Portable finite/Inf/NaN classifier value matrix. | Default + no-HDF5; [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |
| `unit_test_nrpyleakage_optically_thin_gas.c` | Optically thin leakage evolution + RK lookup fault checks. | HDF5 (SLy4); [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |
| `unit_test_nrpyleakage_constant_density_sphere.c` | Sphere opacities, optical-depth iteration, neighbor gather. | HDF5 (SLy4); [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |
| `unit_test_nrpyleakage_luminosities.c` | Fermi branch checks and neutrino luminosity replay. | HDF5 (SLy4); [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |
| `unit_test_PLM_reconstruction.c` | PLM minmod, MC, and superbee face reconstruction. | Default; [Recon Tests](../gems/reconstruction/tests-and-reference-data.md) |
| `unit_test_WENOZ_reconstruction.c` | WENO-z face reconstruction replay. | Default CI-only; [Recon Tests](../gems/reconstruction/tests-and-reference-data.md) |
| `unit_test_ET_Legacy_conservs.c` | ET_Legacy primitive-to-conservative + `T_{\mu\nu}` replay. | Default; [ET Legacy](et-legacy-comparison.md) |
| `unit_test_ET_Legacy_primitives.c` | ET_Legacy hybrid Con2Prim recovery replay. | Default; [ET Legacy](et-legacy-comparison.md) |
| `unit_test_ET_Legacy_flux_source.c` | ET_Legacy geometric source/flux RHS replay. | Default; [ET Legacy](et-legacy-comparison.md) |
| `unit_test_ET_Legacy_HLL_flux.c` | ET_Legacy Induction vector-potential HLL replay. | Default; [ET Legacy](et-legacy-comparison.md) |
| `unit_test_ET_Legacy_induction_gauge_rhs.c` | ET_Legacy BSSN interpolation and gauge RHS replay. | Default; [ET Legacy](et-legacy-comparison.md) |
| `unit_test_ET_Legacy_reconstruction.c` | ET_Legacy PPM face reconstruction replay. | Default; [ET Legacy](et-legacy-comparison.md) |

Evidence (descriptive behavior): `configure::unit_test_`; corroboration: `test_compose_to_grhayl.py` and `test_compose_failure_coverage.py`.

### Radiation M1 Tests

The `m1` group runs in both HDF5 configurations and also runs at the end of `all`. The [M1 test guide](../gems/radiation-m1/tests-and-fixtures.md) gives the invocations and distinguishes the THC_M1 transport data from the independent interaction references.

| Test | Quantities or behavior checked | Execution |
| --- | --- | --- |
| `unit_test_m1_accuracy_operations.c` | State-dependent face opacities and species-summed stress-energy. | `m1` |
| `unit_test_m1_archived_interactions.c` | Archived coherent scattering, nucleon decay and pair reactions. | Interaction replay in both builds, with extra charged-current and pair cases under HDF5. |
| `unit_test_m1_charged_current_coefficients.c` | Number and energy emissivities, absorption and equilibrium source slopes. | `m1`, physical backend checks require HDF5. |
| `unit_test_m1_closure_fallback.c` | Minerbo closure roots, radiation pressure and fallback admissibility. | `m1` |
| `unit_test_m1_collision_rhs.c` | Trial-state sources, matter exchange, pair reactions and the radiation Jacobian. | `m1` |
| `unit_test_m1_interaction_boundaries.c` | Pair blocking and extinction, provider errors, and limits of transport opacity and source updates. | `m1` |
| `unit_test_m1_diffusion_flux.c` | Diffusion, thin-limit speeds and the optically thick comoving energy. | `m1` with the THC_M1 `Jthick` fixture. |
| `unit_test_m1_error_handling.c` | Invalid closure, repair, source and fixture inputs, including arithmetic overflow. | `m1` |
| `unit_test_m1_fd_jacobian.c` | Frozen-rate analytic Jacobian, finite differences, Newton callbacks and convergence. | `m1` |
| `unit_test_m1_heavy_inelastic.c` | Neutrino–electron/positron scattering, thermal relaxation, number conservation and exchange. | `m1` |
| `unit_test_m1_neutrino_rusanov_flux.c` | Five-component flux and neutrino number current. | `m1` with THC_M1 Rusanov fixtures. |
| `unit_test_m1_neutrino_seeded_invariants.c` | Closure, comoving moments, covariant stress-energy and instantaneous sources. | `m1` with THC_M1 pointwise and source fixtures. |
| `unit_test_m1_neutrino_source_update.c` | Thin and stiff source updates, pair exchange, failure and rollback. | `m1` |
| `unit_test_m1_provider_snapshot_isolation.c` | Cache-key comparisons and rejection of invalid medium settings. | `m1`, cache comparisons require HDF5. |
| `unit_test_m1_rate_provider.c` | Rate assembly, cache invalidation, channel selection and provider errors. | `m1` with generated EOS data under HDF5 and disabled-backend checks without HDF5. |
| `unit_test_m1_spectral_boundaries.c` | Transported opacity scaling near underflow and overflow, and outputs on failure. | `m1` |
| `unit_test_m1_spectral_numerical.c` | Fermi–Dirac moment reconstruction and spectral opacity against independent quadrature. | `m1` |
| `unit_test_m1_spectral_opacity.c` | Mean-energy-squared scaling and material recoil in transport. | `m1` and interaction reference replay. |
| `unit_test_m1_spectral_residual.c` | Collision-free residual, coupled Jacobian and backward-Euler source equations. | `m1` |
| `unit_test_m1_spectral_solve.c` | Coupled energy, momentum and number solves, thermalized source dispatch and rollback. | `m1` |
| `unit_test_m1_thcm1_blended_rusanov.c` | Four-point transport and flux limiting on uniform and varying volumes. | `m1` with THC_M1 directional flux fixtures. |
| `unit_test_m1_time_integrator.c` | Local source integration, adaptive steps, exchange and rollback. | `m1` |
| `unit_test_m1_transport_solver_limits.c` | Flux-cone and face limits, dense linear solves and rejection cases. | `m1` |
| `unit_test_rusanov_flux.c` | Component-wise Rusanov arithmetic and M1 physical and numerical fluxes. | `m1` with the THC_M1 generic Rusanov fixture. |

Evidence (CI behavior): `run_tests.sh::run_m1_tests`; corroboration: `neutrino-interactions.yml::run_neutrino_reference_replays.sh`.

### Boundary And Failure Tests

The `all` runner invokes these tests before downloading the reference data.

| Test | Quantities or behavior checked | Module |
| --- | --- | --- |
| `unit_test_coverage_core.c` | Analytic contravariant stress-energy, EOS initializer errors and fatal diagnostics. | [Core Tests](../core/tests-and-reference-data.md) |
| `unit_test_coverage_con2prim.c` | Brent endpoint roots, hybrid backups and tabulated neural-network guess limits. | [Con2Prim Tests](../gems/con2prim/tests-and-reference-data.md) |
| `unit_test_coverage_eos.c` | Hybrid cold pressure and density inversion, plus HDF5 table and allocation failures. | [EOS Tests](../gems/eos/tests-and-reference-data.md) |
| `unit_test_coverage_flux_reconstruction.c` | HLLE errors, maxmod, PPM flattening and steepening. | [Flux](../gems/flux-source/tests-and-reference-data.md) and [Reconstruction](../gems/reconstruction/tests-and-reference-data.md) |
| `unit_test_coverage_leakage.c` | Nonfinite beta moments, invalid nucleon populations and blocking factors. | [Neutrinos Tests](../gems/neutrinos/tests-and-reference-data.md) |

Evidence (descriptive behavior): `run_tests.sh::coverage_test`.

## Sources

- [configure](../../configure) - `Unit_Tests/unit_test_*.c` discovery and `--disable-hdf5` filtering
- [.github/run_tests.sh](../../.github/run_tests.sh) - `all` and `m1` test selection
- [.github/workflows/neutrino-interactions.yml](../../.github/workflows/neutrino-interactions.yml) - independent interaction replays and HDF5/recoil selection
- [Unit_Tests/compose/test_compose_to_grhayl.py](../../Unit_Tests/compose/test_compose_to_grhayl.py) - CompOSE Python conversion tests
- [Unit_Tests/compose/test_compose_failure_coverage.py](../../Unit_Tests/compose/test_compose_failure_coverage.py) - CompOSE Python failure-branch tests

## See Also

- Depends on: [Data Generators And Helpers](data-generators-and-helpers.md)
- Depends on: [Runner And Build Outputs](runner-and-build-outputs.md)
- See also: [Unit Test Coverage And Gap Matrix](unit-test-coverage-and-gap-matrix.md)
