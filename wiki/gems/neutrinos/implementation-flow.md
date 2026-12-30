# Neutrinos Implementation Flow

> Built `GRHayL/Neutrinos/NRPyLeakage/` source files, installed headers, error boundaries, and evaluation flows. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

The Neutrinos make definition delegates to the NRPyLeakage make definition for compiled sources and private header dependencies. The installed declarations live under `GRHayL/include/`. Checked-in source defines the implemented model. The [Generator Provenance](generator-provenance.md) page identifies ancestral notebooks and the provenance of the scattering tables.

## Detail

### Build Manifest And Installed Headers

Link applications against the configured GRHayL library. The leakage opacity, luminosity and combined source files compile alongside the legacy-rate evaluator, Fermi–Dirac and optical-depth kernels, coherent moment ratios, recoil factors and pair sources. The private headers cover material preparation, interaction selection, scattering, blocking, and rate assembly. Public headers are installed through the separate include make definition.

Evidence (descriptive behavior): `GRHayL/Neutrinos/NRPyLeakage/make.code.defn::SRCS`; corroboration: `GRHayL/Neutrinos/NRPyLeakage/make.code.defn::NRPyLeakage_nucleon_blocking.h`.

### EOS-Dependent Routine Flows

With `GHL_DISABLE_HDF5`, the opacity, luminosity and combined source files
still define their public entry points. Compilation skips the private
interaction helpers and EOS calculations. The kernels return
`ghl_error_used_disabled_hdf5`. The material wrappers first validate the
requested outputs and thermodynamic inputs. Supplying a prepared composition
skips the chemistry callback in an enabled build but still requires the
same material kernel.

Evidence (descriptive behavior): `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c::material_rates` and `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c::nrpyl_compute_sources_and_coefficients`.

The [M1 backend](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
selects prepared material rates, relaxation rates or logarithmic LTE
coefficients. Its disabled-HDF5 implementation returns the same error.

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::NRPyLeakage_compute_prepared_material_rates_log_lte` and `ghl_m1_neutrino_rate_backend.c::GHL_DISABLE_HDF5`.

- **Leakage.** Prepare the thermochemical state and free populations from the six-output EOS callback. Use the selected interactions to assemble transport opacities and, where requested, apply optical-depth suppression to emission. When the diffusion ratio overflows and gives zero emission at positive opacity, the electron-flavor routines recompute the suppressed rate in logarithmic form. The luminosity entry point also applies the pointwise metric and Lorentz factors.
- **Material rates.** The combined source translation unit shares local state and coefficient preparation with the leakage calculation. The material entry point uses equilibrium degeneracies and stages the number and energy coefficients and optional pair packet before publishing them. A pair packet from the separate leakage extractor instead uses the leakage optical-depth anchor.
- **Error handling.** Unsupported configurations and EOS or intermediate evaluation failures can stop a call before publication. Legacy leakage sanitizers apply at final writeback; the material and pair interfaces have their own [transactional output guarantees](api-and-data.md#error-behavior-and-writeback-guarantees).

Evidence (descriptive behavior): `NRPyLeakage_compute_neutrino_opacities.c::NRPyLeakage_compute_neutrino_opacities`; corroboration: `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c`.

### Table-Free Routine Flows

- The Fermi–Dirac kernel selects a fit at the small-degeneracy boundary and evaluates supported orders. An unsupported order returns an error with a zero result.
- The optical-depth kernel performs one six-face update on opacities and neighbor depths. Outer boundaries and convergence remain the application's responsibility.
- The explicit pair evaluator uses supplied radiation moments and a prepared packet. It updates no hydrodynamics or transport state.
- The recoil query uses [compiled scattering tables](../../../tools/scattering/README.md) independently of the EOS. Configure with `--disable-nc-grey-recoil-form-factors` to omit the recoil grids. The public query then returns `ghl_error_nrpyleakage_blocking`. Coherent scattering still uses its own grid.

Evidence (descriptive behavior): `NRPyLeakage_nc_recoil.c::NRPyLeakage_compute_nc_recoil_factors` and `configure::NRPYL_COHERENT`.

Evidence (descriptive behavior): `NRPyLeakage_Fermi_Dirac_integrals.c::NRPyLeakage_Fermi_Dirac_integrals`; corroboration: `NRPyLeakage_optical_depths_PathOfLeastResistance.c::NRPyLeakage_optical_depths_PathOfLeastResistance`.

### Interaction Cost

Time each optional capability through the complete public leakage call on matched material states, including composition lookup when the caller needs it. The enabled-minus-disabled time relative to the historical public call isolates incremental cost. Comparing enabled time directly with that public call also includes any baseline difference. Evaluate the added-cost ceiling per capability. Timing a group of interactions measures their combined cost on the measured platform. For nucleon decay and inverse decay, the dimensionless width of the decay window and the charged-lepton occupation determine which quadrature runs. Benchmark opacity, combined opacity and matter sources, and luminosity separately across the relevant EOS states. [Decay quadrature and cold LS220 comparison](optional-interaction-physics.md#guarded-avx2-quadrature)

## Sources

- [M1 material backend](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
- [Scattering grids](../../../tools/scattering/README.md)
- [Standalone build](../../../configure)
- [Installed header manifest](../../../GRHayL/include/make.code.defn) - public headers
- [Recoil implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c) - table evaluator and build guard
- [Explicit pair sources](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_pair_sources.c) - supplied-moment calculation
- [Pair corrections](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_pair_corrections.c) - pair opacity and source helpers

- [GRHayL/Neutrinos/make.code.defn](../../../GRHayL/Neutrinos/make.code.defn) - `SUBDIRS` routing to `NRPyLeakage`
- [GRHayL/Neutrinos/NRPyLeakage/make.code.defn](../../../GRHayL/Neutrinos/NRPyLeakage/make.code.defn) - `SRCS`, `#! INCS` private header tracking
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_luminosities.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_luminosities.c) - `NRPyLeakage_compute_neutrino_luminosities`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c) - `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities.c) - `NRPyLeakage_compute_neutrino_opacities`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c) - `NRPyLeakage_Fermi_Dirac_integrals`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_optical_depths_PathOfLeastResistance.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_optical_depths_PathOfLeastResistance.c) - `NRPyLeakage_optical_depths_PathOfLeastResistance`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h) - `nrpyl_compute_beta_absorption_moments_with_fermi`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h) - `nrpyl_sanitize_opacities`, `nrpyl_sanitize_sources`, `nrpyl_sanitize_luminosities`
- [GRHayL/include/ghl_nrpyleakage.h](../../../GRHayL/include/ghl_nrpyleakage.h) - `robust_isfinite`, `NRPYLEAKAGE_FD_OR_RETURN`
- [Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c](../../../Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c) - `check_sphere_caller_neighbor_order`
- [Unit_Tests/unit_test_nrpyleakage_physics.c](../../../Unit_Tests/unit_test_nrpyleakage_physics.c) - table-free routine checks
- [Tabulated_EOS_IllinoisGRMHD Repository](https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD) - ancestral NRPy+ notebooks
- [Tutorial-Leakage_Scheme-Implementation.ipynb](https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD/blob/master/Tutorial-Leakage_Scheme-Implementation.ipynb) - symbolic C-generation provenance

## See Also

- Depends on: [Neutrinos API And Data](api-and-data.md)
- Depends on: [Nucleon Blocking And EOS Conventions](nucleon-blocking-and-eos-conventions.md)
- See also: [Generator Provenance](generator-provenance.md)
- Validated by: [Neutrinos Tests And Reference Data](tests-and-reference-data.md)
