# Neutrinos Implementation Flow

> Built `GRHayL/Neutrinos/NRPyLeakage/` source files, installed headers, error boundaries, and evaluation flows. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

The Neutrinos make definition delegates to the NRPyLeakage make definition for compiled sources and private header dependencies. The installed declarations live under `GRHayL/include/`. Checked-in source defines the implemented model. The [Generator Provenance](generator-provenance.md) page identifies ancestral notebooks and the provenance of the scattering tables.

## Detail

### Build Manifest And Installed Headers

Link applications against the configured GRHayL library. The leakage opacity, luminosity, and combined source files register alongside the coherent moment ratios, nucleon decay integral, legacy-rate evaluator, Fermi–Dirac and optical-depth kernels, recoil table evaluator, and two pair translation units. The private headers cover material preparation, interaction selection, scattering, blocking, and rate assembly. See the [public header map](../../architecture/public-api-map.md) for installed declarations and the distinction between the generated build configuration and direct-build defaults.

Evidence (descriptive behavior): `GRHayL/Neutrinos/NRPyLeakage/make.code.defn::SRCS`; corroboration: `GRHayL/Neutrinos/NRPyLeakage/make.code.defn::NRPyLeakage_nucleon_blocking.h`.

### EOS-Dependent Routine Flows

- **Leakage.** Prepare the thermochemical state and free populations from the six-output EOS callback. Use the selected interactions to assemble transport opacities and, where requested, apply optical-depth suppression to emission. The luminosity and matter-source routines evaluate pair and plasmon factors only for selected channels. All flavors use logarithms when the diffusion ratio would overflow or its positive denominator rounds to zero. The luminosity entry point also applies the pointwise metric and Lorentz factors.
- **Material rates.** The combined source translation unit shares local state and coefficient preparation with the leakage calculation. The [material routines](api-and-data.md#local-material-rates) use LTE degeneracies for the rates and optional pair coefficients. Prepared calls take composition directly and skip the chemistry lookup. The leakage extractor uses optical depth to set the degeneracies.
- **Error handling.** Check the [return code and output guarantees](api-and-data.md#error-behavior-and-writeback-guarantees) before using rates. Material and pair routines leave outputs unchanged on error.

Evidence (descriptive behavior): `NRPyLeakage_compute_neutrino_opacities.c::NRPyLeakage_compute_neutrino_opacities`; corroboration: `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c`.

Use `NRPyLeakage_compute_neutrino_opacities_with_config` for opacity alone, `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config` for opacity and fluid sources, or `NRPyLeakage_compute_neutrino_luminosities_with_config` for the luminosity integrands.

Evidence (descriptive behavior): `ghl_nrpyleakage.h::NRPyLeakage_compute_neutrino_luminosities_with_config`; corroboration: `ghl_nrpyleakage.h::NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config`, `ghl_nrpyleakage_material.h::NRPyLeakage_compute_prepared_material_rates_v1`.

### Table-Free Routine Flows

- The Fermi–Dirac kernel selects a fit at the small-degeneracy boundary and evaluates supported orders. An unsupported order returns an error with a zero result.
- The optical-depth kernel performs one six-face update on opacities and neighbor depths. Outer boundaries and convergence remain the application's responsibility.
- The explicit pair evaluator uses supplied radiation moments and a prepared packet. It updates no hydrodynamics or transport state.
- The recoil query uses checked-in numerical tables independently of the EOS. Configure with `--disable-nc-grey-recoil-form-factors` to omit those tables and retain the public unsupported-query path.

Evidence (descriptive behavior): `NRPyLeakage_Fermi_Dirac_integrals.c::NRPyLeakage_Fermi_Dirac_integrals`; corroboration: `NRPyLeakage_optical_depths_PathOfLeastResistance.c::NRPyLeakage_optical_depths_PathOfLeastResistance`.

The recoil evaluator checks that every factor is finite and positive before copying the internal `[species][target][moment]` values into the public `[species][moment][target]` array. See the [recoil domains](optional-interaction-physics.md#free-nucleon-recoil-and-weak-magnetism) for the distinction between the public query and prepared material rates.

Evidence (descriptive behavior): `NRPyLeakage_nc_recoil_private.h::nrpyl_nc_publish_factors`; corroboration: `NRPyLeakage_nc_recoil.c::NRPyLeakage_compute_nc_recoil_factors`.

### Legacy Rates From Supplied Thermochemistry

Use `NRPyLeakage_build_legacy_thermo_state_from_eos_quantities` with geometric density, electron fraction, temperature and chemical potentials in MeV, and free neutron and proton fractions. Supply finite degeneracies in the order `nue`, `anue`, `nux`. The heavy-lepton calculation uses zero degeneracy regardless of the third value. Rates use cgs units with energies in MeV and count each heavy-lepton species separately.

Evidence (scientific/interface requirement): `ghl_nrpyleakage_legacy_rates.h::NRPyLeakage_build_legacy_thermo_state_from_eos_quantities`; corroboration: `ghl_nrpyleakage_legacy_rates.h::NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask`.

Call `NRPyLeakage_compute_legacy_raw_rates_from_thermo` for all channels. Use `NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask` to select thermal and scattering channels. Even a zero mask retains equilibrium moments and beta and Kirchhoff diagnostics. The charged-current bit is accepted for compatibility. Unknown bits give `ghl_error_nrpyleakage_medium_invalid`. Both the state builder and the rate evaluators preserve outputs on error.

Evidence (descriptive behavior): `NRPyLeakage_legacy_rates.c::NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask`; corroboration: `ghl_nrpyleakage_legacy_rates.h::ghl_nrpyleakage_legacy_channel_charged_current`.

### Pair Blocking And Number Conversion

`NRPyLeakage_pair_vacuum_energy_asymmetry` computes the signed energy split from the electron and positron mean energies. `NRPyLeakage_pair_vacuum_forward_ratios` uses the two number ratios to return factors for shared number, electron-neutrino energy and electron-antineutrino energy, in that order. It applies no additional occupation bounds.

Evidence (descriptive behavior): `NRPyLeakage_pair_corrections.c::NRPyLeakage_pair_vacuum_forward_ratios`; corroboration: `NRPyLeakage_pair_corrections.c::NRPyLeakage_pair_vacuum_energy_asymmetry`, `ghl_pair_forward_blocking.h::ghl_pair_forward_factors`.

When the packet retains annihilation rates as logarithms, the explicit evaluator adds the two log vacancies to both log rates. It then applies opposite energy shifts to the two species. Supply base opacities without inverse-pair extinction so that the evaluator adds it only once.

Evidence (descriptive behavior): `NRPyLeakage_compute_pair_sources.c::nrpyl_pair_log_forward`; corroboration: `NRPyLeakage_pair_range.h::nrpyl_pair_extract_log_annihilation_weighted`, `ghl_pair_forward_blocking.h::ghl_pair_log_vacancy`.

`NRPyLeakage_compute_pair_sources_with_number_scale` accepts a finite positive multiplier for the number source. Scaling can recover a rate that would round to zero in cgs. A scale of one uses the ordinary cgs error convention. At other scales the final conversion returns `ghl_error_nrpyleakage_pair_number_range` for overflow after checking energy, extinction and transport opacity. Those checks take precedence and return `ghl_error_nrpyleakage_nonfinite_output` on overflow.

Evidence (descriptive behavior): `NRPyLeakage_compute_pair_sources.c::NRPyLeakage_compute_pair_sources_with_number_scale`; corroboration: `ghl_nrpyleakage.h::NRPyLeakage_compute_pair_sources_with_number_scale`.

A caller constructing a packet by hand can exceed the internal exponent limit before conversion. If any forward log rate reaches that upper limit, the evaluator returns `ghl_error_nrpyleakage_nonfinite_output` even when only the number rate exceeds it. Neither output changes.

Evidence (descriptive behavior): `NRPyLeakage_compute_pair_sources.c::nrpyl_pair_scaled_from_log`.

### Interaction Cost

Time each optional capability through the complete public leakage call on matched material states, including composition lookup when the caller needs it. The enabled-minus-disabled time relative to the historical public call isolates incremental cost. Comparing enabled time directly with that public call also includes any baseline difference. Evaluate the added-cost ceiling per capability. Timing a group of interactions measures their combined cost on the measured platform. For nucleon decay and inverse decay, the decay window and the two Fermi edges determine the quadrature intervals. Benchmark opacity, combined opacity and matter sources, and luminosity separately across the relevant EOS states. [Decay quadrature](optional-interaction-physics.md#nucleon-decay-quadrature)

## Sources

- [Legacy channel rates](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_legacy_rates.c)
- [Decay integral](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_decay.c)
- [Installed header manifest](../../../GRHayL/include/make.code.defn) - public headers
- [Recoil implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c) - table evaluator and build guard
- [Explicit pair sources](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_pair_sources.c) - supplied-moment calculation
- [Pair corrections](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_pair_corrections.c) - pair opacity and source helpers
- [Legacy state and rate declarations](../../../GRHayL/include/ghl_nrpyleakage_legacy_rates.h)
- [Material rate declarations](../../../GRHayL/include/ghl_nrpyleakage_material.h)
- [Recoil factor ordering](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil_private.h)
- [Logarithmic pair extraction](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_pair_range.h)
- [Forward blocking](../../../GRHayL/Neutrinos/NRPyLeakage/ghl_pair_forward_blocking.h)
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
