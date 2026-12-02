# Neutrinos API And Data

> Public radiation containers, `NRPyLeakage_*` entry points, input/unit preconditions, error codes, and HDF5/EOS boundaries. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

Include `ghl_radiation.h` for the three-species leakage containers and the `NRPyLeakage_*` entry points. The opacity, luminosity and GRMHD source drivers require an HDF5-enabled build and an initialized tabulated-EOS chemistry callback. The Fermi integral, optical-depth stencil and instantaneous pair-source evaluator operate on supplied inputs in either build mode.

## Detail

### Radiation Data Containers

`GRHayL/include/ghl_radiation.h` includes `ghl.h`, declares the radiation containers, and then includes `ghl_nrpyleakage.h`:

- `ghl_neutrino_luminosities` holds scalar `nue`, `anue`, and `nux` fields in that declaration order.
- `ghl_neutrino_opacities` holds two-element arrays `nue[2]`, `anue[2]`, and `nux[2]`.
- `ghl_neutrino_optical_depths` is a `typedef` alias of `ghl_neutrino_opacities`.

For each species, slot `[0]` holds the number opacity or optical depth and slot `[1]` the energy opacity or optical depth. The number slot enters `R_source` and equilibrium-degeneracy interpolation. The energy slot enters `Q_source` and luminosity suppression. The luminosity references serialize the depth and luminosity structs in field order. The constant-density sphere references store separate arrays in species-then-slot order.

Evidence (scientific/interface requirement): `ghl_radiation.h::ghl_neutrino_opacities`; corroboration: `ghl_radiation.h::ghl_neutrino_luminosities`.

### Public NRPyLeakage Entry Points And Portability Boundary

The historical leakage entry points are

- `NRPyLeakage_Fermi_Dirac_integrals` (returns `ghl_error_codes_t`)
- `NRPyLeakage_compute_neutrino_opacities` (returns `ghl_error_codes_t`)
- `NRPyLeakage_compute_neutrino_luminosities` (returns `ghl_error_codes_t`)
- `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms` (returns `ghl_error_codes_t`)
- `NRPyLeakage_optical_depths_PathOfLeastResistance` (returns `void`)

The material drivers use `ghl_eos_parameters`, the radiation containers, the unit conversions in `ghl_nrpyleakage.h` and `-lm`. Their material-preparation header includes `ghl_nrpyeos_tabulated.h`, which pulls in `hdf5.h` in HDF5 builds. The drivers obtain chemistry through the EOS callback.

Porting NRPyLeakage to another host requires: (1) supplying the six EOS outputs in the units specified in [EOS Inputs And Chemical Potentials](eos-inputs-and-chemical-potentials.md), (2) preserving or translating the three-species/two-slot arrays, (3) replacing GRHayL return codes and `NRPYLEAKAGE_FD_OR_RETURN` without altering early-exit writeback behavior, (4) keeping density, opacity, source, luminosity, and cgs suppression-ratio conversions mutually consistent, (5) carrying the private blocking and rate headers (or equivalent behavior), and (6) revalidating finite-value classification, metric conventions, and path lengths.

Evidence (descriptive behavior): `ghl_nrpyleakage.h::NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms`; corroboration: `ghl_nrpyleakage.h::NRPYLEAKAGE_FD_OR_RETURN`.

### Runtime selection and radiation-dependent pair sources

The `_with_config` opacity, combined-source, and luminosity routines
take both the runtime reaction selection and optional EOS medium inputs.
The `_with_medium` variants take the medium with the legacy reaction selection.
See [runtime switches](runtime-interactions.md) for defaults and the separate
medium and build-time gates.

`NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients`
returns the material coefficients from the same leakage evaluation as
`kappa`, `R_source` and `Q_source`. Supply all four outputs.
The routine publishes them together on success, including when using a
nondefault reaction selection. A failure, even during final sanitization,
preserves all four caller outputs.

Evidence (scientific/interface requirement): `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c::NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients`.

Pass comoving number densities (cm⁻³) and energy densities (MeV cm⁻³) in
`{nue, anue}` order to `NRPyLeakage_compute_pair_sources`. A host can also
supply peak occupations to bound forward neutrino blocking. The helper takes base opacities
that exclude inverse plasmon and bremsstrahlung extinction and adds these contributions to the electron energy slots `[1]`. Annihilation adds zero opacity. Both output structs are written only on success.
`NRPyLeakage_compute_energy_weighted_pair_sources` remains available as a
compatibility alias.
Forward emission is already included in leakage cooling. A host using the
net pair sources must replace the corresponding contribution when assembling
matter exchange to avoid counting forward emission twice.
[Pair rates and units](../../../docs/raw/NRPyLeakage_pair_rates.md)

Evidence (scientific/interface requirement): `ghl_nrpyleakage.h::ghl_nrpyleakage_pair_sources`; corroboration: `NRPyLeakage_compute_pair_sources.c::NRPyLeakage_compute_pair_sources`.

### Input Preconditions, Constants, And Floating-Point Discipline

Routines do not perform general null-pointer checks. Caller preconditions established by the declarations and formulas are:

- `rho` / `rho_b` is in GRHayL geometric density units and is converted internally via `NRPyLeakage_units_geom_to_cgs_D`.
- `Y_e` and positive nonzero `T` (in MeV) must lie within the initialized tabulated EOS domain; formulas divide directly by `T`.
- Opacity outputs are multiplied by `NRPyLeakage_units_geom_to_cgs_L` (inverse geometric length) to pair with geometric coordinate path lengths in dimensionless optical depths.
- `R_source` and `Q_source` are signed fluid-frame scalar rates per proper volume and proper time, already carrying the baryon mass factor in `R_source` and the factor of four for heavy leptons in `Q_source`; metric, lapse, Lorentz, and velocity projections remain caller responsibilities (see [Physics Model And Sources](physics-model-and-sources.md)).
- Luminosities carry `W * alpha^2 * sqrt(det(gamma_ij))` and require finite positive lapse, finite `W >= 1`, and a finite positive-definite spatial metric (a nonnegative determinant alone is insufficient). Each returned luminosity is a pointwise coordinate-volume integrand; total luminosity integrates over coordinate volume without a second `sqrt(gamma)`.
- `NRPyLeakage_optical_depths_PathOfLeastResistance` expects `dxx[3]` in `(x, y, z)` order, metric stencils ordered `[minus-one, center, plus-one]`, finite positive cell widths and face-averaged diagonal metrics, and finite nonnegative opacities and optical depths.

`GRHayL/include/ghl_nrpyleakage.h` defines all physical constants, switches, unit macros, `robust_isnan`, `robust_isfinite`, and `NRPYLEAKAGE_FD_OR_RETURN`. On IEEE binary64 systems, `robust_isnan` and `robust_isfinite` use alias-safe `memcpy` to `uint64_t` with exponent/fraction bit masks, falling back to C99 predicates on non-binary64 targets. Because unsafe floating-point flags can corrupt preceding arithmetic, `configure` rejects `-ffast-math`, `-Ofast`, `-ffinite-math-only`, `-funsafe-math-optimizations`, `-fassociative-math`, `-freciprocal-math`, `-fno-signed-zeros`, `-fno-trapping-math`, Intel `-ftz`, and Intel fast floating-point models, probes predefined fast/finite-only macros and gradual underflow, and appends `-fp-model=precise -no-ftz` for Intel LLVM (which direct builds and executable links must retain).

Evidence (normative rule): `configure::no-ftz`; corroboration: `ghl_nrpyleakage.h::robust_isfinite`.

### Error Behavior And Writeback Guarantees

- **Fermi-Dirac helper:** `NRPyLeakage_Fermi_Dirac_integrals` zeroes `*Fermi_Dirac_integral` before branch dispatch (`z > 1e-3` vs. `z <= 1e-3`), supports keys `0` through `5`, and returns `ghl_error_invalid_fermi_dirac_integral_key` for unsupported keys (leaving output zeroed). `Unit_Tests/unit_test_code_error.c` checks invalid keys on both branches.
- **HDF5 and EOS errors:** Under `GHL_DISABLE_HDF5`, EOS-dependent routines return `ghl_error_used_disabled_hdf5` before table access. With HDF5 enabled, they call `ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T` and propagate any EOS error unchanged before writing outputs.
- **Nucleon-blocking and shifted-moment errors:** Source-private `NRPyLeakage_nucleon_blocking.h` requires finite positive cgs density and temperature and finite `X_n`, `X_p` in `[0, 1]`, normalizing only endpoint excursions within the eight-corner interpolation forward-error bound. Both-zero composition succeeds neutrally; an exactly-one-zero state preserves occupied-species scattering and applies the analytic zero limit to charged-current products without forming divergent degeneracy differences. Larger excursions, nonfinite kinetic-degeneracy inversions or overlaps, or invalid/nonfinite shifted beta-moment inputs or results (including overflow from finite reaction shifts) return `ghl_error_nrpyleakage_blocking` before public output writeback.
- In the ordinary opacity, luminosity and combined-source calls, final sanitization replaces nonfinite opacities with the converted cgs inverse-length floor and nonfinite luminosities or signed sources with `0.0`. Any replacement returns `ghl_error_nrpyleakage_nonfinite_output` and preserves finite siblings. Intermediate `EnsureFinite` guards can substitute values without raising this error. The [pair-coefficient call](#runtime-selection-and-radiation-dependent-pair-sources) sanitizes temporary outputs before publication.
- **Optical-depth update:** Returns `void` with no validation or error channel.

No-HDF5 builds still compile all guarded NRPyLeakage implementation files so `ghl_error_used_disabled_hdf5` paths remain linkable; `configure` excludes only the table-backed NRPyLeakage tests while keeping `unit_test_nrpyleakage_physics.c` and `unit_test_nrpyleakage_classifier_fallback.c`. Test-only EOS setup calls (`ghl_initialize_tabulated_eos_functions_and_params`, `ghl_tabulated_compute_eps_from_T`, `ghl_tabulated_compute_T_from_eps`) live in `Unit_Tests/nrpyleakage_main.h` and `Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c`.

Evidence (descriptive behavior): `NRPyLeakage_Fermi_Dirac_integrals.c::NRPyLeakage_Fermi_Dirac_integrals`; corroboration: `ghl.h::ghl_error_nrpyleakage_blocking`.

## Sources

- [Combined material and coefficient evaluation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c) - staged publication of the coefficient packet and leakage outputs
- [Pair source evaluation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_pair_sources.c) - comoving moments, net sources and energy opacity
- [GRHayL/include/ghl_radiation.h](../../../GRHayL/include/ghl_radiation.h) - `ghl_neutrino_luminosities`, `ghl_neutrino_opacities`, `ghl_neutrino_optical_depths`
- [GRHayL/include/ghl_nrpyleakage.h](../../../GRHayL/include/ghl_nrpyleakage.h) - public declarations, unit/physical constants, `robust_isnan`, `robust_isfinite`, `NRPYLEAKAGE_FD_OR_RETURN`
- [GRHayL/include/ghl.h](../../../GRHayL/include/ghl.h) - `ghl_eos_parameters`, `ghl_error_codes_t`, `ghl_initialize_tabulated_eos_functions_and_params`
- [GRHayL/include/ghl_nrpyeos_tabulated.h](../../../GRHayL/include/ghl_nrpyeos_tabulated.h) - `hdf5.h` inclusion and tabulated EOS definitions
- [GRHayL/include/ghl_eos_functions.h](../../../GRHayL/include/ghl_eos_functions.h) - EOS function-pointer dispatch
- [GRHayL/include/ghl_eos_functions_declaration.h](../../../GRHayL/include/ghl_eos_functions_declaration.h) - `ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c) - Fermi-Dirac branch dispatch and invalid-key zeroing
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h) - private blocking validation and error checks
- [GRHayL/EOS/Tabulated/NRPyEOS_initialize_tabulated_functions.c](../../../GRHayL/EOS/Tabulated/NRPyEOS_initialize_tabulated_functions.c) - tabulated chemistry callback registration
- [configure](../../../configure) - floating-point flag rejection, gradual-underflow probe, `--disable-hdf5` filtering
- [Unit_Tests/nrpyleakage_main.h](../../../Unit_Tests/nrpyleakage_main.h) - test-only EOS table initialization
- [Unit_Tests/unit_test_code_error.c](../../../Unit_Tests/unit_test_code_error.c) - invalid Fermi-Dirac key checks

## See Also

- Depends on: [EOS Inputs And Chemical Potentials](eos-inputs-and-chemical-potentials.md)
- Depends on: [Physics Model And Sources](physics-model-and-sources.md)
- Implements: [Implementation Flow](implementation-flow.md)
- Validated by: [Neutrinos Tests And Reference Data](tests-and-reference-data.md)
- See also: [CompOSE EOS Leakage Callback](compose-eos-leakage-callback.md)
