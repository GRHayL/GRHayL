# Neutrinos API And Data

> Public radiation containers, `NRPyLeakage_*` entry points, input/unit preconditions, error codes, and HDF5/EOS boundaries. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

The installed radiation headers expose the historical leakage calls, configurable variants, and local material and pair interfaces. EOS-dependent evaluation uses the six-output tabulated EOS chemistry callback in an HDF5-enabled build. The Fermi–Dirac helper, optical-depth stencil, and explicit pair-source evaluator operate without EOS access.

## Detail

### Radiation Data Containers

`GRHayL/include/ghl_radiation.h` includes `ghl.h`, declares the radiation containers, and then includes `ghl_nrpyleakage.h`:

- `ghl_neutrino_luminosities` holds scalar `nue`, `anue`, and `nux` fields in that declaration order.
- `ghl_neutrino_opacities` holds two-element arrays `nue[2]`, `anue[2]`, and `nux[2]`.
- `ghl_neutrino_optical_depths` is a `typedef` alias of `ghl_neutrino_opacities`.

Opacity and optical-depth slot `[0]` is number-weighted and slot `[1]` is energy-weighted. Luminosity replay records include raw structs, so field order also matters to those files. See [Tests And Reference Data](tests-and-reference-data.md) for the separate reference data file families.

Evidence (scientific/interface requirement): `ghl_radiation.h::ghl_neutrino_opacities`; corroboration: `ghl_radiation.h::ghl_neutrino_luminosities`.

### Public NRPyLeakage Entry Points And Portability Boundary

| Interface | Role |
| --- | --- |
| `ghl_radiation.h` and `ghl_nrpyleakage.h` | Historical opacity, luminosity, combined opacity and GRMHD source calls, Fermi–Dirac integrals, and the optical-depth stencil. The opacity, luminosity, and combined calls have `_with_config` variants. Pass a null configuration pointer to use the default interactions with a supplied medium. |
| `ghl_nrpyleakage_medium.h` | Composition flags, medium vetoes, pair inverse selection, and pair data used by the leakage API. |
| `ghl_nrpyleakage_material.h` | `NRPyLeakage_compute_material_rates_v1` and its local coefficient structures. |
| `ghl_nrpyleakage_nc_recoil.h` | `NRPyLeakage_compute_nc_recoil_factors` for material-spectrum factors ordered by species, number/energy, then proton/neutron. |
| `ghl_nrpyleakage_legacy_rates.h` | Channel-resolved raw rates from supplied thermochemistry and degeneracies for transport callers that need the legacy grey prescription. |

`NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients` extracts an optical-depth-dependent packet alongside leakage outputs. The explicit evaluator `NRPyLeakage_compute_pair_sources` consumes a packet, supplied radiation moments, and base opacities that exclude the additional inverse-pair extinction. `NRPyLeakage_compute_pair_sources_with_number_scale` also accepts a positive number-source unit conversion factor. See the [public declarations](../../../GRHayL/include/ghl_nrpyleakage.h) and [pair conventions](optional-interaction-physics.md#grey-electron-flavor-pair-sources).

A transport rate backend can reuse the legacy grey kernel with caller-supplied thermochemistry, spectral degeneracies, and a channel mask. This preserves the historical rate convention when selecting components for transport. The material-rate v1 interface evaluates the EOS state with its own LTE spectral anchor. [Legacy raw-rate inputs and outputs](../../../GRHayL/include/ghl_nrpyleakage_legacy_rates.h)

A port needs the EOS callback and the species, units, metric, finite-value, and writeback conventions documented here. The application handles mesh traversal, global optical-depth iteration, spatial transport, metric projections where needed, and time integration.

Evidence (descriptive behavior): `ghl_nrpyleakage.h::NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms`; corroboration: `ghl_nrpyleakage.h::NRPYLEAKAGE_FD_OR_RETURN`.

### Interaction Selection

Start with `NRPyLeakage_default_config()` and a zero-initialized medium. Use compatible selections when computing optical depths and leakage rates.

Evidence (descriptive behavior): `ghl_nrpyleakage.h::NRPyLeakage_default_config`.

| Interaction | Selection and default |
| --- | --- |
| Heavy-nucleus scattering | The default config permits `config.coherent_scattering`. Activate it with `medium.use_coherent_scattering` and provide `has_X_h` and `X_h`. When `X_h > 0`, also supply `has_Abar`, `has_Zbar`, `Abar`, and `Zbar`. (Ev: `NRPyLeakage_coherent_scattering.h::nrpyl_coherent_scattering_coefficients`) |
| Alpha scattering | Opt in with both `config.alpha_scattering` and `medium.use_alpha_scattering`. Supply `has_X_a` and the EOS alpha mass fraction `X_a`. A generic light-cluster fraction cannot provide the alpha abundance. (Ev: `NRPyLeakage_coherent_scattering.h::nrpyl_coherent_scattering_coefficients`) |
| Neutral-current recoil | Opt in with `config.nc_recoil` in a recoil-enabled build. The neutron and proton switches select the free targets. Set `medium.disable_nc_recoil` to veto the correction for a state. (Ev: `NRPyLeakage_interactions.h::nrpyl_select_nc_recoil`) |
| Static nucleon blocking | Enabled by default. Set `medium.disable_nucleon_blocking` to use EOS free fractions as the target populations. (Ev: `NRPyLeakage_nucleon_blocking.h::nrpyl_prepare_nucleon_targets`) |
| Shifted capture and inverse absorption | `config.beta_nue` and `config.beta_anue` are enabled by default. `medium.disable_reaction_shift` sets the capture shift to zero. (Ev: `ghl_nrpyleakage.h::NRPyLeakage_default_config`, `ghl_nrpyleakage_medium.h::ghl_nrpyleakage_medium.disable_reaction_shift`) |
| Grey pair sources | Request the coefficient packet explicitly. The forward selections are `pair_nue_anue`, `plasmon_nue_anue`, `brems_nui_anui`, and `brems_nue_anue`. A zero `medium.pair_inverse` mask selects reciprocal plasmon and bremsstrahlung losses by default. Electron–positron annihilation is forward only. (Ev: `ghl_nrpyleakage.h::ghl_nrpyleakage_config`, `ghl_nrpyleakage_medium.h::ghl_pair_inverse_option_t`) |
| Nucleon decay and inverse decay | Disabled in the default medium. Set `medium.use_decay`. The default config permits the medium opt-in. A zero-initialized config also needs `config.nucleon_decay`. The EOS gap sets the decay window independently of the capture switches and `medium.disable_reaction_shift`. [Decay and quadrature](optional-interaction-physics.md#nucleon-decay-and-inverse-decay) |

Recoil tables are compiled in by default. Omit them with `--disable-nc-grey-recoil-form-factors`.
Configured applications obtain the setting from `ghl_build_config.h`.
For a direct build without recoil tables, set `NRPyLeakage_enable_nc_recoil_form_factors=0` consistently across library and caller translation units.

Evidence (scientific/interface requirement): `configure::disable-nc-grey-recoil-form-factors`; corroboration: `ghl_build_config.h::NRPyLeakage_enable_nc_recoil_form_factors`.

With `ghl_radiation.h` included, the following example selects both coherent targets.
It uses composition from the same EOS state as `rho`, `Ye`, and `T`. [EOS composition inputs](eos-inputs-and-chemical-potentials.md)

```c
ghl_nrpyleakage_config config = NRPyLeakage_default_config();
config.alpha_scattering = true;

const ghl_nrpyleakage_medium medium = {
  .use_coherent_scattering = true,
  .has_X_h = true, .X_h = X_h,
  .has_Abar = true, .Abar = Abar,
  .has_Zbar = true, .Zbar = Zbar,
  .use_alpha_scattering = true,
  .has_X_a = true, .X_a = X_alpha,
};

ghl_neutrino_opacities opacity;
const ghl_error_codes_t status = NRPyLeakage_compute_neutrino_opacities_with_config(
      &config, &medium, eos, rho, Ye, T, tau, &opacity);
if(status != ghl_success) {
  return status;
}
```

### Local Material Rates

Call `NRPyLeakage_compute_material_rates_v1` with optional configuration and medium pointers, an initialized tabulated EOS, geometrized rest-mass density, dimensionless electron fraction, and temperature in MeV. Supply a rates output and optionally a pair packet output. Both use the same comoving LTE anchor. Electron-flavor degeneracies are $\pm(\mu_e-\widehat\mu)/T$ and the representative heavy flavor has zero degeneracy. The material calculation uses no optical depth. Include the installed material header. [Material-rate declarations](../../../GRHayL/include/ghl_nrpyleakage_material.h)

Evidence (descriptive behavior): `ghl_nrpyleakage_material.h::NRPyLeakage_compute_material_rates_v1`.

| Output | Number units | Energy units |
| --- | --- | --- |
| Equilibrium moments | cm⁻³ | MeV cm⁻³ |
| Blocked and unblocked charged-current emissivities and heavy thermal emission | cm⁻³ s⁻¹ | MeV cm⁻³ s⁻¹ |
| Ordinary absorption, stimulated relaxation, and transport scattering | cm⁻¹ | cm⁻¹ |

The species order is `nue`, `anue`, `nux`. Charged-current rates have only the two electron flavors. The `capture` output includes decay and inverse decay when selected. Heavy moments and thermal emissivities are per physical species. Multiply extensive quantities by four for a four-species group and keep its opacity per species. `scatter_e2` and `scatter_fixed` are the transport sums. Individual terms are already included in those sums. Separate subnormal rounding can make their sum differ from the published aggregate.
The entire recoil-corrected free-nucleon contribution goes in `scatter_fixed`. Uncorrected free-nucleon scattering and both coherent terms go in `scatter_e2`.

With the same configuration, medium, and EOS inputs as above, request the local rates and an LTE-anchored pair packet. Pass a null final argument to skip the packet.

```c
ghl_nrpyleakage_material_rates_v1 material;
ghl_nrpyleakage_pair_coefficients pair;
const ghl_error_codes_t material_status = NRPyLeakage_compute_material_rates_v1(
      &config, &medium, eos, rho, Ye, T, &material, &pair);
if(material_status != ghl_success) {
  return material_status;
}
```

If the EOS has already supplied `muhat`, `mu_e`, `X_n` and `X_p` at these coordinates, pass them as `ghl_nrpyleakage_composition` to `NRPyLeakage_compute_prepared_material_rates_v1`. `NRPyLeakage_compute_prepared_material_rates_log_lte` also returns natural logarithms of the electron-flavor LTE moments and plasmon emissivities in material units. Disabled plasmon emissivities have logarithm minus infinity. All prepared calls require an HDF5-enabled build, even when the composition is supplied.

If an equilibrium density rounds to zero, use the logarithms for detailed balance. A successful log-LTE call can return pair coefficients that the ordinary pair-source routines reject, even in vacuum. Number emission requires positive equilibrium number densities for both species. Energy emission requires positive equilibrium energy density for the emitting species and positive equilibrium number density for its partner. Active annihilation requires both equilibrium moments for both species.

Call `NRPyLeakage_compute_prepared_relaxation_rates_v1` when only stimulated capture is needed. If `capture_relaxation_eligible` is true, read `eta_unblocked` and `kappa_relaxation` for capture. The blocked emissivity and ordinary opacity may be omitted and set to zero. Ineligible capture retains the full ordinary rates. Decay and range-sensitive states use the full calculation. Pair, thermal and scattering outputs are unchanged.

Evidence (scientific/interface requirement): `ghl_nrpyleakage_material.h::NRPyLeakage_compute_prepared_material_rates_v1`; corroboration: `ghl_nrpyleakage_material.h::NRPyLeakage_compute_prepared_material_rates_log_lte`.

Null configuration and medium pointers select leakage defaults. Configure individual channels with the public flags and masks, including the free-target and inverse-pair selections. Disabled terms are zero, and sufficiently small positive rates can round to zero. Ordinary absorption and stimulated relaxation have separate outputs. Use the latter only when `capture_relaxation_eligible` is true. Its slope is the unblocked emissivity divided by the LTE moment and the speed of light. Disabling blocking clears eligibility and both slopes. Disabling the capture shift also clears them for configured capture. A decay-only configuration retains eligibility with the shift switch set because decay uses the EOS gap. The `capture_selected` flags record the requested electron-flavor channels even at zero target abundance. The material coefficients are available to radiation calling codes for their own closure and evolution.

Evidence (scientific/interface requirement): `ghl_nrpyleakage_material.h::ghl_nrpyleakage_cc_rates_v1`; corroboration: `NRPyLeakage_material_rates_private.h::nrpyl_material_cc_moment`.

### Input Preconditions, Constants, And Floating-Point Discipline

Follow the pointer and domain requirements in each declaration. The leakage calls use these conventions.

- `rho` / `rho_b` is in GRHayL geometric density units and is converted internally via `NRPyLeakage_units_geom_to_cgs_D`.
- `Y_e` and positive nonzero `T` (in MeV) must lie within the initialized tabulated EOS domain; formulas divide directly by `T`.
- Opacity outputs are multiplied by `NRPyLeakage_units_geom_to_cgs_L` (inverse geometric length) to pair with geometric coordinate path lengths in dimensionless optical depths.
- `R_source` and `Q_source` are signed fluid-frame scalar rates per proper volume and proper time, already carrying the baryon mass factor in `R_source` and the factor of four for heavy leptons in `Q_source`; metric, lapse, Lorentz, and velocity projections remain caller responsibilities (see [Physics Model And Sources](physics-model-and-sources.md)).
- Luminosities carry `W * alpha^2 * sqrt(det(gamma_ij))` and require finite positive lapse, finite `W >= 1`, and a finite positive-definite spatial metric (a nonnegative determinant alone is insufficient). Each returned luminosity is a pointwise coordinate-volume integrand; total luminosity integrates over coordinate volume without a second `sqrt(gamma)`.
- `NRPyLeakage_optical_depths_PathOfLeastResistance` expects `dxx[3]` in `(x, y, z)` order, metric stencils ordered `[minus-one, center, plus-one]`, finite positive cell widths and face-averaged diagonal metrics, and finite nonnegative opacities and optical depths.

`GRHayL/include/ghl_nrpyleakage.h` defines all physical constants, switches, unit macros, `robust_isnan`, `robust_isfinite`, and `NRPYLEAKAGE_FD_OR_RETURN`. On IEEE binary64 systems, `robust_isnan` and `robust_isfinite` use alias-safe `memcpy` to `uint64_t` with exponent/fraction bit masks, falling back to C99 predicates on non-binary64 targets. Because unsafe floating-point flags can corrupt preceding arithmetic, `configure` rejects `-ffast-math`, `-Ofast`, `-ffinite-math-only`, `-funsafe-math-optimizations`, `-fassociative-math`, `-freciprocal-math`, `-fno-signed-zeros`, `-fno-trapping-math`, Intel `-ftz`, and Intel fast floating-point models, probes predefined fast/finite-only macros and gradual underflow, and appends `-fp-model=precise -no-ftz` for Intel LLVM (which direct builds and executable links must retain).

Evidence (normative rule): `configure::no-ftz`; corroboration: `ghl_nrpyleakage.h::robust_isfinite`.

### Error Behavior And Writeback Guarantees

- **Fermi–Dirac helper.** Supports keys 0 through 5. An unsupported key sets the result to zero and returns `ghl_error_invalid_fermi_dirac_integral_key`.
- **EOS-dependent leakage.** No-HDF5 builds return `ghl_error_used_disabled_hdf5` before table access. EOS callback errors are propagated. The opacity, combined-source, and luminosity calls retain final sanitizers that replace nonfinite outputs with numerical fallback values and return `ghl_error_nrpyleakage_nonfinite_output`. A successful result can also include intermediate `EnsureFinite` fallbacks.
- **Material rates.** A missing EOS (or composition for prepared rates), a null rates pointer and invalid basic thermodynamic inputs return `ghl_error_nrpyleakage_medium_invalid`. With HDF5 enabled, a wrong EOS type or missing chemistry callback returns `ghl_error_invalid_eos_type`. Valid calls in a no-HDF5 build return `ghl_error_used_disabled_hdf5`. The routine propagates EOS errors and reports missing or invalid composition with `ghl_error_nrpyleakage_medium_unavailable` or `ghl_error_nrpyleakage_medium_invalid` where applicable. A blocking or recoil domain failure can return `ghl_error_nrpyleakage_blocking` and an unrepresentable material coefficient can return `ghl_error_nrpyleakage_nonfinite_output`. Requested outputs are unchanged on any error. Keep inputs and outputs disjoint.
- **Recoil query.** An unsupported build, incompatible weak constants, or an invalid or out-of-domain state returns `ghl_error_nrpyleakage_blocking` and preserves the factor array. A configured leakage request with active recoil targets can also return this error. The caller controls logging for recoil errors.
- **Pair interfaces.** The combined leakage/packet extractor and explicit evaluator publish outputs only on success. Invalid pair data or masks can return `ghl_error_nrpyleakage_pair_invalid`. Keep inputs and outputs disjoint and check the status before consuming either output.
- **Optical-depth stencil.** The routine returns `void` and relies on the caller to supply valid stencil data.

Evidence (descriptive behavior): `NRPyLeakage_Fermi_Dirac_integrals.c::NRPyLeakage_Fermi_Dirac_integrals`; corroboration: `ghl.h::ghl_error_nrpyleakage_blocking`.

## Sources

- [Material-rate declarations](../../../GRHayL/include/ghl_nrpyleakage_material.h) - units, LTE anchor, and writeback guarantees
- [Medium and pair declarations](../../../GRHayL/include/ghl_nrpyleakage_medium.h) - composition and inverse-process masks
- [Recoil declaration](../../../GRHayL/include/ghl_nrpyleakage_nc_recoil.h) - public query and supported domain
- [Legacy rate declaration](../../../GRHayL/include/ghl_nrpyleakage_legacy_rates.h) - compatibility evaluator

- [GRHayL/include/ghl_radiation.h](../../../GRHayL/include/ghl_radiation.h) - `ghl_neutrino_luminosities`, `ghl_neutrino_opacities`, `ghl_neutrino_optical_depths`
- [GRHayL/include/ghl_nrpyleakage.h](../../../GRHayL/include/ghl_nrpyleakage.h) - public declarations, unit/physical constants, `robust_isnan`, `robust_isfinite`, `NRPYLEAKAGE_FD_OR_RETURN`
- [GRHayL/include/ghl.h](../../../GRHayL/include/ghl.h) - `ghl_eos_parameters`, `ghl_error_codes_t`, `ghl_initialize_tabulated_eos_functions_and_params`
- [GRHayL/include/ghl_nrpyeos_tabulated.h](../../../GRHayL/include/ghl_nrpyeos_tabulated.h) - `hdf5.h` inclusion and tabulated EOS definitions
- [GRHayL/include/ghl_eos_functions.h](../../../GRHayL/include/ghl_eos_functions.h) - EOS function-pointer dispatch
- [GRHayL/include/ghl_eos_functions_declaration.h](../../../GRHayL/include/ghl_eos_functions_declaration.h) - `ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c) - Fermi-Dirac branch dispatch and invalid-key zeroing
- [Coherent scattering implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h) - target selection and composition checks
- [Leakage interaction selection](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_interactions.h) - recoil selection and veto
- [Charged-current material calculations](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_material_rates_private.h) - separate absorption and relaxation
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h) - private blocking validation and error checks
- [GRHayL/EOS/Tabulated/NRPyEOS_initialize_tabulated_functions.c](../../../GRHayL/EOS/Tabulated/NRPyEOS_initialize_tabulated_functions.c) - tabulated chemistry callback registration
- [Build configuration defaults](../../../GRHayL/include/ghl_build_config.h) - compile-time feature defaults for direct builds
- [configure](../../../configure) - recoil selection, floating-point flag rejection, gradual-underflow probe, and `--disable-hdf5` filtering
- [Unit_Tests/nrpyleakage_main.h](../../../Unit_Tests/nrpyleakage_main.h) - test-only EOS table initialization
- [Unit_Tests/unit_test_code_error.c](../../../Unit_Tests/unit_test_code_error.c) - invalid Fermi-Dirac key checks

## See Also

- Depends on: [EOS Inputs And Chemical Potentials](eos-inputs-and-chemical-potentials.md)
- Depends on: [Physics Model And Sources](physics-model-and-sources.md)
- Implements: [Implementation Flow](implementation-flow.md)
- Validated by: [Neutrinos Tests And Reference Data](tests-and-reference-data.md)
- See also: [CompOSE EOS Leakage Callback](compose-eos-leakage-callback.md)
