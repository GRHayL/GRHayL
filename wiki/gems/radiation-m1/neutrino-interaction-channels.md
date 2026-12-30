# Neutrino interaction channels

> Select M1 reactions, material corrections and the matching source and transport calls. · Status: confirmed
> Up: [Radiation M1](../radiation-m1.md)

## Summary

Start with a table-backed provider initializer, select the reactions in
`channel_mask` and set the medium controls before computing rates. A cell's
rates describe the material. Radiation-dependent coefficients must be
evaluated with the current moments. Use the [provider guide](rate-provider-contract.md)
for EOS, caching, recovery and units.

## Detail

### Channel boundary

Both initializers enable charged current and elastic nucleon scattering.
Their remaining selections differ.

| Initializer | Pair annihilation, plasmon decay and bremsstrahlung | Inelastic scattering on electrons and positrons | Neutral-current recoil |
| --- | --- | --- | --- |
| `ghl_neutrino_rate_provider_initialize_default` | Heavy flavors only | Heavy flavors with domain-based omission | Vetoed by `medium.disable_nc_recoil` (Ev: `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_initialize_default`) |
| `ghl_neutrino_rate_provider_initialize_nrpyleakage` | Both electron flavors and the heavy group | Off, strict lookup if enabled | Follows build support (Ev: `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_initialize_nrpyleakage`) |

A family bit selects all its members. To select a subset, clear the family
bit and set the desired member bits. The table omits the common
`ghl_neutrino_rate_channel_` prefix. An empty mask keeps the equilibrium
moments and sets the interaction rates to zero.

Evidence (descriptive behavior): `ghl_neutrino_rate_provider_private.h::m1_material_channels`; corroboration: `ghl_neutrino_rate_provider.h::ghl_neutrino_rate_channel_t`.

| Family | Member bits | Physical effect |
| --- | --- | --- |
| `charged_current` | `beta_nue`, `beta_anue`, `nucleon_decay` | Electron-flavor number, energy and lepton exchange. Decay and inverse decay also need `medium.use_decay`. |
| `nucleon_scattering` | `scatter_neutrons`, `scatter_protons`, `coherent_targets` | Elastic transport opacity. Heavy nuclei and alpha particles require their own medium controls. |
| `pair` | `electron_pair`, `heavy_pair` | Electron–positron annihilation. The electron-flavor reaction emits pairs only. |
| `plasmon` | `electron_plasmon`, `heavy_plasmon` | Plasmon decay with optional reciprocal electron-flavor loss. |
| `bremsstrahlung` | `electron_bremsstrahlung`, `heavy_bremsstrahlung` | Nucleon bremsstrahlung with optional reciprocal electron-flavor loss. |
| `electron_inelastic_scattering` | `nue_inelastic_scattering`, `anue_inelastic_scattering` | Bitwise union of the electron-flavor selections. Each flavor has its own spectrum. |
| `inelastic_scattering` | Heavy group alone | Number-conserving energy exchange and flux damping for a common heavy spectrum. |

### Charged current

For electron flavors the physical provider stores capture in the scalar
absorption and emission fields. The number subset `eta_N_cc` and
`kappa_a_N_cc` determines [charged-current lepton exchange](neutrino-lepton-and-matter-exchange.md).
`medium.disable_nucleon_blocking` selects free target fractions.
`medium.disable_reaction_shift` removes the beta reaction shift.
`provider.disable_stimulated_absorption` requests the ordinary absorption
slope. The [charged-current closure](neutrino-interaction-closures.md#stimulated-charged-current-relaxation)
also checks whether the selected controls admit stimulated relaxation.

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::ghl_m1_neutrino_rate_backend_assemble_with_medium`.

### Nucleon scattering

The `coherent_targets` member gates both `medium.use_coherent_scattering`
(heavy nuclei) and `medium.use_alpha_scattering` (point alpha particles).
The provider needs `X_h` and, for a positive heavy fraction, `Abar` and
`Zbar`. Alpha scattering needs `X_a`. The neutral-current recoil correction
applies to free nucleons only when compiled in and allowed by the medium.
Elastic scattering damps the comoving flux without changing comoving
radiation number or energy. See [transported opacities](neutrino-interaction-closures.md#mean-energy-squared-transport-opacities)
for the split of `kappa_s` into fixed and energy-squared parts.

Evidence (descriptive behavior): `ghl_neutrino_rate_provider_private.h::m1_nuclei`; corroboration: `ghl_neutrino_rate_provider.c::use_alpha_scattering`.

### Recoil at large LTE degeneracy

M1 requests the shared material rates for the two electron flavors at
opposite degeneracies and the heavy group at zero. The corrected
free-nucleon opacity enters the fixed part of the scattering opacity.
Changing the transported mean energy leaves that term unchanged.

For a selected free target with positive scattering weight, the prepared
[material lookup](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c)
selects the grid using `T` and `eta = (mu_e - muhat) / T`. The common
range is `0.01 ≤ T ≤ 50` MeV and `abs(eta) ≤ 40`. Above that degeneracy
the upper limit depends on temperature. The prepared rate functions,
including the logarithmic LTE calculation, can use the extended grids.

At `T ≤ 0.1` MeV, beyond the cold grid in `eta`, the lookup uses
`T abs(eta)` for the degenerate species and the Maxwell–Boltzmann limit
for its partner. Warmer extensions interpolate in temperature and
degeneracy. The M1 backend maps an out-of-range recoil lookup to
`ghl_error_m1_microphysics_failure`.

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::ghl_m1_neutrino_rate_backend_assemble_with_medium`.

### Pair, plasmon, and bremsstrahlung emission

Both initializers set `medium.pair_inverse` to
`ghl_pair_inverse_disable_bremsstrahlung`. A zero-initialized medium instead
allows both reciprocal processes. Use `ghl_pair_inverse_disable_plasmon` to
veto the plasmon inverse, or `ghl_pair_inverse_off` to veto both.
Forward emission is selected independently. `disable_pair_vacancy` suppresses
the trial vacancy correction for annihilation and `disable_pair_energy_asymmetry`
suppresses its energy split. See the [pair equations](neutrino-pair-source-model.md)
for when the electron flavors must be advanced together.

Evidence (descriptive behavior): `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_initialize_nrpyleakage`.

The heavy group uses scalar thermal rates with zero pair arrays. Its
equilibrium moments and emissivities already include all four heavy species.
For electron flavors, use the [stage opacity calls](neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces)
to add partner extinction once. The same calls handle inelastic drag, including
the default heavy channel.

### Validation identities

`ghl_m1_validate_neutrino_rates` checks species and lepton weights, finite
nonnegative scalar rates and targets, positive mean energy and the
[one-body identities](neutrino-equilibrium-and-rate-semantics.md#separate-number-and-energy-data)
under round-to-nearest. It rejects heavy-flavor charged-current or pair
entries. Nonzero electron pair emissivities require positive LTE targets
except for the [dilute LTE representation](neutrino-equilibrium-and-rate-semantics.md#dilute-electron-flavors).

Evidence (descriptive behavior): `ghl_m1_neutrino_rates.c::ghl_m1_validate_neutrino_rates`.

The private single-species validator also rejects electron-flavor rates
with nonzero pair emissivities, explicit inverse coefficients, active
logarithmic annihilation or number rates exceeding their charged-current
subset. The paired solver and collision RHS check agreement across the
two bundles.

Evidence (descriptive behavior): `ghl_m1_neutrino_rates.c::ghl_m1_neutrino_validate_single_species_rates`; corroboration: `ghl_m1_neutrino_implicit.h::ghl_m1_pair_number_rates_agree`.

## Sources

- [Provider selections](../../../GRHayL/include/ghl_neutrino_rate_provider.h)
- [Medium controls](../../../GRHayL/include/ghl_nrpyleakage_medium.h)
- [Family and member masks](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider_private.h)
- [Provider defaults and EOS composition](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c)
- [Material rate assembly](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
- [Shared recoil lookup](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c)
- [Material-rate and recoil checks](../../../Unit_Tests/unit_test_m1_material_rates.c)
- [Rate validation](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rates.c)
- [Paired rate checks](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h)

## See Also

- Depends on: [Shared interaction physics](../../../wiki/gems/neutrinos/optional-interaction-physics.md)
- See also: [Rate provider](rate-provider-contract.md)
- Validated by: [M1 tests and fixtures](tests-and-fixtures.md)
