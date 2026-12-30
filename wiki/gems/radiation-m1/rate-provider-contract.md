# Radiation M1 rate provider

> Tabulated EOS inputs, material coefficients, cache reuse and failure recovery. · Status: confirmed
> Up: [Radiation M1](../radiation-m1.md)

## Summary

Use `ghl_neutrino_rate_provider_compute_cell` to obtain the material rates
in `{nue, anue, nux}` order. The provider evaluates the EOS and the selected
interactions at one cell. M1 then evaluates the [radiation-dependent terms](neutrino-interaction-closures.md)
using the current radiation moments. The provider never applies leakage
optical-depth suppression, luminosities or GRMHD sources.

## Detail

### Public provider surface

Initialize a caller-owned `ghl_neutrino_rate_provider_context` with
`ghl_neutrino_rate_provider_initialize_default` or
`ghl_neutrino_rate_provider_initialize_nrpyleakage`. Follow the
[initializer comparison and reaction masks](neutrino-interaction-channels.md#channel-boundary)
before changing `channel_mask`. Both require HDF5 support. For valid arguments
in a build without HDF5 they return `ghl_error_used_disabled_hdf5` and leave
the context unchanged. The cell call requires an initialized tabulated EOS.

Evidence (scientific/interface requirement): `ghl_neutrino_rate_provider.c::validate_provider_context`; corroboration: `ghl_neutrino_rate_provider.h::ghl_neutrino_rate_provider_context`.

### Table bounds

The inputs are `rho` in geometrized units, `Y_e` in [0,1] and `temperature`
in MeV. For nonpositive or nonfinite temperature, the provider recovers
temperature from finite `eps`, starting at the geometric mean of the table
limits. It checks the coordinates before inversion and again at the
recovered temperature. The default bounds policy rejects excursions.
`ghl_neutrino_rate_table_bounds_clamp` clamps coordinates to the table and
records the event. Nonpositive density and unphysical electron fraction
remain errors.

Evidence (descriptive behavior): `ghl_neutrino_rate_provider.c::compute_thermo`; corroboration: `ghl_neutrino_rate_provider.c::validate_inputs`.

### Optional coherent alpha composition

The same composition lookup supports alpha and heavy-nucleus scattering.
Without a `medium_eos_adapter` the provider obtains enabled nuclear
composition from the EOS. To supply composition, install a callback and mark
the supplied `X_a`, `X_h`, `Abar` and `Zbar` fields with their presence flags.
The callback receives a copy of `provider.medium` at the evaluated coordinates.
It must preserve all interaction switches. Missing required values are
interpolated at those coordinates. Direct material callers supply explicit
composition. See [alpha scattering](../../../docs/raw/Radiation_alpha_scattering.md).

Evidence (descriptive behavior): `ghl_neutrino_rate_provider.c::resolve_medium_packet`; corroboration: `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_compute_cell`.

### Channels

On a rate-cache miss the backend passes `muhat`, `mu_e`, `X_n` and `X_p`
to the [material API](api-build-boundary.md#material-api-prerequisite).
It chooses the first applicable path below.

| Condition | Prepared function | Data used by M1 |
| --- | --- | --- |
| [Dilute LTE](neutrino-equilibrium-and-rate-semantics.md#dilute-electron-flavors) | `NRPyLeakage_compute_prepared_material_rates_log_lte` | Log moments preserve the minority population and inverse rates near underflow. |
| Stimulated absorption requested, with no cache or diagnostics | `NRPyLeakage_compute_prepared_relaxation_rates_v1` | Eligible capture can omit the blocked emissivity and ordinary absorption. Decay and ineligible capture retain the full calculation. |
| Ordinary absorption, cache fill or diagnostics requested | `NRPyLeakage_compute_prepared_material_rates_v1` | Includes ordinary absorption and blocked emission for the mismatch diagnostic. |

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::ghl_m1_neutrino_rate_backend_assemble_with_medium`; corroboration: `ghl_neutrino_rate_provider.c::need_mismatch`.

When the material packet permits stimulated relaxation, the M1 backend
uses `kappa_relaxation` unless ordinary absorption was requested. A zero
in an omitted field does not indicate a missing reaction. Cache fills
preserve the mismatch even if the first call supplied no diagnostics.
The [pair operator](neutrino-pair-source-model.md) handles electron-flavor
pair processes separately. The heavy group includes selected thermal
processes in its scalar coefficients.

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::capture_relaxation_eligible`; corroboration: `ghl_neutrino_rate_provider.c::beta_kirchhoff_relative_mismatch`.

For each electron flavor, `beta_kirchhoff_mismatch_valid` follows the
material `capture_selected` flag. A valid diagnostic compares the blocked
capture number emissivity with ordinary absorption times `n_eq` in code
units. It includes decay when selected. The relative difference is
`abs(beta-kirchhoff)/max(abs(beta),abs(kirchhoff),DBL_MIN)`. It supplies
no additional source and does not measure the stimulated relaxation slope.
The heavy entry and the entries for an empty reaction mask are invalid.

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::beta_kirchhoff_mismatch_valid`; corroboration: `ghl_m1_neutrino_rate_backend.c::capture_selected`.

### Production units and equilibrium policy

Write `L0` and `t0` for the length and time units, `E0=M0 c²` and
`C_MeV` for erg per MeV. Multiply material number density by `L0³`,
energy density by `C_MeV L0³/E0`, mean energy by `C_MeV/E0` and opacity
by `L0`. Emissivity conversions include an additional factor of `t0`.
See [weak equilibrium and one-body identities](neutrino-equilibrium-and-rate-semantics.md)
for the target moments and their binary64 validation.

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::energy_emissivity_conversion`.

### `nu_x_multiplicity`

The required value is exactly four for the summed muon and tau neutrinos
and antineutrinos. Multiply extensive moments and emissions only once.
The provider already does this. Hosts use the returned heavy state and
exchange directly. Opacity and mean energy are intensive.

Evidence (scientific/interface requirement): `ghl_neutrino_rate_provider.h::ghl_neutrino_rate_provider_context.nu_x_multiplicity`.

### Cache and diagnostics

Initialize optional cache storage with `ghl_neutrino_rate_provider_cache_initialize`.
Use separate mutable caches and diagnostics for concurrent calls or synchronize
access. Thermodynamics and final rates have distinct validity flags and keys.
Both require exact evaluated `(rho,T,Ye)`, EOS pointer, `eos_generation`,
physics selections, provider policies and adapter identity. Increment
`eos_generation` after in-place changes to EOS tables or adapter data.

The adapter runs even on a possible rate hit. The rate key additionally
checks the returned medium selections, presence flags and present values.
A hit revalidates every species, including rounding-mode checks. A miss
updates the cache only after validation. Never store a trial opacity or
inelastic coefficient in place of a cached material rate.

Evidence (descriptive behavior): `ghl_neutrino_rate_provider.c::same_thermo_key`; corroboration: `ghl_neutrino_rate_provider.c::same_rates_key`.

### Failure and physical recovery

The default `ghl_neutrino_rate_failure_return_error` preserves the rates.
Invalid context, unavailable HDF5 and failed thermodynamic reconstruction
return before recovery. Following an adapter, assembly or validation failure,
the provider can attempt to recompute and validate the same cell with an
empty channel mask. A failed recovery leaves the caller's rates untouched.

- `ghl_neutrino_rate_failure_transparent` publishes the equilibrium targets
  with zero interaction coefficients.
- `ghl_neutrino_rate_failure_equilibrium` uses `equilibrium_recovery_rate`
  for each electron flavor with selected capture or enabled decay, and for
  the heavy group if a heavy thermal channel is selected. With no eligible
  species the recovery is transparent.

Even successful recovery returns the original error. Inspect `last_recovery`
before using the rates. The failed calculation leaves the cache unchanged.

Evidence (descriptive behavior): `ghl_neutrino_rate_provider.c::recover_failure`; corroboration: `ghl_neutrino_rate_provider.c::publish_recovered_rates`.

### Inelastic scattering on electrons and positrons

On a successful material call, `heavy_inelastic_omitted` and
`active_channel_mask` record any default omission due to `mu_e/T`.
The coefficient field `omitted_outside_radiation_domain` records omission
for an individual radiation trial. Clear
`omit_heavy_inelastic_outside_material_domain` for strict heavy lookup.
See the [inelastic scattering domain](neutrino-interaction-closures.md#inelastic-neutrinoelectron-and-positron-scattering).

`ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients`
evaluates scattering for the supplied `J` and `n_com` on each successful
material call, including cache hits. Disabled species receive zero
coefficients. Both output arrays publish together only on success. A
material recovery still returns an error, so the combined call publishes
neither array. The material call's cache and diagnostic effects remain.

Evidence (scientific/interface requirement): `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients`.

## Sources

- [Provider declarations](../../../GRHayL/include/ghl_neutrino_rate_provider.h)
- [Provider implementation](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c)
- [EOS and material backend](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
- [Material coefficients](../../../GRHayL/include/ghl_nrpyleakage_material.h)
- [Rate validation](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rates.c)

## See Also

- Depends on: [Channel selection](neutrino-interaction-channels.md)
- See also: [M1 interaction closures](neutrino-interaction-closures.md)
- Validated by: [M1 tests and fixtures](tests-and-fixtures.md)
