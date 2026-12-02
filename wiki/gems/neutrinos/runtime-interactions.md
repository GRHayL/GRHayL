# Runtime Interaction Selection

> Effective defaults and runtime controls for leakage and the physical M1 provider. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

Leakage selects reactions per call through `ghl_nrpyleakage_config` and the
optional medium. M1 uses its provider's `channel_mask`, medium flags, and
per-species radiation parameters. Leakage and the default M1 provider both select
capture and free-nucleon scattering. Leakage enables forward pair emission,
plasmon decay and bremsstrahlung for all flavors. The default M1 provider
selects these three processes for the heavy group. Each electron-flavor pair
process requires an opt-in with that initializer.
[Shared interaction microphysics](interaction-microphysics.md)

## Detail

### Defaults for leakage and M1

The leakage column assumes `NRPyLeakage_default_config()` with no supplied medium.
The M1 column assumes `ghl_neutrino_rate_provider_initialize_default` in a
standard HDF5-backed build. Set or clear M1 channel bits in `provider.channel_mask`.
The bit names below omit the common `ghl_neutrino_rate_channel_` prefix.

Evidence (descriptive behavior): `ghl_nrpyleakage.h::NRPyLeakage_default_config`; corroboration: `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_initialize_default`.

| Capability | Leakage default and control | M1 default and control |
| --- | --- | --- |
| Coherent heavy-nucleus scattering | **Off.** Requires both `config.coherent_scattering` (defaults true) and `medium.use_coherent_scattering`, plus the heavy-target composition. | **Off.** Set `provider.medium.use_coherent_scattering` with `nucleon_scattering` or `coherent_targets` selected. Composition comes from the EOS or the medium adapter. |
| Coherent alpha scattering | **Off.** Set both `config.alpha_scattering` and `medium.use_alpha_scattering` and supply the alpha fraction. | **Off.** Set `provider.medium.use_alpha_scattering` with `nucleon_scattering` or `coherent_targets` selected. The alpha fraction comes from the EOS or the medium adapter. |
| Scalar nucleon decay and inverse decay | **Off.** Requires both `config.nucleon_decay` (defaults true) and `medium.use_decay`. The beta-capture switches are independent of decay. | **Off.** Set `provider.medium.use_decay` with `charged_current` or `nucleon_decay` selected. The individual bit allows decay with capture off. (Ev: `ghl_m1_nrpyleakage_kernel.c::compute_kernel`) |
| Neutral-current recoil and weak magnetism on free nucleons | **Off.** Set `config.nc_recoil` for selected free targets. | **Off** with the default initializer. Clear `provider.medium.disable_nc_recoil` to opt in. The explicit NRPyLeakage M1 initializer selects recoil in recoil-enabled builds. Both interfaces require build support and an in-domain state when recoil is active. (Ev: `NRPyLeakage_interactions.h::nrpyl_select_nc_recoil`) |
| Inelastic scattering on electrons and positrons | M1 only. | **On** for the heavy group with the default initializer, which omits it outside the supported material or radiation domain. The explicit M1 initializer `ghl_neutrino_rate_provider_initialize_nrpyleakage` starts with it **off**. Set or clear `inelastic_scattering` for the heavy group. Both electron flavors default **off**, with independent `nue_inelastic_scattering` and `anue_inelastic_scattering` bits. (Ev: `ghl_neutrino_rate_provider.h::ghl_neutrino_rate_channel_nue_inelastic_scattering`) |
| Static nucleon blocking | **On.** Set `medium.disable_nucleon_blocking` to use the free neutron and proton fractions for scattering and beta transitions. | **On.** Same switch in `provider.medium`. |
| Shifted capture and absorption moments | **On.** Set `medium.disable_reaction_shift` for unshifted capture (`q=0`). | **On.** Same switch in `provider.medium`. Scalar decay still uses the EOS gap. |
| Stimulated charged-current absorption | Leakage uses ordinary absorption. | **On.** Set `provider.medium.disable_stimulated_absorption` for ordinary number and energy absorption. M1 constructs the corresponding emissivities as `κ_N n_eq` and `κ_E J_eq`. |
| Electron-flavor grey pairs | **Explicit helper only** for inverse reactions. Ordinary leakage emits forward pairs. The pair helper includes reciprocal plasmon and bremsstrahlung terms for number and energy. | Electron–positron emission, plasmon decay and bremsstrahlung are **off** in the default M1 provider. Set `electron_pair`, `electron_plasmon` or `electron_bremsstrahlung` to opt in. The explicit NRPyLeakage provider selects the full leakage channel set. |
| Transported mean-energy-squared opacity | M1 only. | **Off.** Set or clear each species' `transported_spectrum` boolean. The provider scales point nuclei, alphas and recoil-free elastic nucleons. (Ev: `ghl_m1.h::ghl_m1_neutrino_parameters.transported_spectrum`) |

For measured costs, baselines and unmeasured refinements, see the [BNS interaction inventory](bns-interaction-selection.md) and [timing comparisons](interaction-development-decisions.md). The quoted timings apply to the configurations and workloads described there.

### Selecting individual M1 reactions

After initializing the provider, `provider.channel_mask = 0` disables all collision channels. The provider still computes the equilibrium moments. A family bit enables its members. To isolate one member, start from zero or clear the family bit before setting the individual bit. The bit names below omit `ghl_neutrino_rate_channel_`.

| Family | Individual bits |
| --- | --- |
| `charged_current` | `beta_nue`, `beta_anue`, `nucleon_decay`. Each capture includes its reciprocal absorption. Decay also requires `medium.use_decay`. |
| `nucleon_scattering` | `scatter_neutrons`, `scatter_protons`, `coherent_targets`. The heavy and alpha medium opt-ins select the coherent populations independently. |
| `pair` | `electron_pair`, `heavy_pair` |
| `plasmon` | `electron_plasmon`, `heavy_plasmon` |
| `bremsstrahlung` | `electron_bremsstrahlung`, `heavy_bremsstrahlung` |

For example, this provider selection computes scalar decay and its inverse wherever the EOS gap opens the channel.

```c
provider.channel_mask = ghl_neutrino_rate_channel_nucleon_decay;
provider.medium.use_decay = true;
```

Changes to these material selections invalidate cached rates on the next provider call. An EOS adapter supplies material values and must preserve the caller's physics switches. [M1 provider and cache](../radiation-m1/rate-provider-contract.md)

### Selecting electron-flavor pair losses and corrections

Set `medium.pair_inverse` when extracting leakage coefficients or `provider.medium.pair_inverse` before obtaining M1 rates. Zero enables inverse plasmon decay and inverse bremsstrahlung. Both electron-flavor packets must agree on those selections. Electron–positron annihilation emits pairs in every configuration that selects the forward channel.

| Selection | Effect |
| --- | --- |
| `ghl_pair_inverse_disable_plasmon`, `ghl_pair_inverse_disable_bremsstrahlung` | Each flag disables the corresponding inverse number and energy loss. Combine flags with bitwise OR. |
| `ghl_pair_inverse_off` | Disables both losses. Each selected process supplies equal forward number gains to νₑ and ν̄ₑ. Pair extinction is zero. |
| `disable_pair_vacancy`, `disable_pair_energy_asymmetry` | Disable the radiation-dependent forward vacancy or the opposite energy shifts of the emitted species, respectively. |
| `ghl_pair_inverse_disable_annihilation`, `disable_pair_inverse_blocking` | Accepted for compatibility. Neither setting activates an inverse annihilation source. |

For example, `provider.medium.pair_inverse |= ghl_pair_inverse_disable_bremsstrahlung` switches off inverse bremsstrahlung. Clear that bit to restore it. An upper bound on a species' peak occupation can constrain its forward neutrino vacancy. Zero selects the density-based estimate. The former inverse material coefficients and incident spectral widths are reserved and ignored. The grouped heavy flavors use scalar LTE relaxation for the selected channels. [Pair equations](../radiation-m1/neutrino-pair-source-model.md) · [M1 fields](../../../GRHayL/include/ghl_m1.h) · [Leakage fields](../../../GRHayL/include/ghl_nrpyleakage.h)

### Configuration And Compatibility

```c
ghl_nrpyleakage_config config = NRPyLeakage_default_config();
config.beta_nue = false; /* capture AND its inverse absorption */
config.scatter_neutrons = false;

ghl_error_codes_t error = NRPyLeakage_compute_neutrino_opacities_with_config(
      &config, NULL, &eos, rho, Y_e, T, &tau, &kappa);
```

The arguments before the historical parameters are `config`, then `medium`.
`NULL` selects `NRPyLeakage_default_config()`, which leaves alpha scattering
and neutral-current recoil off. A zero-initialized config switches every
interaction off. Pass the same selection and medium to
`NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config`
and `NRPyLeakage_compute_neutrino_luminosities_with_config`.

The historical routines and their `_with_medium` variants preserve their
signatures and select the legacy interactions; alpha scattering remains disabled. Existing callers need no changes to
retain existing behavior. Callers wanting runtime selection must use the
configurable variants; editing the historical emission-only `NRPyLeakage_enable_*`
constants is not the runtime interface. The selection is caller-owned and
has no global state. Configure M1 through its separate
[provider and radiation closure controls](../radiation-m1/neutrino-interaction-closures.md).

### Interaction Contributions

The table describes the legacy leakage drivers. Its reaction switches are independent. Emission includes the applicable number
and energy free rates, effective leakage source terms, and luminosity integrands.
Opacity includes both number and energy moments, in the standalone opacity
routine, combined source routine, and the energy opacity used by luminosities.

| Configuration member | Emission | Absorption or scattering opacity |
| --- | --- | --- |
| `beta_nue` | Electron capture on protons emits `nue` | Inverse absorption of `nue` on neutrons |
| `beta_anue` | Positron capture on neutrons emits `anue` | Inverse absorption of `anue` on protons |
| `pair_nue_anue` | Electron-positron annihilation emits the electron pair | No pair absorption opacity is implemented in legacy leakage |
| `pair_nux_anux` | Electron-positron annihilation emits heavy-lepton pairs | No pair absorption opacity is implemented in legacy leakage |
| `plasmon_nue_anue` | Transverse plasmon decay emits the electron pair | No inverse plasmon opacity is implemented |
| `plasmon_nux_anux` | Transverse plasmon decay emits heavy-lepton pairs | No inverse plasmon opacity is implemented |
| `brems_nui_anui` | Nucleon–nucleon bremsstrahlung emits all flavors. Clear this switch to select `brems_nue_anue` and `brems_nux_anux` separately. | The explicit pair helper can add electron-flavor inverse bremsstrahlung. |
| `scatter_neutrons` | No direct emission | Elastic neutron scattering for every species |
| `scatter_protons` | No direct emission | Elastic proton scattering for every species |
| `nc_recoil` | No direct emission | Applies the neutral-current recoil and weak-magnetism factors to selected, populated free-nucleon scattering targets. (Ev: `NRPyLeakage_interactions.h::nrpyl_select_nc_recoil`) |
| `coherent_scattering` | No direct emission | Existing optional coherent heavy-nucleus scattering for every species |
| `alpha_scattering` | No direct emission | Optional coherent alpha scattering; requires the medium opt-in and explicit `X_a` |
| `nucleon_decay` | Existing optional nucleon decay emits electron-flavor neutrinos | Its inverse charged-current absorption |

Decay and coherent scattering additionally require `medium.use_decay` and
`medium.use_coherent_scattering`, respectively, with their existing state
requirements. Setting a config member to true does not opt into either model.
Decay can remain active with capture disabled, and capture can remain active
with decay disabled. Capture uses the selected shift and target weights. Decay requires an open EOS gap even with unshifted capture. With a populated free target, a recoil
request outside the table domain or in a build without the table returns
`ghl_error_nrpyleakage_blocking`. The medium flag `disable_nc_recoil`
vetoes the correction. Heavy nuclei and alpha particles retain their own
coherent opacities. See the [material and public-query temperature ranges](interaction-microphysics.md#weak-magnetism-and-recoil)
and [build flags](../../architecture/build-and-configure.md).

Evidence (descriptive behavior): `NRPyLeakage_interactions.h::nrpyl_select_nc_recoil`; corroboration: `ghl_nrpyleakage.h::NRPyLeakage_default_config`.

### Diffusion And Disabled Contributions

A disabled interaction contributes exactly zero before rates and opacities
are combined. Its moment evaluation or final term evaluation is skipped.
Shared EOS, blocking, Fermi integrals and generated common expressions may
still be evaluated. Existing HDF5, EOS, and medium validation and output-on-error
contracts remain in effect, even for an all-disabled selection. With valid
inputs that selection returns zero opacities, luminosities, and matter sources.

Scattering changes effective emission indirectly through diffusion suppression;
turning it off need not leave cooling unchanged at finite optical depth.
Changing absorption changes both the transport opacity and its paired capture
emission. Free rates and opacity contributions are additive; diffusion-suppressed
rates generally are not. The legacy routines add no absorption heating or momentum deposition. The
explicit [instantaneous pair helper](../../../docs/raw/NRPyLeakage_pair_rates.md)
can reuse the selected electron pair/plasmon/bremsstrahlung coefficients and
add partner-dependent energy opacity; the host still owns source replacement
and advancement.
`nux` remains a single representative species, with the existing heavy-species
factor in the matter energy source.

The optical-depth stencil accepts opacity data rather than a config. Recompute
opacity and optical depths consistently after changing the selected interactions;
a previously computed optical depth still contains the previous selection's
transport effects. Do not apply differing selections to standalone opacity,
combined sources, and luminosity calls for the same physical state.

### Verification Route

[unit_test_nrpyleakage_interactions.c](../../../Unit_Tests/unit_test_nrpyleakage_interactions.c)
uses a synthetic EOS callback to exercise the public routines without an
external EOS table. Existing kernel identities, endpoint behavior, and error
contracts route through [tests and fixtures](tests-and-reference-data.md).

### Alpha Composition And ABI

`alpha_scattering` defaults to false. Enabling it requires
`medium.use_alpha_scattering`, `medium.has_X_a` and a valid alpha mass fraction.
Heavy nuclei and alpha particles are distinct populations; the active free,
heavy and alpha fractions share the existing composition-overcounting guard.
See [alpha scattering](../../../docs/raw/Radiation_alpha_scattering.md) for
normalization, provider availability, cache identity and model limitations.
Rebuild the library and its C/C++ callers together when upgrading the public configuration, medium, coefficient and rate structs. Initialize leakage with `NRPyLeakage_default_config()`, M1 providers with a provider initializer, and caller-built rate or medium structs with zero initialization before filling their fields.

## Sources

- [Leakage header](../../../GRHayL/include/ghl_nrpyleakage.h) for defaults, configuration, and API signatures.
- [Medium header](../../../GRHayL/include/ghl_nrpyleakage_medium.h) for medium fields and composition switches.
- [Material and target selection](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_interactions.h) for the recoil gates.
- [M1 provider initializers](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c) and [channel bits](../../../GRHayL/include/ghl_neutrino_rate_provider.h) for the default and explicit providers.
- [M1 leakage kernel](../../../GRHayL/Radiation/Neutrinos/ghl_m1_nrpyleakage_kernel.c) and [material rate assembly](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c) for how channel selection enters the rates.
- [M1 parameters](../../../GRHayL/include/ghl_m1.h) for per-species transported opacities.
- [Configure](../../../configure) for the momentum-dependent neutral-current build switch.
- [Leakage runtime tests](../../../Unit_Tests/unit_test_nrpyleakage_interactions.c) for reaction selection and consistency.
- [Grey pair source interfaces](../../../docs/raw/NRPyLeakage_pair_rates.md) for pair coefficients and inverse sources.

## See Also

- Depends on: [Shared neutrino interaction microphysics](interaction-microphysics.md)
- See also: [Interaction development decisions](interaction-development-decisions.md)
- See also: [M1 interaction closures](../radiation-m1/neutrino-interaction-closures.md)
