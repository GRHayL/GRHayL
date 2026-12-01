# Runtime Interaction Selection

> Per-call leakage switches, medium inputs, and opacity consistency. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

The legacy NRPyLeakage opacity, source, and luminosity routines accept per-call
interaction selection through `ghl_nrpyleakage_config` and their `_with_config`
variants. Source authority is
[ghl_nrpyleakage.h](../../../GRHayL/include/ghl_nrpyleakage.h), the
[leakage implementations](../../../GRHayL/Neutrinos/NRPyLeakage/), and
[the selection helper](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_interactions.h).
The switches select the kernels described in
[Shared neutrino interaction microphysics](interaction-microphysics.md).

## Detail

### Configuration And Compatibility

```c
ghl_nrpyleakage_config config = NRPyLeakage_default_config();
config.beta_nue = false; /* capture AND its inverse absorption */
config.scatter_neutrons = false;

ghl_error_codes_t error = NRPyLeakage_compute_neutrino_opacities_with_config(
      &config, NULL, &eos, rho, Y_e, T, &tau, &kappa);
```

The arguments before the historical parameters are `config`, then `medium`.
`NULL` config selects the legacy-enabled default with alpha scattering disabled. A zero-initialized config
switches every interaction off. Pass the same selection and medium to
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
| `brems_nui_anui` | Nucleon-nucleon bremsstrahlung emits every species | No inverse bremsstrahlung opacity is implemented |
| `scatter_neutrons` | No direct emission | Elastic neutron scattering for every species |
| `scatter_protons` | No direct emission | Elastic proton scattering for every species |
| `coherent_scattering` | No direct emission | Existing optional coherent heavy-nucleus scattering for every species |
| `alpha_scattering` | No direct emission | Optional coherent alpha scattering; requires the medium opt-in and explicit `X_a` |
| `nucleon_decay` | Existing optional nucleon decay emits electron-flavor neutrinos | Its inverse charged-current absorption |

Decay and coherent scattering additionally require `medium.use_decay` and
`medium.use_coherent_scattering`, respectively, with their existing state
requirements. Setting a config member to true does not opt into either model.
Decay can remain active with capture disabled, and capture can remain active
with decay disabled. The selected moments retain the same reaction shift,
and target-population weights. Set `config.nc_recoil` to apply the momentum-dependent
neutral-current correction to selected free-nucleon scattering. The default
leakage configuration leaves this correction off. The table is compiled in by
default. An active request outside the table domain or in a build without the
table returns `ghl_error_nrpyleakage_blocking`. The medium flag
`disable_nc_recoil` vetoes an explicit leakage request or the M1 provider's
selection. Heavy and alpha targets retain their own coherent opacities.

Evidence (descriptive behavior): `configure::--disable-nc-grey-recoil-form-factors`.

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
Appended public configuration and medium fields require rebuilding the library
and consumers together; source packets should be zero-initialized.


## Sources

- [Leakage header](../../../GRHayL/include/ghl_nrpyleakage.h) for defaults, configuration, and API signatures.
- [Medium header](../../../GRHayL/include/ghl_nrpyleakage_medium.h) for medium fields and composition switches.
- [Configure](../../../configure) for the momentum-dependent neutral-current build switch.
- [Leakage runtime tests](../../../Unit_Tests/unit_test_nrpyleakage_interactions.c) for reaction selection and consistency.
- [Grey pair source interfaces](../../../docs/raw/NRPyLeakage_pair_rates.md) for pair coefficients and inverse sources.

## See Also

- Depends on: [Shared neutrino interaction microphysics](interaction-microphysics.md)
- See also: [Interaction development decisions](interaction-development-decisions.md)
- See also: [M1 interaction closures](../radiation-m1/neutrino-interaction-closures.md)
