# Runtime Interaction Selection

The legacy NRPyLeakage opacity, source, and luminosity routines accept per-call
interaction selection through `ghl_nrpyleakage_config` and their `_with_config`
variants. Source authority is
[ghl_nrpyleakage.h](../../../GRHayL/include/ghl_nrpyleakage.h), the
[leakage implementations](../../../GRHayL/Neutrinos/NRPyLeakage/), and
[the selection helper](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_interactions.h).
This interface selects existing physics; it adds no interaction model.

## Configuration And Compatibility

```c
ghl_nrpyleakage_config config = NRPyLeakage_default_config();
config.beta_nue = false; /* capture AND its inverse absorption */
config.scatter_neutrons = false;

ghl_error_codes_t error = NRPyLeakage_compute_neutrino_opacities_with_config(
      &config, NULL, &eos, rho, Y_e, T, &tau, &kappa);
```

The arguments before the historical parameters are `config`, then `medium`.
`NULL` config selects the all-enabled default. A zero-initialized config
switches every interaction off. Pass the same selection and medium to
`NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config`
and `NRPyLeakage_compute_neutrino_luminosities_with_config`.

The historical routines and their `_with_medium` variants preserve their
signatures and select all interactions. Existing callers need no changes to
retain existing behavior. Callers wanting runtime selection must use the
configurable variants; editing the historical emission-only `NRPyLeakage_enable_*`
constants is not the runtime interface. The selection is caller-owned and
has no global state. It does not configure the separate Radiation M1 rate
provider or spectral collision kernels.

## Interaction Contributions

Each row is independently selectable. Emission includes the applicable number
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
| `nucleon_decay` | Existing optional nucleon decay emits electron-flavor neutrinos | Its inverse charged-current absorption |

Decay and coherent scattering additionally require `medium.use_decay` and
`medium.use_coherent_scattering`, respectively, with their existing state
requirements. Setting a config member to true does not opt into either model.
Decay can remain active with capture disabled, and capture can remain active
with decay disabled. The selected moments retain the same reaction shift,
target-population weights, and optional quasiparticle response. Medium and
build-time mass/weak-magnetism choices still select their existing models;
they do not introduce additional interactions.

## Diffusion And Disabled Contributions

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
rates generally are not. No absorption heating or momentum deposition is added.
`nux` remains a single representative species, with the existing heavy-species
factor in the matter energy source.

The optical-depth stencil accepts opacity data rather than a config. Recompute
opacity and optical depths consistently after changing the selected interactions;
a previously computed optical depth still contains the previous selection's
transport effects. Do not apply differing selections to standalone opacity,
combined sources, and luminosity calls for the same physical state.

## Verification Route

[unit_test_nrpyleakage_interactions.c](../../../Unit_Tests/unit_test_nrpyleakage_interactions.c)
uses a synthetic EOS callback to exercise the public routines without an
external EOS table. Existing kernel identities, endpoint behavior, and error
contracts route through [tests and fixtures](tests-and-reference-data.md).
