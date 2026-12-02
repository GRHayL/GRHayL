# Radiation M1 Rate Provider Contract

Purpose: route questions about the grey neutrino rate-provider boundary. This
page covers the public provider API in
[`ghl_neutrino_rate_provider.h`](../../../GRHayL/include/ghl_neutrino_rate_provider.h)
and the provider orchestration in
[`ghl_neutrino_rate_provider.c`](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c).
The private [rate backend](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
owns the tabulated-EOS callbacks and physical rate assembly, with file-scope
enabled and disabled-HDF5 implementations.

## Boundary

Radiation consumes frozen `ghl_m1_neutrino_rates` bundles. The provider owns
the rate source, EOS/table access, unit conversion, channel policy, table-bound
policy, failure recovery, cache state, and provider diagnostics.

The pointwise Radiation kernels do not own production weak-rate physics. They
validate and consume frozen bundles through the neutrino M1 kernels, returning
`ghl_error_m1_microphysics_failure` when a bundle violates the contract.

The design rationale for keeping the frozen-rate solve separate from the
pointwise kernels — the reuse rubric, file-by-file disposition, and the
provider design contract — is distilled in
[Neutrino reuse strategy](neutrino-reuse-strategy.md). The scientific scope the
provider's channel set is bounded by lives in
[Neutrino grey physics scope](neutrino-grey-physics-scope.md).

## Public Provider Surface

The installed API exposes a production context, caller-owned cache and
diagnostics, the default and explicit NRPyLeakage initializers, cache
initialization, and `ghl_neutrino_rate_provider_compute_cell`.
The context owns the channel mask, failure/table-bound policies,
`nu_x_multiplicity`, EOS generation and equilibrium recovery opacity. It may
also carry a caller-supplied `medium_eos_adapter` and read-only adapter context
for state-dependent medium data. The adapter receives evaluated density in
geometrized code units, temperature in MeV, and dimensionless `Ye`. It runs
after temperature recovery and bounds handling and before the rate-cache
lookup. The adapter receives a copy of `context.medium` and must preserve all
physics selections, including inverse-pair flags and the correction vetoes.
The provider uses nuclear composition marked present by the adapter and
interpolates missing fields from the EOS.
The production provider always uses a tabulated EOS and returns
`ghl_error_used_disabled_hdf5` without publishing rates in a no-HDF5 build.
Synthetic rates and reference-only scales belong to test-local support,
not the installed API or libghl.

Both initializers use the table-backed production provider. The explicit
NRPyLeakage initializer starts with the leakage channels for all applicable
flavors. The default M1 initializer selects the heavy group for pair emission,
plasmon decay and bremsstrahlung. It also enables heavy-flavor inelastic
scattering within the material electron-degeneracy range of its lookup table.
[Channel defaults and switches](../neutrinos/runtime-interactions.md#defaults-for-leakage-and-m1)

The default failure
and table-bound policies return the original error. `nu_x_multiplicity` is
exactly four and the returned heavy-flavor bundle is already summed.

For electron-flavor transport, scalar `kappa_tr` excludes the separated pair
channels. The host adds the partner-dependent opacity of inverse plasmon decay and bremsstrahlung before
constructing the face opacity, as specified in the
[pair collision model](../../../docs/raw/Radiation_pair_source_model.md#opacity-supplied-to-transport).

## Channels

Choose a family or individual reactions in `channel_mask`. Beta capture is
selectable by electron flavor, elastic scattering by target, and each pair
production mechanism by electron or grouped heavy flavor. Inelastic scattering
on electrons and positrons has a separate bit for each evolved species.
The initialized provider can also return equilibrium moments with all reactions
disabled. [Channel names and examples](../neutrinos/runtime-interactions.md#selecting-individual-m1-reactions)

The production provider maps exposed Ruffert channels:
charged-current channels contribute to electron flavors, nucleon scattering
contributes to all species. Electron-flavor pair, plasmon, and bremsstrahlung
emissivities are retained separately in `eta_N_pair` and `eta_E_pair`; scalar
electron-flavor absorption/emission contains only independent charged-current
channels. The lumped heavy species retains aggregate detailed-balance
absorption. `kappa_tr` is formed in the exact order `kappa_a_E + kappa_s`.
Number-weighted scattering is diagnostic raw data only and never enters
number absorption.

`medium.use_coherent_scattering` optionally adds coherent elastic scattering
on heavy nuclei under the `nucleon_scattering` or `coherent_targets` bit. The table-backed
provider obtains `Xh`, `Abar` and `Zbar` through the medium adapter or from
the EOS at its evaluated coordinates. Pointwise NRPyLeakage and backend
callers supply explicit nuclear composition.
The shared [NRPyLeakage helper](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h)
owns the weak charge and transport normalization. Missing/invalid enabled
composition returns an error. The switch is part of cache provenance; nuclear
EOS values follow the state/EOS generation key. It changes neither material
emission/absorption nor charged-current lepton exchange. Nuclear scattering
receives no free-nucleon weak-magnetism factor or heavy-flavor multiplicity.

Charged-current scalar extinction defaults to stimulated absorption. The backend derives its LTE-weighted
number and energy coefficients from material beta emission before final-neutrino
blocking, divided by the corresponding equilibrium density. Setting `medium.disable_stimulated_absorption` uses ordinary absorption with its LTE emissivity product. See the
[charged-current model](../../../docs/raw/Radiation_charged_current_model.md)
for the spectral identity and the retained nonequilibrium limitations.

The independent number source is `eta_N-kappa_a_N*N/Gamma_N`. Electron-flavor
pair reactions require the coupled operation and its shared reaction extent;
one-species source calls reject those rates. See the
[grey pair collision model](../../../docs/raw/Radiation_pair_source_model.md)
for the equations, time splitting, and energy/number weighting.
Charged-current lepton bookkeeping comes from the provider's charged-current
number fields and the species lepton weights.

The raw beta emissivity is retained as a provider diagnostic, not added
independently to the M1 source. On successful table-backed provider calls,
the provider stores
`abs(beta-kirchhoff)/max(abs(beta),abs(kirchhoff),DBL_MIN)` in
`beta_kirchhoff_relative_mismatch` and sets
`beta_kirchhoff_mismatch_valid` for electron flavors. The `nu_x` entry remains invalid.
This diagnostic continues to compare the old blocked leakage emissivity with
the old ordinary-opacity equilibrium product; it is not a check of the corrected
unblocked material source. The public bundle remains exactly
Kirchhoff-consistent through `eta_N_cc = kappa_a_N_cc*n_eq`; the beta and
Kirchhoff approximations are never averaged into a new formula. The
unmasked charged-current reconstruction makes the diagnostic independent of
the active thermal or charged-current mask.

Channel toggles are deterministic and are part of provider state. Radiation
does not inspect the channel mask; it only sees the final frozen rates.
The production raw kernel evaluates only enabled channel rates, while it keeps
the equilibrium Fermi moments and electron-flavor beta/Kirchhoff consistency
diagnostics independent of the mask. Consequently, an empty mask publishes
finite equilibrium targets with zero interaction coefficients and pair-process
emissivities. A disabled channel's unused Fermi integral cannot fail the
provider call.

## Table bounds

The provider reads bounds from `ghl_eos_parameters`, recovers temperature when
required, and obtains composition and chemical potentials through the
initialized tabulated-EOS callbacks. The bounds policy either returns the
underlying error or clamps inputs, recording the clamp in diagnostics. A
configured medium adapter sees the final evaluated coordinates after either
temperature recovery or clamping.

## Failure and physical recovery

`ghl_neutrino_rate_failure_return_error` preserves caller rates on failure.
The transparent and equilibrium policies can publish a recovery only after
successful same-cell thermodynamic reconstruction and positive, finite
physical Fermi equilibrium moments. The transparent bundle has zero
interaction coefficients. The equilibrium bundle uses the configured
`equilibrium_recovery_rate` and those physical number/energy targets, with
Kirchhoff-consistent emissivities. Electron flavors relax only when charged
current is enabled. The heavy group relaxes only when pair annihilation,
plasmon decay, or bremsstrahlung is enabled. If neither group can relax, the
provider reports transparent recovery.

Every recovery still returns the original error and records `last_recovery`.
A host accepting a recovery must check that diagnostic. If thermodynamic or
physical-target reconstruction fails, rates remain unchanged. Disabled HDF5
and invalid configuration are boundary errors. The former hold-last policy
was removed because an exact validated cache hit already returns success
before any failing rate calculation.
An adapter failure occurs after physical thermodynamics are available, so the
configured transparent or equilibrium recovery policy can handle it under
the same rules as a rate-assembly failure. Failed calls do not commit the
staged cache or caller rates unless the configured recovery publishes rates.

## Cache and diagnostics

Initialize each cache with `ghl_neutrino_rate_provider_cache_initialize`.
Exact reuse includes recovered `(rho,T,Ye)`, the complete context, EOS pointer
and host-managed `eos_generation`. It also includes adapter function/context
identity and the medium packet returned by the adapter. Advance that
generation after in-place EOS or adapter-data mutation; changed resolved
medium values independently break the rate key. Cache values commit only
after every species validates, and a cache hit is validated again before
publication, so it fails like an uncached calculation when validation rejects
it, for example under a rounding mode other than round-to-nearest.

Diagnostics record failures, bounds/clamp events, cache hits/misses,
transparent/equilibrium recoveries, active channels, last error/recovery and
beta/Kirchhoff mismatch values with validity flags. These complement
Radiation's bundle-validation diagnostics. Cache and diagnostics are mutable
caller-owned records; concurrent callers require separate records or external
synchronization.

## Production units and equilibrium policy

The NRPyLeakage backend uses literal neutrino number. Number density converts
with `L0^3`; MeV energy density with `C_MeV L0^3/E0`; mean energy with
`C_MeV/E0`; opacity with `L0`; and the corresponding emissivities include one
factor of `t0`. Here `L0`, `t0`, and `E0=M0 c^2` come from
`ghl_nrpyleakage.h`. Its equilibrium degeneracies are local and tau-free:
`(mu_e-muhat)/T`, its negative, and zero for `nu_e`, `anti-nu_e`, and `nu_x`.
Leakage diffusion suppression, source terms, and luminosities never enter an M1
bundle.

## Cache ownership and failure

Cache and diagnostics records are caller-owned and mutable. A host must provide
one record per cell or thread, or externally synchronize access. Exact reuse
includes recovered `(rho,T,Ye)`, every context field including the
mask, EOS pointer, and `eos_generation`. Failed calls publish neither partial
rates, partial cache state, nor partial beta/Kirchhoff diagnostics. Invalid
provider/table configuration and disabled
HDF5 are boundary errors and are not hidden by a recovery policy.

## `nu_x_multiplicity`

`nu_x` is a lumped heavy-lepton species. The provider context records
`nu_x_multiplicity`, which must be exactly `4`. The
value denotes the summed heavy-lepton content for `nu_mu`, `anti-nu_mu`,
`nu_tau`, and `anti-nu_tau`; it is not a caller-selectable per-species scale.

The production backend applies the factor exactly once to extensive equilibrium
and emission quantities. It does not multiply opacities or mean energy. Radiation kernels
and hosts do not consume the multiplicity field or reapply the factor.

## Physics inventory and limitations

The opt-in [transported-spectrum opacity model](../../../docs/raw/Radiation_transported_spectrum.md)
scales the identified energy-squared scattering contribution by the squared
ratio of transported to equilibrium mean energy. Effective coefficients belong to each radiation
trial. The cached provider bundle remains an LTE material quantity.
The option defaults to disabled.

NRPyLeakage supplies its existing Ruffert charged-current, free-nucleon
scattering, pair, bremsstrahlung, and plasmon algebra. Omitted physics includes
heavy-nucleus capture, full inelastic recoil redistribution, many-body
corrections, and full spectral
thermalization. The paired source operation gives both electron flavors
the same pair number increment. Electron–positron annihilation contributes its forward number and energy emissivities with the selected neutrino vacancy factors. Inverse plasmon and bremsstrahlung terms depend on the number occupancies. See the [pair source model](neutrino-pair-source-model.md)
for the paired timestep and face opacity.

Legacy leakage and the M1 raw-rate adapter share the opt-in
[direct neutral-current recoil and weak-magnetism correction](../../../GRHayL/Neutrinos/NRPyLeakage/NC_RECOIL.md).
The transported mean-energy closure retains the material recoil opacity and
scales point targets separately.

## Local Ground Truth

- [`GRHayL/include/ghl_neutrino_rate_provider.h`](../../../GRHayL/include/ghl_neutrino_rate_provider.h)
- [`GRHayL/include/ghl_m1.h`](../../../GRHayL/include/ghl_m1.h)
- [`GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c`](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c)
- [`GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rates.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rates.c)
- [`GRHayL/Radiation/Neutrinos/make.code.defn`](../../../GRHayL/Radiation/Neutrinos/make.code.defn)
- [`docs/raw/Radiation_integration_contract.md`](../../../docs/raw/Radiation_integration_contract.md)

## Optional Coherent Alpha Composition

The provider can include point-alpha scattering when its medium opt-in and
scattering-channel selection permit it and the EOS supplies a separate alpha
fraction. Alpha abundance and selection are part of cache identity.
See [alpha scattering](../../../docs/raw/Radiation_alpha_scattering.md)
and the [transported-spectrum closure](../../../docs/raw/Radiation_transported_spectrum.md)
for composition, normalization and the optional mean-energy-squared mode.

## Transported Grey Opacity Completion

`transported_spectrum` selects the r² mean-energy closure described in
[the transported-opacity contract](../../../docs/raw/Radiation_transported_spectrum.md).
Material-rate providers supply the equilibrium grey coefficients.

## Inelastic scattering on electrons and positrons

The default M1 channel adds trial-dependent fixed-number thermalization and
momentum drag for the grouped heavy flavors. Independently selectable
channels supply the same closure form for each electron flavor using its
own scattering kernel. The M1 source exchanges energy and momentum with
matter while conserving neutrino number. Pass the same caller-owned cache
to reuse material rates on exact provider, EOS, and matter-state matches.
`ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients` evaluates
scattering at the supplied comoving `J` and `n_com` on every call. Disabled
species receive zero coefficients. Both output arrays publish on success,
while cache and diagnostic updates follow the material-provider rules.
The four heavy flavors share one spectrum.

The default provider resolves the heavy-flavor lookup domain from the
evaluated material state before assembling rates. Outside the
electron-degeneracy interval it omits that channel, publishes the other rates,
and records the omission in `heavy_inelastic_omitted` and
`active_channel_mask`. Cache identity includes
`omit_heavy_inelastic_outside_material_domain`. Clear this setting for strict
lookup when selecting heavy-flavor scattering. Active default heavy packets
skip scattering outside the radiation lookup domain, including the exact
zero-temperature Fermi limit, and for zero number with positive floor
energy. The coefficient output records this decision in
`omitted_outside_radiation_domain`.

Evidence (scientific/interface requirement): `ghl_neutrino_rate_provider.h::ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients`.

 See the
[physics and integration contract](../../../docs/raw/Radiation_heavy_inelastic_scattering.md)
for retained and omitted physics, map domain, rejection/fallback behavior and
conservative source integration.

See [M1 interaction closures](neutrino-interaction-closures.md) for the
independent kernel comparison, the direct FD maps, and how this channel
interacts with the analytic predictor and transport-opacity API.
