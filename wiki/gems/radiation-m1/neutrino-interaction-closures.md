# M1 Neutrino Interaction Closures

> Material rates, trial-state opacity and scattering, and local source integration. · Status: confirmed
> Up: [Radiation M1](../radiation-m1.md)

## Summary

The table-backed provider shares material rates with NRPyLeakage. M1 uses
the radiation moments to close transport extinction and collision terms.
See the [channel guide](neutrino-interaction-channels.md)
for reaction selection and the [rate provider](rate-provider-contract.md)
for material inputs.

## Detail

### Mean-energy-squared transport opacities

Set `transported_spectrum` for each species. With `r=(J/n_com)/rates.mean_energy`, the physical M1 provider uses `kappa_s_fixed + r² kappa_s_energy_squared` for scattering and `kappa_a_E + kappa_s` for transport. The number and energy absorption coefficients remain at their material values. Exact vacuum and the LTE anchor recover the material opacities.

Evidence (descriptive behavior): `ghl_m1_neutrino_spectral_opacity.c::ghl_m1_compute_neutrino_spectral_opacities`.

The option acts when `transported_spectrum` is set and a nonzero
`kappa_s_energy_squared` or the caller's `opacities_are_energy_squared`
flag identifies a scalable kernel. The latter flag scales both absorption
opacities and all elastic scattering by `r²` and requires the split scattering
fields to be zero. For active scaling, `J` and `n_com` must be finite and
either both positive or both zero. The implementation separates exponents
when an intermediate ratio or square loses range.

Evidence (descriptive behavior): `ghl_m1_neutrino_implicit.h::ghl_m1_uses_transported_opacity`; corroboration: `ghl_m1_neutrino_spectral_opacity.c::scale_opacity`.

For pure elastic scattering in matter at rest with respect to the Eulerian
observer, the energy and number densities are conserved, so the effective
opacity is constant over the substep. The solver evaluates
`F_i,new = F_i,old / (1 + alpha*dt*kappa_tr)` with scaled arithmetic when
the denominator exceeds binary64 range.
[Transported-spectrum solver](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.c)

The `r²` law is exact for a fixed-shape spectrum and an energy-squared
kernel. The physical provider identifies point nuclei, alpha particles and
recoil-free elastic nucleons. Capture thresholds, thermal absorption, and
recoil-corrected free nucleons retain their material opacities. Source trials and
face opacities use the same scaling without runtime energy quadrature.
[Transported opacity equations](../../../docs/raw/Radiation_transported_spectrum.md)
· [Material NC recoil](../../../docs/raw/Radiation_nc_recoil.md)
· [NuLib alpha kernel](https://github.com/evanoconnor/NuLib/blob/master/src/scattering.F90)

### Grey inverse pair reactions

Use the [paired number and energy equations](neutrino-pair-source-model.md)
for ordinary grey reactions and the logarithmic LTE tail.
The [channel switches](neutrino-interaction-channels.md#pair-plasmon-and-bremsstrahlung-emission)
select forward emission and allow a separate veto of inverse losses.

The [standalone archived number comparison](../../../Unit_Tests/unit_test_nrpyleakage_archived_kernels.c)
compares grey electron–positron emission and historical inverse models
against the nuX_NuRates microscopic kernel. For unequal occupancies or
hard irradiation of cold matter, density weighting alone can give the
wrong net reaction sign. The microscopic Fermi–Dirac equilibria admit
opposite neutrino chemical potentials beyond the grey target.

The plasmon and bremsstrahlung source and extinction terms have separate
checks against exact rational evaluations, individually and in combination.
The provider groups heavy-flavor pair processes into scalar thermal rates.

The absorbed number and energy from νₑ + ν̄ₑ → e⁻ + e⁺ depend on spectral details beyond these grey moments. Both sinks are omitted. The paired timestep freezes the forward neutrino vacancy during a substep. For ordinary grey rates the collision Jacobian differentiates the vacancy on smooth branches. The affected columns require numerical derivatives at a vacancy kink. [Pair coefficients](../../../docs/raw/Radiation_pair_source_model.md#provider-coefficients) · [Collision Jacobian](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_collision_jacobian.c)

[Pair source model](neutrino-pair-source-model.md)
· [Leakage pair coefficients](../../../docs/raw/NRPyLeakage_pair_rates.md)
· [nuX_NuRates kernels](https://github.com/jaykalinani/nuX/tree/odesolvers/nuX_NuRates/src)

### Inelastic neutrino–electron and positron scattering

`ghl_neutrino_rate_provider_initialize_default` enables heavy-lepton
scattering within the material lookup domain. Provider packets calibrate
the FD lookup units to their LTE moments so inelastic energy exchange
vanishes at that state. The explicit
`ghl_neutrino_rate_provider_initialize_nrpyleakage`
initializer leaves the inelastic channels off. The heavy channel reconstructs
an FD spectrum from aggregate number and energy and assumes a common
spectrum for all four heavy species. Set
`ghl_neutrino_rate_channel_nue_inelastic_scattering` or
`ghl_neutrino_rate_channel_anue_inelastic_scattering` to enable the
respective electron-flavor channel. Each uses its own moments and kernel.

Evidence (descriptive behavior): `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_initialize_default`; corroboration: `ghl_neutrino_rate_provider.h::ghl_neutrino_rate_channel_nue_inelastic_scattering`.

Given a material bundle and trial `J` and `n_com`,
`ghl_m1_compute_neutrino_inelastic_coefficients` returns the coefficients
for one species. The closure relaxes the energy toward the matter-temperature
equilibrium at fixed number. A separate coefficient damps the energy flux.
The source changes energy and momentum and conserves neutrino number. FD
maps accelerate the reconstruction in the supported interior. Edge states
use the safeguarded inversions, and near thermal equilibrium the original
fixed-number equilibrium solve preserves the heating/cooling sign. The
heavy coefficient table covers `mu_e/T` in `[-10,64]`, fixed-number degeneracy
`-12–12`, and `Tnu/T=0.25–4`. The active five-variable residual evaluates
the state-dependent closure. Its frozen-rate predictor can use the analytic
Minerbo Jacobian, with finite differences for the full trial-dependent solve.
The finite-difference stencil uses the base residual's scattering branch
when a perturbation crosses the omission boundary.

For neutrino scattering on electrons and positrons (NEPS), the relaxation
target `J_eq_number` is the equilibrium energy at the **trial number** and
matter temperature. It can differ from the weak-equilibrium `J_eq`.
The heating rate is `Q=energy_relaxation (J_eq_number-J)`. During cooling,
`momentum_relaxation` is bounded below by `-Q/J` to preserve
`Q + momentum_relaxation J >= 0`. The field `momentum_bound_applied`
records this correction.

Evidence (descriptive behavior): `ghl_m1_neutrino_inelastic.c::evaluate_coefficients`; corroboration: `ghl_m1.h::momentum_bound_applied`.

Exact vacuum gives zero coefficients. The [heavy omission policy](rate-provider-contract.md#inelastic-scattering-on-electrons-and-positrons)
can also skip an out-of-domain heavy spectrum, the zero-temperature Fermi
limit or zero number with positive floor energy. Strict lookup rejects
those cases. A spectrum below the Pauli minimum at fixed number remains
an error. Both electron flavors use strict lookup.

Evidence (descriptive behavior): `ghl_m1_neutrino_inelastic.c::outside_radiation_domain`; corroboration: `ghl_m1_neutrino_inelastic.c::evaluate_coefficients`.

The implicit solve uses a private workspace for
[Fermi–Dirac reconstruction](neutrino-equilibrium-and-rate-semantics.md#fermidirac-reconstruction)
and coefficient reuse. A hit requires the same species and bitwise matches
for `J`, `n_com`, temperature, electron chemical potential, both LTE scales
and the equilibrium energy key. That key is `J_eq` only at the calibrated
equilibrium number and zero elsewhere. Electron flavors with matching
material inputs can share units and the electron-degeneracy bracket while
evaluating their own spectra.

Evidence (descriptive behavior): `ghl_m1_neutrino_inelastic.c::evaluate_coefficients`; corroboration: `ghl_m1_neutrino_inelastic.h::ghl_m1_neutrino_inelastic_coefficients_pair_validated`.

The heavy table interpolates the log rates quadratically in `mu_e/T`
and linearly in fixed-number degeneracy and `log(Tnu/T)`. The shared
grid ends at `mu_e/T = 30`. The heavy extension uses this endpoint
and continues to 64. Each electron flavor uses trilinear interpolation
on its own refined grid with `mu_e/T` in `[-10,30]`, fixed-number
degeneracy in `[-12,12]` and `Tnu/T` in `[0.0625,4]`.

Evidence (descriptive behavior): `ghl_m1_neutrino_inelastic.c::interpolate_heavy_pair`; corroboration: `ghl_m1_neutrino_inelastic.c::interpolate_electron_pair`.

The independent replay uses the nuX_NuRates two-energy zeroth angular kernel.
The replay checks heating and cooling, vacuum,
domain rejection, and coefficient equality with and without workspace reuse.
The comparison assumes relativistic electrons and the reconstructed common
heavy spectrum. Finite electron mass, higher angular redistribution,
and separate heavy spectra are outside that comparison.
[Heavy-flavor scattering model](../../../docs/raw/Radiation_heavy_inelastic_scattering.md)
· [Independent replay](../../../Unit_Tests/neps_reference/README.md)

See [NEPS table generation](../../architecture/generated-boundaries.md#neutrino-scattering-tables)
for the compiled data and [the coupled Newton solve](m1-implicit-newton-and-failure-policy.md#frozen-local-problem)
for trial evaluation and branch selection.

### Stimulated charged-current relaxation

By default the physical M1 provider forms effective charged-current absorption from
material emission before final-neutrino blocking. For the matched spectral
parent, `j(1-f)-chi*f=(j+chi)(f_eq-f)`. The grey number and energy
opacities divide the unblocked emissivity moments by `n_eq` and `J_eq`.
This makes the empty-bath emission and LTE relaxation slope consistent.
The ordinary leakage capture opacity and the older beta/Kirchhoff
diagnostic retain their original conventions. If `disable_stimulated_absorption` is set or `capture_relaxation_eligible` is false, ordinary absorption sets the slope and its LTE product sets the emission intercept. Disabling nucleon blocking removes eligibility. Disabling the reaction shift does so for beta capture, with an exception for decay alone. Transported opacities are a separate trial-state approximation.

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::ghl_m1_neutrino_rate_backend_assemble_with_medium`; corroboration: `ghl_m1.h::kappa_a_N_cc`.

### State-based transport and collision interfaces

Use `ghl_m1_compute_neutrino_transport_opacities_from_states` at each
stage endpoint for transported opacity or inelastic scattering. The call
also derives the partner density for [inverse pair extinction](neutrino-pair-source-model.md#pair-opacity-in-transport).
Use `ghl_m1_compute_neutrino_transport_opacities_from_closures`
if the supplied closures match those exact states, metric and primitives.
Both return `effective.kappa_tr + pair_extinction + inelastic_drag`.
The heavy scalar bundle already includes its thermal processes.

Evidence (scientific/interface requirement): `ghl_m1_neutrino_spectral_opacity.c::compute_neutrino_transport_opacities`.

For fixed material opacities, `ghl_m1_compute_neutrino_transport_opacities`
takes the **partner's** comoving number in each electron slot, in the order
`{n_anue, n_nue, unused}`. This call adds ordinary or dilute inverse pair
extinction. The electron-flavor inverse flags must agree. This call cannot
apply transported scaling and rejects active inelastic scattering, including
the default heavy channel when present. On failure the opacity array is
unchanged.

Evidence (descriptive behavior): `ghl_m1_neutrino_transport_opacity.c::ghl_m1_compute_neutrino_transport_opacities`; corroboration: `ghl_m1_neutrino_pair_source.c::ghl_m1_neutrino_pair_energy_extinction`.

`ghl_m1_compute_neutrino_collision_rhs` evaluates the instantaneous coupled
source for `{nue, anue, nux}` with equal and opposite matter exchange.
These are undensitized rates. The host applies lapse, volume and time
weights and converts the charged-current lepton rate to its matter variable
using the baryon normalization. Count each collision contribution once,
including when mixing explicit and implicit stages.

Evidence (scientific/interface requirement): `ghl_m1.h::ghl_m1_neutrino_collision_rhs`; corroboration: `ghl_m1.h::ghl_m1_compute_neutrino_collision_rhs`.

Admit the state with a successful RHS call before computing the Jacobian.
The prepared variant
`ghl_m1_compute_neutrino_collision_rhs_prepared` also supplies geometry,
closure, comoving moments, `Gamma_N` and `n_com` for that trial.
Use `ghl_m1_compute_neutrino_collision_radiation_jacobian` or reuse that
preparation with `ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared`
only for the identical successful RHS inputs.

Evidence (scientific/interface requirement): `ghl_m1.h::ghl_m1_compute_neutrino_collision_rhs_prepared`; corroboration: `ghl_m1.h::ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared`.

For a numerical derivative with respect to a matter variable,
`ghl_m1_neutrino_collision_matter_probe` accepts the base preparation and
the perturbed primitives and rates. Keep the metric, radiation and
parameters fixed. The probe uses a linear change in the comoving moments
for small velocity changes on a regular closure branch. If it returns
false, evaluate the full collision RHS at the perturbed state. Always
use the full RHS for a residual or update.

Evidence (scientific/interface requirement): `ghl_m1.h::ghl_m1_neutrino_collision_matter_probe`; corroboration: `ghl_m1_neutrino_collision_rhs.c::matter_moment_tangent`.

Each radiation derivative column holds rates and geometry fixed and varies one
radiation component, species first and then `(N,E,Fx,Fy,Fz)`. Check
`column_valid` even on success. Active transported scaling or inelastic
scattering makes all analytic columns unavailable. Logarithmic annihilation
permits analytic columns when both absolute log odds are below 40 and
both flavors have normal, positive blocked number and energy emissivities.
Outside this range the caller must use numerical derivatives. An irregular
closure or a tie between the free and limited vacancy gains can invalidate
individual columns. Numerically differentiate the complete RHS for each
unavailable column, refreshing trial quantities after each perturbation.

Evidence (descriptive behavior): `ghl_m1_neutrino_collision_jacobian.c::compute_analytic_columns`; corroboration: `ghl_m1_neutrino_collision_jacobian.c::collision_jacobian_core`.

### Optional frozen-rate local integrators

These single-species calls freeze the material and grey rates over a
coordinate-time interval. They reject active pair and inelastic rates.
For radiation-dependent interactions, use the
[ordinary dispatcher or paired update](m1-source-update-branches-and-rollback.md).

- `ghl_m1_time_integrator_evolve_EF` takes densitized E/F. The host handles
  number and matter separately. Spectral descriptors leave the grey
  coefficients fixed.
- `ghl_m1_time_integrator_evolve_source` takes an undensitized state. Number
  uses each stage's `Gamma_N`. The same stages supply matter exchange.
  This call and the ROS2-W variant reject `transported_spectrum`.

Evidence (scientific/interface requirement): `ghl_m1_neutrino_time_integrator.c::validate_local_source_environment`; corroboration: `ghl_m1_time_integrator.h::ghl_m1_time_integrator_evolve_source`.

Both calls compare one full step with two half steps of backward Euler
(`p = 1`) or SDIRK2 (`p = 2`, diagonal coefficient `1 - 1/sqrt(2)`).
They accept the two-half-step state when the largest scaled difference
`abs(fine - coarse) / (2^p - 1)` is within tolerance. Rejection halves
the step. Acceptance retains its size. Absolute tolerances use densitized
E/F and undensitized number and lepton units. The lepton comparison uses
the increment over the current trial interval. The estimate measures
local time error and requires suitably accurate nonlinear solves.

Evidence (descriptive behavior): `ghl_m1_neutrino_time_integrator.c::ghl_m1_source_error_ratio`; corroboration: `ghl_m1_time_integrator.h::ghl_m1_time_integrator_evolve_EF`.

For a positive interval, `ghl_m1_time_integrator_evolve_source_ros2` uses
two fixed ROS2-W half steps. Each freezes an approximate analytic Jacobian
and reuses one LU factorization for two stages. It refreshes the closure
and number current at stage states and endpoints. There is no time-error
estimate or adaptation.

All three interfaces validate zero-duration calls. Any observed closure
fallback fails the update. Accepted endpoints receive no repair. Failure
leaves state and any exchange output unchanged, even after partial progress.
[Diagnostics](m1-diagnostics-and-verification.md#source-and-solver-diagnostics)
retain the attempted work.

Evidence (descriptive behavior): `ghl_m1_neutrino_time_integrator.c::ros2_step`; corroboration: `ghl_m1_time_integrator.h::ghl_m1_time_integrator_evolve_source_ros2`.

## Sources

- [M1 header](../../../GRHayL/include/ghl_m1.h) for state-based opacities, RHS preparation and Jacobian columns.
- [Trial opacity assembly](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_opacity.c)
- [Transported-opacity selection](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h)
- [NEPS lookup and drag bound](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.c)
- [NEPS workspace](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.h) and [table expansion](../../../tools/neps/emit_tables.py)
- [Coefficient regeneration](../../../tools/neps/README.md) and [grid](../../../tools/neps/v1/grid.json)
- [Range-safe extinction products](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_extinction.h)
- [Pair extinction](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_source.c)
- [Coupled collision RHS](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_collision_rhs.c)
- [Analytic columns](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_collision_jacobian.c)
- [Endpoint opacity implementation](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_transport_opacity.c) for density-only inputs and rejected channels.
- [Provider header](../../../GRHayL/include/ghl_neutrino_rate_provider.h) for flavor flags and the combined rate and coefficient API.
- [Provider initialization](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c) for default flags, cache identity and coefficient evaluation.
- [Rate assembly](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c) for stimulated charged-current coefficients.
- [Charged-current coefficient convention](../../../docs/raw/Radiation_charged_current_model.md) for the detailed-balance derivation.
- [Transported opacity model](../../../docs/raw/Radiation_transported_spectrum.md) for the spectral assumptions and domain.
- [Archived inverse-annihilation comparisons](../../../Unit_Tests/unit_test_nrpyleakage_archived_kernels.c)
- [Independent scattering replay](../../../Unit_Tests/neps_reference/README.md) for the nuX_NuRates comparison.
- [Local integration header](../../../GRHayL/include/ghl_m1_time_integrator.h) for the optional evolution interfaces.
- [Time integration code](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_time_integrator.c) for method selection and rejected inputs.
- [Time integration regression](../../../Unit_Tests/unit_test_m1_time_integrator.c) for continuous and discrete reference cases.

## See Also

- Depends on: [Shared interaction microphysics](../../../wiki/gems/neutrinos/optional-interaction-physics.md)
- See also: [Interaction channels and validation](neutrino-interaction-channels.md)
- See also: [Rate provider](rate-provider-contract.md)
