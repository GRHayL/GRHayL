# Radiation M1 Gem

> Grey neutrino transport, closure, material rates and radiation–matter exchange. · Status: confirmed
> Up: [Gems](index.md)

## Summary

M1 evolves Eulerian number density, energy density and covariant flux
`(N,E,F_i)` for `nue`, `anue` and the summed heavy flavors `nux`.
Start with the [state and ordering](radiation-m1/neutrino-m1-contract.md#state-and-ordering)
and [host responsibilities](radiation-m1/host-integration-and-downstream.md).
The host supplies metric and fluid data, constructs transport stencils,
and applies accepted radiation and matter increments.

## Detail

Evidence (scientific/interface requirement): `ghl_m1_neutrino.h::ghl_m1_neutrino_state`; corroboration: `ghl_neutrino_rate_provider.h::ghl_neutrino_rate_provider_compute_cell`.

### From a cell state to a source update

| Task | Where to start |
| --- | --- |
| Prepare the material dependency | [Configure with the shared material and pair APIs](radiation-m1/api-build-boundary.md#material-api-prerequisite) |
| Initialize parameters and choose an energy admission mode | [Public functions](radiation-m1/m1-public-api-quick-reference.md) and [energy and number floors](radiation-m1/m1-realizability-repair.md) |
| Choose reactions and corrections | [Initializer defaults, family masks and medium flags](radiation-m1/neutrino-interaction-channels.md) |
| Get material rates from the EOS | [Rate provider, cache and recovery](radiation-m1/rate-provider-contract.md) and [EOS chemical potentials](neutrinos/eos-inputs-and-chemical-potentials.md) |
| Evaluate a stage opacity | [Transported mean energy, inelastic drag and partner extinction](radiation-m1/neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces) |
| Construct the face flux and limit a correction | [Four-point transport](radiation-m1/m1-four-point-blended-rusanov.md) and [volume-weighted operands](radiation-m1/m1-host-stage-and-volume-weighted-integration.md) |
| Assemble the RHS | [Geometry and explicit source units](radiation-m1/m1-neutrino-source-equations.md#explicit-conservative-rhs-sources) and [coupled collision RHS and Jacobian](radiation-m1/neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces) |
| Advance radiation with fixed material data | [One-species or paired update](radiation-m1/m1-source-update-branches-and-rollback.md) and [optional backward Euler, SDIRK2 and ROS2-W methods](radiation-m1/neutrino-interaction-closures.md#optional-frozen-rate-local-integrators) |
| Apply matter feedback | [Exchange signs and units](radiation-m1/m1-exchange-equations.md) and [stage acceptance](radiation-m1/m1-host-stage-and-volume-weighted-integration.md#species-and-pair-scheduling) |
| Trace code and run checks | [Header and build map](radiation-m1/api-build-boundary.md), [test and fixture guide](radiation-m1/tests-and-fixtures.md) and [comparison limits](radiation-m1/compatibility-evidence.md) |

### Interaction models

- [Grey physics and limitations](radiation-m1/neutrino-grey-physics-scope.md)
- [Recoil at large degeneracy](radiation-m1/neutrino-interaction-channels.md#recoil-at-large-lte-degeneracy)
- [Fermi–Dirac reconstruction](radiation-m1/neutrino-equilibrium-and-rate-semantics.md#fermidirac-reconstruction)
- [Capture and stimulated absorption](radiation-m1/neutrino-interaction-closures.md#stimulated-charged-current-relaxation)
- [Transported energy-squared opacity](radiation-m1/neutrino-interaction-closures.md#mean-energy-squared-transport-opacities)
- [Neutrino scattering on electrons and positrons](radiation-m1/neutrino-interaction-closures.md#inelastic-neutrinoelectron-and-positron-scattering)
- [Forward electron–positron annihilation and blocking](radiation-m1/neutrino-pair-source-model.md#forward-annihilation-and-blocking)
- [Inverse plasmon and bremsstrahlung loss at dilute LTE](radiation-m1/neutrino-equilibrium-and-rate-semantics.md#dilute-electron-flavors)
- [Selecting grey bremsstrahlung and its inverse](radiation-m1/neutrino-pair-source-model.md#grey-bremsstrahlung-selection)
- [Shared material corrections and optional interactions](../../wiki/gems/neutrinos/optional-interaction-physics.md)

### Physics

- [Species, state, and scope](radiation-m1/neutrino-species-state-and-scope.md)
- [Interaction channels](radiation-m1/neutrino-interaction-channels.md)
- [Equilibrium and rate semantics](radiation-m1/neutrino-equilibrium-and-rate-semantics.md)
- [Pair source model](radiation-m1/neutrino-pair-source-model.md)
- [Lepton and matter exchange](radiation-m1/neutrino-lepton-and-matter-exchange.md)
- [Approximation limits and use cases](radiation-m1/neutrino-approximation-limits-and-use-cases.md)

### Mathematics

- [3+1 radiation equations](radiation-m1/m1-3plus1-radiation-equations.md)
- [Comoving moments and source projection](radiation-m1/m1-comoving-moments-and-source-projection.md)
- [Four-dimensional Minerbo closure](radiation-m1/m1-four-dimensional-minerbo-closure.md)
- [Realizability repair](radiation-m1/m1-realizability-repair.md)
- [Number current and transport](radiation-m1/m1-number-current-and-transport.md)
- [Neutrino source equations](radiation-m1/m1-neutrino-source-equations.md)
- [Exchange equations](radiation-m1/m1-exchange-equations.md)

### Numerical methods

- [Finite-volume and face flux](radiation-m1/m1-finite-volume-and-face-flux.md)
- [Four-point blended Rusanov](radiation-m1/m1-four-point-blended-rusanov.md)
- [Geometry and wave-speed policy](radiation-m1/m1-geometry-and-wave-speed-policy.md)
- [Thick limit and optional diffusion](radiation-m1/m1-thick-limit-and-optional-diffusion.md)
- [Implicit Newton and failure policy](radiation-m1/m1-implicit-newton-and-failure-policy.md)
- [Source-update branches and rollback](radiation-m1/m1-source-update-branches-and-rollback.md)
- [Host stages and volume-weighted integration](radiation-m1/m1-host-stage-and-volume-weighted-integration.md)
- [Dense linear solves and reusable LU factors](radiation-m1/m1-public-api-quick-reference.md#dense-linear-systems)
- [Diagnostics and verification](radiation-m1/m1-diagnostics-and-verification.md)

### Public neutrino calls

The [header map](radiation-m1/api-build-boundary.md#installed-public-headers)
identifies which declarations require a direct include. The
[shared and species-specific kernels](radiation-m1/neutrino-reuse-strategy.md)
use separate source lists.

- Transport and repair use `ghl_m1_compute_neutrino_number_flux`,
  `ghl_m1_compute_neutrino_physical_number_flux`,
  `ghl_m1_compute_neutrino_rusanov_flux`,
  `ghl_m1_compute_neutrino_four_point_transport_flux`,
  `ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux`,
  `ghl_m1_compute_neutrino_diffusion_flux`,
  `ghl_m1_validate_neutrino_rates`, and
  `ghl_m1_repair_neutrino_state`
- Reuse a supplied closure with `ghl_m1_compute_neutrino_number_flux_from_closure`,
  `ghl_m1_compute_neutrino_physical_number_flux_from_closure`, and
  `ghl_m1_compute_neutrino_interaction_sources_from_closure`
- Apply the number floor with `ghl_m1_apply_neutrino_number_floor`
  or use `ghl_m1_repair_neutrino_state` for the
  [combined E/F and number repair](radiation-m1/m1-realizability-repair.md)
- Source and update routines include `ghl_m1_compute_neutrino_interaction_sources`,
  `ghl_m1_compute_neutrino_collision_rhs`,
  `ghl_m1_compute_neutrino_explicit_rhs_sources`,
  `ghl_m1_update_neutrino_number_backward_euler`,
  `ghl_m1_try_neutrino_explicit_thin_update`,
  `ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics`,
  `ghl_m1_solve_neutrino_source_update`,
  `ghl_m1_solve_neutrino_implicit_homogeneous_update`,
  `ghl_m1_solve_neutrino_pair_source_update`,
  `ghl_m1_compute_neutrino_lepton_increment`
  (residual/Jacobian/trial/admissibility helpers are declared privately in
  `ghl_m1_neutrino_implicit.h`)
- Follow the [explicit RHS conventions](radiation-m1/m1-neutrino-source-equations.md#explicit-conservative-rhs-sources)
  for densitized geometry and optional frozen-rate interactions. Omit
  interactions here if the IMEX stage already applies them.
- Provider routines include `ghl_neutrino_rate_provider_initialize_default` (production
  NRPyLeakage provider),
  `ghl_neutrino_rate_provider_cache_initialize`,
  `ghl_neutrino_rate_provider_initialize_nrpyleakage`,
  `ghl_neutrino_rate_provider_compute_cell`,
  `ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients`

### Verification and downstream use

Use [M1 tests and fixtures](radiation-m1/tests-and-fixtures.md) to select
the ordinary suite, [interaction reference replays](radiation-m1/tests-and-fixtures.md#neutrino-interaction-reference-replays)
or [THC_M1 comparisons](radiation-m1/tests-and-fixtures.md#thc_m1-reference-data).
See [diagnostics and verification](radiation-m1/m1-diagnostics-and-verification.md)
for the scope of the numerical checks and [GRHayLib](../implementations/grhaylib-cactus-build.md)
for the Cactus build.

## Sources

- [M1 headers and adapters](../../GRHayL/include/ghl_m1.h)
- [Neutrino species and state](../../GRHayL/include/ghl_m1_neutrino.h)
- [Rate provider](../../GRHayL/include/ghl_neutrino_rate_provider.h)
- [Shared Radiation sources](../../GRHayL/Radiation/make.code.defn)
- [Neutrino sources](../../GRHayL/Radiation/Neutrinos/make.code.defn)
- [Radiation Doxygen overview](../../docs/raw/Radiation.dox)
- [Host integration](../../docs/raw/Radiation_integration_contract.md)
- [Implementation map](../../docs/raw/Radiation_traceability.md)
- [Optional source integration](../../docs/raw/Radiation_source_integration.md)
- [M1 unit-test guide](../../docs/raw/Radiation_unit_tests.md)

## See Also

- Depends on: [Neutrino microphysics](neutrinos/index.md)
- See also: [Evolution equations](../physics/evolution-equation-map.md)
- Validated by: [Radiation tests](radiation-m1/tests-and-fixtures.md)
