# Radiation M1 Gem

## Purpose

The Radiation M1 gem provides grey, one-group, three-species neutrino transport,
explicit radiation-matter source terms, the canonical four-point blended Rusanov
face operation, local implicit updates, and shared closure, moment, stress,
diagnostic, and diffusion helpers. Generic M1 HLL transport is not part of the
neutrino surface. The public diffusion helpers are optional operations; the
canonical neutrino four-point transport route does not apply a separate
diffusion correction.

The grey three-species neutrino M1 surface is scoped by
[neutrino grey physics scope](radiation-m1/neutrino-grey-physics-scope.md),
governed by the [neutrino reuse strategy](radiation-m1/neutrino-reuse-strategy.md),
and carried forward by the [post-phase-1 roadmap](radiation-m1/post-phase1-roadmap.md).

## Read First

- [Neutrino M1 contract — closure and realizability](radiation-m1/neutrino-m1-contract.md#fixed-numerical-path)
- [Neutrino M1 contract — transport](radiation-m1/neutrino-m1-contract.md#four-point-transport)
- [Neutrino M1 contract — source update](radiation-m1/neutrino-m1-contract.md#transactional-source-update)
- [Neutrino M1 contract — failure and fallback](radiation-m1/neutrino-m1-contract.md#failure-and-fallback-behavior)
- [Neutrino M1 contract — transport and rates](radiation-m1/neutrino-m1-contract.md)
- [Neutrino rate provider](radiation-m1/rate-provider-contract.md)
- [Neutrino interaction closures and comparisons](radiation-m1/neutrino-interaction-closures.md)
- [Neutrino interaction cost, validation, and development decisions](neutrinos/interaction-development-decisions.md)
- [Grey electron-flavor pair collision model](../../docs/raw/Radiation_pair_source_model.md)
  (`docs/raw/Radiation_pair_source_model.md`)
- [Neutrino grey physics scope](radiation-m1/neutrino-grey-physics-scope.md)
- [Neutrino reuse strategy](radiation-m1/neutrino-reuse-strategy.md)
- [Post-phase-1 roadmap](radiation-m1/post-phase1-roadmap.md)
- [`docs/raw/Radiation_integration_contract.md`](../../docs/raw/Radiation_integration_contract.md) for
  the transport policy, validation boundary, and configuration/validation
  route
- [`docs/raw/Radiation_traceability.md`](../../docs/raw/Radiation_traceability.md)
  for the per-family implementation map
- [M1 tests and fixtures](radiation-m1/tests-and-fixtures.md) for the
  runner, retained fixture families, provider fixture, CI routes,
  and coverage limits
- [`docs/raw/Radiation.dox`](../../docs/raw/Radiation.dox) for the Doxygen
  group and public behavior summary
- [M1 unit-test guide](../../docs/raw/Radiation_unit_tests.md) for scoped build commands,
  frozen THC_M1 comparisons, provenance, and coverage limits
- [`docs/raw/Radiation_fresh_fixture_production.md`](../../docs/raw/Radiation_fresh_fixture_production.md)
  for the fresh THC_M1 production record behind the published pinned
  `GRHayL/TestData` `radiation/*.bin` members
- [`GRHayL/include/ghl_m1.h`](../../GRHayL/include/ghl_m1.h)
- [`GRHayL/include/ghl_neutrino_rate_provider.h`](../../GRHayL/include/ghl_neutrino_rate_provider.h)
- [Neutrinos hub](neutrinos/index.md) for the NRPyLeakage raw-rate bridge and
  radiation structs
- [Evolution Equation Map](../physics/evolution-equation-map.md)

## Physics, Mathematics, And Numerical Methods

The contract pages above define the public boundary. These focused leaves
explain the equations and algorithms behind that boundary, with current source
and test references:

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
- [Optional complete local source integration](../../docs/raw/Radiation_source_integration.md)
  describes frozen-grey BE, SDIRK2 and ROS2-W evolution of E/F, number and physical exchange;
  it is separate from the default source dispatcher and host IMEX stages.
- [Diagnostics and verification](radiation-m1/m1-diagnostics-and-verification.md)

## Public Headers

- [`GRHayL/include/ghl_m1.h`](../../GRHayL/include/ghl_m1.h)
- [`GRHayL/include/ghl_neutrino_rate_provider.h`](../../GRHayL/include/ghl_neutrino_rate_provider.h)
- [`GRHayL/include/ghl_radiation.h`](../../GRHayL/include/ghl_radiation.h)
- [`GRHayL/include/ghl_nrpyleakage.h`](../../GRHayL/include/ghl_nrpyleakage.h)
- [`GRHayL/include/ghl.h`](../../GRHayL/include/ghl.h)

The [M1 public API quick reference](radiation-m1/m1-public-api-quick-reference.md)
indexes the public initialization, solver/closure controls, and shared
helper kernels declared in `ghl_m1.h`, with source ownership, prerequisites,
output/failure boundaries, and test routes.

For the installed transport-limiter, stress-energy, dense-solver and local
time-integration headers, see the [Radiation header map](radiation-m1/api-build-boundary.md#installed-public-headers).

Key public surface (the installed headers remain the complete declaration
surface):

- Shared M1 kernels used by the neutrino path cover closure, realizability
  repair, comoving moments, metric wave speeds, physical/Rusanov fluxes,
  stress-energy, diagnostics, Newton/projection, `Jthick`, optional diffusion,
  and both pointwise and volume-weighted prepared-face transport support.
- Neutrino transport: `ghl_m1_compute_neutrino_number_flux`,
  `ghl_m1_compute_neutrino_physical_number_flux`,
  `ghl_m1_compute_neutrino_rusanov_flux`,
  `ghl_m1_compute_neutrino_four_point_transport_flux`,
  `ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux`,
  `ghl_m1_compute_neutrino_diffusion_flux`,
  `ghl_m1_validate_neutrino_rates`, and
  `ghl_m1_repair_neutrino_state`
- Neutrino closure-reuse wrappers (precomputed-closure
  variants): `ghl_m1_compute_neutrino_number_flux_from_closure`,
  `ghl_m1_compute_neutrino_physical_number_flux_from_closure`, and
  `ghl_m1_compute_neutrino_interaction_sources_from_closure`
- Neutrino number-floor helper: `ghl_m1_apply_neutrino_number_floor`
  (separate from `ghl_m1_realizability_repair` and from the bundled
  `ghl_m1_repair_neutrino_state`; see
  [realizability repair](radiation-m1/m1-realizability-repair.md))
- Neutrino source/update: `ghl_m1_compute_neutrino_interaction_sources`,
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
- [Explicit RHS source units and stage use](radiation-m1/m1-neutrino-source-equations.md#explicit-conservative-rhs-sources):
  densitized geometry with optional frozen-rate interactions; the interaction
  option belongs to manual host stages, not the normal IMEX source stage.
- Rate provider: `ghl_neutrino_rate_provider_initialize_default` (production
  NRPyLeakage provider),
  `ghl_neutrino_rate_provider_cache_initialize`,
  `ghl_neutrino_rate_provider_initialize_nrpyleakage`,
  `ghl_neutrino_rate_provider_compute_cell`
- Private NRPyLeakage rate adapter:
  `ghl_m1_nrpyleakage_compute_raw_rates_from_thermo`

The raw-rate bridge is private to the rate provider's Radiation build; it is
not part of `ghl_nrpyleakage.h` and does not extend the legacy scalar leakage
API.
Neutrino species keep the existing leakage naming `nue`, `anue`, `nux`
(`ghl_m1_neutrino_species_count = 3`).

## Implementation Paths

- Shared M1 kernels consumed by neutrino code: `GRHayL/Radiation/`
- Neutrino M1: `GRHayL/Radiation/Neutrinos/`
- Rate provider: `GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c`
- Build manifest: `GRHayL/Radiation/make.code.defn`,
  `GRHayL/Radiation/Neutrinos/make.code.defn`
- Ordinary test runner: `.github/run_tests.sh`
- Fixture formats and historical evidence: `docs/raw/m1_thcm1/`

## Test Paths

- Test sources: `Unit_Tests/unit_test_m1_*.c` and
  `Unit_Tests/unit_test_rusanov_flux.c`
- Test-only replay helpers: `Unit_Tests/m1_helpers/`
- Build, explicit replay arguments and delivery prerequisites:
  [Radiation unit-test guide](../../docs/raw/Radiation_unit_tests.md)
- The [interaction reference replays](radiation-m1/tests-and-fixtures.md#neutrino-interaction-reference-replays) cover material rates and state-dependent interaction terms.

## Key Contracts

- Native transport uses the four-point blended Rusanov face operation. It
  applies the metric light-cone speed to `{N, E, Fx, Fy, Fz}` and densitizes
  the final face flux once with the face `sqrt_detgamma`.
- The shared undensitized helper `ghl_calculate_Rusanov_flux` and the typed
  M1 wrapper `ghl_m1_compute_rusanov_flux` are Radiation-owned operations
  declared in `ghl_m1.h`; the Flux_Source HLLE routines are separate
  Flux_Source-owned GRMHD fluxes and share none of that implementation. See
  the [API and build boundary](radiation-m1/api-build-boundary.md) for the
  ownership split.
- The canonical neutrino transport operation has no separate diffusion
  correction or optical-depth wavespeed cap. Optional public `Jthick` and
  diffusion helpers remain available and are tested separately.
- The production NRPyLeakage backend computes one frozen rate bundle per grey
  neutrino species. Both public initializers — `ghl_neutrino_rate_provider_initialize_default`
  and `ghl_neutrino_rate_provider_initialize_nrpyleakage` — use the same
  production provider, require `nu_x_multiplicity == 4`, and return an
  already-summed heavy-lepton bundle. The default M1 initializer also enables
  heavy-lepton inelastic scattering. The raw-rate bridge exposes one
  single-species `nux` channel; the provider applies the multiplicity once
  when building the already-summed bundle. Hosts must not multiply the
  returned heavy-lepton state or exchange again.
- Electron-flavor pair, plasmon, and bremsstrahlung emissivities remain
  separate from charged-current coefficients and require the paired `nue` /
  `anue` source update. The provider returns lumped `nu_x` pair channels in
  the already-aggregated scalar bundle with zero pair arrays, so the
  single-species `nu_x` source operation remains valid.
- In a `--disable-hdf5` build, `ghl_neutrino_rate_provider_initialize_default`
  and tabulated-EOS rate recovery return `ghl_error_used_disabled_hdf5`
  without publishing output. Synthetic table-free models are test-local.
- `ghl_neutrino_rate_provider_initialize_default` selects the production
  NRPyLeakage provider. No synthetic model is installed or built into libghl.
- `ghl_neutrino_rate_provider_compute_cell` returns `ghl_success` only for a
  validated bundle. When a transparent or equilibrium policy publishes a recovery bundle,
  the original error is still returned and `diagnostics->last_recovery`
  identifies the recovery; a host that accepts recovery must check that field.
- For a local implicit update, select the equations by their inputs. The
  [Newton solver](radiation-m1/m1-implicit-newton-and-failure-policy.md) describes
  the frozen-coefficient E/F Jacobian and the coupled solve for state-dependent rates.

## Common Edit Routes

- Change a neutrino transport, source, or implicit routine: update the
  relevant shared `GRHayL/Radiation/` or neutrino
  `GRHayL/Radiation/Neutrinos/` source, `GRHayL/include/ghl_m1.h`,
  `GRHayL/Radiation/make.code.defn`,
  the contract, and the traceability map together.
- Add a header or directory: add it to the module and install manifests.
- Change the rate-provider boundary: update
  `ghl_neutrino_rate_provider.h`, `ghl_nrpyleakage.h`, and the provider tests.
- Change an M1 test, fixture schema, or CI selection: update
  [M1 tests and fixtures](radiation-m1/tests-and-fixtures.md),
  `docs/raw/Radiation_unit_tests.md`, `.github/run_tests.sh`,
  `.github/actions/run_m1/action.yml`,
  `.github/actions/m1-code-coverage/action.yml`,
  `.github/radiation-testdata-ref`, and
  `.github/prepare_m1_fixtures.sh`, together with the matching fixture
  metadata or CI action.

## Drift Risks

- Generic M1 HLL transport is outside the neutrino API. Separate diffusion is
  a public optional helper, but it is not part of the canonical neutrino
  four-point transport route.
- Unit tests establish unit and invariant behavior only; they are not
  cross-code continuum or Cactus host-integration evidence.

## Do Not Duplicate

Keep equations and per-function documentation in the installed headers and
source. Keep the complete API/validation boundary in the integration contract,
the implementation map in the traceability document, and test/fixture details
in the tests-and-fixtures leaf. This page is for edit routing.
