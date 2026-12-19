# Radiation M1 API And Build Boundary

> Public headers, private helpers and source selection for the Radiation gem. · Status: confirmed
> Up: [Radiation M1](../radiation-m1.md)

## Summary

M1 combines the Radiation sources with the NRPyLeakage material and pair
APIs in the same source tree.

## Detail

### Material API prerequisite

Run [configure](../../../configure) at the repository root. Use the configured
include directory so feature switches and declarations match the library.
The build expands the [NEPS coefficients](../../../tools/neps/README.md)
with Python 3 and its standard `lzma` module in both HDF5 modes.
The private scattering table stays in the build directory.

Evidence (descriptive behavior): `configure::NEPS_TABLE` and `tools/neps/emit_tables.py::write_tables`.

The provider consumes `ghl_nrpyleakage_material.h` and
`ghl_nrpyleakage_legacy_rates.h`. The pair kernel uses
`ghl_pair_forward_blocking.h` and `ghl_pair_number_source.h`.

Evidence (scientific/interface requirement): `ghl_m1_neutrino_rate_backend.c::NRPyLeakage_compute_prepared_material_rates_v1`; corroboration: `ghl_m1_neutrino_pair_source.c::ghl_pair_forward_factors`.

### Installed public headers

`GRHayL/include/make.code.defn` installs these Radiation-facing headers:

| Header | Role |
| --- | --- |
| [ghl_m1.h](../../../GRHayL/include/ghl_m1.h) | M1 states, rates, closure, repair, moments, fluxes, number and lepton exchange, sources and local implicit solves. Declares endpoint transport opacities from partner densities, states or closures. |
| [ghl_m1_axial.h](../../../GRHayL/include/ghl_m1_axial.h) | Splits the axial M1 flux and computes the swept number and energy corrections for source-free transport in flat spacetime. |
| [ghl_m1_transport.h](../../../GRHayL/include/ghl_m1_transport.h) | Bounds a conservative flux correction from an admissible low-order state and checks the retained factor at the actual face. |
| [ghl_m1_stress_energy.h](../../../GRHayL/include/ghl_m1_stress_energy.h) | Computes one species' contravariant tensor, one state's covariant tensor from its closure, or the covariant sum over species. |
| [ghl_m1_time_integrator.h](../../../GRHayL/include/ghl_m1_time_integrator.h) | Optional single-species, frozen-grey E/F integration and complete number, E/F and exchange updates. |
| [ghl_m1_dense_solver.h](../../../GRHayL/include/ghl_m1_dense_solver.h) | Dense linear solves on caller-owned row-major buffers. The `_checked` functions return `ghl_error_codes_t`. The GRHayLM1 compatibility call `ghl_m1_dense_linear_solve` returns one on success and zero on failure. |
| [ghl_neutrino_rate_provider.h](../../../GRHayL/include/ghl_neutrino_rate_provider.h) | Production provider context, channel and failure policies, cache, diagnostics, initialization, and frozen cell-rate computation. |
| [ghl_radiation.h](../../../GRHayL/include/ghl_radiation.h) | Aggregate header for core, M1, provider, and legacy NRPyLeakage radiation declarations. |
| `ghl_nrpyleakage.h` | Leakage declarations and the [shared material API](#material-api-prerequisite). |

Include the axial, transport, stress-energy, dense-solver or time-integrator header
directly when calling its functions. The radiation aggregate includes
`ghl_m1.h`, the rate provider and NRPyLeakage.

Evidence (scientific/interface requirement): `GRHayL/include/make.code.defn::install_headers`; corroboration: `ghl_radiation.h`.

`ghl_m1_closure_private.h`, `ghl_m1_minerbo_root.h`,
`ghl_m1_rusanov_private.h`, `ghl_m1_utils.h`,
`ghl_m1_neutrino_implicit.h`,
`ghl_m1_neutrino_rate_backend.h`, `ghl_m1_neutrino_spectral_solve.h`, and
`ghl_neutrino_rate_provider_private.h` are private build inputs listed through
`INCS`; they are not installed as public headers.

The installed `ghl_radiation.h` and `ghl_neutrino_rate_provider.h` headers
leave the tabulated-EOS includes to their callers. Code that needs the
tabulated-EOS API includes `ghl_nrpyeos_tabulated.h` explicitly.

### Compiled source lists

`GRHayL/make.code.defn` includes the `Radiation` gem. The shared manifest
`GRHayL/Radiation/make.code.defn` contains the shared closure, moments,
source-geometry, wave-speed, prepared-face transport, `Jthick`, diffusion,
stress-energy, diagnostics, Newton, and utility implementations used by the
neutrino path.

The nested manifest `GRHayL/Radiation/Neutrinos/make.code.defn` contains the
provider, rate validation, repair, number flux, pointwise five-component
Rusanov wrapper, source, lepton-exchange, and local implicit-solve files.
For endpoint opacity, choose the call by the radiation moments it needs.
The [interaction closures](neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces)
describe the number-density and full-state interfaces and when to use each.

The canonical four-point/prepared-face transport implementation, including
both four-point APIs and its private five-component low-flux wrapper, is
compiled by the shared Radiation manifest from
`GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c`. That wrapper accepts
the prepared volume-weighted operands and retains M1 error and publication
behavior. It calls the unit-agnostic component-wise scalar arithmetic in
`GRHayL/Radiation/ghl_calculate_Rusanov_flux.c` directly through the private
`ghl_rusanov_candidate_finite` helper declared in
[`ghl_m1_rusanov_private.h`](../../../GRHayL/Radiation/ghl_m1_rusanov_private.h).
The public `ghl_calculate_Rusanov_flux` wrapper shares this arithmetic and
accepts undensitized operands.
Both `ghl_calculate_Rusanov_flux` and the typed M1 wrapper
`ghl_m1_compute_rusanov_flux` are Radiation-owned operations declared in
`ghl_m1.h`: the unit-agnostic helper applies a caller-supplied interface
speed componentwise without densitization, while
`ghl_m1_compute_rusanov_flux` builds the symmetric M1 E/F_i Rusanov flux
from caller-supplied physical fluxes on the same boundary. Neither is part
of Flux_Source. The Flux_Source `ghl_calculate_HLLE_fluxes_*` GRMHD fluxes
are separate Flux_Source-owned operations generated by
`GRHayL/Flux_Source/generate_flux_source.py`; they consume Valencia states
and HLLE wave-speed checks, do not consume M1 radiation states, and share no
implementation with the Radiation Rusanov helpers.

The [material backend](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
uses the [prepared rate interfaces](#material-api-prerequisite).
The [rate provider](rate-provider-contract.md) converts units, selects
the eligible absorption slope and groups the heavy species. Separate
neutrino sources implement [grey pair exchange](neutrino-pair-source-model.md),
[NEPS and collision derivatives](neutrino-interaction-closures.md) and the
[time integrators](neutrino-interaction-closures.md#optional-frozen-rate-local-integrators).
The [scattering tables](../../architecture/generated-boundaries.md#neutrino-scattering-tables)
are private compile-time inputs.

### Ownership and call boundary

- The rate provider owns EOS/table lookup, channel policy, caching, unit
  conversion, and validation. It publishes frozen
  `ghl_m1_neutrino_rates` bundles.
- M1 pointwise kernels consume the frozen bundle and do not perform an EOS
  lookup. They operate on undensitized states and leave host mesh/storage
  policy to the caller.
- The EOS and rate assembly functions in `ghl_m1_neutrino_rate_backend.h`
  are private. The shared material, composition and medium types are public.
- The legacy leakage APIs retain their existing opacity, luminosity,
  optical-depth, and GRMHD source contracts.

### Production boundary

Only the files listed by the active make manifests define the supported
production build surface described here. The neutrino M1 implementation has one
primary pointwise numerical path: metric light-cone speeds, the squared-ratio
`E^2(1-epsilon)/F^2` realizability rescale, the full four-dimensional closure,
and four-point blended Rusanov transport without a separate diffusion
correction. The public `Jthick` and diffusion functions are separate optional
helpers and are not selected by that canonical transport operation. A finite
full-four-dimensional closure candidate that fails the
pressure or Eulerian covariance positivity check is replaced by the built-in Eulerian Minerbo admissibility
fallback and marked in the returned closure; this is not a user-selectable
alternative. The [local implicit solver](m1-implicit-newton-and-failure-policy.md)
handles source integration. The host owns mesh traversal, reconstruction,
boundaries, scheduling, AMR, matter recovery and final application of the
coupled increments. See [GRHayLib](../../implementations/grhaylib-cactus-build.md)
for how Cactus compiles these sources.

## Sources

- [Installed header list](../../../GRHayL/include/make.code.defn)
- [GRHayL modules](../../../GRHayL/make.code.defn)
- [Shared M1 sources](../../../GRHayL/Radiation/make.code.defn)
- [Neutrino M1 sources](../../../GRHayL/Radiation/Neutrinos/make.code.defn)
- [Branch build instructions](../../../README.md#building-m1-radiation-transport)
- [Archived comparison driver](../../../Unit_Tests/unit_test_m1_archived_interactions.c)
- [Standalone build](../../../configure) and [private table expansion](../../../tools/neps/emit_tables.py)
- [M1 states](../../../GRHayL/include/ghl_m1.h)
- [Material backend](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
- [Paired sources](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_source.c)
- [Radiation declarations](../../../GRHayL/include/ghl_radiation.h)
- [Four-point flux](../../../GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c)
- [Scalar Rusanov arithmetic](../../../GRHayL/Radiation/ghl_calculate_Rusanov_flux.c)
- [Closure decomposition](../../../GRHayL/Radiation/ghl_m1_closure_decomposition_diagnostic.c)
- [Stress-energy tensor](../../../GRHayL/Radiation/ghl_m1_stress_energy.c)
- [Moment diagnostics](../../../GRHayL/Radiation/ghl_m1_diagnostics.c)

## See Also

- See also: [M1 public functions](m1-public-api-quick-reference.md)
- Validated by: [M1 tests and fixtures](tests-and-fixtures.md)
