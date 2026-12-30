# M1 diagnostics and verification boundary

Diagnostics in the current Radiation M1 implementation describe local
numerical decisions and failures. They are essential for interpreting a
downstream run, but they are not a substitute for a mesh-level verification
campaign.

Shared diagnostic structures and flags are declared in
[`ghl_m1_core.h`](../../../GRHayL/include/ghl_m1_core.h). The source paths that update
them are included by
[`Radiation/make.code.defn`](../../../GRHayL/Radiation/make.code.defn) and
[`Radiation/Neutrinos/make.code.defn`](../../../GRHayL/Radiation/Neutrinos/make.code.defn).

## Transport diagnostics

[`ghl_m1_four_point_transport_diagnostics`](../../../GRHayL/include/ghl_m1_flux.h) reports, for the five components in
`{N,E,Fx,Fy,Fz}`:

- the componentwise limiter `phi`;
- the componentwise sawtooth decision;
- the common face opacity-suppression factor; and
- the maximum adjacent speed used by the Rusanov low flux.

These fields explain why a face was closer to the centered high flux or the
Rusanov low flux. They do not report a closure solve, a global CFL condition,
or a continuum error estimate. The implementation is
[`ghl_m1_four_point_blended_rusanov.c`](../../../GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c).

## Closure and diffusion diagnostics

The shared `ghl_m1_diagnostics` record can carry the closure reduced flux,
root residual, root iteration count and status, squared Eulerian flux factor,
Minerbo factor, realizability-repair flag, `Jthick` validity, and optional diffusion
blend factors. The returned `comoving_minerbo` flag identifies the default
fluid-frame closure. The `four_point_compatibility` flag is true for that
closure and the original interpolation. Only the Eulerian fallback of the
original interpolation sets it to false.

The optional diffusion helper reports its blend factor when requested. A
no-op caused by a thin optical depth, invalid thick-limit scalar, or invalid
face velocity is not evidence that the canonical four-point transport was
used; the host must know which operation it called.

## Source and solver diagnostics

`ghl_m1_neutrino_source_diagnostics` records the selected source path, whether
a closure fallback was observed, terminal no-update status, and nested
implicit-solver diagnostics. The latter include:

- Newton iteration count;
- line-search backtracks;
- fallback substep count and whether substepping was used;
- maximum and weighted residual norms; and
- solution-path flags for convergence, projection, backtracking, closure
  fallback, substepping, endpoint acceptance, or terminal failure.

`ghl_m1_neutrino_diagnostics` additionally records provider/rate failures,
source convergence and terminal fallback counts, hard source failures,
number and E/F repair counts, limiter reductions, post-update mean-energy
checks, accumulated repair magnitudes, and accepted rate-product underflow
events. Initialize caller-owned diagnostics with
`ghl_m1_neutrino_diagnostics_initialize` before first use.

Diagnostics do not turn an invalid candidate into a valid candidate. Source
and pair outputs remain transactional: on hard failure or terminal no-update,
the source base and zero exchange packet are retained while the applicable
failure/path counters are updated. After required pointer validation, a hard
pair failure increments `source_failures` exactly once per species from the
caller’s pre-call accumulator; a terminal no-update increments
`source_terminal_fallbacks` exactly once per species instead. Other caller-owned
neutrino diagnostic fields remain unchanged on an aborted pair transaction, and
partial independent or pair-stage source diagnostics are not published. A
successful active pair update retains the independent-stage diagnostics and
adds exactly one `source_converged` count per species for the paired E/F stage.
When all pair fields are inactive, the paired entry point remains equivalent to
the independent single-species route.

For the [optional frozen-rate methods](neutrino-interaction-closures.md#optional-frozen-rate-local-integrators),
inspect attempted, accepted and rejected steps even on failure.
`projection_observed` records Newton trial projection.
`closure_fallback_observed` includes rejected trials. ROS2-W counts
substeps and leaves `newton_iterations` and `largest_accepted_error`
at zero because it performs neither Newton solves nor error estimation.

Evidence (descriptive behavior): `ghl_m1_time_integrator.h::ghl_m1_time_integrator_diagnostics`; corroboration: `ghl_m1_neutrino_time_integrator.c::ghl_m1_time_integrator_evolve_source_ros2`.

## Scattering diagnostics

The two heavy-flavor omission flags answer different questions.

- The [provider](rate-provider-contract.md#inelastic-scattering-on-electrons-and-positrons)
  sets `heavy_inelastic_omitted` when material electron degeneracy
  excludes the requested heavy channel. Check `active_channel_mask` for
  the channels exported with the rates.
- A subsequent [coefficient evaluation](neutrino-interaction-closures.md#inelastic-neutrinoelectron-and-positron-scattering)
  can set `omitted_outside_radiation_domain` when the trial radiation
  state lies outside the lookup domain. `momentum_bound_applied` records
  a lower bound on drag during cooling.

Evidence (descriptive behavior): `ghl_neutrino_rate_provider.c::heavy_inelastic_omitted`; corroboration: `ghl_m1_neutrino_inelastic.c::evaluate_coefficients`.

## Local test inventory

Use the [test and fixture guide](tests-and-fixtures.md) for runner
selection, comparison inputs and the behavior each executable exercises.
The [unit-test catalog](../../tests/unit-test-catalog.md#radiation-m1-tests)
indexes the drivers by file.

## What the evidence establishes

These tests provide local evidence for closure/realizability, physical and
Rusanov transport, four-point blending, optional diffusion, rate-provider
validation, finite-difference Jacobians, source endpoints, and error paths.
Stored pointwise and prepared-face comparisons validate the corresponding
discrete operations and their input/output conventions.

They do not by themselves establish:

- a complete finite-volume mesh evolution or stable global timestep policy;
- AMR, boundaries, refluxing, reconstruction, or framework integration;
- continuum convergence or physical validation against a production transport
  code;
- a successful remote CI run merely because a workflow selects these tests; or
- line/branch coverage without inspecting actual execution artifacts.

For the stored THC_M1 comparisons, the tests read reference values and
compute the GRHayL result locally. [Interaction replays](tests-and-fixtures.md#neutrino-interaction-reference-replays)
use separate material and spectral references.

## Verification practice for downstream hosts

When integrating a host, retain the local diagnostics and record the selected
transport/source path, metric and volume convention, rate-provider status,
repair budgets, limiter reductions, endpoint failures, and terminal no-update
events. Add host-level tests for stencil assembly, volume preparation, flux
divergence, species pairing, common limiting, matter recovery, and stage
ordering. Those checks are outside the shipped GRHayL unit-test boundary and
must not be implied by a passing local executable.

## Sources

- [Shared diagnostics](../../../GRHayL/include/ghl_m1_core.h)
- [Provider diagnostics](../../../GRHayL/include/ghl_neutrino_rate_provider.h) and [channel publication](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c)
- [Scattering coefficients](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.c)
- [Time integration diagnostics](../../../GRHayL/include/ghl_m1_time_integrator.h) and [implementation](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_time_integrator.c)
