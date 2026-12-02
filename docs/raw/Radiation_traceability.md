# Radiation M1 Traceability

This page records only repository-local implementation evidence. A
declaration is part of the production surface only when its implementation is
listed by an active make manifest. A test is evidence for the behavior it
actually exercises; it is not evidence of a complete host evolution or
physical validation.

## Production boundary

The shared M1 implementation is listed in
`GRHayL/Radiation/make.code.defn`. The neutrino implementation is listed in
`GRHayL/Radiation/Neutrinos/make.code.defn`. The installed declarations are in
`GRHayL/include/ghl_m1.h` and `GRHayL/include/ghl_radiation.h`.

The canonical M1 production surfaces are:

| Public surface | Implementation | Contract |
| --- | --- | --- |
| `ghl_m1_compute_closure_with_primitives` and its Minerbo helpers | `GRHayL/Radiation/ghl_m1_closure.c` and `GRHayL/Radiation/ghl_m1_utils.h` | Primary direct four-dimensional closure; every published tensor obeys the radiation trace identity. Finite candidates failing pressure or Eulerian covariance positivity and invalid exact-zero-flux tensors use a flagged Eulerian Minerbo admissibility fallback. |
| `ghl_m1_compute_neutrino_four_point_transport_flux` and its limiter, opacity, and blend helpers | `GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c` | Canonical four-point host-prepared face operation; metric light-cone speeds; `{N,E,Fx,Fy,Fz}`; exactly-once face densitization; no separate diffusion correction. |
| `ghl_m1_solve_neutrino_source_update` and `ghl_m1_try_neutrino_explicit_thin_update` | `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_source_update.c` and the existing neutrino source/implicit files | Frozen-input, transactional source update; transport state is the source base; existing finite-difference/Newton implicit solver; separate total-number and charged-current exchange. |
| `ghl_m1_solve_neutrino_pair_source_update` | `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_source.c` | Independent charged-current/scattering stage followed by a shared electron-pair number reaction and grey E/F solve; equal pair number increments, zero pair electron-fraction exchange, and atomic two-species publication. The approximation is specified in [the pair source model](Radiation_pair_source_model.md). |
| `ghl_m1_compute_neutrino_collision_rhs` | `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_collision_rhs.c` | Simultaneous trial-state ordinary and pair RHS for three species; equal pair number reactions, separate charged-current lepton source, exact negative matter partners, and atomic publication. No timestep, lapse or densitization is applied. |
| `ghl_m1_compute_neutrino_transport_opacities` | `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_transport_opacity.c` | Endpoint opacity from scalar coefficients and partner number densities for plasmon decay and bremsstrahlung. Electron–positron annihilation contributes zero energy extinction even with an occupied partner. |
| `ghl_neutrino_rate_provider_initialize_nrpyleakage` and `ghl_neutrino_rate_provider_compute_cell` | `GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c`, private `ghl_m1_neutrino_rate_backend.c`, and `ghl_m1_nrpyleakage_kernel.c` | Production table-backed NRPyLeakage rates with separated electron pair number/energy emissivities, aggregate heavy-flavor rates, stable finite-tail evaluation, positive equilibrium targets before detailed-balance division, and final bundle validation. The adapter consumes the NRPyLeakage-owned installed inline blocking, beta-moment, reaction-shift, and bremsstrahlung helpers; it does not copy those formulas. |
| Prepared-transport low-flux wrapper | Private `ghl_m1_compute_neutrino_four_point_rusanov_flux` in `GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c` | Componentwise Rusanov wrapper for the volume-weighted operands of the prepared four-point face operation; it remains private because its operand units differ from the undensitized component-wise helper. It shares the unit-agnostic scalar arithmetic in `GRHayL/Radiation/ghl_calculate_Rusanov_flux.c` declared in `ghl_m1.h`, with inline arithmetic in private `GRHayL/Radiation/ghl_m1_rusanov_private.h`. |

Other source files present under `GRHayL/Radiation/` are not production code
unless their manifest lists them. In particular, a parked or diagnostic file
does not become a public implementation merely because a declaration exists.

The optional `ghl_m1_time_integrator_evolve_EF` and
`ghl_m1_time_integrator_evolve_source` operations are implemented in
`GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_time_integrator.c`, declared in the
installed `ghl_m1_time_integrator.h`, and built by the existing Neutrinos
manifest. The complete-source operation adds stage-consistent N and physical
exchange to the same frozen-grey BE/SDIRK2 methods; it does not change the
ordinary dispatcher or host schedule. See
[the complete-source contract](Radiation_source_integration.md).

## Claim boundary

The current evidence supports the listed installed API operations. It does not
support claims about a particular grid framework, schedule, AMR
implementation, production downstream host, or full-evolution equivalence. It
also does not turn a table-backed or table-free client check into physical
validation; downstream consumers own any such campaign.

## NRPyLeakage/M1 helper boundary

The private M1 adapter includes the shared NRPyLeakage-owned headers:

- `GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h`
- `GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h`
- `GRHayL/Radiation/Neutrinos/make.code.defn`
- `GRHayL/Radiation/Neutrinos/ghl_m1_nrpyleakage_kernel.c`

The helper implementations remain NRPyLeakage-owned and are installed through
`GRHayL/include/make.code.defn`; Radiation uses that shared header boundary.
The public helper paths are symlinks to upstream's canonical NRPyLeakage
headers; installation copies their contents. Upstream's blocking evaluator
normalizes interpolation roundoff internally. The M1 adapter uses a private
normalizer with the same envelope rather than depending on the removed
standalone leakage helper. The M1 rate bundle remains tau-free. In
particular, NRPyLeakage optical-depth suppression, leakage luminosity/source
assembly, and legacy leakage finite-output fallback policies remain outside
the M1 adapter; M1 retains its own validation and provider recovery contract.

## Heavy-flavor inelastic electron/positron scattering

- Contract: [optional heavy inelastic model](Radiation_heavy_inelastic_scattering.md).
- Runtime: `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.c`,
  provider/channel selection, trial source and coupled spectral source solve.
- Integration proof: `Unit_Tests/unit_test_m1_heavy_inelastic.c`.
- Independent microscopic reference: `Unit_Tests/neps_reference/`.
- The heavy-flavor benchmark compares enabled and disabled M1 calls using public NRPyLeakage time as the denominator. [Timings and limitations](../../wiki/gems/neutrinos/interaction-development-decisions.md#heavy-lepton-inelastic-scattering-on-electrons-and-positrons)
