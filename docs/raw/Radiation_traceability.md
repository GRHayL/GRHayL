# Radiation M1 Traceability

This page maps installed operations to their implementations and tests.

## Production boundary

The shared M1 implementation is listed in
`GRHayL/Radiation/make.code.defn`. The neutrino implementation is listed in
`GRHayL/Radiation/Neutrinos/make.code.defn`. The installed declarations are in
`GRHayL/include/ghl_m1.h` and `GRHayL/include/ghl_radiation.h`.

The canonical M1 production surfaces are:

| Public surface | Implementation | Contract |
| --- | --- | --- |
| `ghl_m1_compute_closure_with_primitives` and its Minerbo helpers | `GRHayL/Radiation/ghl_m1_closure.c` and `GRHayL/Radiation/ghl_m1_comoving_minerbo.h` | Fluid-frame Minerbo by default. The solver checks the radiation trace and pressure and covariance positivity. Only the original interpolation can return the Eulerian fallback. |
| `ghl_m1_compute_neutrino_four_point_transport_flux` and its limiter, opacity, and blend helpers | `GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c` | Canonical four-point host-prepared face operation; metric light-cone speeds; `{N,E,Fx,Fy,Fz}`; exactly-once face densitization; no separate diffusion correction. |
| `ghl_m1_solve_neutrino_source_update` and `ghl_m1_try_neutrino_explicit_thin_update` | `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_source_update.c` and the existing neutrino source/implicit files | Frozen-input, transactional source update; transport state is the source base; existing finite-difference/Newton implicit solver; separate total-number and charged-current exchange. |
| `ghl_m1_solve_neutrino_pair_source_update` | `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_source.c` | Independent charged-current/scattering stage followed by a shared electron-pair number reaction and grey E/F solve; equal pair number increments, zero pair electron-fraction exchange, and atomic two-species publication. The approximation is specified in [the pair source model](Radiation_pair_source_model.md). |
| `ghl_m1_compute_neutrino_collision_rhs` | `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_collision_rhs.c` | Simultaneous trial-state ordinary and pair RHS for three species; equal pair number reactions, separate charged-current lepton source, exact negative matter partners, and atomic publication. No timestep, lapse or densitization is applied. |
| `ghl_m1_compute_neutrino_transport_opacities` | `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_transport_opacity.c` | Endpoint opacity from scalar coefficients and partner number densities for plasmon decay and bremsstrahlung. Electron–positron annihilation contributes zero energy extinction even with an occupied partner. |
| `ghl_neutrino_rate_provider_initialize_nrpyleakage` and `ghl_neutrino_rate_provider_compute_cell` | `GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c`, private `ghl_m1_neutrino_rate_backend.c`, and `ghl_nrpyleakage_material.h` | Production table-backed NRPyLeakage rates with separated electron pair number/energy emissivities, aggregate heavy-flavor rates, stable finite-tail evaluation, positive equilibrium targets before detailed-balance division, and final bundle validation. The adapter obtains these rates from the prepared material API. |
| Prepared-transport low-flux wrapper | Private `ghl_m1_compute_neutrino_four_point_rusanov_flux` in `GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c` | Componentwise Rusanov wrapper for the volume-weighted operands of the prepared four-point face operation; it remains private because its operand units differ from the undensitized component-wise helper. It shares the unit-agnostic scalar arithmetic in `GRHayL/Radiation/ghl_calculate_Rusanov_flux.c` declared in `ghl_m1.h`, with inline arithmetic in private `GRHayL/Radiation/ghl_m1_rusanov_private.h`. |

The optional `ghl_m1_time_integrator_evolve_EF` and
`ghl_m1_time_integrator_evolve_source` operations are implemented in
`GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_time_integrator.c`, declared in the
installed `ghl_m1_time_integrator.h`, and built by the existing Neutrinos
manifest. The complete-source operation adds stage-consistent N and physical
exchange to the same frozen-grey BE/SDIRK2 methods; it does not change the
ordinary dispatcher or host schedule. See
[the complete-source contract](Radiation_source_integration.md).

## Claim boundary

Pointwise tests cover the library operations listed above. Host scheduling,
mesh refinement and full-evolution validation belong to the calling code.

## NRPyLeakage/M1 helper boundary

The M1 rate provider uses `ghl_nrpyleakage_material.h` for local material
rates. Optical-depth suppression and leakage luminosities remain in
NRPyLeakage. M1 validates the rate bundle and handles provider recovery.

The [header manifest](../../GRHayL/include/make.code.defn) distinguishes
installed interfaces from shared private arithmetic, blocking and pair
number helpers. The residual and Jacobian test adapters live in
[the test helpers](../../Unit_Tests/m1_helpers/m1_neutrino_helpers.h).
The implicit kernels remain in `GRHayL/Radiation/Neutrinos/`.

## Heavy-flavor inelastic electron/positron scattering

- Contract: [optional heavy inelastic model](Radiation_heavy_inelastic_scattering.md).
- Runtime: `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.c`,
  provider/channel selection, trial source and coupled spectral source solve.
- Integration proof: `Unit_Tests/unit_test_m1_heavy_inelastic.c`.
- Independent microscopic reference: `Unit_Tests/neps_reference/`.
