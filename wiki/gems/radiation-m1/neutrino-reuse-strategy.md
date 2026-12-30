# Neutrino Reuse Strategy

## Shared radiation kernels

Closure, realizability repair, moments, geometry, wave speeds, stress-energy
and Newton iteration use the shared Radiation implementation. The shared
four-point flux accepts both pointwise and caller-weighted face data.
[Host responsibilities](host-integration-and-downstream.md) describes the
stencil, volume weights and coupled limiter.

## Neutrino rates and sources

The neutrino routines add the number current, species-dependent reactions
and electron-lepton exchange. The [rate provider](rate-provider-contract.md)
evaluates the EOS and material coefficients. The local source solve takes
frozen material data and updates radiation moments without changing the
host fluid. See the [implicit solve](m1-implicit-newton-and-failure-policy.md)
for convergence and failure handling.

## Ground Truth

- [`GRHayL/include/ghl_neutrino_rate_provider.h`](../../../GRHayL/include/ghl_neutrino_rate_provider.h)
- [`GRHayL/Radiation/Neutrinos/make.code.defn`](../../../GRHayL/Radiation/Neutrinos/make.code.defn)
- [`GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c`](../../../GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c)
- [`GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rusanov_flux.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rusanov_flux.c)
- [`GRHayL/Radiation/ghl_calculate_Rusanov_flux.c`](../../../GRHayL/Radiation/ghl_calculate_Rusanov_flux.c)
- [`GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c`](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c)
- [`docs/raw/Radiation_integration_contract.md`](../../../docs/raw/Radiation_integration_contract.md)
