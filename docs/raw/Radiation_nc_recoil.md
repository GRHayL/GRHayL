# Neutral-current transport recoil and weak magnetism

The momentum-dependent neutral-current recoil mode interpolates
free-nucleon transport corrections with momentum-dependent form factors in
shared NRPyLeakage microphysics. M1 consumes the corrected material
coefficients. Its transported closure scales the stored scattering opacity
by the squared ratio of transported to equilibrium mean energy.

See [the canonical model, domain, configuration and validation contract](../../GRHayL/Neutrinos/NRPyLeakage/NC_RECOIL.md).
This is an opacity correction, not an inelastic energy-transfer operator.

NRPyLeakage callers opt in through `ghl_nrpyleakage_config.nc_recoil`.
The M1 provider selects recoil in recoil-enabled builds and accepts
`ghl_nrpyleakage_medium.disable_nc_recoil` as an override.
