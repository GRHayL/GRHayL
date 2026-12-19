# Neutral-current transport recoil and weak magnetism

The momentum-dependent neutral-current recoil mode interpolates
free-nucleon transport corrections with momentum-dependent form factors in
shared NRPyLeakage microphysics. M1 consumes the corrected material
coefficients. Its transported closure keeps the recoil-corrected component
at the material spectrum and scales the separate point-target contribution.

See [free-nucleon recoil and weak magnetism](../../wiki/gems/neutrinos/optional-interaction-physics.md#free-nucleon-recoil-and-weak-magnetism)
for the scattering model. This correction changes opacity without evolving
the neutrino energy distribution.

NRPyLeakage callers opt in through `ghl_nrpyleakage_config.nc_recoil`.
The M1 provider selects recoil in recoil-enabled builds and accepts
`ghl_nrpyleakage_medium.disable_nc_recoil` as an override.
