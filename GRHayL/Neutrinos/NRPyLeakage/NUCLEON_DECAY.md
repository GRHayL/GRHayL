# Optional nucleon decay and inverse decay

Set `ghl_nrpyleakage_medium.use_decay=true` and pass it to the leakage
`*_with_medium` functions, or set the same field on the M1 rate-provider context
or raw thermo state. Zero initialization disables decay; historical leakage
entry points retain their original results. M1 and leakage call the same
NRPyLeakage implementation, including material and neutrino-blocked emission.
All translation units must retain consistent existing mass/WM build options.

The option adds `n -> p + e- + anue` and `p -> n + e+ + nue` and their
three-particle inverse reactions in the constant-gap elastic approximation.
The prepared reaction gap and paired free-nucleon response factors are shared
with ordinary capture. With medium switches disabled, this retains the existing
inferred gap `muhat-T*(eta_n-eta_p)`; it does not silently substitute a vacuum
mass gap. Explicit `dU` and `dm_eff` inputs use the existing availability,
convention and state-matching contract. Decay does not require inventing either
input from an EOS chemical potential.

For neutrinos (`s=+1`) or antineutrinos (`s=-1`), the decay lepton has
`L=-E_nu-s*q`. The finite interval is `0<E_nu<-s*q-m_e` when its upper end is
positive. The phase is `L*sqrt((L-m_e)*(L+m_e))`. Emission uses the emitted-lepton
vacancy and inverse decay its occupation; neutrino-blocked emission also uses
`1-f_nu`. The forward/reverse nucleon factors enforce the spectral detailed-balance
ratio. Capture and decay occupy disjoint lepton-energy branches. No
charged-current weak-magnetism factor is applied to decay, consistent with the
available NuRates prescription; the capture correction remains unchanged.

The private helper `nrpyl_cc_decay_moments` integrates dimensionless number and
energy moments with 16-node Gauss-Legendre panels and a squared coordinate near
the upper endpoint. Callers supply their existing powers of temperature,
normalization, populations and units. Absorption remains ordinary in leakage;
the M1 backend retains stimulated extinction from material emission divided by
its equilibrium moments. Decay adds no transported energy groups or EOS calls.
`use_decay` is part of the provider cache key.

`use_decay` combined with the existing cold-free-target recoil phase prescription
is rejected with `ghl_error_nrpyleakage_medium_invalid`: an elastic three-body
decay is not that two-body model. Existing explicit-medium invalid/unavailable
errors and unresolved susceptibility/end-point restrictions are retained.
The dimensionless interval/panel-count guards reject unrepresentable or excessive
inputs and preserve public outputs on errors.

See `nucleon_decay_validation/` in the enclosing workspace for reproducible
analytical/NuRates comparisons, original/off/on leakage and M1 results, figures,
measured cost and the distinction between prescribed inputs, archived EOS points,
and unvalidated production microscopic-EOS interpolation.
