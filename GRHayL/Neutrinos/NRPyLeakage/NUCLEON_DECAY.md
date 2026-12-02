# Optional nucleon decay and inverse decay

Set `ghl_nrpyleakage_medium.use_decay=true` and pass it to the leakage
`*_with_medium` functions, or set the same field on the M1 rate-provider context
or raw thermo state. Zero initialization disables decay; historical leakage
entry points retain their original results. M1 and leakage call the same
NRPyLeakage implementation, including material and neutrino-blocked emission.

The option adds `n -> p + e- + anue` and `p -> n + e+ + nue` and their
three-particle inverse reactions in the constant-gap elastic approximation.
The prepared reaction gap and paired free-nucleon response factors are shared
with ordinary capture. The EOS determines the inferred gap
`muhat-T*(eta_n-eta_p)`.

For neutrinos (`s=+1`) or antineutrinos (`s=-1`), the decay lepton has
`L=-E_nu-s*q`. The finite interval is `0<E_nu<-s*q-m_e` when its upper end is
positive. The phase is `L*sqrt((L-m_e)*(L+m_e))`. Emission uses the emitted-lepton
vacancy and inverse decay its occupation; neutrino-blocked emission also uses
`1-f_nu`. The forward/reverse nucleon factors enforce the spectral detailed-balance
ratio. Capture and decay occupy disjoint lepton-energy branches. No
weak-magnetism factor is applied to decay, consistent with the available NuRates
prescription.

The scalar rule uses 16-node Gauss-Legendre panels and a squared coordinate
near the upper endpoint. For scalar decay, combined
leakage and luminosity calls share the forward and inverse traversal, and the
M1 rate kernel also accumulates unblocked material emission at those nodes.
The paired evaluator shares phase space and the exponentials for complementary
Fermi occupations. It uses the single-direction logarithmic evaluator for
extreme tails and keeps the dilute inverse normalization. Callers supply the
temperature powers, normalization, populations and units. Absorption remains
ordinary in leakage. The M1 backend retains stimulated extinction from
material emission divided by its equilibrium moments.
`use_decay` is part of the provider cache key.

Standalone opacities, combined leakage, and luminosity calls use the same
scalar inverse-decay dispatcher. It can use eight Gauss-Legendre nodes per
panel through the glibc x86-64 AVX2 vector math path. The library detects AVX2
at runtime and uses this path for scalar decay from 0.1 to 50 MeV,
a dimensionless window no wider than 80, a panel step no larger than 2, and
ordinary FD occupations. The lepton and neutrino FD arguments must stay
within ±256 over the window, and inverse decay must have `eta_nu >= -40`.
The existing scalar 16-node rule handles other states, platforms, and M1
material emission. Define `NRPYL_DISABLE_DECAY_AVX2` consistently when
building the library to select the scalar rule on all hardware.

The dimensionless interval/panel-count guards reject unrepresentable or excessive
inputs and preserve public outputs on errors.

See `nucleon_decay_validation/` in the enclosing workspace for reproducible
analytical/NuRates comparisons, original/off/on leakage and M1 results, figures,
measured cost and the distinction between prescribed inputs, archived EOS points,
and unvalidated production microscopic-EOS interpolation.
