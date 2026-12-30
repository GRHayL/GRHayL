# Grey electron-flavor pair collision model

`ghl_m1_solve_neutrino_pair_source_update` receives the electron neutrino and
antineutrino states together, in `{nue, anue}` order. It remains a pointwise library
operation: metric, matter primitives, and provider coefficients are frozen for
the stage. The host supplies the transport-predicted states and owns matter
recovery and final publication.

Electron–positron annihilation emits one νₑ and one ν̄ₑ. Inverse plasmon decay and bremsstrahlung can remove pairs, absorb energy and damp comoving flux. Set `provider.medium.pair_inverse` before obtaining rates. Their separate veto flags suppress the corresponding losses. `ghl_pair_inverse_off` disables both losses. The grey M1 inverse annihilation option is independent. See `ghl_nrpyleakage_medium.h` for the selectors and defaults.

## Provider coefficients

Electron-flavor `eta_N`, `eta_E`, `kappa_a_N`, `kappa_a_E`, and `kappa_s`
describe the independent charged-current and scattering operator. Pair,
plasmon, and bremsstrahlung emission is supplied separately in
`eta_N_pair[c]` and `eta_E_pair[c]`. The number emissivity for a given process
must be the same for both members of the pair. The energy emissivities may
differ. Existing `n_eq` and `J_eq` are the comoving equilibrium targets.
Callers constructing bundles themselves must initialize the complete struct,
including zero process arrays when those channels are absent. Existing callers
using aggregate electron pair rates must migrate; this changes the public
rate struct's size and requires rebuilding consumers.

The production provider retains the raw number and energy emissivities. It
does not force the emitted mean energy `eta_E_pair/eta_N_pair` to equal the
equilibrium mean energy `J_eq/n_eq`. These are different spectral averages.
Test-local reference support supplies synthetic, symmetric pair-number
emission and remains a test model, not a weak-interaction prescription.

The lumped heavy-flavor species continues to use its existing aggregate
approximation. Its state is already summed over the four heavy flavors and
has zero electron-lepton weight; callers must not apply another multiplicity.

## Grey M1 options

Set `provider.medium.m1_inverse_annihilation` to include a grey reciprocal
loss for the selected electron-flavor annihilation channel. Set
`provider.medium.m1_brems_blocking` and clear the inverse bremsstrahlung
veto to include final-state blocking in the bremsstrahlung gain and
its inverse normalization. Both options default to false.

For bremsstrahlung the gain factor is the product over both species of
`1 - min(1,n_s/n_eq_s)*f_eq_s(E_b)`, evaluated at the spontaneous mean
energy `E_b/T = NRPyLeakage_Brems_C2/NRPyLeakage_Brems_C1`. The density
estimate follows the forward annihilation dilution convention. For an
empty partner use zero occupation. The gain recovers the spontaneous
rate in vacuum. At LTE the blocked gain contains the exponential
suppression needed to cancel the dilute partner in the inverse rate.
The provider combines these terms in logarithms. For very small
coefficients `scaled_inverse` records a common binary scaling of
the two inverse coefficients, removed when evaluating the loss.

For all selected reciprocal channels the loss uses the gain evaluated
at LTE. The instantaneous gain uses trial populations. The same energy
extinction enters the transport opacity. This approximation enforces
grey balance and omits the angular dependence of pair deposition.

## Shared number reaction

For each process let `q_c` be its common number emissivity. At the beginning
of a pair substep, compute each species' number-current normalization
`Gamma_s` from its E/F state. During that substep use `n_s = N_s/Gamma_s`.
For a reciprocal reaction with trial gain factor g and equilibrium gain factor g_eq, the net source is

```
R_c = q_c * (g - g_eq*n_e*n_a/(n_eq_e*n_eq_a)).
```

When the inverse is disabled the channel contributes only its gain. The electron–positron annihilation gain is `g_N*q_pair`, with `g_N` the product of the two final-state neutrino vacancy factors relative to LTE. The instantaneous source evaluates these factors at the trial state. The paired update freezes them for a substep. A host can supply `nu_params[s].pair_max_occupation`, an upper bound on the occupation at every energy throughout the call. Zero selects the density-based vacancy estimate. [Forward vacancy equations](../../docs/raw/NRPyLeakage_pair_rates.md#forward-annihilation-and-neutrino-vacancy)

Let `G` sum the trial gains and `A` sum the LTE gains of processes with an inverse reaction. With
`h = alpha*dt_sub` the shared Eulerian number increment solves

```
d = h * (G - A*(N_e+d)*(N_a+d)/(Gamma_e*Gamma_a*n_eq_e*n_eq_a)).
```

Use the admissible root continuous with `d=0` as `h` tends to zero. Both
species receive that same `d`; neither number is independently clipped.
Consequently the pair operator preserves `N_e-N_a` up to arithmetic
roundoff. If either configured number floor would be violated, the candidate
is rejected. Pair processes produce no matter electron-fraction increment.

Numerically, solve the equivalent quadratic for the smaller surviving
population and recover the larger one from the original number difference.
This avoids subtracting a nearly complete pair absorption increment from a much
larger initial population.

## Energy and momentum

After solving the number reaction, freeze the partner's updated comoving
number density within the E/F solve. The factor `g_s[c]` includes the chosen vacancies and energy split. Use its equilibrium value `g_eq_s[c]` in the extinction sum over enabled inverse processes.

```
K_s = (n_p_new/n_eq_p) * sum_inverse(g_eq_s[c]*eta_E_pair_s[c]/J_eq_s).
Q_s = sum_c(g_s[c]*eta_E_pair_s[c]) - K_s*J_s.
S_E_s = W*Q_s + K_s*Hn_s.
S_i_s = W*Q_s*V_i - K_s*HD_i_s.
```

These use the same comoving moments and Eulerian source projections as the
existing M1 collision operator. Both species' E/F candidates use the same
pair substep schedule. At comoving equilibrium (`n=n_eq`, `J=J_eq`, `H=0`),
all reciprocal processes balance. A forward-only channel can still emit. See the discussion of inverse annihilation in [the pair-rate model](NRPyLeakage_pair_rates.md).

This is an isotropic grey emission and absorption approximation with separate
number and energy weighting. It freezes the number-current normalizations
and partner occupancies during each respective subsolve and is first-order
in time. It is not an energy-resolved or angle-resolved annihilation kernel.
The need for joint neutrino/antineutrino information and the additional
spectral/angular modelling in annihilation are discussed in
[Foucart's moment-transport formulation](https://academic.oup.com/mnras/article/475/3/4186/4810555).
The occupancy-product and time-splitting equations above specify this
library's approximation; they are not a claim of exact equivalence to that
paper's transport scheme.

## Simultaneous trial-state RHS

`ghl_m1_compute_neutrino_collision_rhs` evaluates the ordinary and pair
operators together at one trial, without integrating either operator. It uses
the shared number reaction above with the trial `n_s=N_s/Gamma_s` and the
energy/momentum equations with the trial partner density. It returns no
timestep or geometric factors. This is the reusable physics for a host's
fully coupled nonlinear IMEX residual; the host must recover matter and refresh
microphysics at each trial. It differs from the first-order split endpoint
update above in time discretization, not in the instantaneous grey model.
Do not apply an endpoint source solve in addition to this RHS in one stage.

## Opacity supplied to transport

The host-prepared four-point face operation still receives a total transport
opacity. For an electron species, the provider's scalar `kappa_tr` now contains
only the independent absorption and scattering contribution. Add the pair
extinction from all enabled inverse pair processes when preparing the opacity.

```
kappa_transport_s = effective_kappa_tr
                  + sum_inverse(g_eq_s[c]*eta_E_pair_s[c]/J_eq_s) * (n_partner/n_eq_partner).
```

The density-only helper accepts occupied partners with annihilation enabled. Use
`ghl_m1_compute_neutrino_transport_opacities_from_states` for transported-spectrum opacities or inelastic scattering. Both interfaces use the same inverse selection.

Evaluate the partner density from the transport-stage state using
`n_partner = N_partner/(W-Hn_partner/J_partner)` and the same closure/comoving
moments as the number current. The host owns the existing cell-to-face opacity
construction. Passing scalar `kappa_tr` alone when a reciprocal pair process is active
would omit electron-flavor pair absorption from the thick-limit flux
suppression. The heavy-lepton scalar already contains its aggregate pair
contribution. Supply the completed opacity to the face operation and keep
the material `kappa_tr` in the validated rate bundle.

## Composition, exchange, and failure

The canonical paired update first advances independent charged-current and
scattering sources into temporary states, then advances the pair operator.
Charged-current lepton exchange is accumulated from the first operation.
Energy and momentum exchange are computed from the final published radiation
increments and have exactly opposite densitized matter counterparts.

`n_b_cons` is the undensitized Eulerian baryon number density, `W*rho/m_b`,
compatible with the undensitized charged-current number increment. Thus
`dYe = -dL_rad_cc/n_b_cons`. A host using a densitized baryon variable must
convert its normalization before calling this interface.

Both species' outputs are initialized to their source bases with zero exchange
packets. Validation, source solves, bounds checks, and exchange assembly must
all succeed before either candidate is published. An active pair reaction rejects a number-floor injection on either leg.
With all pair terms disabled, the independent updates retain their usual
number-floor repairs and diagnostics. The host applies a common admissible
limiter to both radiation and all matter increments before matter recovery.

Single-species source operations cannot evaluate electron-flavor pair
collisions. They reject separated pair rates and old aggregate electron
number rates containing a non-charged-current contribution. Callers must use
the paired source operation for these rates.
