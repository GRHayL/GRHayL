# Electron-flavor pair source model

Electron-flavor pair, plasmon, and bremsstrahlung emission is a coupled
`nu_e`/`anti-nu_e` operation. The current equations live in the
[pair-source contract](../../../docs/raw/Radiation_pair_source_model.md) and
the implementation is
[`ghl_m1_neutrino_pair_source.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_source.c).
This leaf explains the physical ownership and approximation; the public API
signatures remain in [`ghl_m1.h`](../../../GRHayL/include/ghl_m1.h).

## Which rates belong to the pair operator

For each electron flavor, the provider returns process-indexed fields

```text
eta_N_pair[c], eta_E_pair[c],
c in {pair, plasmon, bremsstrahlung}.
```

The number emissivity for a process is shared by `nu_e` and `anti-nu_e`; the
energy emissivity is allowed to differ. The provider preserves both raw
moments and does not impose

```text
eta_E_pair[c] / eta_N_pair[c] = J_eq / n_eq.
```

That difference matters because number and energy are separate grey moments.
An absent channel has zero process fields in the complete rate struct.
The provider leaves the reserved inverse-annihilation fields zero. The provider-side mapping is in
[`ghl_neutrino_rate_provider.c`](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c),
and the field contract is in
[`ghl_m1.h`](../../../GRHayL/include/ghl_m1.h).

The scalar electron-flavor `kappa_tr` contains the independent absorption and
scattering contribution. It is not overwritten with a partner-dependent pair
opacity. For `nu_x`, the process arrays are zero in the public bundle and its
already-summed pair/plasmon/bremsstrahlung content is represented by aggregate
scalar rates; the heavy-flavor multiplicity is already applied. See the
[provider boundary](../../../GRHayL/include/ghl_neutrino_rate_provider.h)
and [rate validation](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rates.c).

## Shared number reaction

The pair operation receives both electron-flavor states in `{nue, anue}`
order. During one pair substep, let

```text
n_s = N_s / Gamma_s
```

be the comoving number density represented by the Eulerian number state and its
M1-derived number-current normalization. For plasmon decay or bremsstrahlung with common number
emissivity `q_c`, the reaction is

```text
R_c = q_c * (1 - n_e*n_a/(n_eq_e*n_eq_a)).
```

For all channels together, let `G` sum the forward number emissivities and
`A` sum the inverse coefficients, from the enabled plasmon and bremsstrahlung losses. The annihilation vacancy multiplies only its contribution to `G`.
With `h = alpha*dt_sub`, the shared increment solves

```text
d = h * (G - A*(N_e+d)*(N_a+d)/(Gamma_e*Gamma_a*n_eq_e*n_eq_a)).
```

Clearing an inverse process removes its contribution to `A`. With all inverse losses disabled, `d=h*G`. [Runtime selection](../neutrinos/runtime-interactions.md#selecting-electron-flavor-pair-losses-and-corrections)

The admissible root is continuous with `d = 0` as `h` tends to zero. Both
species receive exactly that same increment, so the pair operator preserves
`N_e - N_a` up to arithmetic roundoff. The implementation solves the
equivalent quadratic using the smaller population when necessary to avoid
catastrophic cancellation during near-complete pair absorption. Number-floor
violations reject the candidate. A zero-duration update uses the validated
source base and leaves pair exchange zero without evaluating pair
coefficients.

These equations and the numerical stabilization are specified in
[`Radiation_pair_source_model.md`](../../../docs/raw/Radiation_pair_source_model.md#shared-number-reaction)
and implemented at
[`ghl_m1_neutrino_pair_source.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_source.c).

## Energy and momentum after number

After the shared number update, the E/F solve freezes the partner's updated comoving number density. Let `g_s[c]` be the forward energy factor for species `s`. It includes final-neutrino blocking for electron–positron annihilation when selected and equals one for the other processes. Only enabled inverse plasmon decay and bremsstrahlung enter the extinction `K_s`.

```text
K_s = (n_p_new/n_eq_p) * sum_enabled_plasmon_brems(eta_E_pair_s[c]/J_eq_s)
Q_s = sum_all_forward(g_s[c]*eta_E_pair_s[c]) - K_s*J_s
```

The existing M1 source projection then gives

```text
S_E_s = W*Q_s + K_s*H_n_s
S_i_s = W*Q_s*V_i - K_s*H_i_s.
```

At paired comoving equilibrium, the reciprocal plasmon and bremsstrahlung sources balance when enabled. Annihilation still emits number and energy there. Its inverse reaction contributes zero to `K_s`, so it supplies no comoving drag or annihilation heating of matter. [Reason for omitting inverse annihilation](../neutrinos/reference-agreement.md#electron-flavor-inverse-annihilation)

The E/F solve uses the same implicit
substep schedule as the ordinary local source route. Provider rates, the metric,
and fluid primitives remain frozen across the pointwise call. The partner
occupancy is frozen within each E/F subsolve; when fallback substepping advances
to another substep, the current states and partner comoving number are
recomputed.

## Pair opacity in transport

For electron species `s`, use `kappa_transport_s = effective_kappa_tr_s + K_s` with the current stage partner density `n_p = N_p/(W - H_n_p/J_p)`. Both M1 opacity interfaces give the same pair contribution from inverse plasmon decay and bremsstrahlung. With annihilation alone, the pair addition is zero even for an occupied partner. The state-aware interface also evaluates any selected transported-spectrum opacity and inelastic drag. [Transport equation](../../../docs/raw/Radiation_pair_source_model.md#opacity-supplied-to-transport)

## Composition and publication

The paired call first applies the independent charged-current/scattering source
to temporary states, then applies the pair reaction. Pair increments are equal
and have weights `+1` and `-1`, so pair reactions contribute no `Y_e` change.
Charged-current lepton exchange from the first stage is retained. Both species
must pass validation, endpoint bounds, source solves, and exchange assembly
before either output is published. A failure restores both source bases and
zeroes both exchange packets.

The public implementation is therefore not a pair of independent one-species
calls. Single-species source operations reject separated electron pair fields;
use [`ghl_m1_solve_neutrino_pair_source_update`](../../../GRHayL/include/ghl_m1.h)
for the coupled case.

## Approximation boundary

Electron–positron annihilation supplies one νₑ and one ν̄ₑ per event. A caller with a bound on the dimensionless occupation over the entire spectrum can supply `pair_max_occupation` for either flavor. It constrains the forward vacancy for that member. The paired solver freezes this factor during each substep. The instantaneous collision source evaluates it at the trial state. Supplying spectral widths or former inverse coefficients has no effect on these sources. [Microscopic comparisons and decision](../neutrinos/reference-agreement.md#electron-flavor-inverse-annihilation)

This is a first-order, grey, isotropic collision approximation with frozen
number-current normalizations and partner occupancies during subsolves. It is
not an energy-resolved or angle-resolved annihilation kernel and does not
provide exact spectral redistribution. See the
[development decision on tabulated blocking](../neutrinos/interaction-development-decisions.md#tabulated-electron-flavor-pair-annihilation-with-spectral-blocking).

The test-local reference pair model is a deterministic test model,
not a calibrated weak-interaction prescription. The table-backed path retains
the production provider's raw pair/plasmon/bremsstrahlung emissivities, but the
M1 pair operator still applies the grey model above.

## Evidence

The [pair comparison](neutrino-interaction-closures.md#grey-inverse-pair-reactions)
describes the agreement with the nuX_NuRates pair kernel at an empty partner
and the errors that arise with asymmetric or hard radiation spectra.

The coupled pair tests in
[`unit_test_m1_neutrino_source_update.c`](../../../Unit_Tests/unit_test_m1_neutrino_source_update.c)
check equal number increments, an independent quadratic oracle, inactive-pair
delegation, endpoint bounds, and transactional failures. The current source
and pair ownership boundary is also summarized in
[`Radiation_traceability.md`](../../../docs/raw/Radiation_traceability.md#production-boundary).
