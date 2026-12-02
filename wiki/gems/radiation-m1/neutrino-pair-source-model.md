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
For annihilation this includes `inverse_annihilation`. An active inverse
coefficient can remain finite when forward emission underflows in cold
matter. The provider-side mapping is in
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
`A` sum the inverse coefficients, including the frozen annihilation factors.
With `h = alpha*dt_sub`, the shared increment solves

```text
d = h * (G - A*(N_e+d)*(N_a+d)/(Gamma_e*Gamma_a*n_eq_e*n_eq_a)).
```

The admissible root is continuous with `d = 0` as `h` tends to zero. Both
species receive exactly that same increment, so the pair operator preserves
`N_e - N_a` up to arithmetic roundoff. The implementation solves the
equivalent quadratic using the smaller population when necessary to avoid
catastrophic cancellation during near-complete annihilation. Number-floor
violations reject the candidate. A zero-duration update uses the validated
source base and leaves pair exchange zero without evaluating pair
coefficients.

These equations and the numerical stabilization are specified in
[`Radiation_pair_source_model.md`](../../../docs/raw/Radiation_pair_source_model.md#shared-number-reaction)
and implemented at
[`ghl_m1_neutrino_pair_source.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_source.c).

## Energy and momentum after number

After the number reaction, the partner's updated comoving number is frozen for
the E/F solve. For species `s` with partner `p`, let `A_s[c]` be the
inverse energy coefficient and `g_s[c]` the forward energy factor. For
plasmon decay and bremsstrahlung, `A_s[c] = eta_E_pair_s[c]` and
`g_s[c] = 1`. Annihilation evaluates the inverse coefficient using the
incident moments and charged-lepton blocking.

```text
K_s = sum_c(A_s[c]/J_eq_s) * (n_p_new/n_eq_p)
Q_s = sum_c(g_s[c]*eta_E_pair_s[c]) - K_s*J_s.
```

The existing M1 source projection then gives

```text
S_E_s = W*Q_s + K_s*H_n_s
S_i_s = W*Q_s*V_i - K_s*H_i_s.
```

At paired comoving equilibrium (`n_s = n_eq_s`, `J_s = J_eq_s`, and `H_i = 0`)
these number and E/F sources vanish. The E/F solve uses the same implicit
substep schedule as the ordinary local source route. Provider rates, the metric,
and fluid primitives remain frozen across the pointwise call. The partner
occupancy is frozen within each E/F subsolve; when fallback substepping advances
to another substep, the current states and partner comoving number are
recomputed.

## Pair opacity in transport

The inverse pair energy contribution depends on the partner state. For an
electron species `s`, with partner `p`, the host prepares the transport
coefficient

```text
kappa_transport_s = rates_s.kappa_tr
  + sum_c(A_s[c]/J_eq_s) * (n_p/n_eq_p).
```

The partner density uses the same current normalization as the number update,
`n_p = N_p/(W - H_n_p/J_p)`. The host adds this contribution while preparing
the face opacity; it must not mutate the validated rate bundle. Omitting it
would suppress the pair inverse reaction from the opacity-aware four-point
transport path. The current transport rule is in
[`Radiation_pair_source_model.md`](../../../docs/raw/Radiation_pair_source_model.md#opacity-supplied-to-transport)
and the [M1 integration contract](../../../docs/raw/Radiation_integration_contract.md#electron-flavor-pair-source-update).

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

By default, electron–positron annihilation multiplies its inverse coefficient by the
product of the two comoving mean energies relative to their LTE means.
The coupled solver freezes this product at each substep base. The shared
number solve remains quadratic because the inverse term is still proportional
to the product of the two updated numbers. The collision RHS uses the
current moments, and the state-aware transport-opacity entry uses the
same correction at the face state. When the product of mean-energy ratios
loses binary64 range, extinction combines it with the emissivity and
occupancy before rounding. M1 and NRPyLeakage use scaled arithmetic when
the supplied spectral-width correction leaves binary64 range. The M1
collision RHS and paired implicit residual use a fused subtraction when the
absorption product overflows with finite emission. If the total emission
overflows, they keep that sum scaled through the subtraction as well. In the
instantaneous number sink, scaled arithmetic combines occupancy with the corrected
annihilation weight before rounding the net source. For a positive step with range loss, the
quadratic retains scaled reaction coefficients through the endpoint solve.
Use `ghl_m1_compute_neutrino_transport_opacities_from_states` when
annihilation energy emissivity is active and the partner is occupied.
The number-only helper handles plasmon decay, bremsstrahlung and a vacant
partner. See the
[comparison against microscopic rates](neutrino-interaction-closures.md#grey-inverse-pair-reactions).

The provider supplies the vacuum gain and species-dependent emitted energies.
For either electron flavor a caller can supply `pair_max_occupation`, a bound
on the dimensionless occupation at every energy throughout the source call.
The forward source enforces the corresponding minimum vacancy. The inverse
number source uses the peak and comoving moments to bound final-state
charged-lepton blocking. Zero selects the density estimate for forward
emission and the universal peak of one for the inverse bound. [Validation and decision](../neutrinos/interaction-development-decisions.md#electron-flavor-grey-inverse-pairs)

A host with a resolved comoving spectrum can supply
`pair_spectral_width = n*M2/J^2` for either species in its
`ghl_m1_neutrino_parameters`. Zero selects the built-in width. The host
refreshes the supplied width as the spectrum changes. The library holds it
fixed within the source call and uses it for inverse energy loss and
state-aware transport extinction.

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
