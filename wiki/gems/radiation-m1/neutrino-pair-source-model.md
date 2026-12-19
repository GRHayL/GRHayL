# Electron-flavor pair source model

> Forward emission, reciprocal loss and the shared number update. · Status: confirmed
> Up: [Radiation M1](../radiation-m1.md)

## Summary

Supply both electron flavors in `{nue, anue}` order for a pair reaction.
Each event creates or removes one of each species. The number source is
shared and the energy sources can differ. The heavy group uses the scalar
thermal rates described in the [provider guide](rate-provider-contract.md#channels).

## Detail

### Which rates belong to the pair operator

The arrays `eta_N_pair[c]` and `eta_E_pair[c]` contain the grey contributions
for electron–positron annihilation, plasmon decay and nucleon bremsstrahlung.
For each process the number entries must agree. The energy per emitted
neutrino can differ from `J_eq/n_eq`. Both electron flavors must agree on
inverse selection, dilute LTE status, the shared inverse number coefficient
and any active logarithmic annihilation inputs.

Evidence (scientific/interface requirement): `ghl_m1_neutrino_implicit.h::ghl_m1_pair_number_rates_agree`.

### Forward annihilation and blocking

Electron–positron annihilation contributes only to emission. Both electron
packets must carry the same finite, nonnegative unblocking odds and the
same finite energy asymmetry with magnitude strictly below unity.
Dilute rates record the inverse reactions used in their normalization in
`dilute_pair_inverse`. Reassemble these rates when changing `pair_inverse`.
Validation and transport extinction reject a stale selection.

Evidence (scientific/interface requirement): `ghl_m1_neutrino_rates.c::ghl_m1_validate_neutrino_rates` and `ghl_m1_neutrino_implicit.h::ghl_m1_pair_number_rates_agree`.

For each flavor let `n_s=N_s/Gamma_s`. The shared blocking function forms
`d_s = (n_eq_s - min(n_s,n_eq_s))/n_eq_s`, subtracting before division
to retain small departures from LTE. If `n_eq_s` rounds to zero, `d_s`
is one for an empty population and zero otherwise.

With equilibrium occupation odds `b_s=f_eq_s/(1-f_eq_s)` the vacancy
relative to the blocked rate is `1 + d_s b_s`. Set `pair_max_occupation`
to zero when no bound is known. A positive value `p_s` must bound the
occupation at every energy throughout the call and cannot exceed one.
The vacancy factor then uses `max(1 + d_s b_s, (1 - p_s)(1 + b_s))`.

Evidence (descriptive behavior): `ghl_m1_neutrino_pair_source.c::ghl_m1_pair_forward_factors`; corroboration: `ghl_m1.h::ghl_m1_neutrino_parameters.pair_max_occupation`.

Multiply the blocked number emissivity by both factors. The energy factors
include an additional `1 ± d_e d_a energy_asymmetry` with the plus sign
for `nue`. When `log_annihilation.active` is set, the solver evaluates the
vacancies in logarithms. It rescales the stored blocked moments where
possible and reconstructs from logarithmic rates when a rounded moment
would lose the gain. With `log_annihilation.use_trial_vacancy` clear,
the logarithmic calculation retains the equilibrium vacancy. The
[energy split has its own switch](neutrino-interaction-channels.md#pair-plasmon-and-bremsstrahlung-emission).
The `dilute_lte` flag independently controls the reciprocal terms.

Evidence (descriptive behavior): `ghl_m1_neutrino_pair_source.c::ghl_m1_pair_prepare_log_rates`; corroboration: `ghl_m1_neutrino_rate_backend.c::use_trial_vacancy`.

### Why spectral HR98 bremsstrahlung was removed

We removed the Hannestad–Raffelt (HR98) spectral treatment of electron-flavor
nucleon bremsstrahlung because its computational cost dominated the M1
collision calculation. Each change in the trial radiation moments required
reconstructing both neutrino spectra and integrating emission and absorption
over both energies. Caching the material rates could not eliminate that work.

### Grey bremsstrahlung selection

M1 retains grey nucleon bremsstrahlung. Select the electron or heavy
[bremsstrahlung channel](neutrino-interaction-channels.md#channel-boundary).
For electron flavors the optional inverse reaction uses the partner number
density. It cannot resolve the spectral dependence of final-state blocking.
The heavy group uses scalar thermal relaxation.

To enable grey electron-flavor bremsstrahlung in both directions after
`ghl_neutrino_rate_provider_initialize_default` succeeds, modify the
initialized context before evaluating cell rates.

```c
provider.channel_mask |= ghl_neutrino_rate_channel_electron_bremsstrahlung;
provider.medium.pair_inverse &= ~(unsigned int)ghl_pair_inverse_disable_bremsstrahlung;
```

The first line adds forward emission while keeping the default heavy
selection. The second clears only the inverse bremsstrahlung veto.
For emission alone, leave the default veto in place. In both cases use
the paired update for nonzero electron-flavor emissivities.

Evidence (scientific/interface requirement): `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_initialize_nrpyleakage`; corroboration: `ghl_neutrino_rate_provider_private.h::m1_electron_brems`.

### Shared number reaction

Let `G` be the sum of the forward number rates after vacancy
corrections. For ordinary grey rates define `C_N` and `C_E,s` by summing
only over enabled inverse plasmon and bremsstrahlung processes. Here `p`
is the partner of species `s`.

```text
C_N   = sum_c eta_N_pair[c]   / (n_eq_e n_eq_a)
C_E,s = sum_c eta_E_pair_s[c] / (J_eq_s n_eq_p)
```

For dilute LTE these coefficients are
already `inverse_number` and `inverse_energy`. Use them directly. With
`h = alpha dt_sub` and the substep's fixed current normalizations, the
common Eulerian number increment `delta` solves

```text
delta = h [G - C_N (N_e + delta)(N_a + delta)/(Gamma_e Gamma_a)].
```

If `C_N=0` both numbers increase by `h G`. Otherwise the solver finds the
nonnegative smaller endpoint with a scaled quadratic, then restores the
initial population difference. This avoids cancellation near depletion.
The instantaneous RHS evaluates `G - C_N n_e n_a` at the trial state.
For ordinary grey rates the shared `ghl_pair_moment_source` function
combines reciprocal emission and loss near LTE. It subtracts a net
loss from the larger forward contribution first so a small independent
gain can survive cancellation. The dilute calculation uses the explicit
`inverse_number` coefficient and a scaled loss product.

Evidence (descriptive behavior): `ghl_m1_neutrino_pair_source.c::ghl_m1_pair_number_extent`; corroboration: `ghl_m1_neutrino_collision_rhs.c::ghl_m1_neutrino_collision_rhs_core`.

### Energy and momentum after number

Freeze the updated partner density `n_p,new = (N_p + delta)/Gamma_p`
during the E/F solve. Let `G_E,s` be the corrected forward energy sum.
The pair contribution alone is

```text
K_s   = C_E,s n_p,new
Q_s   = G_E,s - K_s J_s
S_E,s = W_fluid Q_s + K_s H_n,s
S_i,s = W_fluid Q_s V_i - K_s H_i,s .
```

Here `W_fluid` is the fluid Lorentz factor. The grey reciprocal channels
balance individually at resolved LTE populations with zero comoving flux.
Forward-only channels can still emit at that state. The instantaneous
source and implicit residual use `ghl_pair_moment_source` to balance the
ordinary reciprocal terms before rounding the total energy gain. This
preserves weak emission when the reciprocal channels are near equilibrium.

Evidence (descriptive behavior): `ghl_m1_neutrino_pair_source.c::ghl_m1_pair_make_effective_rates`; corroboration: `ghl_m1_neutrino_pair_source.c::ghl_m1_neutrino_pair_energy_extinction`.

### Pair opacity in transport

Use the current stage partner density for `K_s` at a transport endpoint.
`ghl_m1_neutrino_pair_energy_extinction` returns only this addition for
ordinary or dilute grey rates. A vacant partner gives zero extinction.
If a positive extinction rounds to zero, the function returns
`ghl_error_m1_invalid_state` and leaves its output unchanged. The collision
Jacobian withholds columns that require unrepresentable reciprocal factors.
The [full opacity calls](neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces)
already include the addition and the applicable scattering terms.

Evidence (scientific/interface requirement): `ghl_m1_neutrino_pair_source.c::ghl_m1_neutrino_pair_energy_extinction`.

### Composition and publication

`ghl_m1_solve_neutrino_pair_source_update` advances the independent
sources on temporary states before the pair reaction. Equal pair increments
cancel in the electron-lepton sum. The independent charged-current exchange
survives. An active pair reaction rejects a number-floor violation. With no pair terms, each leg keeps its independent floor repair. On a failed solve
both species retain their source bases with zero exchange. A zero-duration
pair step skips the forward vacancy and number-extent calculations.

Evidence (descriptive behavior): `ghl_m1_neutrino_pair_source.c::ghl_m1_solve_neutrino_pair_source_update`.

### Approximation boundary

The split step freezes the forward factors and current normalizations within
each substep. Grey moments cannot determine arbitrary energy or angular distributions.
See [the pair comparison](neutrino-interaction-closures.md#grey-inverse-pair-reactions)
for the limits of the inverse-annihilation comparisons.

## Sources

- [Pair parameters and rate fields](../../../GRHayL/include/ghl_m1.h)
- [Provider defaults](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c)
- [Channel selectors](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider_private.h)
- [Paired number and energy solves](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_source.c)
- [Pair input agreement and trial preparation](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h)
- [Material assembly](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
- [Validation](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rates.c)
- [Logarithmic emission](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_pair_corrections.c)
- [Instantaneous collision sources](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_collision_rhs.c)
- [State-dependent opacity](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_opacity.c)
- [Interaction boundaries](../../../Unit_Tests/unit_test_m1_interaction_boundaries.c)
- [Grey pair equations](../../../docs/raw/Radiation_pair_source_model.md)

## See Also

- Depends on: [Reaction selection](neutrino-interaction-channels.md)
- See also: [Lepton and matter exchange](neutrino-lepton-and-matter-exchange.md)
- Validated by: [M1 tests and fixtures](tests-and-fixtures.md)
