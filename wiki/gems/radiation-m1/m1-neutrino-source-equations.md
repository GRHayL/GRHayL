# M1 neutrino source equations

This leaf gives the current grey one-body neutrino source equations and the
local E/F-plus-number update order. It uses the provider’s frozen rate bundle;
it does not define weak-interaction microphysics. The relevant implementation
is [ghl_m1_neutrino_sources.c](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_sources.c)
and the public declarations are in
[ghl_m1.h](../../../GRHayL/include/ghl_m1.h).

The closure-reuse entry point
`ghl_m1_compute_neutrino_interaction_sources_from_closure` consumes a closure
for the supplied metric, primitives, and state without solving closure again.
It publishes E/F and number sources together, leaving them unchanged on error.
Its declaration is in [ghl_m1.h](../../../GRHayL/include/ghl_m1.h), and its
[implementation](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_sources.c)
shares the frozen-rate current/source construction below.

## Frozen rate fields

For one species, the single-species source path consumes the one-body fields

$$
\eta_N,\ \eta_E,\ \kappa_{a,N},\ \kappa_{a,E},\ \kappa_s,
\qquad
\kappa_{\rm tr}=\kappa_{a,E}+\kappa_s.
$$

The provider also supplies comoving grey targets `n_eq` and `J_eq`, a positive
mean-energy diagnostic, and charged-current subset fields
\(\eta_{N,cc},\kappa_{a,N,cc}\). Radiation consumes these frozen values. It
does not perform EOS lookup, weak-equilibrium calculations, unit conversion, or
rate refresh inside the local source solve; see the
[rate-provider contract](rate-provider-contract.md) and
[provider header](../../../GRHayL/include/ghl_neutrino_rate_provider.h).

`eta_N`, `eta_E`, and the absorption/scattering coefficients are nonnegative.
The validator enforces the provider’s aggregate and charged-current
identities. Check the [single-species restrictions](neutrino-interaction-channels.md#validation-identities)
before using these equations. The [paired operation](neutrino-pair-source-model.md)
advances both electron flavors together.

## Aggregate energy/momentum source

With fixed grey coefficients and elastic scattering, the comoving energy relaxation residual is

$$
Q=\eta_E-\kappa_{a,E}J.
$$

If the absorption product overflows, `ghl_m1_neutrino_energy_source`
evaluates the difference with a fused multiply-add so a finite net source
survives. The E/F and number-coupled projections use the same calculation.

Evidence (descriptive behavior): `ghl_m1_neutrino_implicit.h::ghl_m1_neutrino_energy_source`; corroboration: `ghl_m1_neutrino_sources.c::ghl_m1_neutrino_project_interaction_sources_validated`.

The corresponding radiation four-force is

$$
G^\mu=Q u^\mu-\kappa_{\rm tr}H^\mu.
$$

Projecting with the current conventions gives the undensitized conservative
source components

$$
S_E=QW+\kappa_{\rm tr}H_n,
$$

$$
S_i=QWV_i-\kappa_{\rm tr}H_i.
$$

Here `H_n = -V_i H^i`, and `H_i` is covariant. The source implementation
uses `V_cov[i]` and `HD[i]` exactly for these lower-index terms; see
[ghl_m1_neutrino_sources.c](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_sources.c).
Scattering contributes to \(\kappa_{\rm tr}\) and damps the comoving flux;
it does not appear in the number reaction below.

With transported opacities, evaluate the energy-squared contributions at
the trial comoving energy and number density. Inelastic scattering
adds its energy source to `Q` and its momentum relaxation coefficient to
`kappa_tr`. The number reaction receives no inelastic term.
[Interaction closures](neutrino-interaction-closures.md)

Evidence (descriptive behavior): `ghl_m1_neutrino_sources.c::ghl_m1_neutrino_project_interaction_sources_validated`.

## Number source

For the number-current normalization of the state being evaluated,

$$
S_N=\eta_N-\kappa_{a,N}\frac{N}{\Gamma_N}.
$$

This is an undensitized local source. In an explicit conservative RHS it is
multiplied by \(\alpha\sqrt{\gamma}\), just like the E/F interaction
projections. The number source uses the current `Gamma_N`, not the fluid `W`.

## Explicit conservative RHS sources

[`ghl_m1_compute_neutrino_explicit_rhs_sources`](../../../GRHayL/include/ghl_m1.h)
combines the already densitized E/F geometry sources with optional frozen-rate
interactions. With `include_interaction_sources` enabled, the E/F results are
the geometry sources plus \(\alpha\sqrt{\gamma}(S_E,S_i)\), and the number
result is \(\alpha\sqrt{\gamma}S_N\). With the flag disabled, it returns
geometry E/F and zero number source; `prims` and `rates` are then unnecessary.
`source_tildeN` may be null when the caller does not need the number result. The routine
validates the complete result before publishing any requested output, leaving
all outputs unchanged on error; see
[`ghl_m1_neutrino_sources.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_sources.c).

The interaction option is for a host that assembles and limits its own manual
explicit source packet. In a host IMEX stage using local source updates, do not
also apply this explicit interaction packet. Follow the [single-species and
paired scheduling rules](m1-host-stage-and-volume-weighted-integration.md#species-and-pair-scheduling).

The [densitization helper](../../../GRHayL/Radiation/ghl_m1_utils.h)
forms `dt alpha sqrt_detgamma S` for the implicit E/F predictor and
residual, with `dt=1` for an explicit interaction RHS. For nonzero `dt`
it separates the exponents with `frexp` and `scalbn` if the lapse-weighted
interval or its product with the volume factor leaves the normal range.
This preserves representable increments when an intermediate weight
overflows or becomes subnormal. The implicit residual still requires a
finite `alpha dt`.

Evidence (descriptive behavior): `ghl_m1_utils.h::ghl_m1_densitized_source`; corroboration: `ghl_m1_neutrino_implicit_residual.c::ghl_m1_densitized_source`.

## Endpoint backward-Euler number update

The public number update uses `dt_alpha = alpha * dt` and an endpoint current
normalization:

$$
N^{n+1}=\frac{N^{\rm base}+\Delta t_\alpha\eta_N}
 {1+\Delta t_\alpha\kappa_{a,N}/\Gamma_N^{n+1}}.
$$

`N_base` is the source base. In the normal dispatcher this is the
transport-predicted state. With fixed grey coefficients and the default
number policy, the endpoint \(\Gamma_N^{n+1}\) is derived from the converged
E/F endpoint before complete-state repair. The number update uses that
provisional endpoint normalization; the candidate is then repaired and
checked. Current is derived again from the published repaired endpoint for
bounds and diagnostics, without repeating the number update. Charged-current
lepton exchange instead uses the un-repaired physical number endpoint selected
by the number policy; total-number and E/F exchange deltas are assembled from
the published candidate relative to the source base. This distinction keeps
repair-floor mutations out of the physical charged-current exchange. The
mathematical denominator is positive; scaled arithmetic can still produce a
finite endpoint when direct binary64 intermediates overflow or underflow.
Scattering-only number evolution leaves `N` unchanged because
\(\kappa_{a,N}=0\) and the corresponding
emissivity identity is enforced by the rate bundle.

The formula does not apply `N_floor` internally. Number-floor repair is a
separate explicit operation, and an undesired floor mutation is rejected by
the conserving paired source path. See
[ghl_m1_neutrino_sources.c](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_sources.c)
and [number-current definitions](m1-number-current-and-transport.md).

## Implicit E/F residual

The fixed-coefficient homogeneous solve uses the densitized E/F vector

$$
\mathbf U=(\widetilde E,\widetilde F_x,\widetilde F_y,\widetilde F_z)^T,
\qquad
\widetilde E=\sqrt{\gamma}E,\quad
\widetilde F_i=\sqrt{\gamma}F_i.
$$

For a substep base \(\mathbf U_{\rm base}\), the residual is

$$
R_0(\mathbf U)=\widetilde E-\widetilde E_{\rm base}
-\Delta t_\alpha\sqrt{\gamma}\,S_E(\mathbf U),
$$

$$
R_i(\mathbf U)=\widetilde F_i-\widetilde F_{i,\rm base}
-\Delta t_\alpha\sqrt{\gamma}\,S_i(\mathbf U).
$$

The trial E/F state is undensitized by `sqrt_detgamma` before closure and
source evaluation. Metric, fluid primitives, and all rate fields are frozen;
the trial closure, comoving moments, and E/F source are reevaluated. `N` and
the number source are intentionally absent from this four-variable residual.
Repair is not applied inside the residual; admissibility is enforced by trial
checks and safeguarded Newton steps. See
[ghl_m1_neutrino_implicit_residual.c](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit_residual.c).

Newton differentiates this residual at the current trial. The
[implicit solver](m1-implicit-newton-and-failure-policy.md#analytic-jacobian)
describes the analytic matrix and finite-difference fallback.

## Local update order and compatibility branches

For one species with frozen coefficients, the default local implicit update
uses the following order. Transported opacities or active inelastic scattering
couple number to E/F during the solve. See the
[radiation-dependent residual](m1-implicit-newton-and-failure-policy.md#frozen-local-problem).

1. solve E/F with the frozen-rate residual;
2. derive the current from the converged E/F endpoint before complete-state
   repair;
3. apply the endpoint number backward-Euler formula;
4. repair/check the complete endpoint;
5. rederive the published endpoint current and assemble diagnostics/exchange.

The opt-in branched compatibility policy can select an explicit thin E/F step
when `dt_alpha*kappa_a_E < 1` and `dt_alpha*kappa_s < 1`. Its number update is
still the endpoint-Gamma backward-Euler formula, unless the separate
[thermalized-number policy](m1-source-update-branches-and-rollback.md#number-projection-is-separate)
selects projection. At exact Eulerian rest, the thick and scattering-dominated
compatibility branches use a comoving backward-Euler relaxation,

$$
J^*=\frac{J+\Delta\tau\eta_E}{1+\Delta\tau\kappa_{a,E}},
\qquad
H_i^*=\frac{H_i}{1+\Delta\tau\kappa_{\rm tr}},
\qquad
\Delta\tau=\frac{\Delta t_\alpha}{W},
$$

then use the \(\chi=1/3\) isotropic boost predictor before the same endpoint
number/current/exchange checks. These are internal source branches, not
alternative transport or closure methods. The comoving damping solves the
Eulerian source equations only at exact Eulerian rest; on a moving cell the
boosted state is a predictor, not a finite source update, and in particular
pure scattering must preserve \(E-V^iF_i\). For a selected thick or
scattering branch with nonzero Eulerian fluid velocity, the dispatcher
therefore routes the frozen transport predictor through the implicit
residual/Newton solve above before publishing. On success it retains the
Newton diagnostics and the selected stiff branch label; only the
exact-rest case publishes the stiff predictor without an implicit solve.
The dispatch and transaction rules
are in [ghl_m1_neutrino_source_update.c](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_source_update.c),
whose `use_implicit` check follows its `ghl_m1_compute_eulerian_velocity`
validation.

## Photon and obsolete-method boundary

The projection structure is shared M1 mathematics. The photon substitution
`J_eq = a_R T^4` and photon opacity formulas are not neutrino
rules; current neutrino equilibrium targets and emissivities come from the
provider. An HLL path and a reduced number-current formula
must not be substituted for the current Rusanov/full-current implementation.

## Focused evidence

- [Neutrino source-update tests](../../../Unit_Tests/unit_test_m1_neutrino_source_update.c)
  covers endpoint number updates, source branches, pair boundaries, diagnostics,
  and transactional failures.
- [Finite-difference Jacobian tests](../../../Unit_Tests/unit_test_m1_fd_jacobian.c)
  covers residual/Jacobian construction, admissibility, Newton safeguarding,
  and rollback paths.
- [Seeded source/invariant tests](../../../Unit_Tests/unit_test_m1_neutrino_seeded_invariants.c)
  cover geometry-only and interaction-enabled explicit RHS composition,
  optional number output and transactional failures, alongside instantaneous source
  projections and conservation-oriented invariants.
