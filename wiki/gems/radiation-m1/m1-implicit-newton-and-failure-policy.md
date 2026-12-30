# Local implicit Newton solve and failure policy

The homogeneous neutrino source update holds the material state fixed at
each grid point. With fixed grey coefficients it solves energy and flux
first, then updates number. Transported opacities or active inelastic
scattering couple number into the same solve. The fixed-coefficient
residual, Jacobian and solve are implemented in
[`ghl_m1_neutrino_implicit_residual.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit_residual.c),
[`ghl_m1_neutrino_implicit_jacobian.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit_jacobian.c),
[`ghl_m1_neutrino_implicit_solve.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit_solve.c),
and the shared driver
[`ghl_m1_newton.c`](../../../GRHayL/Radiation/ghl_m1_newton.c).

## Frozen local problem

The solver receives a frozen metric, frozen fluid primitives, a validated
frozen rate bundle, timestep, baryon normalization, and one undensitized
neutrino state. The caller owns EOS and `Con2Prim`; the solver does not call
either. The material rate bundle stays fixed during Newton iterations and substeps.
With [active transported scaling](neutrino-interaction-closures.md#mean-energy-squared-transport-opacities) or `rates->inelastic_scattering`,
the homogeneous update takes a different path. It solves for scaled
`(E,F_x,F_y,F_z,N)` and evaluates the radiation-dependent coefficients at
each trial. Pure inelastic scattering preserves the input number. The
four-variable residual below applies to the frozen-coefficient path.

The coupled solver scales the undensitized E/F and number by separate energy
and number scales. It finite-differences the five-component backward-Euler
residual. It uses a centered difference when both perturbed states are
admissible and stay on the base inelastic-scattering branch, a one-sided
difference when one qualifies, and a smaller perturbation when neither
qualifies. Each accepted substep advances E/F and number together.

Evidence (descriptive behavior): `ghl_m1_neutrino_spectral_solve.c::ghl_m1_spectral_compute_jacobian`; corroboration: `ghl_m1_neutrino_implicit_solve.c::solve_neutrino_implicit_homogeneous_update`.

The timestep is coordinate time. Every local source calculation uses

```text
dt_alpha = alpha * dt.
```

The source base is the state passed to the homogeneous solver. In the public
source dispatcher this is `state_transport`, the state after the host's
transport stage; `state_input` is retained for pre-transport validation and is
not the base for source increments.

## Residual unknowns

On the fixed-coefficient path, Newton solves the four densitized E/F unknowns

```text
U = (tilde_E, tilde_F_x, tilde_F_y, tilde_F_z)
  = sqrt(det(gamma)) * (E, F_x, F_y, F_z).
```

For base `U_base`, a trial state is undensitized, checked for E/F
admissibility, given a closure and comoving moments, and evaluated with the
frozen neutrino rates. The residual is

```text
R_0   = tilde_E   - U_base[0]
        - dt_alpha * sqrt(det(gamma)) * S_E(trial)

R_i+1 = tilde_F_i - U_base[i+1]
        - dt_alpha * sqrt(det(gamma)) * S_i(trial).
```

The fixed-coefficient residual depends on E/F alone. After convergence,
the solver constructs the endpoint current and advances number by backward
Euler using that current.

At high transport optical depth in moving fluid, roundoff in the comoving
flux can dominate the momentum residual. For fixed rates without a nonlinear
pair gain, the solver rescales the momentum equations and replaces the
energy row by a linear combination of the Eulerian equations. Write
\(C=E-V^iF_i\), \(b=\kappa_{a,E}/\kappa_{\rm tr}\), and let \(\Delta\)
denote the change from the base state. The replacement row is

$$
(1-b+b/W^2)\Delta E -(1-b)V^i\Delta F_i =
\Delta t_\alpha(\eta_E-\kappa_{a,E}C)/W.
$$

For pure scattering this gives \(\Delta C=0\). The Jacobian uses the
derivative of this row and the same momentum scaling. The Newton merit
uses the transformed equations. The reported maximum absolute residual
uses the original Eulerian equations.

Evidence (descriptive behavior): `ghl_m1_neutrino_implicit_solve.c::stiff_residual` and `ghl_m1_neutrino_implicit_solve.c::stiff_jacobian`.

## Analytic Jacobian

On the frozen-coefficient homogeneous path, Newton first differentiates the
four E/F residuals using the closure pressure derivatives at the current
trial. The Jacobian callback can reuse the closure from a residual evaluation
at the same four coordinates. If the attempt has observed closure fallback,
or the derivative cannot be evaluated, the callback finite-differences the
entire matrix for that iteration. The public coupled collision-RHS Jacobian
has a separate, per-column availability flag. See the
[collision interfaces](neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces).

Evidence (descriptive behavior): `ghl_m1_neutrino_implicit_solve.c::ghl_m1_neutrino_newton_jacobian`; corroboration: `ghl_m1_neutrino_implicit_jacobian.c::ghl_m1_neutrino_compute_implicit_jacobian_analytic_with_closure`.

## Finite-difference Jacobian

When Newton takes the finite-difference path, it evaluates the same residual. For each
unknown the solver uses the shared relative/absolute finite-difference step
policy in `ghl_m1_parameters`, first tries a forward perturbation, and uses a
backward one-sided perturbation if the forward trial fails specifically due to
admissibility. Other hard errors propagate. A second inadmissible one-sided
trial becomes an invalid-Jacobian failure.

Because the rates and primitives are frozen, a perturbation changes only the
trial E/F state, closure, comoving moments, and source evaluation. It does not
invoke a provider, EOS callback, or matter recovery. The neutrino residual
and Jacobian inspection helpers are private implementation/test boundaries
declared in
[`ghl_m1_neutrino_implicit.h`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h).
The shared Newton driver, diagnostic callbacks, and diagnostic structs are
the public surface in [`ghl_m1_core.h`](../../../GRHayL/include/ghl_m1_core.h).

## Newton step and acceptance

The shared driver:

1. evaluates the residual and its mixed absolute/relative weighted merit;
2. stops when the merit is at most one;
3. builds the Jacobian and solves the 4-by-4 linear system;
4. backtracks a trial step while its residual and admissibility are tested; and
5. when the residual callback returns `ghl_error_m1_implicit_admissibility`,
   attempts to project the densitized trial E/F vector through the shared
   realizability repair and reevaluates the residual if projection succeeds.

A small Newton correction alone does not establish convergence. The published
iterate must be admissible and its weighted residual merit must be at most one.
An admissible trial above that threshold can continue Newton iteration if it
improves the merit. If no trial is accepted, the driver returns a retryable
solve failure without changing the caller output.

At an exact-zero-flux starting state, the neutrino solver may form an
admissible explicit E/F predictor as the initial Newton iterate. This is only
an initial guess; it does not alter the residual base, source formula, or
convergence normalization. There is no small-flux cutoff and no relaxed
tolerance for this case.

The shared controls and diagnostics are in
[`ghl_m1_core.h`](../../../GRHayL/include/ghl_m1_core.h): Newton iterations,
line-search backtracks, projection use, maximum residual, and weighted merit
are reported rather than silently discarded.

## Fallback schedule and endpoint

For the fixed-coefficient E/F solve, the retryable statuses are `ghl_error_m1_implicit_admissibility`,
`ghl_error_m1_invalid_implicit_jacobian`, and
`ghl_error_m1_implicit_solve_failure`, as classified by
`ghl_m1_schedule_error_allows_retry` in
[`ghl_m1_utils.h`](../../../GRHayL/Radiation/ghl_m1_utils.h).
If an attempt returns one of these statuses, the solver retries the complete
local interval with the fixed substep schedule

```text
1, 2, 4, 8, 16 substeps.
```

Each substep starts from the prior accepted substep state and uses the same
frozen metric, primitives, and rates. On the first successful schedule, the
converged E/F state is undensitized. The solver then:

1. derives the endpoint number-current normalization;
2. applies backward-Euler number evolution using the endpoint `Gamma_N`;
3. repairs the complete neutrino state;
4. recomputes the endpoint current and optional mean-energy diagnostics;
5. checks configured endpoint bounds; and
6. assembles radiation and equal/opposite matter exchange.

The number update is

```text
N_out = (N_base + dt_alpha * eta_N)
        / (1 + dt_alpha * kappa_a_N / Gamma_N_endpoint).
```

`Gamma_N` is a number-current normalization, not the fluid Lorentz factor.
The charged-current lepton packet is formed from the endpoint charged-current
subset after the final state is known.

## Transactional failures

Outputs are initialized to the source base and a zero exchange packet. A hard
failure—invalid inputs, invalid rates, closure failure, an unaccepted
endpoint, or disallowed fallback—does not publish a partial
candidate. Exhausting the retry schedule returns the explicit terminal
no-update status and likewise leaves the source base and exchange packet
unchanged. Diagnostics may record the failure and retry path; they do not
make a failed state publishable.

The dispatcher separately rejects
`interaction_sources_already_applied` so an explicit interaction source cannot
be silently applied a second time. Hosts must treat the state and exchange as
a pair when deciding whether to publish.

## Current source authority and evidence

The public source-update declarations are in
[`ghl_m1_source.h`](../../../GRHayL/include/ghl_m1_source.h); source ownership is specified
by the [M1 integration contract](../../../docs/raw/Radiation_integration_contract.md).
The [coupled spectral solver](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.c) implements the scaled E/F/N residual, its Jacobian and the joint substeps.
The focused tests are
[`unit_test_m1_fd_jacobian.c`](../../../Unit_Tests/unit_test_m1_fd_jacobian.c),
[`unit_test_m1_neutrino_source_update.c`](../../../Unit_Tests/unit_test_m1_neutrino_source_update.c),
and [`unit_test_m1_error_handling.c`](../../../Unit_Tests/unit_test_m1_error_handling.c).
They provide local residual, solver, endpoint, and transactional checks; they
do not establish global timestep stability or full host-framework coupling.
