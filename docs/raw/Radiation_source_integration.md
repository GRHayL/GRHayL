# Complete local source integration

`ghl_m1_time_integrator_evolve_source`, declared in
`GRHayL/include/ghl_m1_time_integrator.h`, is an opt-in constant-grey-rate,
frozen-background source operation. It advances energy, covariant flux, and
number together and returns their consistent matter/lepton exchange. It does
not replace ordinary backward Euler, select compatibility shortcuts, refresh
matter or rates, or supply a host IMEX stage.

## Numerical contract

The operation reuses the established implicit E/F residual and Newton solver.
For coordinate stage length `h`, every interaction carries one lapse factor.
Number is solved after each E/F stage using that stage's current normalization:

```text
U_stage = U_base + h*alpha*sqrt(gamma)*S_EF(U_stage)
N_stage = (N_base + h*alpha*eta_N)
          / (1 + h*alpha*kappa_a_N/Gamma_N(U_stage))
```

`U` is densitized E/F; the public state and N are undensitized. Gamma_N is a
number-current normalization, not the fluid Lorentz factor. Either backward
Euler or the existing L-stable Alexander SDIRK2 tableau is selected explicitly.
For SDIRK2, `gamma=1-1/sqrt(2)`, both diagonal stages have length `gamma*h`,
and the second base includes `(1-gamma)*h` times the first stage source.
E/F uses the actual first-stage source, not its approximate Newton increment.
Number uses its analytically evaluated implicit increment.

Each trial compares a full method step with two half method steps. The fine
two-half-step solution is accepted without extrapolation. The estimated error
is `abs(fine-coarse)/(2^p-1)`, with method order `p`, divided componentwise by
`atol + rtol*max(abs(old),abs(fine))`. E/F, N, and signed charged-current lepton
exchange all participate. Lepton scaling uses the current trial's full/fine
increments instead of the large initial N or accumulated exchange. Absolute
scales for E/F, N and lepton exchange are explicit and dimensionally distinct;
the relative tolerance is shared. A near-zero signed increment needs a nonzero
absolute budget if relative-only control cannot resolve it.

Rejected trials halve the substep; accepted trials retain its length. The
caller supplies minimum substep fraction and maximum attempts. The temporal
estimate is asymptotic and local, not a certified global error bound. Callers
must resolve Newton and closure errors more accurately than the desired time
error: shared algebraic error can escape step doubling. Tightening the temporal
tolerance alone cannot overcome closure/nonlinear arithmetic limits.

## Fixed two-substep ROS2-W alternative

`ghl_m1_time_integrator_evolve_source_ros2` supplies a separate fixed-work
operation. It takes exactly two substeps of length `h=dt/2`; it is not two
backward-Euler calls or an adaptive SDIRK solve. On each substep:

```text
c = 1 + 1/sqrt(2)
M = I - c*h*A
k1 = solve(M, h*f(y))
k2 = solve(M, h*f(y+k1) - 2*k1)
y_next = y + 3*k1/2 + k2/2
```

Here `f` is the coordinate-time source on frozen matter/rates. The analytic
W approximation `A` uses the original thin and thick pressure derivatives
with weights frozen at the initial `chi`. It caps the thin-pressure flux
derivative's `E/|F|` factor at one. This matrix approximates the source
Jacobian even when the host selects fluid-frame Minerbo. The actual source
`f` uses the selected closure at each stage and endpoint.
This is a fresh tensor-algebra implementation of the approximation motivated
by the corrected THC approach, not an imported THC source implementation.

Number uses the same tableau, a scalar matrix block
`1+c*h*alpha*kappa_a_N/Gamma_N(initial)`, and stage-refreshed Gamma_N in its
RHS. The approximate number block omits E/F cross derivatives. W-method
second-order consistency does not require an exact Jacobian: approximate-A
terms cancel through second order. The scalar decay stability function is
L-stable with this root for `c`; this does not establish unconditional
nonlinear stability, positivity, or accuracy.

Each substep requires one E/F factorization and two solves; the first
validated endpoint is reused as the second substep's initial evaluation.
There are no Newton iterations, finite differences, step doubling, tolerance
controls or retries on this path. The existing Newton/finite-difference paths
remain unchanged. The separate API makes this fixed accuracy/cost choice
explicit instead of silently disregarding adaptive tolerances.

Stage and endpoint bounds, fallback rejection, compensated number/lepton
arithmetic and atomic publication apply here too. An inadmissible stage or
nonrepresentable intermediate returns an error without publication; callers
must resolve the interval themselves. Diagnostics count attempted/accepted
half-steps, with zero Newton iterations and zero error-estimate field (no
estimate was computed). No simulation-wide accuracy or speed guarantee follows
from local-source comparisons. Do not substitute this complete-interval
operation into an existing host IMEX stage without a separate analysis.

## Exchange and publication

Validated single-species electron-flavor number reactions are entirely charged
current; heavy flavor has zero electron-lepton weight. Consequently the signed
stage number increments, with the same tableau weights, supply charged-current
lepton quadrature. Small stage increments are formed without subtracting rounded
endpoints. Internal number stages retain a second binary64 limb so sub-ulp
changes feed subsequent stage sources; accepted signed increments also use
compensated summation. Strongly
damped number endpoints use the shared scaled backward-Euler quotient to avoid
losing a small retained number by cancellation.

Radiation energy/momentum exchange is the accepted endpoint difference, and
matter receives its exact negative densitized partner. Composition exchange is
`-dL_rad_cc/n_b_cons`, with the existing positive undensitized Eulerian baryon
normalization. The independently integrated lepton increment may retain a change
lost in the rounded N endpoint; this is physical quadrature, not a floor repair.

Every physical stage must satisfy realizability, number/current floors, and
enabled mean-energy bounds. Shifted SDIRK bases must satisfy E/F admissibility
and the N floor; they are not physical endpoints for mean-energy bounds.
There is no endpoint repair or silent angular-model substitution. Any observed
closure fallback, including a rejected trial, fails the operation. L-stability
alone does not guarantee positivity; inadmissible stages require subdivision
and may exhaust the caller's resources.

State and exchange are published together only after the entire interval
succeeds. Both remain unchanged on any failure, including one after accepted
partial substeps; diagnostics still report attempted work. Input/output state
may alias. Zero duration validates the same inputs/current/bounds and returns
the original state with zero exchange.

## Scope and compatibility

Only the established validated single-species rate bundles are supported.
Kirchhoff consistency is mandatory; zero absorption with arbitrary nonzero
emissivity is not an admissible escape from the existing rate contract. Pair
channels and enabled transported-spectrum evolution are explicitly rejected.
An available spectral descriptor alone does not activate spectral evolution;
this operation uses only frozen grey coefficients.

The existing E/F-only integrator and ordinary source dispatcher remain unchanged.
Do not call the ordinary source dispatcher on the new result to add N/exchange:
that would evolve E/F again. Likewise, inserting this complete interval solve
inside a host's existing IMEX stage requires a separate time-discretization
analysis. No default, fixture, corrected-THC expectation, or agreement gate is
changed by the new entry point. Comparisons must distinguish discrete-root
accuracy, continuous-time accuracy, and angular-model differences.

Implementation: `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_time_integrator.c`.
Focused regression: `Unit_Tests/unit_test_m1_time_integrator.c`.
