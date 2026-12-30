# Thick limit and optional diffusion flux

The M1 library contains a public thick-limit scalar and an optional
energy-flux diffusion correction. These helpers are useful for experiments or
downstream methods that explicitly select them. They are not part of the
canonical neutrino four-point blended Rusanov route: that route uses metric
light-cone speeds, does not apply a speed cap, and does not expose a diffusion-policy flag.

## Thick-limit comoving energy

[`ghl_m1_compute_Jthick`](../../../GRHayL/Radiation/ghl_m1_Jthick.c) computes
the thick-limit comoving energy estimate from an Eulerian state and fluid
velocity:

```text
J_thick = 3 / (2 W^2 + 1)
          * ((2 W^2 - 1) E - 2 W^2 F_i V^i).
```

The helper returns a validity flag. A successful return means that the
calculation completed; it does not certify that the candidate is usable. The
candidate must be finite and strictly positive, and callers must inspect
`Jthick_is_valid`, before passing it to the diffusion correction. A nonpositive
or nonfinite candidate is reported as invalid rather than repaired into a
diffusion state.

## Optional diffusion inputs

[`ghl_m1_compute_diffusion_flux`](../../../GRHayL/Radiation/ghl_m1_diffusion_flux.c)
is an energy-flux helper. The neutrino wrapper
`ghl_m1_compute_neutrino_diffusion_flux` obtains `chi_tr` from
`rates_face->kappa_tr` and otherwise uses the same interface. The caller
supplies:

- an already computed densitized thin-side numerical energy flux (the public
  parameter is historically named `hll_flux_tildeE`);
- `E_star`, the interface energy used for the shift term;
- valid left and right `J_thick` values;
- a face gradient of `J_thick`;
- face `W` and `V^i`;
- transport opacity `chi_tr`, diffusion coefficient `D_face`, and proper
  normal length `delta_l`.

In static matter with zero shift, use `ghl_m1_compute_static_diffusion_flux` and supply the coordinate gradient of `log(lapse)`. It uses `grad J + 4 J grad log(lapse)` at the face, which vanishes in thermal equilibrium when `lapse^4 J` is constant. For discrete gradients, equilibrium cancellation requires compatible face reconstructions.

The diffusion kernel does not construct a face coefficient from cell rates. If
the host wants the available harmonic choice, it can use
[`ghl_m1_compute_harmonic_diffusion_coefficient`](../../../GRHayL/Radiation/ghl_m1_utils.c)
and validate `D_face` before the call. For neutrinos, use the
[full endpoint opacities](neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces)
for the current stage when assembling `chi_tr`. These include any active
transported scaling, partner extinction and inelastic drag. Adding the
inverse-pair opacity again would count it twice.

## Optical-depth blend

The optional helper forms

```text
tau_face = chi_tr * delta_l.
```

It returns the original input energy flux unchanged when `tau_face` is below
`m1_params->zeta_min`, either `J_thick` input is invalid, or the supplied face
velocity fails the timelike consistency check. In these no-op cases the blend
factor is `a_face = 1` when that output is requested.

These no-op cases return `ghl_success` and publish the input flux and blend
factor. Every non-success return, including direction, metric, gradient, and
late arithmetic failures, leaves each non-NULL output argument unchanged.

When the inputs are valid, it uses

```text
a = exp(-tau_face)
J_face = 0.5 * (J_thick_L + J_thick_R)
F_adv = (4/3) W^2 V^d J_face
F_diff = W D_face * (gamma^di grad_i J_face + V^d V^i grad_i J_face)
F_asym = F_adv - F_diff.
```

The asymptotic coordinate energy flux is

```text
f_asym_tilde = sqrt_detgamma
               * (alpha F_asym - beta^d max(E_star, E_min)).
```

Here `E_min` is zero for positive-state admission and `E_floor` for floor-based admission.

The published corrected energy flux is

```text
f_tilde = a * f_input_tilde + (1 - a) * f_asym_tilde.
```

Thus the input numerical flux dominates at small optical depth (`a -> 1` as
`tau_face -> 0`) and the thick-limit asymptotic flux dominates as `tau_face`
grows (`a ~ 4.5e-5` at `tau = 10`). The exponential blend law replaces the
historical `tanh(1 / tau_face)`: with the implicit scattering source active,
the slower tanh decay left a residual hyperbolic energy-flux dissipation of
order `c/(2 chi_tr)` that stalled grid convergence in the Radice+2022 Sec. 4.2
diffusion limit. The exponential blend removes that floor. The helper validates
the direction, finite scalar inputs, nonnegative opacity and diffusion
coefficient, and positive length. On the active path it checks finite
gradients, face-velocity timelike consistency with the supplied metric, and
arithmetic finiteness before publishing either output. Metric symmetry,
positive definiteness, inverse consistency, and determinant consistency remain
caller prerequisites; these local checks do not establish full metric coherence.

## Scope of the correction

This helper corrects only the energy flux. It does not replace the five
component four-point transport operation, does not update number flux, and
does not provide a coupled E/F/N diffusion scheme. It also does not alter
source terms or the local implicit update.

The four-point APIs have no diffusion-policy flag and do not apply this
correction. A host must choose and document an explicit downstream method
boundary; applying this correction after the canonical four-point blend would
violate that route's no-separate-diffusion contract.

## Geometry and current policy

`delta_l` is a proper face-normal length, distinct from the four-point
`delta_x` coordinate spacing. See the
[geometry and wave-speed leaf](m1-geometry-and-wave-speed-policy.md). The
diffusion path checks that `W_face` agrees with the metric norm of `V_face` and
that the velocity remains subluminal. The current helper uses
`rates_face->kappa_tr` for `chi_tr`; it does not apply the canonical
four-point opacity suppression factor.

## Evidence and historical context

The focused implementation check is
[`unit_test_m1_diffusion_flux.c`](../../../Unit_Tests/unit_test_m1_diffusion_flux.c).
The ordinary runner downloads the pinned external fixtures by default, or
uses a directory supplied through `M1_FIXTURE_DIR`. It passes
`jthick_thcm1.bin` to that test and it replays the retained baseline/perturbed
radiation RNG pairs from the package.
Each endpoint is evaluated by GRHayL and compared directly with the retained
values attributed to the THC_M1 `calc_Pthick` result projected to comoving `J`;
the paired replay also compares `G(x1)-G(x0)` with `T(x1)-T(x0)` using the
existing fixture policy. This is scalar thick-limit replay, not evidence for
full-grid thick-limit convergence or verified THC_M1 provenance.
Each retained baseline/perturbed pair is exercised under the existing
`pointwise_a1_a2_v1` policy by
[`m1_thcm1_fixture_compare_paired`](../../../Unit_Tests/m1_helpers/m1_thcm1_fixture_utils.c),
which evaluates every endpoint against its retained baseline or perturbed
reference and then gates the perturbed-minus-baseline response against the
corresponding retained pair difference; every comparison is normalized by the
fixture `normalization` array and must clear the policy's absolute and
relative tolerances before the pair is accepted. The optional
Fick helper is not cross-code compared because THC_M1 has no one-to-one public
operation for that caller-prepared corrected flux; its local boundary and
arithmetic checks remain the appropriate coverage. The shared source and API are
[`ghl_m1_diffusion_flux.c`](../../../GRHayL/Radiation/ghl_m1_diffusion_flux.c),
[`ghl_m1_Jthick.c`](../../../GRHayL/Radiation/ghl_m1_Jthick.c), and
[`ghl_m1_flux.h`](../../../GRHayL/include/ghl_m1_flux.h).

The photon-era speed-cap and diffusion discussion is background for why these
helpers exist, but current neutrino callers
must follow the separate canonical-path restriction in the
[integration contract](../../../docs/raw/Radiation_integration_contract.md).
