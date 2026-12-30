# M1 geometry and wave-speed policy

The current neutrino transport speed policy is deliberately simple: use the
metric light cone at the face, without an optical-depth cap. Geometry is still
part of the numerical contract because the lapse, shift, spatial metric,
inverse metric, determinant, coordinate spacing, and proper normal spacing
must not be mixed accidentally.

## Coherent face geometry

Every face operation must use one coherent
[`ghl_metric_quantities`](../../../GRHayL/include/ghl.h) record. A
symmetric positive-definite `gammaDD` whose inverse matches the supplied
`gammaUU` is a host precondition documented in
[`ghl_m1_flux.h`](../../../GRHayL/include/ghl_m1_flux.h). Local kernel checks do not
establish the complete metric's coherence. The pointwise
four-point face flux additionally requires a finite positive `sqrt_detgamma`,
which it uses for its one output densitization.

The face record supplies:

- `alpha`, the lapse;
- `betaU[i]`, the contravariant shift;
- `gammaDD[i][j]`, the spatial metric;
- `gammaUU[i][j]`, its inverse; and
- `sqrt_detgamma`, the spatial-volume factor used for one pointwise flux
  densitization.

Do not average `gammaDD`, `gammaUU`, and `sqrt_detgamma` independently if that
breaks inverse consistency. The face metric is also the metric used by the
physical flux, speed, and optional diffusion calculations at that face.
Checks depend on the operation: the pointwise four-point API checks the
`sqrt_detgamma` it consumes, the volume-weighted four-point API inspects no
metric, and the raw-speed helper checks the scalars entering its products.

## Raw light-cone speeds

For coordinate direction `d`,
[`ghl_m1_compute_raw_lightcone_speeds`](../../../GRHayL/Radiation/ghl_m1_wavespeeds.c)
returns the signed coordinate speeds

```text
s_minus_raw = -beta^d - alpha * sqrt(gamma^dd)
s_plus_raw  = -beta^d + alpha * sqrt(gamma^dd).
```

Because the helper trusts metric coherence, its checks target the scalars
consumed by its products: it validates `lapse * sqrt(gammaUU[d][d])` (finite
and positive) and the two resulting endpoint values, without re-establishing
full positive definiteness or `gammaDD`/`gammaUU` inverse consistency.

The public `ghl_m1_compute_wavespeeds` wrapper additionally clips these
endpoints to the HLL envelope with `min(0, s_minus_raw)` and
`max(0, s_plus_raw)`. That clipping helper is useful to shared compatibility
callers; it is not the canonical neutrino four-point interface.

The four-point API receives the adjacent nonnegative speed scalars accepted by
its contract and takes their maximum for the Rusanov dissipation. A host must
map its raw light-cone estimate to that scalar consistently, without applying
an optical-depth cap. The current four-point implementation rejects negative,
nonfinite speed inputs and records the selected maximum in its diagnostics.

There is no closure-dependent M1 eigenvalue solve in this transport path. The
full M1 closure is still needed to construct the physical E/F fluxes, but it
does not replace the metric light-cone speed policy.

## Optional thin-limit speed estimate

A host can explicitly request `ghl_m1_compute_thin_limit_characteristic_speed`.
For a pencil beam at the realizability boundary, let
`n^d = F^d / sqrt(F_i F^i)`. The helper takes the larger of the two absolute
coordinate speeds `|±alpha n^d - beta^d|` and bounds it by the metric
light-cone speed. In flat space a beam transverse to the face gives zero.
For finite angular width or zero flux the helper returns the light-cone speed. The canonical
four-point path takes its speed inputs from the host.

Evidence (descriptive behavior): `ghl_m1_wavespeeds.c::ghl_m1_compute_thin_limit_characteristic_speed`; corroboration: `unit_test_m1_diffusion_flux.c::ghl_m1_compute_thin_limit_characteristic_speed`.

## Coordinate spacing versus proper normal spacing

The four-point opacity suppression uses `delta_x`, the coordinate spacing in
the selected direction:

```text
tau_four_point = kappa_face * delta_x.
```

It is not the proper face-normal thickness. When a proper normal length is
needed, the current helper
[`ghl_m1_compute_face_normal_delta_l`](../../../GRHayL/Radiation/ghl_m1_utils.c)
uses the face geometry to provide the corresponding `delta_l`. In the
coordinate-direction convention used by the methods contract, the geometric
relationship is

```text
delta_l = delta_x / sqrt(gamma^dd).
```

Use `delta_x` for the four-point limiter's opacity factor and `delta_l` for
the optional thick-limit diffusion optical depth. Substituting one for the
other changes the numerical method on a non-unit or non-Euclidean metric.

## Densitization and index placement

Radiation states use covariant `F_i`, while the physical energy flux uses the
raised component `F^d = gamma^di F_i`. The momentum physical flux uses the
mixed pressure component `P^d_i`. The shift terms are applied before
densitization:

```text
f_E^d   = alpha F^d - beta^d E
f_F_i^d = alpha P^d_i - beta^d F_i.
```

These product differences use a binary64-only compensated fallback when both
individual products overflow but their difference is representable. Its use is
bounded to the physical E/F fluxes, the neutrino Rusanov number fluxes, and the
physical neutrino number flux. Ordinary finite products take the direct path.
Finite operands that still produce a nonrepresentable result fail closed at
the owning kernel's existing finiteness check.

The private arithmetic header disables Clang contraction so the overflow
decision observes the same two rounded products in every translation unit; an
implicit fused multiply-add could otherwise bypass the fallback. The fallback
itself uses `frexp`, `scalbn`, and `fma` on `double` values and introduces no
extended-precision or platform-width branch.

The pointwise four-point operation then multiplies the completed numerical
flux by `sqrt_detgamma` once. A host using volume-prepared operands follows a
different contract and must not add this factor in the library; see the
[finite-volume leaf](m1-finite-volume-and-face-flux.md).

## What is intentionally not combined

The current canonical sequence is:

1. construct repaired states and closures;
2. construct physical E/F and number fluxes;
3. derive adjacent metric light-cone speed inputs;
4. call four-point blended Rusanov; and
5. apply the returned flux in the host divergence.

An optical-depth speed cap is not inserted between steps 3 and 4. The
four-point signature carries no diffusion selector and applies no separate
diffusion correction. The optional
diffusion helper has its own proper-length, face-velocity, and thick-limit
contract, documented in the
[thick-limit leaf](m1-thick-limit-and-optional-diffusion.md).

Photon-era capped speeds and HLL-oriented choices do not apply where they
conflict with the
[M1 integration contract](../../../docs/raw/Radiation_integration_contract.md).

## Implementation and evidence

The shared speed and physical-flux kernels are compiled by
[`Radiation/make.code.defn`](../../../GRHayL/Radiation/make.code.defn); the
neutrino transport wrapper is compiled by
[`Radiation/Neutrinos/make.code.defn`](../../../GRHayL/Radiation/Neutrinos/make.code.defn).
The public declarations and comments in
[`ghl_m1_flux.h`](../../../GRHayL/include/ghl_m1_flux.h) are the interface authority.

Focused local checks include
[`unit_test_m1_neutrino_rusanov_flux.c`](../../../Unit_Tests/unit_test_m1_neutrino_rusanov_flux.c),
[`unit_test_m1_thcm1_blended_rusanov.c`](../../../Unit_Tests/unit_test_m1_thcm1_blended_rusanov.c),
and the generic shared flux test
[`unit_test_rusanov_flux.c`](../../../Unit_Tests/unit_test_rusanov_flux.c).
They exercise local operations and fixture comparisons; they do not prove a
complete downstream mesh evolution or a continuum convergence result.
