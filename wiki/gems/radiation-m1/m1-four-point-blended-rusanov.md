# Four-point blended Rusanov transport

`ghl_m1_compute_neutrino_four_point_transport_flux` is the canonical
neutrino face operation. It combines a two-state symmetric Rusanov low flux
with a centered high flux using four stencil states. The implementation is
componentwise and applies the same policy to `N`, `E`, and each covariant
`F_i`; it does not construct an HLL intermediate state.

The current implementation is in
[`ghl_m1_four_point_blended_rusanov.c`](../../../GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c),
with the public contract and component ordering in
[`ghl_m1_flux.h`](../../../GRHayL/include/ghl_m1_flux.h).

## Inputs and high/low fluxes

The stencil is `{j-1, j, j+1, j+2}`. Physical fluxes `f_L` and `f_R` belong
to cells `j` and `j+1`, respectively. The scalar speed supplied for each
side is nonnegative; the operation uses

```text
a = max(speed_L, speed_R).
```

For each transport component `q`, the high and low candidates are

```text
f_high[q] = 0.5 * (f_L[q] + f_R[q])

f_low[q]  = 0.5 * (f_L[q] + f_R[q])
              - 0.5 * a * (U_R[q] - U_L[q]).
```

Here `U_L` and `U_R` are the middle stencil states `j` and `j+1`. The high
candidate is the centered physical-flux average; the low candidate adds
Rusanov dissipation using the state jump. The caller remains responsible for
computing physical E/F and number fluxes from repaired states and closures.

The low-flux core calls `ghl_rusanov_candidate_finite` in
[`ghl_calculate_Rusanov_flux.c`](../../../GRHayL/Radiation/ghl_calculate_Rusanov_flux.c),
also used by the two-state M1/number wrappers. It retains the ordinary finite
double expression, with explicit FMA and half-scaled retries for overflowing
intermediates whose final flux is representable. Prepared operands can carry a
host volume scale, so this shared scalar contract does not impose an artificial
magnitude cap. Existing finite-jump, overflowing-jump and cancellation endpoints
are checked in
[`unit_test_rusanov_flux.c`](../../../Unit_Tests/unit_test_rusanov_flux.c); the
four-point owner also checks subnormal-speed dissipation. Removing the retry
would turn established successful finite endpoints into errors. Genuinely
nonfinite final candidates are rejected before publication; no extended-precision
arithmetic or relaxed accuracy gate is involved.

## Componentwise four-point limiter

For each component, form

```text
d_minus = U[j]   - U[j-1]
d_center = U[j+1] - U[j]
d_plus  = U[j+2] - U[j+1].
```

With `theta = m1_params->minmod_theta`, the limiter is:

- if all three differences have the same nonzero sign,

  ```text
  phi = min(1, theta*d_minus/d_center, theta*d_plus/d_center);
  ```

- if both outer differences have a nonzero sign opposite to `d_center`, set
  `sawtooth = true`;
- otherwise set `phi = 0` and leave `sawtooth = false`.

The implementation accepts `0 <= theta <= 2`. `theta = 0` yields `phi = 0`
for every stencil. This selects the low flux when `A = 1` or the stencil is a
sawtooth; an ordinary optically thick stencil with `A < 1` still blends the
high and low fluxes. The zero-theta case is decided before the ratios are
formed, so an overflowing `d_minus/d_center` cannot turn `0 * inf` into a
`NaN` that `fmin` would resolve to `phi = 1`.
A zero difference does not qualify as a same-sign or opposite-sign pattern,
so it takes the zero-limiter case. The decision is made independently for all five components; a sawtooth
in one component does not change another component's limiter.

## Opacity suppression and final blend

The face opacity and the coordinate spacing form the optical width

```text
tau = kappa_face * delta_x.
```

`delta_x` is coordinate spacing in the selected direction and must use units
consistent with the inverse-length opacity. The suppression factor is

```text
A = 1                                         if tau <= 1
    max(mindiss, min(1, 1/tau))                if tau > 1.
```

For the ordinary limited branch, the final component is

```text
f_num = f_high - A * (1 - phi) * (f_high - f_low).
```

For a sawtooth pattern, the dissipation factor is `1` rather than `A`:

```text
f_num = f_high - (1 - phi) * (f_high - f_low).
```

Thus smooth, optically thin data can retain the high flux. In the ordinary
limited branch, optically thick data has `A >= mindiss`, but the applied
Rusanov contribution is `A * (1 - phi)` and can therefore be smaller than
`mindiss` (or zero when `phi = 1`). The sawtooth branch uses the full
Rusanov difference factor. The diagnostic record reports each component's
`phi`, each sawtooth flag, the common opacity suppression, and the selected
face speed.

## Densitization and policy guards

Coherent positive face geometry is a host precondition here, as in the rest
of the face-transport boundary. The pointwise API validates only the face
`sqrt_detgamma` it consumes (finite and strictly positive), computes the
undensitized blend, and multiplies every component by
`metric_face->sqrt_detgamma` exactly once. Its output is therefore a
densitized face flux. It does not inspect `gammaDD` or
`gammaUU`; a host relying on inverse consistency or the full SPD property
establishes it before the call. The volume-weighted companion performs the
same componentwise blend on host-prepared operands but performs no metric
inspection or additional densitization. See the
[finite-volume boundary](m1-finite-volume-and-face-flux.md) and the
[speed-policy leaf](m1-geometry-and-wave-speed-policy.md).

The canonical operation carries no diffusion-correction flag. It
also does not apply an optical-depth wave-speed cap. Metric light-cone speed
inputs are supplied by the host; see the
[geometry and speed policy](m1-geometry-and-wave-speed-policy.md). Separate
diffusion is an explicitly requested helper and is documented in the
[optional diffusion leaf](m1-thick-limit-and-optional-diffusion.md).

The generic two-state Rusanov and HLL-related shared helpers are not a second
canonical neutrino route. In particular, do not replace this four-point
operation with a historical photon HLL recipe.

## Conservative flux correction

A host that limits transport after computing the face flux can request the
canonical candidate and the full Rusanov flux in one call. Use
`ghl_m1_compute_neutrino_four_point_transport_flux_pair` for pointwise inputs
or `ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux_pair`
for volume-weighted inputs. Both outputs use the same face speed and volume
convention. The Rusanov flux retains the full jump dissipation even at large
optical depth. Supply disjoint output arrays. Both fluxes and the optional
diagnostics are published together on success.

Evidence (scientific/interface requirement): `ghl_m1_flux.h::ghl_m1_compute_neutrino_four_point_transport_flux_pair`; corroboration: `ghl_m1_four_point_blended_rusanov.c::ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux_pair`.

For a cell with an admissible low-order update,
`ghl_m1_transport_cone_blend_factor` bounds the correction toward the
candidate using the supplied energy floor and the flux norm from
`gammaUU`. To check the updated states using the actual face fluxes, pass the
three species bounds and a host admissibility callback to
`ghl_m1_transport_retained_actual_face_factor`. It accepts admissible bounds
directly. Otherwise it tests the zero correction, bisects a common factor,
and rechecks the retained point before publishing it. The host applies the
accepted face flux consistently to both adjacent cells.

Evidence (descriptive behavior): `ghl_m1_transport_limiter.c::ghl_m1_transport_cone_blend_factor`; corroboration: `ghl_m1_transport_limiter.c::ghl_m1_transport_retained_actual_face_factor`.

## Failure behavior

The implementation validates all stencil states, physical fluxes, speeds,
opacity, spacing, limiter controls, and intermediate products before
publishing output. The pointwise and prepared paths keep candidate values
local; an error leaves the output flux and optional diagnostics unchanged.
This matters to hosts that reuse an output buffer across faces.

Relevant focused evidence is in
[`unit_test_m1_thcm1_blended_rusanov.c`](../../../Unit_Tests/unit_test_m1_thcm1_blended_rusanov.c),
[`unit_test_m1_neutrino_rusanov_flux.c`](../../../Unit_Tests/unit_test_m1_neutrino_rusanov_flux.c),
and the external retained transport fixtures replayed by the ordinary runner
by default, as described in the
[M1 fixture guide](../../../docs/raw/Radiation_unit_tests.md#stored-reference-boundary). The
[M1 test guide](../../../docs/raw/Radiation_unit_tests.md) explains the pointwise and
variable-volume evidence boundary.

## Sources

- [Four-point transport declarations](../../../GRHayL/include/ghl_m1_flux.h)
- [Four-point flux implementation](../../../GRHayL/Radiation/ghl_m1_four_point_blended_rusanov.c)
- [Transport limiter and callback](../../../GRHayL/include/ghl_m1_transport.h)
- [Cone and face-factor searches](../../../GRHayL/Radiation/ghl_m1_transport_limiter.c)

Use the [M1 integration contract](../../../docs/raw/Radiation_integration_contract.md),
the [shared build manifest](../../../GRHayL/Radiation/make.code.defn), and the
[neutrino build manifest](../../../GRHayL/Radiation/Neutrinos/make.code.defn)
to distinguish compiled current behavior from uncompiled files.
