# Direct-factor neutral-current recoil and weak magnetism

The material-grey transport correction is compiled in by default in configured
and direct builds. Use `--disable-nc-grey-recoil-form-factors` to omit it from
a configured build, or set `NRPyLeakage_enable_nc_recoil_form_factors=0`
consistently across direct-build library and consumer translation units.
Configured consumers obtain the build setting from `ghl_build_config.h`.

For NRPyLeakage, set `ghl_nrpyleakage_config.nc_recoil = true` and use
the configurable entry points. Keep the same selection when preparing
optical depths and evaluating opacities, matter sources, and luminosities.
Legacy entry points and the default leakage configuration use the original
free-nucleon scattering rates. An explicit request with active free targets
returns `ghl_error_nrpyleakage_blocking` if the table is unavailable or the
requested state lies outside its domain.

The default M1 initializer selects ordinary free-nucleon scattering. Clear
`provider.medium.disable_nc_recoil` to enable recoil for supported states in
a recoil-enabled build. The explicit NRPyLeakage M1 initializer selects recoil
when build support is enabled. Set `medium.disable_nc_recoil` to veto it in
that provider or in a configurable leakage call.

## Momentum-dependent form factors

The correction substitutes the weak Dirac, Pauli, and axial form factors from
Horowitz Appendix B into Eq. 12, using the momentum transfer from Eqs. 13–14.
At incident energy `E` and scattering cosine `mu`, define
`e=E/M`, `r=1/(1+e*(1-mu))`, and `tau=e^2*r*(1-mu)/2`.
The integration evaluates all form factors at each angle using that `tau`.
Recoil, interference, and quadratic terms contribute to one transport cross
section. The correction divides by the Born transport cross section at zero
momentum transfer, using GRHayL's `g_A=1.25`, `sin^2(theta_W)=0.23`, and
`M=939 MeV` for both free targets.

The correction multiplies only free-neutron and free-proton scattering.
It changes scattering opacity and diffusion-dependent leakage for stationary
free nucleons. Number and energy use separate transport averages weighted
by `x^4 f_FD(x,eta)` and `x^5 f_FD(x,eta)`, respectively. The grouped
heavy-lepton species uses the arithmetic sign average at zero degeneracy.

```sh
python tools/generate_nc_recoil_table.py \
  --output GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil_form_factors_table.h
python tools/generate_nc_recoil_table.py --cold \
  --output GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil_cold_table.h
```

## Evaluation and supported inputs

An immutable float table stores positive correction factors on a log-temperature
and linear-degeneracy grid. A four-node Lagrange stencil along each axis
interpolates the factors directly. Near either boundary the stencil shifts
inward. The evaluator checks the interpolated factors for positivity and
finiteness before returning them. It uses one temperature logarithm and
requires neither runtime spectral quadrature nor a mutable rate cache.

The public factor query covers `0.1 <= T <= 50 MeV` and `|eta| <= 40`.
Configured leakage and the M1 material provider use four uniformly spaced
temperature nodes for `0.01 <= T <= 0.1 MeV`. This cold table reaches
`|eta| = 42` on the same one-third degeneracy spacing. Both tables use
the same free-nucleon cross sections and quadrature. At 0.1 MeV their
common nodes have identical stored factors. Above 0.1 MeV the material
domain extends to `|eta| = 40`.
The API guards
the supported GRHayL baseline configuration
(`NRPyLeakage_WM_ga=1.25`, `NRPyLeakage_WM_sinthw2=0.23`,
`NRPyLeakage_WM_mass_MeV=939.0`). Unsupported overrides, invalid or nonfinite
inputs, and out-of-domain states return `ghl_error_nrpyleakage_blocking`. No clipping, extrapolation, unity substitution
or expensive quadrature fallback is performed.

The public `NRPyLeakage_compute_nc_recoil_factors` API returns
`factors[species nue/anue/nux][number/energy][proton/neutron]` and leaves output
unchanged on failure. In a disabled build it returns the same error without
writing output; table data are omitted. The header is installed with the library.

Per-call leakage neutron/proton switches and the M1 scattering-channel mask
suppress evaluation when there are no enabled free-nucleon targets.
M1 raw material rates reject a nonzero heavy-group degeneracy when applying
the free-nucleon correction.
The M1 provider evaluates the recoil table at the material temperature.
The transported closure keeps that contribution at its material value.
The energy-dependent recoil and form factors break the pure energy-squared
law used for the separate point targets.

## Momentum-dependent validation and cost

The 161 × 241 table was checked on 2,858 material and degeneracy
prescriptions, including a random interior panel and probes near its
boundaries. Across 34,296 comparisons of number and energy factors,
the maximum relative difference from independent angular and split
Fermi–Dirac integration was **7.59 × 10⁻⁶**. That reference computes the
cross section in its invariant A/B/C form using Sachs form factors, then
converts to the angular transport moment. Quadrature refinement at the
witness points changed those reference values by less than **5 × 10⁻¹⁴**
relative.

The existing-code comparison combines the `NucFrmFac` routine from
nuX_NuRates with NuLib's differential recoil expression. The comparison
adapter feeds the actual momentum transfer to nuX_NuRates by inverting
its incident-energy mapping. It matches the weak constants, supplies the
resulting form factors to the extracted NuLib expression, and integrates
the same FD moments. Across the same 34,296 comparisons, the maximum
relative difference from the table was **7.59 × 10⁻⁶**. The two
references agreed within **1.85 × 10⁻¹⁴ relative** across that panel.
Across five regression fixtures checked separately, the maximum table
error against each reference was **7.98 × 10⁻⁶ relative**, and the
references agreed within **3.82 × 10⁻¹⁴ relative**.
[nuX_NuRates form factors](https://github.com/jaykalinani/nuX/blob/odesolvers/nuX_NuRates/src/weak_magnetism.hpp) ·
[NuLib recoil expression](https://github.com/evanoconnor/NuLib/blob/master/src/weak_magnetism_correction.F90)

The complete fresh leakage opacity and matter-source call averaged
**1.063 µs**, versus **0.9525 µs** in the matched disabled build and
**0.9405 µs** in unchanged public NRPyLeakage. The individual increment
was **+11.7% of public runtime** and the total was **+13.0%** versus public.
The timing used 53 jointly supported LS220 states. One additional state fell
outside the degeneracy domain and was excluded from both timing arms.

## Source and verification

`NRPyLeakage_nc_recoil.c` evaluates the factors at runtime.
[`tools/generate_nc_recoil_table.py`](../../../tools/generate_nc_recoil_table.py)
integrates over angle and energy offline to produce
`NRPyLeakage_nc_recoil_form_factors_table.h`.
[`unit_test_nrpyleakage_nc_recoil.c`](../../../Unit_Tests/unit_test_nrpyleakage_nc_recoil.c)
checks the public API, reference factors, symmetry and failure contract.
The leakage physics and M1 rate-provider suites cover assembly and routes.
Regeneration of ancestral leakage sources must preserve the correction hooks.
