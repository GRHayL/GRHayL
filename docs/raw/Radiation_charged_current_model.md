# Charged-current coefficient convention

The physical M1 rate backend uses the existing massless-lepton, shifted
free-nucleon spectral parent of NRPyLeakage. This is not a dense-response or
finite-lepton-mass extension. By default its capture shift is
`q = muhat - T*(eta_n-eta_p)`, with density-derived kinetic nucleon populations.
The sign is positive for electron neutrinos and negative for antineutrinos;
in units of T, the charged-lepton energy is `x + sign*q/T`, with both energies
nonnegative. The material-equilibrium neutrino degeneracy is
`sign*(mu_e-muhat)/T`.

At each energy the reciprocal collision operator is

```
C = j*(1-f) - chi*f = (j+chi)*(f_eq-f),
j/chi = exp(eta_nu_eq-x).
```

Here `j` is material emission **before** final-neutrino blocking; `chi` is
ordinary absorption including charged-lepton vacancy. The coefficient of a
linear relaxation operator is `j+chi`, not `chi`. Number and energy moment
measures are proportional to x squared and x cubed, respectively.

By default the provider uses matter-LTE spectral weighting. Detailed
balance then gives

```
eta_N = integral(j*x^2),       kappa_a_N = eta_N/n_eq,
eta_E = integral(j*x^3),       kappa_a_E = eta_E/J_eq.
```

These effective moments equal the independently integrated `(j+chi)*f_eq`
moments divided by their equilibrium densities. The raw adapter obtains j's
moments from the existing shifted Fermi polynomial before its representative-
energy neutrino vacancy is applied. The adapter also retains the blocked beta
emission and ordinary absorption used by leakage. Setting
`medium.disable_stimulated_absorption` selects the ordinary absorption moments
as the M1 relaxation coefficients.

The provider's beta/Kirchhoff mismatch diagnostic continues to compare the old
blocked leakage number emission with the old ordinary-opacity equilibrium
product. It does not compare the corrected material j against the new source,
and is not a physical detailed-balance acceptance test.

This normalization makes the empty-bath intercept and LTE-shaped amplitude
relaxation slope consistent with the parent operator. It also removes the
representative-energy charged-lepton vacancy from the production M1 coefficient
construction through the detailed-balance identity. It does **not** determine
the spectrum from transported J and n, integrate blocking for legacy leakage,
or supply a separate flux-weighted spectrum. Radiation with a different spectral
shape still requires a state-dependent moment model. The established Fermi
integral fits and simplified nucleon response retain their own errors.

With `medium.disable_stimulated_absorption`, the M1 provider takes the number and energy opacities from the ordinary grey absorption moments, including charged-lepton vacancy. It forms the source intercepts as `kappa_a_N*n_eq` and `kappa_a_E*J_eq`. This comparison preserves the LTE fixed point and charged-current lepton bookkeeping. The raw blocked capture emissivity still enters the mismatch diagnostic.

Setting `disable_nucleon_blocking` uses the EOS free fractions as the initial target populations. Setting `disable_reaction_shift` uses `q=0` for capture and inverse absorption, including on a populated target at a single-species endpoint. Scalar decay uses its own EOS gap. All selections keep the EOS neutrino chemical potential in the LTE targets. Independently switching the capture shift or target weights changes the spectral reciprocity assumptions behind the default derivation.

The opt-in transported-spectrum model retains the material CC emission
and absorption coefficients. A shifted threshold and charged-lepton vacancy
prevent a general energy-squared scaling. The provider uses the configured
capture shift and nucleon target weights for the charged-current moments.
The retained recoil and weak-magnetism correction applies to neutral-current
scattering on free nucleons.
[Transported-spectrum model](Radiation_transported_spectrum.md) · [Neutral-current recoil](Radiation_nc_recoil.md)

`unit_test_m1_charged_current_coefficients` fixes the material normalization
independently of backend assembly using the established FD helper, covers both
electron flavors and signed degeneracies, and checks collision intercepts and
amplitude slopes. Independent spectral quadrature is required to assess the
parent physical model and the FD fits; this algebraic regression does not
establish production-EOS or arbitrary nonequilibrium accuracy.

The development decisions record the accuracy and cost of the finite-mass
and quasiparticle models evaluated for this branch.
[Finite charged-lepton mass](../../wiki/gems/neutrinos/interaction-development-decisions.md#finite-charged-lepton-mass) · [Mean fields and effective masses](../../wiki/gems/neutrinos/interaction-development-decisions.md#mean-fields-and-effective-masses)
