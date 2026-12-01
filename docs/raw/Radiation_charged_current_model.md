# Charged-current coefficient convention

The physical M1 rate backend uses the existing massless-lepton, shifted
free-nucleon spectral parent of NRPyLeakage. This is not a dense-response or
finite-lepton-mass extension. Its reaction shift remains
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

The provider retains its existing matter-LTE spectral weighting. Detailed
balance then gives

```
eta_N = integral(j*x^2),       kappa_a_N = eta_N/n_eq,
eta_E = integral(j*x^3),       kappa_a_E = eta_E/J_eq.
```

These effective moments equal the independently integrated `(j+chi)*f_eq`
moments divided by their equilibrium densities. The raw adapter obtains j's
moments from the existing shifted Fermi polynomial before its representative-
energy neutrino vacancy is applied. It retains the old blocked beta emission
and ordinary absorption separately as leakage diagnostics. The legacy leakage
API and its physical approximation are unchanged; ordinary leakage opacity
must not be supplied directly as a fermionic M1 relaxation coefficient.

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

The frozen bundle ABI, channel masks, electron-lepton signs, pair channel
separation and heavy-flavor multiplicity are unchanged. The host consumes the
new effective scalar coefficient through the same collision and face interfaces;
electron inverse-pair face opacity remains an additional, separate contribution.
Material emission is not rescaled when the radiation field changes at fixed
matter. Configured synthetic-rate providers retain their declared model.

The opt-in [transported-spectrum model](Radiation_transported_spectrum.md)
applies the approximate r² closure to the stored grey coefficients and leaves
the material emission intercept unchanged. It performs no transported-energy
quadrature or microscopic-response fallback. Material coefficients still use
the provider's configured phase-space and weak-magnetism helpers.

`unit_test_m1_charged_current_coefficients` fixes the material normalization
independently of backend assembly using the established FD helper, covers both
electron flavors and signed degeneracies, and checks collision intercepts and
amplitude slopes. Independent spectral quadrature is required to assess the
parent physical model and the FD fits; this algebraic regression does not
establish production-EOS or arbitrary nonequilibrium accuracy.

The development decisions record the finite-mass and explicit quasiparticle
models evaluated for this branch.
[Interaction development decisions](../../wiki/gems/neutrinos/interaction-development-decisions.md)
