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
adds state-dependent one-dimensional averaging of the stimulated coefficient.
It anchors the averages to this material normalization and leaves the material
emission intercept unchanged. It uses the canonical phase-space and
weak-magnetism helpers selected by the provider's build options.

`unit_test_m1_charged_current_coefficients` fixes the material normalization
independently of backend assembly using the established FD helper, covers both
electron flavors and signed degeneracies, and checks collision intercepts and
amplitude slopes. Independent spectral quadrature is required to assess the
parent physical model and the FD fits; this algebraic regression does not
establish production-EOS or arbitrary nonequilibrium accuracy.

## Explicit quasiparticle mean field and effective masses

Enabling `medium.use_dU` or `medium.use_dm_eff` selects the finite
**equal-momentum** quasiparticle response in leakage and M1. The host must
provide `has_quasiparticles`, absolute positive effective masses
`m_n_eff_MeV`, `m_p_eff_MeV`, kinetic chemical potentials
`mu_n_kin_MeV`, `mu_p_kin_MeV`, and `nb_fm3`. A kinetic chemical potential
excludes both the effective rest mass and the additive vector potential.
For each state these occupations must reproduce the EOS free neutron and
proton fractions. The supplied baryon density must match the material density.
Missing data or inconsistent thermodynamics return a medium error; the code
does not infer absolute masses from their difference.

Write `q = (use_dm_eff ? dm_eff : vacuum_gap) + (use_dU ? dU : 0)`.
The reciprocal rates integrate

```
k_i(p) = sqrt(p*p + m_i*m_i) - m_i,
f_i(p) = FD((k_i(p) - mu_i_kin)/T),
gap(p) = q + k_n(p) - k_p(p),
dY_np = p*p dp / (pi*pi (hbar*c)^3 nb) * f_n*(1-f_p),
dY_pn = p*p dp / (pi*pi (hbar*c)^3 nb) * f_p*(1-f_n).
```

The implementation evaluates the kinetic energy in a cancellation-free form.
It uses `gap(p)` inside the charged-lepton phase space and blocking, together
with these same occupations. The compatibility relation is
`mu_n_kin-mu_p_kin = muhat-q`. Thus spectral detailed balance follows at every
momentum, including equal neutron and proton populations. In contrast, the
scalar identity `(Xn-Xp)/(1-exp(-(muhat-q)/T))` assumes equal kinetic
dispersions and is singular at equal populations. It is not used by this
explicit response.

The momentum integral uses composite Gaussian quadrature, controlled by
`NRPyLeakage_qp_step`; existing charged-lepton quadrature controls still apply.
The response includes target populations once. Optional decay uses the same
momentum dependent gap in its complementary lepton phase space. Transported
spectral averaging holds matter temperature and occupations fixed while
changing the neutrino weighting temperature. The feature-disabled path retains
its existing scalar prescription.

This extension resolves unequal quasiparticle dispersions within the
zero-momentum-transfer approximation. It does not supply a dynamic response
at finite momentum transfer, recoil energy redistribution, nucleon
correlations, or additional many-body physics. Agreement with an independent
integral establishes numerical accuracy for this specified model; it does not
by itself establish accuracy against a full interacting-medium calculation.
