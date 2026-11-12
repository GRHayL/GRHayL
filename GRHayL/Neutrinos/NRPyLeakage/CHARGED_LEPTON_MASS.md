# Finite charged-lepton mass and charged-current thresholds

In configured builds, use `--enable-charged-lepton-mass` for electron/positron
massive phase space and energy-resolved Fermi blocking. The setting defaults
off and retains the original algebraic leakage and M1 formulas, including the
selected weak-magnetism settings. The generated `ghl_build_config.h` keeps the
library and installed inline helpers aligned. Direct builds that bypass
`configure` may still define `NRPyLeakage_enable_charged_lepton_mass=1`, but
must apply it consistently across library and consumer translation units.
The installed forwarding header is `ghl_nrpyleakage_charged_lepton_mass.h`;
implementation belongs to NRPyLeakage. No EOS struct, runtime cache key,
species convention or host API changes.

With sign s=+1 for nue and -1 for anue, the thermal static-nucleon model is

```
E_l = E_nu + s*q
P(E_nu) = E_l sqrt((E_l-m_e)(E_l+m_e)) Theta(E_l-m_e)
j(E_nu) = C n_reverse P(E_nu) f_l(E_l)
chi(E_nu) = C n_forward P(E_nu) [1-f_l(E_l)]
C = c sigma_0 (1+3 alpha^2)/(4 m_e^2)
```

The existing density-derived nucleon overlaps and
`q = muhat - T*(eta_n-eta_p)` are unchanged. Consequently
`j/chi = exp((mu_nu-E_nu)/T)` with `mu_nu=s*(mu_e-muhat)`.
There is no new mean-field prescription or effective-mass input. The existing
EOS reconciliation can differ substantially from the vacuum neutron-proton
mass gap; callers must not interpret it as a newly implemented mean field.

The same spectral phase factor enters emission and absorption. Leakage
integrates `E^2 j(1-f_nu)` and `E^3 j(1-f_nu)`; its ordinary absorption
moments integrate `E^(2,3) chi f_nu`, divided by the existing equilibrium
Fermi moments. M1 consumes the material emission before neutrino blocking,
and retains its existing LTE stimulated-extinction construction `j_grey/U_eq`.
This preserves number/energy pairing, species signs and matter-source
bookkeeping. Scattering, pair, plasmon, bremsstrahlung and diffusion algebra
are unchanged. Massive quadrature also applies the existing weak-magnetism
spectral factor, when selected, in both inverse reactions.

Composite eight-point Gauss-Legendre quadrature uses a squared coordinate
inside each panel to remove the threshold square root. Panels span at most
`NRPyLeakage_cc_quadrature_step*T` (default 2T); both Fermi surfaces and an
additional 48T tail are covered. The panel-width override is a convergence
control, not a new physical parameter. Dilute absorption cancels the common
neutrino fugacity before normalization. The inherited approximate complete
Fermi integrals still normalize absorption and define M1 equilibrium moments;
this is a distinct error from the new spectral quadrature.

The panel width must be finite and positive, and the resulting panel count
must fit in a positive `int`. Invalid settings return
`ghl_error_nrpyleakage_blocking` without publishing output moments.

## Free-nucleon thresholds and scope

The static approximation has `E_min=max(0,m_e-s*q)`; for a vacuum mass gap,
anti-nue begins near 1.80433 MeV. A free proton at rest instead has the exact
inverse-beta threshold

```
E_th = ((m_n+m_e)^2-m_p^2)/(2m_p) ~= 1.80607 MeV.
```

`nrpyl_cc_two_body_threshold` computes the general invariant expression.
The optional build setting `NRPyLeakage_cc_free_nucleon_kinematics=1`, used
with the mass correction enabled, uses the common CM phase factor E_l* p_l*
with `s_invariant=M_initial^2+2 M_initial E_nu`. This produces the exact
threshold and square-root onset for isolated free nucleons. For the existing
EOS q it is a kinematic approximation with final mass M_initial-s*q, not an
EOS effective-mass model. Occupations still use E_nu+s*q so detailed balance
with the existing population closure is preserved. It is **not** an exact
thermal nucleon response, angular differential cross section or recoil energy
redistribution. The static setting is the appropriate matched comparison to
nuX's current beta kernel. Do not combine the optional CM phase model with
charged-current weak magnetism: both contain kinematic recoil contributions.

These approximations omit nucleon thermal motion, inverse neutron decay,
Coulomb/radiative corrections and a full in-medium dynamic response. Static
thresholds are not exact laboratory thresholds; an exact laboratory cutoff
is not a sharp finite-temperature threshold either. Near-threshold validation
must label the selected approximation.

References: [Bruenn (1985)](https://articles.adsabs.harvard.edu/pdf/1985ApJS...58..771B),
[ILEAS Appendix B/C](https://doi.org/10.1093/mnras/stz613),
[Vogel & Beacom (1999)](https://arxiv.org/abs/hep-ph/9903554).
The companion `charged_lepton_mass_validation` directory contains executable
analytical, nuX, legacy/M1 and performance checks.
