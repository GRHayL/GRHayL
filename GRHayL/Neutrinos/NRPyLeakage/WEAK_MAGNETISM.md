# Opt-in weak magnetism and approximate recoil

`NRPyLeakage_weak_magnetism.h` owns the correction physics. The public
`ghl_nrpyleakage_weak_magnetism.h` is a forwarding symlink, like the existing
nucleon-blocking and rate-helper headers. M1 consumes this implementation;
no GRHayLM1 host changes are needed.

In configured builds, select the charged-current and scattering corrections
independently with:

```text
./configure --enable-weak-magnetism-cc --enable-weak-magnetism-scattering
```

The corresponding configure switches are also independently disableable, and
both features default off. Configured library sources and installed inline
helpers share the generated `ghl_build_config.h`. Direct builds that bypass
`configure` retain the compiler definitions
`NRPyLeakage_enable_weak_magnetism_ab` and
`NRPyLeakage_enable_weak_magnetism_sc`; define them consistently for library
and consumer translation units. Disabled preprocessing retains the original
expressions and arithmetic order. No public structure or function ABI changes.

Horowitz, PRD 65, 043001 (2002), DOI 10.1103/PhysRevD.65.043001,
Eq.22 supplies absorption/emission factors. Scattering uses the reduced
Legendre-coefficient treatment implemented by nuX_NuRates `WMScatt`, normalized
as `(h0*R0-h1*R1/3)/(h0-h1/3)`, where `h0=cv(0)^2+3ca(0)^2` and
`h1=cv(0)^2-ca(0)^2`. It has no linear recoil or sign-dependent
neutrino/antineutrino interference term; it is not the fuller Eqs.12/32
transport correction. Appendix B10--B17 gives effective form factors, with
angle-independent representative momentum transfer. The default couplings
remain NRPyLeakage's `alpha` and `sinthw2`, and the correction nucleon mass is
939 MeV. Override `NRPyLeakage_WM_ga`, `NRPyLeakage_WM_sinthw2`, and
`NRPyLeakage_WM_mass_MeV` only when intentionally matching another convention.
The baseline cross-section constants are not changed by these overrides.

Number and energy moments get distinct FD-weighted correction ratios. Beta
moments use the existing threshold-shifted spectral polynomial, multiplying
the original moment after its representative-energy blocking factor. M1's
unblocked material beta emissivity receives the same emission correction;
the provider continues to construct effective absorption through Kirchhoff's
law. Scattering uses FD powers four and five, and separate proton/neutron
factors. Spectral scattering factors are identical for neutrinos and
antineutrinos; different FD spectra can still yield different grey factors.
The grouped heavy-lepton spectrum and multiplicity are unchanged.

The new correction ratios use fixed Gauss-Legendre quadrature with resolved
FD panels; existing Fermi fits, nucleon blocking, optical-depth iteration,
leakage diffusion, grey transport and collision algorithms are unchanged.
These extra integrations can be expensive; benchmark the uncached rate path
before deployment. Above shifted degeneracy 10000, the occupied bulk uses
geometrically widening panels and normalized moment weights; the Fermi edge
retains thermal-scale resolution. Work grows logarithmically with degeneracy,
so valid cold states do not fail at an arbitrary quadrature cutoff. Invalid
or unrepresentable correction moments propagate the existing
blocking/microphysics error rather than silently substituting unity.

This is an isoenergetic grey-opacity correction, not a recoil energy-transfer
or thermalization operator. Lepton masses, EOS mean fields/effective masses,
threshold prescriptions and other reaction channels are not upgraded.

There is no supported repo-local generator for the adapted leakage C. These
are hand-applied correction hooks; ancestral regeneration must preserve them.
