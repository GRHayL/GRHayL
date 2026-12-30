# Nucleon Blocking And EOS Conventions

> Density-derived free-nucleon blocking in `NRPyLeakage_nucleon_blocking.h`, Kirchhoff reaction-energy pairing, and dense-matter limitations. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

The density-derived blocking model reconstructs free-neutron and free-proton kinetic degeneracies from $(\rho_{\rm cgs},T,X_n,X_p)$ using a common bare nucleon mass. The EOS value $\widehat\mu$ sets the equilibrium neutrino chemical potential and enters the reaction shift. Blocking and the scalar shift are active under the default configuration. The medium can request unblocked scattering populations and capture overlaps or zero reaction shift for comparison runs.

## Detail

### Installed Density-Derived Blocking Model

The EOS-dependent leakage and material calculations use the private blocking implementation in `NRPyLeakage_nucleon_blocking.h`. For each free species $N \in \{n, p\}$, it inverts the nonrelativistic ideal-gas density relation with common bare mass $m_N = 938.91872\,\mathrm{MeV}$ (following ILEAS Appendix B, Eqs. (69)-(71)):

$$n_N = N_A \rho X_N = C(T) F_{1/2}(\eta_N), \qquad C(T) = \frac{4\pi(2 m_N T)^{3/2}}{(hc)^3}, \qquad B_N = \frac{X_N}{1 + \frac{2}{3}\max(\eta_N, 0)}.$$

For ordered free fractions $X_h \ge X_l$ and $a = \eta_h - \eta_l \ge 0$, the same-energy transition overlaps are:

$$Y_{h \to l} = \frac{X_h - X_l}{-\mathrm{expm1}(-a)}, \qquad Y_{l \to h} = e^{-a} Y_{h \to l},$$

using `expm1` and Sterbenz exact subtraction for close populations, plus the analytic equal-population limit $X F'_{1/2}(\eta) / F_{1/2}(\eta)$. At an exactly-one-zero endpoint, the occupied-to-empty overlap tends to the occupied fraction, the reverse overlap tends to zero, and every overlap-times-shifted-beta-moment product tends to zero exponentially; the implementation applies that zero-product limit directly without forming the divergent degeneracy difference or shift (this is the continuous extension of the ideal-gas closure, not a general interacting-EOS claim). A both-zero state returns a neutral result. Evaluated two-species states enforce $0 \le B_N, Y_{N \to N'} \le X_N$.

Scalar $F_{-1/2}$ and inverse-$F_{1/2}$ minimax rational fits are ported from FDINT / Fukushima under BSD-3 attribution, avoiding runtime quadrature, root iteration, or extra EOS lookups. GRHayL's density normalization, overlap algebra, endpoint handling, and reaction pairing are local adaptations.

Evidence (descriptive behavior): `NRPyLeakage_nucleon_blocking.h::nrpyl_compute_population`; corroboration: `unit_test_nrpyleakage_physics.c::main`.

### Equilibrium Pairing And Why Raw EOS `mu_n`/`mu_p` Fail

The EOS thermodynamic difference $\widehat\mu = \mu_n - \mu_p$ still defines $\eta_{\nu_e}^{\rm eq} = (\mu_e - \widehat\mu) / T$, preserving the EOS equilibrium target. Charged-current emission and ordinary absorption share one reaction-energy shift:

$$q = \widehat\mu - T(\eta_n - \eta_p),$$

with opposite threshold orientations and algebraic shifted Fermi moments derived from a common spectral parent satisfying Kirchhoff detailed balance (ILEAS Appendix B and Appendix C, Eqs. (100)-(109), distinguishing ordinary and stimulated absorption). Production uses a grey reduction that neglects charged-lepton mass in the phase-space polynomial and evaluates final-state blocking at representative energies.

In a nonrelativistic quasiparticle EOS, $\mu_i^{\rm table} = \mu_i^{\rm full} - E_{\rm ref}$ and $\eta_i^{\rm kin} = (\mu_i^{\rm table} + E_{\rm ref} - m_i - U_i) / T$, where $E_{\rm ref}$ is a producer zero-point shift and $U_i$ is the interaction mean field. Because the six-output callback exposes neither $E_{\rm ref}$, $U_i$, nor effective masses (and the table's `energy_shift` is strictly for logarithmic internal-energy storage), absolute `mu_n / T` and `mu_p / T` cannot serve as kinetic degeneracies. An earlier blocking implementation fed raw `mu_n`, `mu_p` to scattering and full `muhat / T` to a transition quotient, creating zero-point dependence and a pole near equal populations; subtracting a vacuum mass gap alone cannot fix that quotient because even a classical unequal-mass gas adds a temperature-dependent kinetic term.

Evidence (descriptive behavior): `NRPyLeakage_nucleon_blocking.h::nrpyl_compute_beta_emission_moments`; corroboration: `NRPyLeakage_nucleon_blocking.h::nrpyl_compute_beta_absorption_moments_with_fermi`.

### Free Populations And Dense-Matter Effective-Mass Limitation

Free fractions exclude bound nucleons from free-target rates. The optional coherent channels use separate nuclear composition fields. The common-bare-mass model approximates degeneracy and transition overlaps in interacting dense matter. The EOS can influence the scalar shift, while consistent quasiparticle effective masses and energy-resolved blocking would require additional microphysical inputs. The optional weak-magnetism and recoil correction applies to free-target neutral-current transport. The charged-current treatment still uses the grey shifted phase-space model. [Interaction limits](optional-interaction-physics.md#static-blocking-and-shifted-capture) · [NuRates dense-matter model](https://arxiv.org/abs/2412.04570)

Evidence (descriptive behavior): `NRPyLeakage_nucleon_blocking.h::nrpyl_prepare_nucleon_targets`.

## Sources

- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h) - `nrpyl_compute_population`, `nrpyl_compute_beta_emission_moments`, `nrpyl_compute_beta_absorption_moments_with_fermi`, FDINT BSD-3 provenance
- [Unit_Tests/unit_test_nrpyleakage_physics.c](../../../Unit_Tests/unit_test_nrpyleakage_physics.c) - table-free blocking, endpoint, and Kirchhoff reference checks
- [ILEAS (Ardevol-Pulpillo et al., arXiv:1808.00006v2)](https://arxiv.org/html/1808.00006v2) - Appendices B and C density-derived degeneracies and reaction pairing
- [BNS_NURATES Repository](https://github.com/RelNucAs/bns_nurates) - independent beta-process reference kernels
- [Chiesa et al., PRD 111, 063053 (2025)](https://doi.org/10.1103/PhysRevD.111.063053) - six DD2 BNS merger comparison states
- [CompOSE Reference Manual Version 3.01](https://compose.obspm.fr/download/pdf/manual_v3.00.pdf) - sections 3.5 and 4.2.2 thermodynamic and microscopic fields
- [FDINT Repository](https://github.com/scott-maddox/fdint) - scalar Fermi-Dirac minimax implementation
- [FDINT _fdint.pyx](https://github.com/scott-maddox/fdint/blob/master/fdint/_fdint.pyx) - ported `fdm1h` and `ifd1h` rational fits
- [Fukushima (2015) Half-Odd Fermi Integrals](https://doi.org/10.1016/j.amc.2015.03.009) - $F_{-1/2}$ minimax fit
- [Fukushima (2015) Inverse Fermi Integrals](https://doi.org/10.1016/j.amc.2015.03.015) - inverse $F_{1/2}$ minimax fit
- [NuRates dense-matter model](https://arxiv.org/abs/2412.04570)

## See Also

- Depends on: [EOS Inputs And Chemical Potentials](eos-inputs-and-chemical-potentials.md)
- Depends on: [StellarCollapse Table Adapter](../eos/stellarcollapse-table-adapter.md)
- Implements: [Implementation Flow](implementation-flow.md)
- Validated by: [Neutrinos Tests And Reference Data](tests-and-reference-data.md)
- See also: [Generator Provenance](generator-provenance.md)
