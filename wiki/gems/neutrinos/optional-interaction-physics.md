# Optional Interaction Physics

> Coherent nuclear scattering, recoil corrections, shifted capture, nucleon decay, and local pair exchange. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

The leakage routines can include nuclear scattering, free-nucleon recoil, and nucleon decay with its inverse. The material and pair evaluators provide local emission, absorption, and radiation exchange coefficients.

## Detail

### Coherent Nuclear And Alpha Scattering

Both channels add elastic neutral-current transport opacity for all flavors. In the point-target limit the weak amplitudes add coherently across a nucleus. For target mass fraction $X$, mass number $A$, and charge number $Z$, the transport opacity is $\kappa_{\mathrm{tr}}(E_\nu)=C E_\nu^2$, with

$$
C = \frac{\rho}{m_u}\frac{X Q_W^2\sigma_0}{24 A (m_e c^2)^2},
\qquad Q_W = A-(2-4\sin^2\theta_W)Z.
$$

Here $\rho$ is the mass density in cgs units, $m_u$ is the atomic mass unit, and $C$ is in $\mathrm{cm}^{-1}\,\mathrm{MeV}^{-2}$. Weighting the vector angular kernel by $1-\cos\theta$ gives a transport cross section two thirds of the total cross section. Helium-4 uses $A=4$, $Z=2$, and $Q_W=8\sin^2\theta_W$.

Evidence (descriptive behavior): `NRPyLeakage_coherent_scattering.h::nrpyl_coherent_scattering_coefficients`.

The grey averages use $T^2 F_4/F_2$ for number and $T^2 F_5/F_3$ for energy. The evaluator linearly interpolates the ratio table for $-20\le\eta\le12$, uses the dilute ratios 12 and 20 below that interval, and uses reflected Fermi–Dirac polynomials above it. When the added scattering is appreciable along an optically thick path, it shortens the transport mean free path and can slow diffusion when optical depths are recomputed. The elastic terms leave local free emission and beta rates unchanged. [Coherent scattering implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h) · [Burrows, Reddy & Thompson](https://arxiv.org/abs/astro-ph/0404432)

Evidence (descriptive behavior): `NRPyLeakage_coherent_ratio.c::nrpyl_coherent_moment_ratio`.

#### Coherent Heavy-Nucleus Scattering

Neutrons contribute most of the weak charge of a neutron-rich nucleus, so a large coherent charge can compensate for having fewer nuclei per baryon. The contribution depends on the EOS heavy-nucleus fraction and representative mass and charge. It is most relevant in cooler, subnuclear matter where nuclei can survive or assemble, such as parts of the remnant envelope or an outer disk. In hot, dissociated regions the heavy mass fraction can be too small to compete with free-nucleon scattering. Cusinato et al. identify the low heavy-nucleus abundance as a reason this contribution is small in the merger conditions they consider. Including it as an option makes the opacity respond to nuclei-rich material where that hierarchy can differ. [Cusinato et al., Sect. 2.3.1](https://doi.org/10.1140/epja/s10050-022-00743-5) · [Lu & Quataert, Sect. 1](https://doi.org/10.1093/mnras/stad1336)

Enable the channel through the medium selection and supply $X_h$ and, for positive $X_h$, the representative $A$ and $Z$ from the same EOS state as the free fractions. A point nucleus retains full coherence at all energies. A finite nuclear weak radius reduces coherence as the momentum transfer resolves the nucleus. Ion correlations can also change scattering, especially at small momentum transfer. Both effects are outside this model. [Composition requirements](api-and-data.md#interaction-selection) · [Burrows, Reddy & Thompson](https://arxiv.org/abs/astro-ph/0404432)

Evidence (scientific/interface requirement): `NRPyLeakage_coherent_scattering.h::nrpyl_coherent_scattering_coefficients`.

#### Coherent Alpha-Particle Scattering

Spin-zero alpha particles contribute coherent vector scattering with their own weak charge and EOS mass fraction $X_a$. They can assemble from free neutrons and protons as disk material cools and expands, where the temperature permits bound light nuclei and the proton abundance permits their formation. The small alpha weak charge gives much less enhancement per target than a neutron-rich heavy nucleus. In the merger regions where scattering matters most, alpha targets are typically much less numerous than free neutrons, making this channel usually subdominant. Its value is to include the independently varying alpha opacity when the EOS predicts appreciable $X_a$, including compositions with few heavy nuclei. The code requires explicit config and medium opt-ins and uses the same point-target and independent-ion assumptions as the heavy channel. [Foucart, Sect. 3.2.3](https://doi.org/10.1007/s41115-023-00016-y) · [Lu & Quataert, Sect. 1](https://doi.org/10.1093/mnras/stad1336)

Evidence (descriptive behavior): `NRPyLeakage_interactions.h::nrpyl_prepare_material`.

### Free-Nucleon Recoil And Weak Magnetism

Finite nucleon mass changes the outgoing neutrino energy and angular cross section. Weak magnetism adds a magnetic term to the weak nucleon current, with vector–axial interference of opposite sign for neutrinos and antineutrinos. The resulting change to the free-target transport mean free path becomes more relevant as $E_\nu/(m_N c^2)$ grows. When free nucleons dominate the scattering opacity, as in hot dissociated remnant or disk layers, antineutrino scattering can be reduced more than neutrino scattering. This can change their relative diffusion and decoupling. Recoil and weak magnetism are refinements of an important opacity in this regime, with the effect on the total opacity depending on the energy, target mix, and competing absorption. Horowitz derives the correction in the supernova context.
Chiesa et al. compare weak rates with and without microphysical corrections on merger-remnant states. [Horowitz (2002)](https://doi.org/10.1103/PhysRevD.65.043001) · [Chiesa et al. (2025)](https://doi.org/10.1103/PhysRevD.111.063053)

The correction uses stationary free targets. It substitutes the weak Dirac, Pauli, and axial form factors of Horowitz Appendix B into Eq. 12 with the kinematics of Eqs. 13–14. For incident energy $E$, scattering cosine $\mu$, and nucleon mass energy $M$, use $e=E/M$, outgoing energy fraction $r=1/[1+e(1-\mu)]$, and form-factor argument $\tau=e^2r(1-\mu)/2$. The angular transport integral is normalized to the zero-transfer Born transport cross section with $g_A=1.25$, $\sin^2\theta_W=0.23$, and $M=939\,\mathrm{MeV}$ for both targets. For $x=E/T$, the number and energy averages use $x^4 f_{\mathrm{FD}}(x,\eta)$ and $x^5 f_{\mathrm{FD}}(x,\eta)$. The representative heavy flavor uses the arithmetic neutrino–antineutrino average at zero degeneracy. [Horowitz, Appendix B](https://arxiv.org/abs/astro-ph/0109209)

The factor tables use four-node Lagrange interpolation along each axis, with one-sided stencils at the edges. The warm grid uses logarithmic temperature and linear degeneracy. The public query covers $0.1\le T\le50\,\mathrm{MeV}$ and $|\eta|\le40$. Configured leakage and material calls also use a uniform-temperature cold grid from $0.01$ to $0.1\,\mathrm{MeV}$, with $|\eta|\le47\tfrac{1}{3}$. The grids share stored factors at their common $0.1\,\mathrm{MeV}$ knots. The cold evaluator also recognizes the StellarCollapse representation $\exp(-2\log 10)\,\mathrm{MeV}$ of the lower temperature knot. The evaluator checks positivity and finiteness and performs no extrapolation. The factors correct grey neutral-current scattering opacity.

The prepared material interfaces take opposite electron-flavor LTE degeneracies.
They use extra interpolation stencils at high degeneracy. For $0.01 \le T
\le 0.1$ MeV and $|\eta| > 47\tfrac{1}{3}$, the positive leg uses a
chemical-potential grid through $T |\eta| = 24\tfrac{2}{3}$ MeV. The
negative leg uses the stored Maxwell–Boltzmann limit. Above 0.1 MeV,
the signed tables cover the union of three regions. The first two extend
to $|\eta| = 76\tfrac{1}{3}$ and $116$, each with its own upper temperature.
The last requires $|\eta| \le 246\tfrac{2}{3}$ and
$T |\eta| \le 24\tfrac{2}{3}$ MeV. The evaluator enforces the temperature
bounds of each table. The public factor query and the ordinary leakage
calls keep their original domains.

Evidence (descriptive behavior): `NRPyLeakage_nc_recoil.c::nrpyl_nc_recoil_prepared`.

Charged-current weak magnetism and scattering-induced spectral energy redistribution are outside this implementation. [Recoil implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c) · [Interaction selection](api-and-data.md#interaction-selection)

Evidence (descriptive behavior): `NRPyLeakage_nc_recoil.c::nrpyl_nc_grey_batch`; corroboration: `NRPyLeakage_nc_recoil.c::nrpyl_nc_recoil_factors_extended`.

### Static Blocking And Shifted Capture

#### Static Nucleon Blocking

The Pauli principle removes occupied final nucleon states from the available phase space. For free-nucleon scattering, the relevant population is the part of the initial species that can scatter into a vacant state. For beta reactions, the overlap uses the occupied initial and vacant final states of *different* species. Treating all free nucleons as available is a useful dilute limit but can overestimate the active populations when the nucleon Fermi energies are comparable to or greater than $T$. This is important in dense remnant matter and can matter in a dense, cooler disk, even where the matter is too hot to bind most of its nucleons in nuclei. The neutron-rich composition can affect the two charged-current overlaps differently. [Ardevol-Pulpillo et al., Appendix B](https://doi.org/10.1093/mnras/stz613) · [Foucart, Sects. 3.2.1 and 3.2.3](https://doi.org/10.1007/s41115-023-00016-y)

The inherited default uses the EOS free fractions, density, and temperature to reconstruct free-gas kinetic populations. This keeps bound nucleons out of the free-target rates and keeps kinetic blocking independent of arbitrary EOS chemical-potential zeros. The scattering factors $B_n$ and $B_p$ change the transport opacity, while the two transition overlaps change capture emission and absorption. The medium can request the unblocked limit for comparison. This static, common-bare-mass closure leaves dynamical nuclear response, correlations, and interacting effective masses outside the model. [Blocking implementation and EOS conventions](nucleon-blocking-and-eos-conventions.md) · [Horowitz & Pérez-García (2003), many-body effects in supernova matter](https://doi.org/10.1103/PhysRevC.68.025803)

Evidence (descriptive behavior): `NRPyLeakage_nucleon_blocking.h::nrpyl_prepare_nucleon_targets`.

#### Shifted Charged-Current Capture And Absorption

The paired reactions $e^-+p\leftrightarrow n+\nu_e$ and $e^++n\leftrightarrow p+\bar{\nu}_e$ exchange energy and electron lepton number with matter. They are leading reactions for electron-flavor cooling and absorption in hot, dissociated merger material. Electron-neutrino absorption converts neutrons into protons, while antineutrino absorption converts protons into neutrons. In irradiated outflows the competition can therefore affect $Y_e$ and the conditions for nucleosynthesis. Just et al. demonstrate a role for absorption in setting the electron fraction of modeled accretion disks and their ejecta. That comparison concerns the role of absorption in transport. It does not measure the effect of the GRHayL scalar shift on ejecta. [Foucart, Sect. 3.2.1](https://doi.org/10.1007/s41115-023-00016-y) · [Just et al. (2022)](https://doi.org/10.1093/mnras/stab2861)

Thresholds and final-state blocking control how much of the spectrum can react. In neutron-rich, degenerate matter, the two lepton populations and the neutron–proton thermochemical difference can differ enough to make a zero-shift, unblocked estimate inaccurate. For neutrino energy $E_\nu$ the implemented massless lepton polynomial uses $E_\nu+s q$, with $s=+1$ for $\nu_e$ and $s=-1$ for $\bar{\nu}_e$, and the integral starts at $\max(0,-s q)$. The shift is most consequential when its magnitude competes with the energies that carry the rates, including near a reaction threshold. The inherited scalar shift subtracts the kinetic neutron–proton difference from the EOS thermodynamic difference. This couples forward and inverse phase space to the EOS equilibrium chemical potentials in the spectral parent of the grey closure.

Evidence (descriptive behavior): `NRPyLeakage_nucleon_blocking.h::nrpyl_compute_beta_absorption_moments_with_fermi`; corroboration: `NRPyLeakage_nucleon_blocking.h::nrpyl_compute_reaction_shift`.

The configurable calls retain this mechanism, offer a zero-shift comparison, and expose separate blocked emissivity, ordinary absorption, and eligible stimulated relaxation for transport calling codes. The grey vacancy samples a representative final-state energy. Energy-resolved blocking, finite charged-lepton mass in the phase-space polynomial, and full quasiparticle momentum integration are outside the model. [Reaction pairing and EOS conventions](nucleon-blocking-and-eos-conventions.md) · [Material-rate conventions](api-and-data.md#local-material-rates) · [Ardevol-Pulpillo et al., Appendices B and C](https://doi.org/10.1093/mnras/stz613) · [Chiesa et al. (2025)](https://doi.org/10.1103/PhysRevD.111.063053)

Evidence (descriptive behavior): `NRPyLeakage_material_rates_private.h::nrpyl_material_publish_cc`; corroboration: `ghl_nrpyleakage_material.h::NRPyLeakage_compute_material_rates_v1`.

#### Nucleon Decay And Inverse Decay

The scalar EOS reaction gap can open a beta-decay window for
$n \leftrightarrow p+e^-+\bar\nu_e$ or
$p \leftrightarrow n+e^++\nu_e$. For the flavor sign $s=+1$ for neutrinos
and $s=-1$ for antineutrinos, the charged lepton has
$L=-E_\nu-sq$. The window opens when $L$ can exceed the electron rest mass.
The kernel integrates the charged-lepton phase space and paired
Fermi occupations over this window. These reactions add electron-lepton
and energy exchange in matter where the EOS gap opens the window.

Set `medium.use_decay` to opt in. The configuration selects decay separately
from capture. The decay window always uses the EOS gap. The local material
evaluator adds blocked and unblocked decay emission and inverse absorption
to the corresponding electron-flavor charged-current coefficients.
[Interaction selection](api-and-data.md#interaction-selection)

Evidence (descriptive behavior): `NRPyLeakage_interactions.h::nrpyl_selected_beta_source_moments`; corroboration: `NRPyLeakage_material_rates_private.h::nrpyl_material_fill_cc`.

##### Guarded AVX2 Quadrature

The AVX2 quadrature limits each panel to a width of 1.875 in $E_\nu/T$.
A smaller configured step takes precedence. This limits the energy-moment
error near the upper edge of a single panel at high temperature.
The AVX2 leakage evaluator sets the charged-lepton occupation to one when
its Fermi argument stays at or below `-32` across the entire decay window.
The relative error from this replacement is bounded by $e^{-32}$ before
floating-point rounding. The product of the two vacancies divided by the
product of the two occupations is an energy-independent exponential.
The evaluator uses that ratio to recover blocked forward emission from
the unnormalized inverse moment, preserving both reaction directions.
Number and energy sums accumulate in vector registers. The quadrature
nodes, weights, and endpoint transformation are shared with the ordinary
AVX2 evaluation. The scalar evaluator handles material rates that request
unblocked emission and leakage states outside the AVX2 domain.
[Decay implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_decay.h)

For the earlier cold LS220 comparison at $T=0.1$ and $0.5$ MeV with thin optical depths,
decay and inverse decay added about 35% for opacities, 18% for opacities plus
matter sources, and 22% for luminosities, in units of the corresponding
public NRPyLeakage call. These increments compare decay enabled and disabled
within the same build. The opacity-only increment exceeded the 30% budget.
Very wide windows at low temperature can fall outside the shortcut and
require many integration panels.
[Cost comparison conventions](implementation-flow.md#interaction-cost)

### Grey Electron-Flavor Pair Sources

Thermal $e^-e^+$ annihilation produces $\nu\bar{\nu}$ pairs when hot matter supplies positrons. Shocked remnant layers and hot inner disk regions can meet that condition. Strong electron degeneracy suppresses the positron population. Pair emission is a major source for heavy flavors, and in denser, cooler matter nucleon bremsstrahlung can compete with or exceed it. For electron flavors, charged-current reactions generally contribute more to emission and lepton-number exchange. Legacy leakage already includes forward pair cooling for electron and heavy flavors. [Foucart, Sects. 3.2.1–3.2.2](https://doi.org/10.1007/s41115-023-00016-y)

The explicit electron-flavor evaluator adds local, radiation-dependent exchange for a host evolving comoving number and energy densities. The forward vacancy approximation reduces the gain as neutrino states fill. The evaluator returns a shared signed number source in cm⁻³ s⁻¹ for both members, separate signed energy sources in MeV cm⁻³ s⁻¹, and supported inverse plasmon and bremsstrahlung extinction in the electron-flavor energy slots. The pair-number source carries no net electron lepton number. Heavy-flavor thermal emission remains a separate material-rate output. The host accounts for the forward gain once, applies the opposite matter energy exchange, and evolves the state. [Pair equations and integration limits](../../../docs/raw/NRPyLeakage_pair_rates.md) · [Material-rate conventions](api-and-data.md#local-material-rates)

Evidence (scientific/interface requirement): `ghl_nrpyleakage.h::ghl_nrpyleakage_pair_sources`; corroboration: `ghl_nrpyleakage_material.h::NRPyLeakage_compute_material_rates_v1`.

Electron–positron annihilation supplies forward emission only. Inverse annihilation depends on both radiation distributions and can compete with forward emission in sufficiently irradiated material, even where local thermal pair production and optical depth are small. Its omission can leave a nonzero LTE energy or number residual. The grey source gives a local gain and the specified reciprocal loss channels for supplied moments. A microscopic net collision calculation requires the omitted inverse reaction and spectral and angular information. [Foucart, Sects. 3.2.2 and 5.1](https://doi.org/10.1007/s41115-023-00016-y) · [Pair equations and integration limits](../../../docs/raw/NRPyLeakage_pair_rates.md)

Evidence (descriptive behavior): `NRPyLeakage_compute_pair_sources.c::NRPyLeakage_compute_pair_sources`.

The [interaction-by-interaction reference comparisons](tests-and-reference-data.md#agreement-with-independent-references) check the adopted kernels and conventions against angular integrals, provider comparisons, or archived rates. They establish local numerical behavior. The relative importance of these terms in a particular remnant and their effect on observables depend on its material state and the transport calculation.

## Sources

- [Coherent scattering evaluator](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h)
- [Coherent grey moment ratios](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_ratio.c)
- [Material preparation and interaction selection](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_interactions.h)
- [Neutral-current recoil evaluator](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c)
- [Nucleon blocking and capture](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h)
- [Charged-current material-rate publication](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_material_rates_private.h)
- [Public material-rate interface](../../../GRHayL/include/ghl_nrpyleakage_material.h)
- [Public pair-source interface](../../../GRHayL/include/ghl_nrpyleakage.h)
- [Pair source evaluator](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_pair_sources.c)
- [Burrows, Reddy & Thompson](https://arxiv.org/abs/astro-ph/0404432)
- [Cusinato et al., Sect. 2.3.1](https://doi.org/10.1140/epja/s10050-022-00743-5)
- [Lu & Quataert, Sect. 1](https://doi.org/10.1093/mnras/stad1336)
- [Foucart, Sect. 3.2.3](https://doi.org/10.1007/s41115-023-00016-y)
- [Horowitz (2002)](https://doi.org/10.1103/PhysRevD.65.043001)
- [Chiesa et al. (2025)](https://doi.org/10.1103/PhysRevD.111.063053)
- [Horowitz, Appendix B](https://arxiv.org/abs/astro-ph/0109209)
- [Ardevol-Pulpillo et al., Appendix B](https://doi.org/10.1093/mnras/stz613)
- [Horowitz & Pérez-García (2003), many-body effects in supernova matter](https://doi.org/10.1103/PhysRevC.68.025803)
- [Just et al. (2022)](https://doi.org/10.1093/mnras/stab2861)
- [Pair equations and integration limits](../../../docs/raw/NRPyLeakage_pair_rates.md)

## See Also

- See also: [Neutrinos API and data](api-and-data.md)
- See also: [Leakage model and source conventions](physics-model-and-sources.md)
