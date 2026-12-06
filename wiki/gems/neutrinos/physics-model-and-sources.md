# Neutrinos Physics Model And Sources

> Grey neutrino-leakage reactions, species and `[0]`/`[1]` slot meanings, effective rates, Valencia source projections, and cgs suppression-ratio units. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

NRPyLeakage implements a grey neutrino-leakage model that computes local free emission rates, evaluates energy-averaged transport opacities and optical depths, and suppresses free rates by local diffusion-to-loss-time ratios. It is not a Boltzmann, Monte Carlo, or moment-transport solver and includes neither nonlocal absorption heating nor neutrino momentum deposition in optically thin ejecta. Current GRHayL C source, headers, and tests are the implementation authority; the ancestral NRPy+ notebooks and accompanying papers provide derivation background.

## Detail

### Physical Model And Species Convention

The default leakage closure retains the established NRPyLeakage reactions. In hot, dissociated matter the free-nucleon channels set much of the electron-flavor cooling and opacity. The thermal pair channels supply emission for all flavors, including the heavy flavors that have no charged-current reaction in this model. [Werneck et al.](https://doi.org/10.1103/PhysRevD.107.044037) · [Foucart, Sect. 3.2](https://doi.org/10.1007/s41115-023-00016-y)

- **Electron and positron capture** convert free protons to neutrons and free neutrons to protons, respectively. Their escaping neutrinos carry energy and signed electron lepton number away from the fluid. The balance depends on the target fractions and the electron and positron populations in the hot remnant and disk.
- **Electron-flavor absorption** is the inverse of capture on free nucleons. It contributes to the opacity in leakage. In a transport calculation it can also heat irradiated matter and change its electron fraction.
- **Neutral-current free-nucleon scattering** redirects all flavors in nucleon-rich matter. It contributes to diffusion and is often a leading transport opacity for heavy flavors, which lack the beta absorption channel in this model.
- **Electron–positron annihilation** supplies thermal pair emission where temperatures sustain an appreciable positron population. It is particularly valuable for heavy-flavor cooling in hot matter.
- **Transverse plasmon decay** converts a collective electromagnetic excitation in the plasma into a neutrino pair. Its contribution depends on temperature and electron degeneracy and is usually secondary to the other thermal channels in merger matter.
- **Nucleon–nucleon bremsstrahlung** radiates a pair during a nucleon collision. Its density dependence makes it a competing thermal source in sufficiently dense, cooler parts of a remnant or disk.

The default already uses static blocking and the scalar charged-current shift. Coherent nuclear and recoil opacities are optional, while moment-dependent grey pair sources are evaluated in a separate call. [Interaction selectors](api-and-data.md#interaction-selection) · [Foucart, Sects. 3.2.1–3.2.3](https://doi.org/10.1007/s41115-023-00016-y)

Public containers order species as `nue` ($\nu_e$), `anue` ($\bar\nu_e$), and `nux` (one representative heavy-lepton species out of $\nu_\mu, \bar\nu_\mu, \nu_\tau, \bar\nu_\tau$). The formulation assumes all four heavy-lepton species contribute equally: `nux` rates and `lum.nux` represent one species, `Q_source` multiplies the effective `nux` cooling rate by four, and heavy-lepton number rates do not enter `R_source`.

Pointwise luminosities returned in `ghl_neutrino_luminosities` equal `W * alpha^2 * sqrt(det(gamma)) * Q_eff` converted to geometric units. The routine takes no cell volume and performs no spatial sum; callers integrate over coordinate volume without multiplying by a second `sqrt(gamma)`.

Evidence (descriptive behavior): `NRPyLeakage_compute_neutrino_luminosities.c::NRPyLeakage_compute_neutrino_luminosities`; corroboration: `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c`.

### Coherent Nuclear And Alpha Scattering

Both channels add elastic neutral-current transport opacity for all flavors. In the point-target limit the weak amplitudes add coherently across a nucleus. For target mass fraction $X$, mass number $A$, and charge number $Z$, the transport opacity is $\kappa_{\mathrm{tr}}(E_\nu)=C E_\nu^2$, with

$$
C = \frac{\rho}{m_u}\frac{X Q_W^2\sigma_0}{24 A (m_e c^2)^2},
\qquad Q_W = A-(2-4\sin^2\theta_W)Z.
$$

Here $\rho$ is the mass density in cgs units, $m_u$ is the atomic mass unit, and $C$ is in $\mathrm{cm}^{-1}\,\mathrm{MeV}^{-2}$. Weighting the vector angular kernel by $1-\cos\theta$ gives a transport cross section two thirds of the total cross section. Helium-4 uses $A=4$, $Z=2$, and $Q_W=8\sin^2\theta_W$.

The grey averages use $T^2 F_4/F_2$ for number and $T^2 F_5/F_3$ for energy. The evaluator linearly interpolates the ratio table for $-20\le\eta\le12$, uses the dilute ratios 12 and 20 below that interval, and uses reflected Fermi–Dirac polynomials above it. When the added scattering is appreciable along an optically thick path, it shortens the transport mean free path and can slow diffusion when optical depths are recomputed. The elastic terms leave local free emission and beta rates unchanged. [Coherent scattering implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h) · [Burrows, Reddy & Thompson](https://arxiv.org/abs/astro-ph/0404432)

#### Coherent Heavy-Nucleus Scattering

Neutrons contribute most of the weak charge of a neutron-rich nucleus, so a large coherent charge can compensate for having fewer nuclei per baryon. The contribution depends on the EOS heavy-nucleus fraction and representative mass and charge. It is most relevant in cooler, subnuclear matter where nuclei can survive or assemble, such as parts of the remnant envelope or an outer disk. In hot, dissociated regions the heavy mass fraction can be too small to compete with free-nucleon scattering. Cusinato et al. identify the low heavy-nucleus abundance as a reason this contribution is small in the merger conditions they consider. Including it as an option makes the opacity respond to nuclei-rich material where that hierarchy can differ. [Cusinato et al., Sect. 2.3.1](https://doi.org/10.1140/epja/s10050-022-00743-5) · [Lu & Quataert, Sect. 1](https://doi.org/10.1093/mnras/stad1336)

Enable the channel through the medium selection and supply $X_h$ and, for positive $X_h$, the representative $A$ and $Z$ from the same EOS state as the free fractions. A point nucleus retains full coherence at all energies. A finite nuclear weak radius reduces coherence as the momentum transfer resolves the nucleus. Ion correlations can also change scattering, especially at small momentum transfer. Both effects are outside this model. [Composition requirements](api-and-data.md#interaction-selection) · [Burrows, Reddy & Thompson](https://arxiv.org/abs/astro-ph/0404432)

#### Coherent Alpha-Particle Scattering

Spin-zero alpha particles contribute coherent vector scattering with their own weak charge and EOS mass fraction $X_a$. They can assemble from free neutrons and protons as disk material cools and expands, where the temperature permits bound light nuclei and the proton abundance permits their formation. The small alpha weak charge gives much less enhancement per target than a neutron-rich heavy nucleus. In the merger regions where scattering matters most, alpha targets are typically much less numerous than free neutrons, making this channel usually subdominant. Its value is to include the independently varying alpha opacity when the EOS predicts appreciable $X_a$, including compositions with few heavy nuclei. The code requires explicit config and medium opt-ins and uses the same point-target and independent-ion assumptions as the heavy channel. [Foucart, Sect. 3.2.3](https://doi.org/10.1007/s41115-023-00016-y) · [Lu & Quataert, Sect. 1](https://doi.org/10.1093/mnras/stad1336)

### Free-Nucleon Recoil And Weak Magnetism

Finite nucleon mass changes the outgoing neutrino energy and angular cross section. Weak magnetism adds a magnetic term to the weak nucleon current, with vector–axial interference of opposite sign for neutrinos and antineutrinos. The resulting change to the free-target transport mean free path becomes more relevant as $E_\nu/(m_N c^2)$ grows. When free nucleons dominate the scattering opacity, as in hot dissociated remnant or disk layers, antineutrino scattering can be reduced more than neutrino scattering. This can change their relative diffusion and decoupling. Recoil and weak magnetism are refinements of an important opacity in this regime, with the effect on the total opacity depending on the energy, target mix, and competing absorption. Horowitz derives the correction in the supernova context. Chiesa et al. compare weak rates with and without microphysical corrections on merger-remnant states. [Horowitz (2002)](https://doi.org/10.1103/PhysRevD.65.043001) · [Chiesa et al. (2025)](https://doi.org/10.1103/PhysRevD.111.063053)

The correction uses stationary free targets. It substitutes the weak Dirac, Pauli, and axial form factors of Horowitz Appendix B into Eq. 12 with the kinematics of Eqs. 13–14. For incident energy $E$, scattering cosine $\mu$, and nucleon mass energy $M$, use $e=E/M$, outgoing energy fraction $r=1/[1+e(1-\mu)]$, and form-factor argument $\tau=e^2r(1-\mu)/2$. The angular transport integral is normalized to the zero-transfer Born transport cross section with $g_A=1.25$, $\sin^2\theta_W=0.23$, and $M=939\,\mathrm{MeV}$ for both targets. For $x=E/T$, the number and energy averages use $x^4 f_{\mathrm{FD}}(x,\eta)$ and $x^5 f_{\mathrm{FD}}(x,\eta)$. The representative heavy flavor uses the arithmetic neutrino–antineutrino average at zero degeneracy. [Horowitz, Appendix B](https://arxiv.org/abs/astro-ph/0109209)

The factor tables use four-node Lagrange interpolation along each axis, with one-sided stencils at the edges. The warm grid uses logarithmic temperature and linear degeneracy. The public query covers $0.1\le T\le50\,\mathrm{MeV}$ and $|\eta|\le40$. Configured leakage and material calls also use a uniform-temperature cold grid from $0.01$ to $0.1\,\mathrm{MeV}$, with $|\eta|\le47\tfrac{1}{3}$. The grids share stored factors at their common $0.1\,\mathrm{MeV}$ knots. The cold evaluator also recognizes the StellarCollapse representation $\exp(-2\log 10)\,\mathrm{MeV}$ of the lower temperature knot. The evaluator checks positivity and finiteness and performs no extrapolation. The factors correct grey neutral-current scattering opacity. Charged-current weak magnetism and scattering-induced spectral energy redistribution are outside this implementation. [Recoil implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c) · [Interaction selection](api-and-data.md#interaction-selection)

### Static Blocking And Shifted Capture

#### Static Nucleon Blocking

The Pauli principle removes occupied final nucleon states from the available phase space. For free-nucleon scattering, the relevant population is the part of the initial species that can scatter into a vacant state. For beta reactions, the overlap uses the occupied initial and vacant final states of *different* species. Treating all free nucleons as available is a useful dilute limit but can overestimate the active populations when the nucleon Fermi energies are comparable to or greater than $T$. This is important in dense remnant matter and can matter in a dense, cooler disk, even where the matter is too hot to bind most of its nucleons in nuclei. The neutron-rich composition can affect the two charged-current overlaps differently. [Ardevol-Pulpillo et al., Appendix B](https://doi.org/10.1093/mnras/stz613) · [Foucart, Sects. 3.2.1 and 3.2.3](https://doi.org/10.1007/s41115-023-00016-y)

The inherited default uses the EOS free fractions, density, and temperature to reconstruct free-gas kinetic populations. This keeps bound nucleons out of the free-target rates and keeps kinetic blocking independent of arbitrary EOS chemical-potential zeros. The scattering factors $B_n$ and $B_p$ change the transport opacity, while the two transition overlaps change capture emission and absorption. The medium can request the unblocked limit for comparison. This static, common-bare-mass closure leaves dynamical nuclear response, correlations, and interacting effective masses outside the model. [Blocking implementation and EOS conventions](nucleon-blocking-and-eos-conventions.md) · [Horowitz & Pérez-García (2003), many-body effects in supernova matter](https://doi.org/10.1103/PhysRevC.68.025803)

#### Shifted Charged-Current Capture And Absorption

The paired reactions $e^-+p\leftrightarrow n+\nu_e$ and $e^++n\leftrightarrow p+\bar{\nu}_e$ exchange energy and electron lepton number with matter. They are leading reactions for electron-flavor cooling and absorption in hot, dissociated merger material. Electron-neutrino absorption converts neutrons into protons, while antineutrino absorption converts protons into neutrons. In irradiated outflows the competition can therefore affect $Y_e$ and the conditions for nucleosynthesis. Just et al. demonstrate a role for absorption in setting the electron fraction of modeled accretion disks and their ejecta. That comparison concerns the role of absorption in transport. It does not measure the effect of the GRHayL scalar shift on ejecta. [Foucart, Sect. 3.2.1](https://doi.org/10.1007/s41115-023-00016-y) · [Just et al. (2022)](https://doi.org/10.1093/mnras/stab2861)

Thresholds and final-state blocking control how much of the spectrum can react. In neutron-rich, degenerate matter, the two lepton populations and the neutron–proton thermochemical difference can differ enough to make a zero-shift, unblocked estimate inaccurate. For neutrino energy $E_\nu$ the implemented massless lepton polynomial uses $E_\nu+s q$, with $s=+1$ for $\nu_e$ and $s=-1$ for $\bar{\nu}_e$, and the integral starts at $\max(0,-s q)$. The shift is most consequential when its magnitude competes with the energies that carry the rates, including near a reaction threshold. The inherited scalar shift subtracts the kinetic neutron–proton difference from the EOS thermodynamic difference. This couples forward and inverse phase space to the EOS equilibrium chemical potentials in the spectral parent of the grey closure. The configurable calls retain this mechanism, offer a zero-shift comparison, and expose separate blocked emissivity, ordinary absorption, and eligible stimulated relaxation for transport consumers. The grey vacancy samples a representative final-state energy. Energy-resolved blocking, finite charged-lepton mass in the phase-space polynomial, and full quasiparticle momentum integration are outside the model. [Reaction pairing and EOS conventions](nucleon-blocking-and-eos-conventions.md) · [Material-rate conventions](api-and-data.md#local-material-rates) · [Ardevol-Pulpillo et al., Appendices B and C](https://doi.org/10.1093/mnras/stz613) · [Chiesa et al. (2025)](https://doi.org/10.1103/PhysRevD.111.063053)

### Grey Electron-Flavor Pair Sources

Thermal $e^-e^+$ annihilation produces $\nu\bar{\nu}$ pairs when hot matter supplies positrons. Shocked remnant layers and hot inner disk regions can meet that condition. Strong electron degeneracy suppresses the positron population. Pair emission is a major source for heavy flavors, and in denser, cooler matter nucleon bremsstrahlung can compete with or exceed it. For electron flavors, charged-current reactions generally contribute more to emission and lepton-number exchange. Legacy leakage already includes forward pair cooling for electron and heavy flavors. [Foucart, Sects. 3.2.1–3.2.2](https://doi.org/10.1007/s41115-023-00016-y)

The explicit electron-flavor evaluator adds local, radiation-dependent exchange for a host evolving comoving number and energy densities. The forward vacancy approximation reduces the gain as neutrino states fill. The evaluator returns a shared signed number source in cm⁻³ s⁻¹ for both members, separate signed energy sources in MeV cm⁻³ s⁻¹, and supported inverse plasmon and bremsstrahlung extinction in the electron-flavor energy slots. The pair-number source carries no net electron lepton number. Heavy-flavor thermal emission remains a separate material-rate output. The host accounts for the forward gain once, applies the opposite matter energy exchange, and evolves the state. [Pair equations and integration limits](../../../docs/raw/NRPyLeakage_pair_rates.md) · [Material-rate conventions](api-and-data.md#local-material-rates)

Electron–positron annihilation supplies forward emission only. Inverse annihilation depends on both radiation distributions and can compete with forward emission in sufficiently irradiated material, even where local thermal pair production and optical depth are small. Its omission can leave a nonzero LTE energy or number residual. The grey source gives a local gain and the specified reciprocal loss channels for supplied moments. A microscopic net collision calculation requires the omitted inverse reaction and spectral and angular information. [Foucart, Sects. 3.2.2 and 5.1](https://doi.org/10.1007/s41115-023-00016-y) · [Pair equations and integration limits](../../../docs/raw/NRPyLeakage_pair_rates.md)

The [interaction-by-interaction reference comparisons](tests-and-reference-data.md#agreement-with-independent-references) check the adopted kernels and conventions against angular integrals, provider comparisons, or archived rates. They establish local numerical behavior. The relative importance of these terms in a particular remnant and their effect on observables depend on its material state and the transport calculation.

### Number And Energy Slots And Optical Depths

Although `ghl_neutrino_opacities` leaves `[0]` and `[1]` unnamed, the implementation assigns:

- `[0]` ($j=0$, neutrino-number transport): used for `nue` and `anue` equilibrium-degeneracy interpolation, number diffusion time, and `R_source`. `nux[0]` opacity is written and its optical depth updated, though current source and luminosity routines do not consume `nux[0]`.
- `[1]` ($j=1$, neutrino-energy transport): used for energy diffusion time, `Q_source`, and luminosity suppression.

Slots `[0]` and `[1]` use distinct Fermi-Dirac energy moments and cannot be interchanged. The default transport opacity (inverse mean free path) has the following channel sum.

$$\kappa_{t,j}^{\nu_e} = \kappa_{s,j}^{\nu_e n} + \kappa_{s,j}^{\nu_e p} + \kappa_{a,j}^{\nu_e n}, \qquad \kappa_{t,j}^{\bar\nu_e} = \kappa_{s,j}^{\bar\nu_e n} + \kappa_{s,j}^{\bar\nu_e p} + \kappa_{a,j}^{\bar\nu_e p}, \qquad \kappa_{t,j}^{\nu_x} = \kappa_{s,j}^{\nu_x n} + \kappa_{s,j}^{\nu_x p}.$$

Dimensionless optical depth represents $\tau_j^{\nu_i} = \int ds\,\kappa_{t,j}^{\nu_i}$. `NRPyLeakage_optical_depths_PathOfLeastResistance` performs one six-face-neighbor update with no diagonal paths; global iteration to convergence, outer-boundary initialization, and AMR synchronization remain caller responsibilities.

Evidence (descriptive behavior): `NRPyLeakage_optical_depths_PathOfLeastResistance.c::NRPyLeakage_optical_depths_PathOfLeastResistance`; corroboration: `unit_test_nrpyleakage_constant_density_sphere.c::run_unit_test`.

### Effective Rates And Heavy-Lepton Timescale

For every species and transport moment, leakage suppresses the free rate by the local diffusion-to-loss-time ratio:

$$R_{\nu_i}^{\rm eff} = \frac{R_{\nu_i}^{\rm free}}{1 + t_{\nu_i,0}^{\rm diff} / t_{\nu_i,0}^{\rm loss}}, \qquad Q_{\nu_i}^{\rm eff} = \frac{Q_{\nu_i}^{\rm free}}{1 + t_{\nu_i,1}^{\rm diff} / t_{\nu_i,1}^{\rm loss}}.$$

In cgs, $t_{\nu_i,j}^{\rm diff} = 6(\tau_j^{\nu_i})^2 / (c\,\kappa_{t,j}^{\nu_i})$, while inverse loss times are $1 / t_{\nu_i,0}^{\rm loss} = R_{\nu_i}^{\rm free} / n_{\nu_i}$ and $1 / t_{\nu_i,1}^{\rm loss} = Q_{\nu_i}^{\rm free} / e_{\nu_i}$ using equilibrium neutrino number and energy densities $n_{\nu_i}$ and $e_{\nu_i}$. Small $\tau$ recovers free streaming; large $\tau$ gives diffusion-limited leakage.

Both the matter-source and luminosity routines evaluate the single-species heavy-lepton free energy rate `Q_free_nux` once and use it both as the `nux` effective-energy numerator and in its inverse loss time $(t_{\nu_x,1}^{\rm loss})^{-1} = Q_{\nu_x}^{\rm free} / e_{\nu_x}$ paired with `nux` energy optical depth and opacity. Luminosity reference generation exercises nonzero optical depths in `[1, 1000]` across this suppression path, whereas the optically thin gas test sets all optical depths to zero. Electron-neutrino and antineutrino degeneracies interpolate between zero (transparent) and equilibrium using `exp(-tau.nue[0])` and `exp(-tau.anue[0])`; heavy-lepton degeneracy is zero.

Evidence (descriptive behavior): `NRPyLeakage_rate_helpers.h::nrpyl_effective_emission_rate`; corroboration: `unit_test_nrpyleakage_luminosities.c::generate_test_data`.

### Matter-Source Signs And Valencia Projections

Before baryon-mass and geometric-unit scaling, the fluid-frame source convention is:

$$R_{\rm source} = R_{\bar\nu_e}^{\rm eff} - R_{\nu_e}^{\rm eff}, \qquad Q_{\rm source} = -\left(Q_{\nu_e}^{\rm eff} + Q_{\bar\nu_e}^{\rm eff} + 4Q_{\nu_x}^{\rm eff}\right).$$

Positive `R_source` raises matter $Y_e$; positive cooling yields negative `Q_source`, reducing internal energy. The C implementation multiplies `R_source` by the atomic mass unit and cgs-to-geometric conversion and converts `Q_source` to geometric units. Under $\rho_b = m_u n_b$, `R_source` sources $\rho_b Y_e$ directly (an EOS using a different baryon-mass reference requires consistent adaptation). In the homogeneous optically thin test, $dY_e/dt = R_{\rm source}/\rho$ and $d\epsilon/dt = Q_{\rm source}/\rho$.

For the isotropic fluid-frame radiation closure $G^\mu = Q_{\rm source} u^\mu$ (Siegel & Metzger, Eqs. (1)-(3), (7), (19)), additions to the densitized Valencia conservative RHS are:

$$\Delta_D = 0, \qquad \Delta_\tau = \alpha\sqrt{\gamma}\,W Q_{\rm source}, \qquad \Delta_{S_j} = \alpha\sqrt{\gamma}\,u_j Q_{\rm source}, \qquad \Delta_{DY_e} = \alpha\sqrt{\gamma}\,R_{\rm source},$$

where $D = \rho_b W$, $W = \alpha u^0$, and $u_j = W v_j$ for the covariant Eulerian Valencia velocity. Because GRHayL stores transport velocity `prims.vU[i] = u^i / u^0`, form the contravariant Eulerian velocity as `(prims.vU[i] + beta^i) / alpha` before lowering its index. Returned scalars carry no metric factors, velocity factors, or timestep, and already include baryon mass and the factor of four for heavy leptons.

Evidence (scientific/interface requirement): `ghl_nrpyleakage.h::NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms`; corroboration: `unit_test_nrpyleakage_optically_thin_gas.c::run_unit_test`.

### Units, Suppression-Ratio Scaling, And Model Limits

Leakage constants assume geometrized units ($G = c = M_\odot = 1$) in `GRHayL/include/ghl_nrpyleakage.h`. These macros are not numerically identical to the `CODE_TO_CGS_*` / `CGS_TO_CODE_*` macros in `GRHayL/include/ghl_nrpyeos_tabulated.h`; ports must update density, length, number-rate, and energy-rate conversions as one coherent set rather than mixing EOS and leakage macros.

The diffusion-to-loss-time ratio is built entirely in cgs using `6.0 / NRPyLeakage_c_light`, so $t^{\rm diff} = 6\tau^2 / (c\,\kappa_{\rm cgs})$ multiplies an inverse loss rate in $\mathrm{s}^{-1}$ to form a dimensionless ratio; opacity is converted to inverse geometric length only when writing `kappa`. A port must not additionally apply `NRPyLeakage_units_geom_to_cgs_T` or `NRPyLeakage_units_geom_to_cgs_L` to this diffusion prefactor: converting only its time unit misscales it by `NRPyLeakage_units_cgs_to_geom_T` ($\approx 2.03 \times 10^5$), and converting only its length unit misscales it by `NRPyLeakage_units_geom_to_cgs_L` ($\approx 1.48 \times 10^5$). Either express both times in cgs, as here, or convert both consistently to code time.

Model limits: grey energy-averaged rates only; no nonlocal heating or momentum deposition; four equal heavy-lepton species; limited reaction and opacity channels; focused blocking input checks rather than full thermodynamic validation; `EnsureFinite` guards are numerical fallbacks rather than EOS-convention checks; and six-face-neighbor path updates without built-in global convergence or outer boundaries.

Evidence (descriptive behavior): `NRPyLeakage_rate_helpers.h::NRPyLeakage_c_light`; corroboration: `ghl_nrpyleakage.h::NRPyLeakage_units_cgs_to_geom_T`.

## Sources

- [GRHayL/include/ghl_radiation.h](../../../GRHayL/include/ghl_radiation.h) - `ghl_neutrino_luminosities`, `ghl_neutrino_opacities`, `ghl_neutrino_optical_depths`
- [GRHayL/include/ghl_nrpyleakage.h](../../../GRHayL/include/ghl_nrpyleakage.h) - `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms`, `NRPyLeakage_c_light`, `NRPyLeakage_units_cgs_to_geom_T`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h) - `nrpyl_effective_emission_rate`, cgs diffusion-time prefactor
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c) - `R_source`, `Q_source`, `[0]`/`[1]` opacity writeback
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_luminosities.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_luminosities.c) - pointwise luminosity scaling and suppression
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_optical_depths_PathOfLeastResistance.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_optical_depths_PathOfLeastResistance.c) - six-face minimum optical-depth update
- [Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c](../../../Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c) - `run_unit_test`
- [Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c](../../../Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c) - `run_unit_test`
- [Unit_Tests/unit_test_nrpyleakage_luminosities.c](../../../Unit_Tests/unit_test_nrpyleakage_luminosities.c) - `generate_test_data`
- [Foucart (2023)](https://doi.org/10.1007/s41115-023-00016-y) - reaction hierarchy, transport, and pair-rate limitations in mergers
- [Cusinato et al. (2022)](https://doi.org/10.1140/epja/s10050-022-00743-5) - representative merger conditions and coherent scattering
- [Lu & Quataert (2023)](https://doi.org/10.1093/mnras/stad1336) - nuclear recombination in cooling post-merger disks
- [Burrows, Reddy & Thompson](https://arxiv.org/abs/astro-ph/0404432) - transport cross sections, nuclear form factors, and ion correlations
- [Horowitz (2002)](https://doi.org/10.1103/PhysRevD.65.043001) - recoil kinematics and weak-magnetism interference
- [Horowitz & Pérez-García (2003)](https://doi.org/10.1103/PhysRevC.68.025803) - free nucleons and many-body response in supernova matter
- [Ardevol-Pulpillo et al. (2019)](https://doi.org/10.1093/mnras/stz613) - free-gas blocking and beta rates
- [Chiesa et al. (2025)](https://doi.org/10.1103/PhysRevD.111.063053) - microphysical rate comparisons on merger-remnant states
- [Just et al. (2022)](https://doi.org/10.1093/mnras/stab2861) - absorption and electron-fraction evolution in accretion disks
- [Siegel & Metzger (arXiv:1711.00868)](https://arxiv.org/abs/1711.00868) - Eqs. (1)-(3), (7), (19) Valencia leakage closure
- [Werneck et al. (arXiv:2208.14487)](https://arxiv.org/abs/2208.14487) - NRPyLeakage formulation
- [Werneck et al. PRD 107, 044037](https://doi.org/10.1103/PhysRevD.107.044037) - published NRPyLeakage reference
- [Ruffert, Janka & Schaefer (1996)](https://ui.adsabs.harvard.edu/abs/1996A%26A...311..532R/abstract) - grey leakage background

## See Also

- Depends on: [EOS Inputs And Chemical Potentials](eos-inputs-and-chemical-potentials.md)
- Depends on: [Nucleon Blocking And EOS Conventions](nucleon-blocking-and-eos-conventions.md)
- Implements: [Implementation Flow](implementation-flow.md)
- Validated by: [Neutrinos Tests And Reference Data](tests-and-reference-data.md)
- See also: [Variables And Conventions](../../physics/variables-and-conventions.md)
