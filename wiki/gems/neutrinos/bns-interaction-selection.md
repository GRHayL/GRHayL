# Neutrino Interaction Choices for Binary Neutron Star Mergers

> Merger regimes, physical effects, and computational reasons for each interaction decision. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

In a binary neutron star (BNS) remnant, scattering controls diffusion and energy exchange shapes the escaping spectrum. In the disk and ejecta, νₑ and ν̄ₑ absorption also changes the electron fraction, `Y_e`. Grey M1 represents these effects with energy-integrated moments.

Decisions refer to the `neutrino-interactions` library. For discrepancies that changed the model, see [agreement with independent references](reference-agreement.md). [Runtime defaults](runtime-interactions.md#defaults-for-leakage-and-m1) · [Timings and references](interaction-development-decisions.md)

## Detail

### Interpreting the cost comparisons

The predecessor used a 40% complete-call cost criterion. The branch study used (enabled time − disabled time) / public NRPyLeakage opacity-plus-source time, with a target below 30%. Each timing applies to its stated workload and equation of state (EOS). Research rows without timings have no qualified public-call measurement. Whole-merger cost is unmeasured. [Benchmark definitions](interaction-development-decisions.md#how-to-read-cost-and-agreement)

### Reactions inherited from public NRPyLeakage

The public reference already evaluates these reactions. Each has zero added cost against that baseline. Isolated timings are unavailable. [Leakage switches](runtime-interactions.md#interaction-contributions)

Evidence (descriptive behavior): `ghl_nrpyleakage.h::NRPyLeakage_default_config`.

| Capability | Branch decision | BNS physics and reason |
| --- | --- | --- |
| Charged-current capture / absorption | Keep baseline | Electron capture on protons emits νₑ and lowers matter `Y_e`. Positron capture on neutrons emits ν̄ₑ and raises it. Both cool the fluid. In M1 their inverse reactions heat irradiated ejecta and compete to set `Y_e`. Leakage uses the absorption opacity for diffusion. |
| Elastic scattering on free neutrons and protons | Keep baseline | Free nucleons in the hot remnant redirect all flavors and set their transport mean free paths. Elastic deflection transfers momentum with zero comoving energy exchange. |
| Electron–positron pair emission | Keep baseline | Hot, positron-rich matter cools by emitting neutrino–antineutrino pairs. The grey rate supplies all flavors and conserves net electron lepton number. |
| Nucleon–nucleon (NN) bremsstrahlung emission | Keep baseline | Colliding nucleons radiate pairs in dense matter even when degeneracy suppresses positrons. The analytic fit covers heavy-flavor production there. |
| Plasmon decay | Keep baseline | A transverse plasma excitation emits a pair even where positrons are scarce. This was a subdominant channel in the merger studied by Rath et al. Its isolated cooling contribution is unmeasured. |

### Nuclear targets in cool matter and ejecta

Rath et al. found heavy nuclei important in cold regions early in the merger. Alphas contributed about 2% of scattering opacity in their sampled configurations. [Merger opacity study](https://arxiv.org/html/2605.29187v1)

| Capability | Branch decision | BNS physics and reason |
| --- | --- | --- |
| Coherent heavy-nucleus scattering | Opt-in | Coherence makes the cross section proportional to squared nuclear weak charge. Even modest abundances can affect diffusion. The point model needs only heavy fraction, mean mass and charge. In the predecessor's prepared-composition test the full call was +12% over public, already +11% with the option off. [nuX WeakRates comparison](interaction-development-decisions.md#coherent-heavy-nucleus-scattering) |
| Coherent alpha scattering | Independent opt-in | Helium-4 adds a spin-zero elastic target in recombining matter. One EOS alpha fraction and the point-alpha formula suffice. The earlier +12% total (interval +9% to +19%) included heavy nuclei and assumed prepared composition. [Analytic and branch comparisons](interaction-development-decisions.md#coherent-alpha-scattering) |
| Nuclear finite size / screening / recoil | Research only | Finite size reduces coherence at large momentum transfer. Ion correlations and electron screening modify small-transfer scattering. Nuclear recoil transfers energy. Their grey average needs a nuclear and plasma response over energy and angle in nuclei-rich matter. Cost and merger impact are unmeasured. |
| Nuclear composition distributions | Deferred | Point-nucleus opacity depends on the abundance-weighted squared weak charge. A representative mass and charge leave its variance undetermined. An EOS could supply this additional moment. |
| Nuclear electron capture / inverse absorption | Deferred | Gieg et al. found νₑ absorption on nuclei can compete with absorption on scarce free neutrons in cool, proton-rich ejecta (roughly 1 MeV or colder in their study). Reciprocal rates need isotope abundances, transition strengths and reaction energies, plus abundance histories after nuclear statistical equilibrium freezes out. |
| Light-cluster reactions / breakup | Deferred | Breaking up deuterons or other light clusters exchanges binding energy. Charged-current conversion also changes composition. Elastic alpha scattering supplies neither rate. Species abundances, in-medium thresholds and a comparison to outflow expansion times are missing. |

### Charged-current response of free nucleons

By default, ordinary charged-current (CC) capture uses a massless lepton and a scalar EOS reaction shift. Scalar decay has its own charged-lepton threshold. [CC coefficients](../../../docs/raw/Radiation_charged_current_model.md) · [Decay phase space](../../../GRHayL/Neutrinos/NRPyLeakage/NUCLEON_DECAY.md)

| Capability | Branch decision | BNS physics and reason |
| --- | --- | --- |
| Static nucleon blocking | Default on | In degenerate remnant matter, occupied nucleon states suppress beta transitions and scattering. An ideal-gas estimate uses the existing free fractions and temperature. Its isolated public cost is unmeasured. [Occupancy model](nucleon-blocking-and-eos-conventions.md) |
| Shifted charged-current moments | Default on | The EOS neutron–proton chemical-potential difference shifts the capture window oppositely for νₑ and ν̄ₑ. Algebraic Fermi moments retain this effect. Legacy representative-energy blocking can give poor raw equilibrium balance in cold degenerate matter. M1 normalizes stimulated relaxation separately. Isolated cost is unmeasured. (Ev: `NRPyLeakage_nucleon_blocking.h::nrpyl_compute_reaction_shift`) |
| Stimulated charged-current relaxation | Default on in M1 | Neutrino final-state blocking matters in the opaque remnant. The LTE-normalized unblocked emissivity sets the grey relaxation slope. The alternative uses ordinary absorption with an LTE emission product. Its isolated complete-call cost is unmeasured. [Coefficient comparison](interaction-development-decisions.md#stimulated-charged-current-relaxation) |
| Finite charged-lepton mass | Exclude from capture and absorption | Near threshold the electron or positron mass changes phase space and blocking. The predecessor's integration improved sampled equilibrium balance but cost +276–392% on EOS-backed cache misses versus updated massless rates. The smaller +18.9–35.2% used a coupled source-cell baseline. [Branch leakage timings](interaction-development-decisions.md#finite-charged-lepton-mass) |
| Charged-current weak magnetism / recoil | Exclude | Recoil and sign-dependent interference alter the relative νₑ and ν̄ₑ absorptions that set ejecta heating and `Y_e`. Complete LS220 leakage calls exceeded the cost criterion. Faster trials left the quadrature fallback untested. [Timing and accuracy](interaction-development-decisions.md#charged-current-weak-magnetism-and-recoil) |
| Nucleon decay / inverse decay | Opt-in | A sufficient EOS gap opens a low-energy beta window complementary to capture, allowing additional energy and lepton exchange. The predecessor's combined call took about 2.6× public time. Sharing forward and inverse quadrature brought the branch LS220 feature increment below budget. [Decay timings](interaction-development-decisions.md#scalar-nucleon-decay-and-inverse-decay) |
| Common-gap / effective-mass CC model | Exclude | Dense-matter dispersions shift beta thresholds. The prototype required equal positive kinetic masses and a consistent EOS gap. With its required finite-lepton-mass integration, the combined call on controlled gas states cost about +220% over public leakage. Accuracy did not extend uniformly to finite transfer. [Effective-mass comparisons](interaction-development-decisions.md#mean-fields-and-effective-masses) |
| Finite-transfer / unequal-mass CC response | Prototype retired, full response deferred | Moving nucleons with different dispersions change beta thresholds and blocking. Nucleon-momentum integration was too costly. A compressed response covered only a narrow EOS and energy range. The full finite-transfer model still lacks a validated average across thresholds and a matched public timing. |
| Modified Urca / finite nucleon widths | Deferred | Where direct Urca is suppressed in cool degenerate matter, a spectator nucleon can enable beta equilibration. Finite collision widths can broaden the same threshold. A consistent rate must avoid double counting and show that relaxation competes with the remnant's dynamical time. |

### Scattering, thermalization, and transported spectra

| Capability | Branch decision | BNS physics and reason |
| --- | --- | --- |
| Neutral-current weak magnetism / recoil | Opt-in transport correction in the default M1 provider | Energy- and sign-dependent scattering changes diffusion on free nucleons. A table of transport averages with momentum-dependent form factors avoids live integration. Leakage opts in per call. The explicit NRPyLeakage M1 initializer enables recoil in supported builds. The predecessor's +28.49% mean (some states above 40%) timed an earlier model. [Branch cost](interaction-development-decisions.md#direct-neutral-current-recoil-with-momentum-dependent-form-factors) |
| Nucleon thermal redistribution | Research only | Repeated scattering on moving nucleons can thermalize heavy flavors near decoupling at fixed neutrino number. The elastic transport opacity cannot determine this energy exchange. Offline finite-transfer studies have yet to yield a conservative grey source with a traceable production timing. |
| Interacting many-body nucleon response | Research only | Density and spin correlations change mean free paths in dense matter. An unpolarized EOS does not determine the axial spin response. The model needs consistent neutron–proton correlations and Pauli suppression without double counting. Cost is unmeasured. |
| Full NC weak-magnetism angular response | Research only | The retained neutral-current (NC) factor integrates over the outgoing angle. Resolving the directional redistribution near decoupling needs angular collision moments and a consistent sign average for grouped heavy flavors. Its additional value and cost are unmeasured. |
| Inelastic ν–e± scattering | Heavy flavors on in default M1, νₑ and ν̄ₑ independent opt-ins | Electrons and positrons thermalize neutrinos and damp flux at fixed number. Heavy flavors lack electron CC absorption. Their tabulated scattering met the cost criterion, which all flavors together exceeded. The default HDF5-backed M1 provider omits the heavy term outside its material or radiation domain. The explicit NRPyLeakage provider initializer leaves it off. [Flavor costs](interaction-development-decisions.md#electron-flavor-inelastic-scattering-on-electrons-and-positrons) (Ev: `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_initialize_default`) |
| Finite-mass / angular NEPS | Research only | Electron mass changes neutrino–electron/positron scattering (NEPS) on nonrelativistic targets. Anisotropic irradiation also tests the isotropic model's drag. Temperature alone determines neither effect. Finite-mass and dipole reference integrals exist, but a validated, affordable grey angular rate is missing. |
| Transported-spectrum opacities | Opt-in for identified energy-squared terms | Harder radiation increases point-target and recoil-free elastic opacity at fixed spectral shape. A cold irradiated comparison reversed heating and lepton exchange with uniformly scaled absorption. The physical provider keeps its material absorption and recoil rates. [Comparison and cost](reference-agreement.md#transported-spectrum-opacity) |

### Pair reactions, bremsstrahlung, and out-of-equilibrium radiation

| Capability | Branch decision | BNS physics and reason |
| --- | --- | --- |
| Grey inverse-pair closure | Omit inverse electron–positron annihilation for number and energy in M1 and the explicit leakage helper. | Annihilation removes one νₑ and one ν̄ₑ. Opposing neutrino beams above the remnant can deposit energy, but spectra with identical grey moments can have different charged-lepton blocking. The inexpensive closures missed microscopic number and energy losses by more than roundoff. Forward pair emission and the reciprocal plasmon and NN bremsstrahlung terms are included. [Reference comparisons and cost](reference-agreement.md#electron-flavor-inverse-annihilation) |
| Heavy-flavor inverse-pair refinement | Exclude extra feedback | Partner feedback improves fixed-shape dilution, but the grouped field cannot distinguish partner spectra. Cold irradiation gave large inverse-energy errors. The predecessor's +89–98% over public leakage included fresh rates and prepared moments. Retain the existing scalar heavy rates. [Branch comparison](interaction-development-decisions.md#grouped-heavy-lepton-inverse-pairs) |
| HR98 bremsstrahlung moments | Exclude alternative emissivity | Hannestad–Raffelt (HR98) number and energy moments change the dense-matter emission spectrum. They cost +13.6–20.4% over the predecessor's analytic provider with a synthetic EOS callback. The study found no evidence that the extra work improved accuracy over the analytic fit. [Provider comparison](interaction-development-decisions.md#other-evaluated-physics) |
| Bremsstrahlung inverse / angular source | Predecessor prototype only | In moving, partly transparent matter, the partner direction affects inverse NN pair loss and momentum exchange. The HR98 prototype couples both spectra and fluxes within a restricted angular family. Mixed-channel implicit evolution and complete public-call cost remain unqualified. |
| Full spectral / angular pair kernels | Exclude live evaluation | Polar annihilation heating depends on both incident energies and the angle between beams. Identical grey densities can give different deposition. Live two-energy quadrature is too expensive per cell and would still require an angular and spectral closure. |
| Full bremsstrahlung response | Research only | HR98, Guo–Martínez-Pinedo (GP19) and Burrows–Reddy–Thompson (BRT06) model dense-matter emission differently. Inverse loss also depends on both neutrino spectra. Tabulating spontaneous emissivities cannot recover this blocked collision term. No EOS-consistent, low-cost full replacement has been qualified. |
| Near-equilibrium pair/brems linearizations | Restricted research use | A linear response near local thermodynamic equilibrium (LTE) cheaply couples number and energy relaxation in opaque matter. Farther from LTE, the tested update produced moments incompatible with any Pauli-allowed spectrum. This rules out a general source even though its linear modes damp. |

Foucart et al. varied pairs and inelastic scattering together, measuring their combined effect on the heavy spectrum and early ejecta. [Merger transport comparison](https://arxiv.org/html/2606.27425v1)

### Additional species and conditional emission mechanisms

| Capability | Branch decision | BNS physics and reason |
| --- | --- | --- |
| Muon capture / absorption | Deferred | Muons in a dense remnant can alter composition and muon-neutrino emission. Five-species BNS studies find model-dependent ejecta changes. Conserving muon lepton number requires a muonic EOS, evolved muon fraction, and separate νμ and ν̄μ radiation. One grouped heavy field cannot supply their difference. |
| Flavor-pair conversion / νν collisions | Both deferred | An electron-flavor neutrino pair can convert to a muon- or tau-flavor pair and back. Non-forward νν scattering redistributes energy and momentum while preserving flavors. Both require coupled partner spectra, angles and blocking. Their timescales relative to escape are unestablished. Coherent forward flavor evolution is a separate process. |
| Photoneutrino / nuclear de-excitation | Both deferred | Photoneutrino emission (e± + γ → e± + ν + ν̄) is weak relative to electron–positron annihilation in hot nondegenerate matter. Nuclear de-excitation needs surviving excited nuclei, level populations and weak strengths. Neither has a demonstrated incremental cooling benefit in the cited BNS regimes. |
| Magnetized / exotic-phase / BSM rates | Contextual proposals | Magnetic quantization and polarization matter where strong fields overlap weak reactions. Hyperon or quark reactions require an EOS with that phase and its abundances. Beyond-Standard-Model (BSM) rates require specified particles and couplings. Their cost and BNS relevance depend on those inputs. |

## Sources

- [Leakage switches](../../../GRHayL/include/ghl_nrpyleakage.h), [M1 provider defaults](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c), and [nucleon blocking](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h).
- [CC coefficients](../../../docs/raw/Radiation_charged_current_model.md) and [decay phase space](../../../GRHayL/Neutrinos/NRPyLeakage/NUCLEON_DECAY.md).
- Historical [cost and value decisions](https://github.com/sandyghedger/GRHayL-m1-interactions/blob/b97f1c01757574b25181fbaa9dada8bd52659e91/interaction_cost_value_decisions.md) and [public leakage benchmarks](https://github.com/sandyghedger/GRHayL-m1-interactions/blob/b97f1c01757574b25181fbaa9dada8bd52659e91/interactions_review_validation/public_legacy_cost/REPORT.md).
- [Historical common-gap comparison](https://github.com/sandyghedger/GRHayL-m1-interactions/blob/b97f1c01757574b25181fbaa9dada8bd52659e91/mean_field_low_cost_validation/PERFORMANCE.md) with finite lepton mass.
- [Literature review and channel-specific comparisons](https://github.com/sandyghedger/GRHayL-m1-interactions/blob/b97f1c01757574b25181fbaa9dada8bd52659e91/research/2026-11-06-grey-m1-literature-review/README.md) and the [historical HR98 moving-fluid prototype](https://github.com/sandyghedger/GRHayL-m1-interactions/blob/b97f1c01757574b25181fbaa9dada8bd52659e91/microphysics_completion_validation/hr98_moving_rhs/REPORT.md).
- [Foucart et al. on grey spectral weighting](https://arxiv.org/abs/1607.07450) and the [historical supplied-mean timing study](https://github.com/sandyghedger/GRHayL-m1-interactions/blob/b97f1c01757574b25181fbaa9dada8bd52659e91/transported_opacity_cost_validation/REPORT.md).
- Merger opacity and transport comparisons by [Rath et al.](https://arxiv.org/html/2605.29187v1) and [Foucart et al.](https://arxiv.org/html/2606.27425v1).
- Nuclear absorption in ejecta in [Gieg et al.](https://arxiv.org/html/2409.04420v2#S3.SS4), and muonic merger comparisons by [Ng et al.](https://arxiv.org/html/2411.19178v2) and [Gieg et al.](https://arxiv.org/html/2604.14225v2).

## See Also

- Depends on: [Interaction Development Decisions](interaction-development-decisions.md)
- See also: [Runtime Interaction Selection](runtime-interactions.md)
- See also: [M1 Interaction Closures](../radiation-m1/neutrino-interaction-closures.md)
