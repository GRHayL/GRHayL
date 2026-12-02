# Neutrino Interaction Development Decisions

> Retained, superseded, and excluded interaction models, with cost and validation scope. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

For the merger physics behind each decision, see [Neutrino Interaction Choices for Binary Neutron Star Mergers](bns-interaction-selection.md).
The branch adds coherent nuclear scattering, free-nucleon recoil, scalar decay,
electron-flavor inverse pairs, stimulated charged-current relaxation, transported opacities,
and inelastic scattering. It also supports runtime selection and exact rate
reuse. Public leakage supplies the baseline reactions. The M1 parent already
supplies scalar heavy-lepton pair, plasmon, and bremsstrahlung rates.

## Detail

### How to read cost and agreement

The branch study defined the feature increment as (enabled time − disabled time) / public NRPyLeakage opacity-plus-source time and targeted an increment below 30%. Total overhead uses the entire enabled call. M1-to-M1 percentages use the named M1 control. Combined features can exceed the target even if each passes alone. Fresh calls recompute material rates. Independent grey evaluations check the arithmetic. Spectral comparisons measure the approximation over the sampled spectra.

The baseline rates already enter the public timing. Static nucleon blocking, the scalar capture shift and stimulated M1 normalization lack isolated complete-call timings. The pair measurements below cover specific closures. The cost of each separate forward correction or inverse-process switch is unmeasured. [BNS selection rationale](bns-interaction-selection.md)

### Coherent heavy-nucleus scattering

Retain as an opt-in. The weak charge of a representative nucleus contributes
elastic transport opacity using the EOS heavy fraction, mass number, and
charge. This supplies composition-dependent scattering at low incremental
cost. A complete LS220 call measured a **+1.71% feature increment** in
public-leakage units, with total runtime within about 1.3% of public leakage.
A separate run measured **+12.08% total**. The FD moment-ratio lookup differed
from independent ratios by at most **0.000205%** on the expanded validation set.
The point model omits nuclear finite size and ion correlations. [WeakRates and exact FD comparisons](reference-agreement.md#coherent-heavy-nucleus-scattering)

### Coherent alpha scattering

Retain as an independent opt-in where the EOS supplies the alpha fraction.
The spin-zero point-alpha weak charge adds elastic transport opacity.
Composition validation checks the enabled targets against the free nucleons.
With heavy nuclei already enabled, the measured increment was **+0.71% of
public runtime**, and the full call was **+3.62%**. Against matched NuLib the
point-alpha coefficient agreed to **4.5 × 10⁻¹⁶ relative**, and the independent
point-target expression checks the same normalization. NuLib's native
constants in the atomic-mass density convention give about **0.057%**
difference. [Alpha model](../../../docs/raw/Radiation_alpha_scattering.md)

### Direct neutral-current recoil with momentum-dependent form factors

The stationary-free-nucleon model combines
recoil and sign-sensitive weak magnetism with Dirac, Pauli, and axial form
factors evaluated at each momentum transfer. It corrects transport opacity
without adding comoving energy redistribution. The same-panel leakage
comparison measured **+11.7% feature increment in public units** and
**+13.0% total**. The maximum relative factor difference was **7.59 × 10⁻⁶**
on the main grid and **7.98 × 10⁻⁶** on the separate regression cases against
independent integration and the matched nuX_NuRates plus NuLib adapter.
Build support defaults on. Leakage opts in per call. The default M1 initializer
requires opt-in. The explicit NRPyLeakage M1 initializer applies the correction
to active free targets unless the medium vetoes it.
The [recoil temperature ranges](interaction-microphysics.md#weak-magnetism-and-recoil) specify the domains of the material tables and public factor query.

### Scalar nucleon decay and inverse decay

Retain as an opt-in. The scalar gap can open
n ↔ p + e⁻ + ν̄ₑ or p ↔ n + e⁺ + νₑ phase space. These reactions contribute
energy and electron-lepton exchange with paired occupations. The isolated
LS220 comparison measured **+10.41% total** and a **+15.28% increment in
public units**. A separate combined run with coherent targets and direct
neutral-current recoil measured **+31.86% total**. Matched nuX_NuRates
phase-space terms agreed to roundoff, and the scalar grey comparison reached
**4.5 × 10⁻¹² relative** with common FD normalization. The maximum sampled
difference between the accelerated and scalar quadrature on individual
moments was **6.17 × 10⁻⁶ relative**. [Decay model](../../../GRHayL/Neutrinos/NRPyLeakage/NUCLEON_DECAY.md)

### Stimulated charged-current relaxation

Retain in the physical M1 provider. The coefficient matches a collision
operator with final-neutrino vacancy and its inverse by normalizing the
unblocked material emissivity to the corresponding LTE moment. This keeps
the empty-bath source and the LTE relaxation slope consistent. In matched
massless capture with decay disabled, nuX_NuRates and the independent spectral
integral both gave **0.06111% mean** and **0.2288% maximum** relative opacity
error with exact FD normalization. With the production normalization fit
shared by both sides, these were **0.007119% mean** and **0.07473% maximum**.
These are coefficient comparisons. A standalone end-to-end cost comparison
for the normalization alone is unavailable in this record.
[Coefficient convention](../../../docs/raw/Radiation_charged_current_model.md)

### Transported M1 opacities

The physical provider dilates coherent targets and recoil-free elastic nucleons at fixed spectral shape. Thresholded absorption, heavy thermal absorption and recoil-corrected scattering use the material coefficients. [Reference comparison and cost](reference-agreement.md#transported-spectrum-opacity)

Evidence (descriptive behavior): `ghl_m1_neutrino_spectral_opacity.c::ghl_m1_compute_neutrino_spectral_opacities`.

Earlier LS220 M1 comparisons measured **+8.87%** for rates plus the instantaneous source and **+32.67% median** for a local implicit update against equilibrium opacities. The **0.00112%** agreement applied to a retired shifted capture multiplier. [M1 interaction closures](../radiation-m1/neutrino-interaction-closures.md#mean-energy-squared-transport-opacities)

### Electron-flavor grey inverse pairs

The branch keeps forward electron–positron emission, including the option to bound each emitted neutrino's occupation. It omits νₑ + ν̄ₑ → e⁻ + e⁺ from the explicit leakage helper and M1. The available grey moments leave the final charged-lepton blocking undetermined. Inverse plasmon decay and bremsstrahlung each retain their number and energy sources. [Reference agreement and merger implications](reference-agreement.md#electron-flavor-inverse-annihilation)

Evidence (scientific/interface requirement): `ghl_nrpyleakage.h::NRPyLeakage_compute_pair_sources`; corroboration: `ghl_m1.h::ghl_m1_neutrino_parameters.pair_max_occupation`.

In the hot, dilute case, NuRates and independent Pons quadrature give
−5.76477 × 10³¹ cm⁻³ s⁻¹. The former M1 and leakage number closure gave −5.76297 × 10³¹ with the
known peak of 1.95945 × 10⁻⁵. The net error fell from 0.205% to 0.0314%.
That rate differed from NuLib by 0.0313% with matched weak
constants and 0.0965% with native constants. The Pons error was 0.845% with
grey moments alone and 0.526% for the same-moment cold/hot mixture. In the
earlier test of the analytic number bound, all nine hot spectra improved.
Four of 549 NuRates net rates changed and each improved. The largest error on that panel belongs to
forward emission. [Reference fixture and replay](../../../Unit_Tests/README.neutrino_replay.md)

On that panel, paired CPU timings for the bound gave +1.3% for M1,
+2.2% for default leakage with pair sources and +5.2% for pair-only leakage.

The fixed-coefficient energy-weighted number closure differed from microscopic NuRates by up to 23.2%. The density-weighted closure could also predict the wrong net sign. The binary fixtures retain both comparisons. [Archived validation](../../../Unit_Tests/README.neutrino_replay.md) · [Available controls](runtime-interactions.md#selecting-electron-flavor-pair-losses-and-corrections)

### Heavy-lepton inelastic scattering on electrons and positrons

Enable in the default M1 provider. The explicit NRPyLeakage provider
initializer leaves the channel off. The grouped heavy flavors share a fitted
FD spectrum. The closure exchanges energy and momentum with electrons and
positrons at fixed neutrino number. A distinct-state LS220 comparison measured
a **+27.20% fresh increment in public-leakage units** versus the matched
M1 call with heavy scattering off.

In the NuRates replay, mean and maximum relative errors were
**0.03407% / 0.2860%** for energy relaxation, **0.02948% / 0.2222%** for drag,
and **0.01353% / 0.1436%** for normalized energy exchange. The separate
independent integral gave **0.0910% / 0.199%** for energy exchange and
**0.04794% / 0.153%** for drag. The panels use different energy-exchange
normalizations.
[Model](../../../docs/raw/Radiation_heavy_inelastic_scattering.md) ·
[Reference replay](../../../Unit_Tests/neps_reference/README.md)

### Electron-flavor inelastic scattering on electrons and positrons

Retain independent M1 opt-ins for νₑ and ν̄ₑ. They use the same reaction as
the heavy channel, with flavor-specific weak couplings and spectra fitted to
each species' evolved moments. Fresh increments averaged **+20.29%** and
**+22.84%** in public-leakage units over the heavy-only M1 control. The
antineutrino increment reached **+32.39%** in an individual repeat. Enabling
all three added about **+69.06% of public-leakage time** over the matched
M1 call with all three disabled. The largest NuRates replay differences were
**0.05683%** and **0.04712%** for νₑ and ν̄ₑ. The independent collision
integral gave maximum energy-exchange errors of **0.0487%** and **0.0395%**.
[Species switches and table domains](../radiation-m1/neutrino-interaction-closures.md#inelastic-neutrinoelectron-and-positron-scattering)

### Runtime selection and exact reuse

Leakage and M1 select reactions per call. Exact material-rate reuse requires matching state and configuration. Radiation-dependent coefficients use current moments. With additions disabled, the sampled shared leakage outputs matched public NRPyLeakage exactly. [Runtime switches](runtime-interactions.md) ·
[Provider cache](../radiation-m1/rate-provider-contract.md)

### State-based M1 interfaces and optional integrators

Retain the checked state-based opacity and collision APIs and their exact-trial
prepared variants. They give a host access to the same trial-dependent
collision and transport terms, including the available analytic radiation
Jacobian columns. The optional backward Euler, SDIRK2, and ROS2-W integrators
advance a single species with frozen grey rates. Their validation separates
discrete integrator agreement from error against continuous evolution.
For example, ROS2-W agreed with its independently calculated discrete update
to roundoff, while the largest continuous relaxation discrepancy was
**40.17%** at the timesteps in a separate panel. Public leakage has no matching
M1 solver interface. Standalone cost qualification for these interfaces
requires a matched M1 workload.
[M1 interfaces, fallback, and restrictions](../radiation-m1/neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces)

### Reduced neutral-current weak magnetism

Superseded by the momentum-dependent direct correction. The earlier model
modified the first two angular moments of free-nucleon scattering at a
representative momentum transfer. It omitted linear recoil and
neutrino–antineutrino sign dependence. The bounded lookup agreed with
matched nuX_NuRates `WMScatt` and independent integration to **9.89 × 10⁻⁶
relative** at worst and measured **+5.09% total** versus public leakage in its
in-domain comparison. Its former runtime quadrature fallback was far more
expensive and had been removed. The selection retains one more complete
transport correction for the same nucleon opacity, avoiding overlap between
multiplicative corrections. [Retained recoil model](../../../GRHayL/Neutrinos/NRPyLeakage/NC_RECOIL.md)

### Direct neutral-current recoil with fixed form factors

Superseded by the momentum-dependent direct correction. The fixed-form
version included recoil and sign-sensitive terms for stationary nucleons but
held the weak form factors at their zero-transfer values. The retained model
evaluates them at the actual transfer and covers the same transport role.
On the matched final leakage panel the fixed-form and momentum-dependent
totals were **+12.58%** and **+12.99%** versus unchanged public leakage.
The added momentum dependence justified retaining one direct option.
[Momentum-dependent form factors](../../../GRHayL/Neutrinos/NRPyLeakage/NC_RECOIL.md#momentum-dependent-form-factors)

### Finite charged-lepton mass

Exclude the finite-mass capture and absorption extension. It included
electron or positron mass in the phase-space momentum, enforced the threshold,
and integrated energy-dependent occupations. The complete LS220 leakage
call cost **+1,629.8%** versus public. The fastest scratch path still cost
**+53.56%**. Matched nuX_NuRates and independent spectral calculations checked
the thresholds and occupations. The inherited FD normalization gave about
**0.225%** difference in the sampled grey opacity. Scalar decay retains its
own charged-lepton threshold.

### Mean fields and effective masses

Exclude the explicit charged-current quasiparticle response and its extra EOS
inputs. The evaluated model integrated capture and absorption for unequal
neutron and proton dispersions with mean-field potentials and effective
masses. Cost was about **+737,500%** versus public leakage on synthetic EOS
states, or **+189,900%** for the faster scratch quadrature. Matched equal
dispersions recovered the scalar reference within about **10⁻¹⁴ relative**
and an independent integration covered unequal dispersions. The faster path
agreed with the original response within **3.21 × 10⁻⁸** in opacity and
**3.59 × 10⁻⁹** in matter sources on that panel. The common-gap approximation
also stayed outside the branch. It took **+215% of public runtime** in
equivalent work and did not carry its matched agreement uniformly to
finite-transfer rates. [Retained scalar response](nucleon-blocking-and-eos-conventions.md)

### Grouped heavy-lepton inverse pairs

Exclude the partner-density refinement of the existing grouped scalar rates.
It changes inverse number loss to quadratic occupancy and inverse energy loss
to the product of number and energy occupancies, giving one-quarter of LTE
loss at half occupancy and fixed shape. Fixed-shape matched dilution agreed
with nuX_NuRates to roundoff, but net number and energy exchange differed by
up to **2.45%** and **1.89%** of gross emissivity because forward blocking
also changes. One colder spectrum gave about **62 times** the reference
inverse energy loss. The same scaling lacked independent checks for plasmon
decay and bremsstrahlung. The stiff moving-fluid update added **+88.52%** of
a public leakage call, equivalent to **+2.95%** over the matched grey M1 update.

### Tabulated electron-flavor pair annihilation with spectral blocking

Exclude the table model. It estimated final-neutrino blocking in forward
production and electron and positron blocking in inverse annihilation from
reconstructed grey spectra. Shared forward and inverse calculations reduced
the measured cost increment from **48.78–50.30%** to **44.11–45.67%** of public
leakage time. Against isotropic, massless nuX_NuRates, the maximum relative
discrepancies were **3.79%** in forward gain and **10.04%** in inverse loss.
Different spectra with identical grey number and energy moments forced at
least **5.46%** relative inverse-loss error for one of them. A case with all
three moments, including width, still forced at least **0.0504%**. These errors motivated the omission of both inverse sinks. [Decision on inverse annihilation](reference-agreement.md#electron-flavor-inverse-annihilation)

### Charged-current weak magnetism and recoil

Exclude the optional correction and retain it as a candidate for further
review. It modifies capture absorption and inverse emission for νₑ and ν̄ₑ
with nucleon recoil and sign-sensitive weak-magnetism interference. Separate
grey number and energy averages used the Horowitz correction. Complete
LS220 leakage overhead was **34.5–37.5%**. Scratch refinements reached
**24.20–30.67%** without exercising the direct integration fallback.
The maximum relative correction-factor difference was **1.95 × 10⁻⁵**
against matched nuX_NuRates and independent Horowitz integration. Substituting
the reference changed the complete leakage outputs by at most
**5.84 × 10⁻⁶ relative**. The cost criterion requires a repeatable pass on the
applicable workload, including calls that need the fallback.

### Other evaluated physics

The predecessor's Hannestad–Raffelt bremsstrahlung table adds spontaneous
pair emissivity moments with an approximate inverse closure. Its
**+13.6–20.4%** overhead was relative to the predecessor's default provider,
which did not establish a complete-call pass against public leakage.
Nonequilibrium discrepancies and the lack of a demonstrated gain over the
analytic baseline kept the table outside this branch.
[Predecessor study](https://github.com/sandyghedger/GRHayL-m1-interactions/blob/cec7e60ff76829e0711a5cba4729bb5525f6304b/microphysics_completion_validation/brems_integration/REPORT.md)

## Sources

- [Leakage API](../../../GRHayL/include/ghl_nrpyleakage.h) for interaction switches and the grey pair closure.
- [M1 API](../../../GRHayL/include/ghl_m1.h) for state-dependent transport and collision interfaces.
- [Provider header](../../../GRHayL/include/ghl_neutrino_rate_provider.h) for selectable flavor channels.
- [Transported opacity evaluator](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_opacity.c) for the mean-energy scaling.
- [Neutral-current model](../../../GRHayL/Neutrinos/NRPyLeakage/NC_RECOIL.md) for the retained recoil model and comparison conventions.
- [Independent scattering replay](../../../Unit_Tests/neps_reference/README.md) for checks against the external scattering kernel.
- [Local source integration](../../../docs/raw/Radiation_source_integration.md) for frozen-rate method scope.
- [Horowitz transport correction](https://doi.org/10.1103/PhysRevD.65.043001) for the stationary-target equations and form factors.

## See Also

- Depends on: [Shared interaction microphysics](interaction-microphysics.md)
- See also: [Runtime interaction selection](runtime-interactions.md)
- See also: [M1 interaction closures](../radiation-m1/neutrino-interaction-closures.md)
