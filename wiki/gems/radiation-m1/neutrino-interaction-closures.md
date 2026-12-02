# M1 Neutrino Interaction Closures

> Material rates, trial-state opacity and scattering, and local source integration. · Status: confirmed
> Up: [Radiation M1](../radiation-m1.md)

## Summary

The table-backed provider shares material rates with NRPyLeakage. M1 uses
the radiation moments to close transport extinction and collision terms.
For the material-side switches and external kernel comparisons, see
[Shared neutrino interaction microphysics](../neutrinos/interaction-microphysics.md)
and the [rate-provider contract](rate-provider-contract.md).
The [interaction development decisions](../neutrinos/interaction-development-decisions.md)
record what the cost and validation evidence qualifies.

## Detail

### Mean-energy-squared transport opacities

Enable `transported_spectrum` for trial-state scaling of the material grey
coefficients. With `r=(J/n_com)/rates.mean_energy`, scale the number and
energy absorption and elastic scattering coefficients by `r²` and reconstruct
`kappa_tr=kappa_a_E+kappa_s`.
The calculation retains the base coefficients at the LTE anchor and for
exact vacuum and rejects inconsistent moments transactionally. Material
emissivities remain fixed through the source solve. Scattering uses the
provider's stored material opacity, including any neutral-current
recoil correction already applied there.

For pure elastic scattering in matter at rest with respect to the Eulerian
observer, the energy and number densities are conserved, so the effective
opacity is constant over the substep. The solver evaluates
`F_i,new = F_i,old / (1 + alpha*dt*kappa_tr)` with scaled arithmetic when
the denominator exceeds binary64 range.
[Transported-spectrum solver](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.c)

The `r²` law is exact for a fixed-shape spectrum and an energy-squared
kernel, including point coherent scattering on heavy nuclei and alpha
particles. For charged-current capture thresholds, blocking, and free-nucleon
recoil the transported scaling is a grey approximation. Source trials and
face opacities use the same scaling without runtime energy quadrature.
[Transported opacity contract](../../../docs/raw/Radiation_transported_spectrum.md)
· [Material NC recoil](../../../GRHayL/Neutrinos/NRPyLeakage/NC_RECOIL.md)
· [NuLib alpha kernel](https://github.com/evanoconnor/NuLib/blob/master/src/scattering.F90)

### Grey inverse pair reactions

The electron-flavor pair closure keeps process-indexed pair, plasmon and
bremsstrahlung emissivities. It uses one shared number reaction with equal
increments and zero pair contribution to electron lepton number. Plasmon
decay and bremsstrahlung scale energy extinction by the partner's number
density relative to equilibrium. Electron–positron annihilation also uses
both species' mean energies. Each process gives zero inverse loss for a
vacant partner and zero net exchange at joint LTE.
Leakage optionally publishes coefficients for its lightweight instantaneous
helper. The M1 update advances both states and publishes them together after
the number and energy/flux solves. Face opacities add the partner-dependent
extinction once, outside the material cache.

The historical comparison with the nuX_NuRates microscopic electron–positron
kernel evaluated the retired number-only model. A forward-only comparison at zero electron degeneracy and negligible final
blocking finds relative number and energy differences of `5.61e-5` and
`8.43e-6` after matching the weak normalization. Those differences
follow from the inherited phase-space constants and Fermi fits.
A sampled asymmetric-occupancy case overestimates inverse number loss
by 15.5% and electron-neutrino inverse energy loss by 15.6% relative
to the microscopic reference.
The microscopic FD equilibrium family includes opposite chemical potentials
away from the grey model's selected anchor. In cold matter irradiated by
a much hotter spectrum, the grey occupancy product can substantially
underestimate inverse loss. In sampled 2 MeV matter with hard incident
neutrinos, the grey inverse loss is about 0.74–1.61% of the reference.
The dilute hot Maxwell–Boltzmann case changes the sign of net pair exchange
from loss in the microscopic reference to emission in the grey model.
The plasmon and bremsstrahlung source and extinction terms have separate
checks against exact rational evaluations, individually and in combination.
The microscopic inverse spectra for plasmon and bremsstrahlung remain
outside that check. M1 keeps the grouped heavy pair channels in their scalar
provider representation. The [interaction development decision](../neutrinos/interaction-development-decisions.md#grouped-heavy-lepton-inverse-pairs)
records the evaluated refinement.

The default energy-weighted annihilation model uses the product of the
two comoving energies relative to their LTE targets in the inverse number
reaction. In degenerate matter, both the number and energy sinks use an
absolute inverse coefficient and the vacancy above the charged-lepton Fermi
surface. The energy moment weights the neutrinos removed by the reaction.
With unknown spectral widths the model assumes a Fermi–Dirac width for hard
irradiation. Both supplied widths constrain the narrow-spectrum limit.
[Pair model and limits](../../../docs/raw/NRPyLeakage_pair_rates.md#degenerate-electrons-and-positrons) ·
[M1 and leakage comparisons](../../../Unit_Tests/README.neutrino_replay.md#electron-flavor-pair-annihilation-in-degenerate-matter)

The earlier energy-weighted model recovered net loss for the hot dilute
case. Its sampled cold-irradiation panel had a maximum inverse-loss error
of 3.21% relative to nuX_NuRates. The density-only annihilation calculation
is retained in the reference records as a historical comparator.
The M1 face opacity for occupied annihilation uses the state-aware interface.
The paired timestep freezes
the mean-energy factors within each substep, and the instantaneous RHS
and face opacity evaluate them from the supplied states. The collision
Jacobian differentiates the smooth default-width weighted terms, including
forward blocking and partner-dependent extinction. At a blocking kink, the
affected columns are marked unavailable for numerical differentiation.
Supplied widths can also require numerical differentiation.
[Collision Jacobian](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_collision_jacobian.c)

The [interaction development decision](../neutrinos/interaction-development-decisions.md#tabulated-electron-flavor-pair-annihilation-with-spectral-blocking)
records the evaluated spectral blocking model and the reason for its exclusion.

[Pair source model](neutrino-pair-source-model.md)
· [Leakage pair coefficients](../../../docs/raw/NRPyLeakage_pair_rates.md)
· [nuX_NuRates kernels](https://github.com/jaykalinani/nuX/tree/odesolvers/nuX_NuRates/src)

### Inelastic neutrino–electron and positron scattering

`ghl_neutrino_rate_provider_initialize_default` enables heavy-lepton
scattering within the material lookup domain. Provider packets calibrate
the FD lookup units to their LTE moments so inelastic energy exchange
vanishes at that state. The explicit
`ghl_neutrino_rate_provider_initialize_nrpyleakage`
initializer leaves the inelastic channels off. The heavy channel reconstructs
an FD spectrum from aggregate number and energy and assumes a common
spectrum for all four heavy species. Set
`ghl_neutrino_rate_channel_nue_inelastic_scattering` or
`ghl_neutrino_rate_channel_anue_inelastic_scattering` to enable the
respective electron-flavor channel. Each uses its own moments and kernel.

Evidence (descriptive behavior): `ghl_neutrino_rate_provider.c::ghl_neutrino_rate_provider_initialize_default`; corroboration: `ghl_neutrino_rate_provider.h::ghl_neutrino_rate_channel_nue_inelastic_scattering`.

The closure relaxes the energy toward the matter-temperature equilibrium at fixed
number. A separate stimulated extinction coefficient damps the energy flux.
The source changes energy and momentum and conserves neutrino number. FD
maps accelerate the reconstruction in the supported interior. Edge states
use the safeguarded inversions, and near thermal equilibrium the original
fixed-number equilibrium solve preserves the heating/cooling sign. The
heavy coefficient table covers `mu_e/T` in `[-10,64]`, fixed-number degeneracy
`-12–12`, and `Tnu/T=0.25–4`. The active five-variable residual evaluates
the state-dependent closure. Its frozen-rate predictor can use the analytic
Minerbo Jacobian, with finite differences for the full trial-dependent solve.
The finite-difference stencil uses the base residual's scattering branch
when a perturbation crosses the omission boundary.

The independent replay integrates the nuX_NuRates two-energy zeroth angular
kernel. The heavy table uses quadratic interpolation in electron degeneracy and
linear interpolation along the two remaining axes. The electron tables use
trilinear interpolation on the refined grid over `Tnu/T=0.0625–4`
and retain the original material interval `mu_e/T` in `[-10,30]`. The heavy
extension shares the original endpoint and uses the same kernel for its
added planes.
The replay checks heating and cooling, vacuum,
domain rejection, and coefficient equality with and without workspace reuse.
The comparison assumes relativistic electrons and the reconstructed common
heavy spectrum. Finite electron mass, higher angular redistribution,
and separate heavy spectra are outside that comparison. The
[interaction development decision](../neutrinos/interaction-development-decisions.md#electron-flavor-inelastic-scattering-on-electrons-and-positrons)
records the electron-flavor selection and measurements.
[Heavy-flavor contract](../../../docs/raw/Radiation_heavy_inelastic_scattering.md)
· [Independent replay](../../../Unit_Tests/neps_reference/README.md)

### Configuration, caching and implicit solve

The provider channel mask controls material contributions. A caller-owned
cache reuses exact thermodynamic or rate inputs when the EOS identity,
generation and provider configuration also match. Explicit medium state,
including alpha composition, participates in rate identity. Runtime
selection and cache reuse are checked against disabled-channel and uncached
GRHayL evaluations. They have no external reaction formula. In the source
solver the analytic frozen-rate Jacobian differentiates the same local M1
residual as the finite-difference implementation. Pair occupancy, opacity
dilation and inelastic reconstruction determine when the full residual needs
a trial-state path. The checked comparison is to finite differences of the
same residual.
[Provider contract](rate-provider-contract.md)
· [Provider regression](../../../Unit_Tests/unit_test_m1_rate_provider.c)
· [Jacobian regression](../../../Unit_Tests/unit_test_m1_fd_jacobian.c)

### Stimulated charged-current relaxation

The physical M1 provider forms effective charged-current absorption from
material emission before final-neutrino blocking. For the matched spectral
parent, `j(1-f)-chi*f=(j+chi)(f_eq-f)`. The grey number and energy
opacities divide the unblocked emissivity moments by `n_eq` and `J_eq`.
This makes the empty-bath emission and LTE relaxation slope consistent.
The ordinary leakage capture opacity and the older beta/Kirchhoff
diagnostic retain their original conventions. Transported opacities are a
separate trial-state approximation.

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::ghl_m1_neutrino_rate_backend_assemble_with_medium`; corroboration: `ghl_m1.h::kappa_a_N_cc`.

### State-based transport and collision interfaces

- Use `ghl_m1_compute_neutrino_transport_opacities_from_states` when face
  extinction depends on the radiation moments. It adds partner-dependent
  electron pair extinction and inelastic momentum drag to the applicable
  material or transported opacities.
- Use `ghl_m1_compute_neutrino_collision_rhs` for the instantaneous coupled
  source. The prepared variant publishes closure, geometry and comoving
  quantities for the exact input trial, including its number density.
- The collision Jacobian differentiates that RHS with material rates and
  geometry fixed. Its columns are species-major `(N,E,Fx,Fy,Fz)`. Use
  `column_valid` to choose numerical differentiation of the same RHS for
  unavailable columns. The analytic path supports smooth default-width pair
  trials. Transported-spectrum and inelastic trials use numerical
  differentiation. The RHS and Jacobian both reject incompatible pair
  closure selections before publishing outputs. Prepared derivatives require
  the exact successful RHS inputs.

Evidence (scientific/interface requirement): `ghl_m1.h::ghl_m1_compute_neutrino_transport_opacities_from_states`; corroboration: `ghl_m1.h::ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared`.

### Optional frozen-rate local integrators

`ghl_m1_time_integrator_evolve_source` advances energy, flux and number in
a fixed material background using backward Euler or SDIRK2 with step
doubling. The separate `ghl_m1_time_integrator_evolve_source_ros2` uses the
THC-motivated closure derivative approximation and two half steps. It
does not do adaptive step doubling. These single-species integrators reject
active pair fields, inelastic scattering and transported-spectrum evolution.
Use the coupled source path for state-dependent interactions. Validation
distinguishes the discrete time update from the error against continuous
relaxation.

Evidence (scientific/interface requirement): `ghl_m1_neutrino_time_integrator.c::validate_local_source_environment`; corroboration: `ghl_m1_time_integrator.h::ghl_m1_time_integrator_evolve_source_ros2`.

## Sources

- [M1 header](../../../GRHayL/include/ghl_m1.h) for state-based opacities, RHS preparation and Jacobian columns.
- [Provider header](../../../GRHayL/include/ghl_neutrino_rate_provider.h) for flavor flags and the combined rate and coefficient API.
- [Provider initialization](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c) for default flags, cache identity and coefficient evaluation.
- [Rate assembly](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c) for stimulated charged-current coefficients.
- [Charged-current coefficient convention](../../../docs/raw/Radiation_charged_current_model.md) for the detailed-balance derivation.
- [Transported opacity model](../../../docs/raw/Radiation_transported_spectrum.md) for the spectral assumptions and domain.
- [Independent scattering replay](../../../Unit_Tests/neps_reference/README.md) for the nuX_NuRates comparison.
- [Local integration header](../../../GRHayL/include/ghl_m1_time_integrator.h) for the optional evolution interfaces.
- [Time integration code](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_time_integrator.c) for method selection and rejected inputs.
- [Time integration regression](../../../Unit_Tests/unit_test_m1_time_integrator.c) for continuous and discrete reference cases.

## See Also

- Depends on: [Shared interaction microphysics](../neutrinos/interaction-microphysics.md)
- See also: [Interaction development decisions](../neutrinos/interaction-development-decisions.md)
- See also: [Rate provider](rate-provider-contract.md)
