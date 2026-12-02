# Shared Neutrino Interaction Microphysics

> Coherent nuclei, scalar nucleon decay, and free-nucleon recoil shared by leakage and M1. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

NRPyLeakage and the M1 material provider share the reaction kernels. Leakage
uses the rates in its opacity, matter source, and luminosity calls. M1 uses
them to assemble material grey rates and then applies its own radiation-state
closures. For defaults, runtime selection, and the EOS data required by each
model, see [Runtime interaction selection](runtime-interactions.md),
[EOS inputs and chemical potentials](eos-inputs-and-chemical-potentials.md), and
[M1 interaction closures](../radiation-m1/neutrino-interaction-closures.md).
See [interaction development decisions](interaction-development-decisions.md)
for each capability's cost and validation outcome.

## Detail

### Coherent targets

Heavy nuclei use a representative point target with
`Q_w=A-(2-4 sin²(theta_W))Z` and number density `rho X_h/(A m_u)`.
The transport angular weight gives the cross section
`sigma0 Q_w^2 (E/m_e)^2 / 24`. Its number and energy grey moments use
`T² F4/F2` and `T² F5/F3`. Heavy-nucleus and point-alpha scattering share
a ratio lookup with dilute and degenerate limits. Its maximum sampled
relative error against exact FD ratios was 0.000205%. The EOS provides the heavy fraction, mean
mass number, and mean charge. An enabled zero heavy fraction requires no
meaningful mean mass or charge. Native nuX_WeakRates uses the neutron-only
charge `A-Z` and the total-cross-section denominator 16. Comparison of
native results must retain those convention differences. The conversion
to GRHayL's transport convention is `(2/3) [Q_w/(A-Z)]²` when `A>Z`.
[Matched and native comparisons](reference-agreement.md#coherent-heavy-nucleus-scattering) · [GRHayL kernel](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h)
· [nuX_WeakRates](https://github.com/jaykalinani/nuX/tree/odesolvers/nuX_WeakRates)

The separate point-alpha population uses `A=4`, `Z=2`,
`Q_w=8 sin²(theta_W)`, and `rho X_a/(4 m_u)`. It is opt-in and needs a
valid EOS alpha fraction. The shared kernel checks the total of the enabled
nuclear fractions and the free-neutron and free-proton fractions once. With
alpha enabled, the sum may exceed unity by at most `1e-9` to accommodate
tabulated composition roundoff. Heavy-only scattering uses the tighter
interpolation-roundoff tolerance. Each enabled fraction must lie in `[0,1]`.
With the same
weak cross-section constants and baryon-mass convention, NuLib
`nu_scatter_elastic_alpha_total` agrees to `4.5e-16` relative on sampled
transport opacities. With NuLib's native constants and atomic-mass
density convention, the relative difference is about 0.057%. NuLib's
LS220 neutron-mass density convention changes that normalization separately.
The alpha and heavy terms describe elastic momentum transfer in the
comoving frame. Their point kernels omit form factors, ion correlations,
and inelastic energy redistribution.
[Alpha contract](../../../docs/raw/Radiation_alpha_scattering.md)
· [NuLib scattering](https://github.com/evanoconnor/NuLib/blob/master/src/scattering.F90)

### Charged-current response

- The public leakage baseline already supplies the density-derived static
  blocking and algebraic shifted charged-current moments. The scalar response
  combines the kinetic degeneracy difference with the EOS chemical-potential
  difference. [Blocking conventions](nucleon-blocking-and-eos-conventions.md) ·
  [Evaluated charged-current alternatives](interaction-development-decisions.md#finite-charged-lepton-mass)
- Nucleon decay and inverse decay add the charged-current domain complementary
  to capture. In the scalar model the charged lepton has
  `L=-E_nu-sign*q > m_e`. The two directions use paired occupations and
  opposite lepton-number signs. Capture and decay have independent leakage
  selectors. Combined leakage and luminosity calls share their phase-space
  traversal. A guarded AVX2 path uses eight-point quadrature for ordinary
  scalar states. GL16 serves unsupported CPUs, extreme inputs and paths that
  request material emission. Matched NuRates phase-space terms agree at rounding level and
  the original grey integration agrees to about `4.5e-12` relative with a
  common FD normalization. AVX2 versus scalar GL16 differs by up to
  `6.17e-6` relative in sampled individual moments. Standalone opacity
  and the joint leakage path use the same inverse-decay quadrature dispatch.
  [Decay implementation and conventions](../../../GRHayL/Neutrinos/NRPyLeakage/NUCLEON_DECAY.md)
  · [nuX beta kernel](https://github.com/jaykalinani/nuX/tree/odesolvers/nuX_NuRates/src)

### Weak magnetism and recoil

See the [development decision on charged-current weak magnetism and recoil](interaction-development-decisions.md#charged-current-weak-magnetism-and-recoil).

The optional momentum-dependent neutral-current correction evaluates the
Horowitz Dirac, Pauli and axial
form factors at the momentum transferred at each scattering angle. The
transport average includes recoil and sign-dependent interference. The grouped
heavy flavor averages the neutrino and antineutrino factors at zero degeneracy.

The public `NRPyLeakage_compute_nc_recoil_factors` query covers
`0.1 ≤ T ≤ 50 MeV` using a cubic interpolant along log temperature and
degeneracy for each free target and grey moment. Configured leakage and the
M1 material provider also cover `0.01 ≤ T < 0.1 MeV` using a table spaced
uniformly in temperature. Both evaluations require `−40 ≤ eta ≤ 40` and
return an error outside their respective domains.

Evidence (descriptive behavior): `NRPyLeakage_nc_recoil.c::nrpyl_nc_recoil_factors_extended`; corroboration: `NC_RECOIL.md`.

The correction applies to stationary free-nucleon transport. Leakage and M1
evaluate it only when an enabled free-nucleon target contributes. Coherent
opacity remains evaluable in cold matter with only bound targets. The earlier reduced and fixed-form-factor options are described
in the [development decisions](interaction-development-decisions.md#reduced-neutral-current-weak-magnetism).
[NC implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NC_RECOIL.md)

## Sources

- [Coherent scattering implementation](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h) for nuclear targets and moment ratios.
- [Alpha scattering model](../../../docs/raw/Radiation_alpha_scattering.md) for EOS requirements and conventions.
- [Scalar decay model](../../../GRHayL/Neutrinos/NRPyLeakage/NUCLEON_DECAY.md) for phase space, reference checks, and dispatch.
- [Momentum-dependent neutral-current model](../../../GRHayL/Neutrinos/NRPyLeakage/NC_RECOIL.md) for interpolation bounds and transport weights.
- [Neutral-current recoil evaluator](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c) for the public query and the material temperature extension.

## See Also

- See also: [Runtime interaction selection](runtime-interactions.md)
- See also: [Interaction development decisions](interaction-development-decisions.md)
- See also: [M1 interaction closures](../radiation-m1/neutrino-interaction-closures.md)
