# Transported mean-energy-squared opacity closure

Set `ghl_m1_neutrino_parameters.transported_spectrum=true` for each species
whose incident spectrum should dilate at fixed shape. An opacity proportional
to neutrino energy squared then scales by the square of the mean-energy ratio.
For a physical M1 rate packet with an energy-squared scattering contribution,
the evaluator uses

```
r = (J/n_com) / rates.mean_energy
kappa_a_N = rates.kappa_a_N
kappa_a_E = rates.kappa_a_E
kappa_s   = rates.kappa_s_fixed + rates.kappa_s_energy_squared * r²
kappa_tr  = kappa_a_E + kappa_s
```

The option defaults to false, which returns the stored coefficients unchanged.
Use `ghl_m1_compute_neutrino_spectral_opacities` to evaluate the closure.

## Physics and range contract

The physical provider assigns point nuclei, alphas and recoil-free elastic
nucleons to `kappa_s_energy_squared`. Static target blocking is a material
prefactor. Recoil-corrected nucleons enter `kappa_s_fixed`. The provider
retains both components before summation so a small target can become dominant
after dilation. Capture, scalar decay and the grouped heavy thermal channels
use their material number and energy absorption. Their thresholds, vacancies
or inverse reactions have different energy dependence.

A caller building rates can provide the two scattering components. Their
sum must equal `kappa_s`. Leaving both zero keeps the supplied material
opacity. A caller whose number absorption, energy absorption and scattering
all come from energy-squared kernels can set `opacities_are_energy_squared=true`
and leave both components zero. This explicitly selects the analytic
all-coefficient dilation. Rebuild callers and the library together after
the rate-struct change. A packet with no identified energy-squared term
uses the material rates and unit diagnostic factors.

Exact supplied LTE anchors and the empty (J,n_com)=(0,0) state retain the
stored coefficients. Finite energy with zero number, finite number with zero
energy, invalid inputs or overflowing final opacities fail transactionally.
Exponent decomposition preserves representable final opacities even when
their factor exceeds double range. Diagnostic factors saturate at DBL_MAX; tiny
final opacities may round to zero without an imposed physical floor.

## Source, solve and transport integration

Carry the same `transported_spectrum` setting through source trials,
finite-difference Jacobian perturbations and transport endpoints. The frozen
predictor disables it; the accepted nonlinear residual uses live radiation
moments. The state-aware transport API adds partner-dependent inverse-pair
extinction separately, once, after the independent opacity closure.

An active energy-squared contribution selects the coupled radiation-dependent
source solver. Purely material rates use the ordinary source route unless
inelastic scattering needs the coupled solve. Its historical
`spectral_solve` name does not imply an energy quadrature. Changes to opacity
physics can change timestep solutions and iteration work; instantaneous
source timings do not establish timestep performance or astrophysical accuracy.

## LS220 cost comparison

The matched measurement calls `ghl_neutrino_rate_provider_compute_cell` with
no caller cache, then `ghl_m1_compute_neutrino_collision_rhs` for all three
species. It uses the explicit NRPyLeakage M1 initializer, material recoil,
coherent heavy nuclei and alphas. Both modes perform the same EOS lookups.
Only the per-species `transported_spectrum` flag differs.

The density grid is 10¹⁰, 10¹² and 10¹⁴ g cm⁻³, the temperatures are 5, 10
and 30 MeV, and the electron fractions are 0.1 and 0.3. In flat spacetime
with matter at rest, take `N=n_eq`, `F_i=0` and `E=r J_eq` for
`r = 0.5, 1, 1.5, 2, 3`. The public energy floor admits the lowest
positive input. All 90 states gave finite sources in both modes.

Fourteen interleaved repeat pairs on one CPU with the optimized HDF5 build
gave median process times of 13.95 µs per cell with material rates and
14.21 µs with energy-squared dilation. The median paired increment was
1.99%, with individual pairs ranging from −5.30% to +4.56%. Table loading,
time integration and flux transport are outside the timed call.
