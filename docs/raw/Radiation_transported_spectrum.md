# Transported mean-energy-squared opacity closure

Set `ghl_m1_neutrino_parameters.transported_spectrum=true` to scale the
provider's stored grey opacities using actual comoving radiation moments:

```
r = (J/n_com) / rates.mean_energy
kappa_a_N = rates.kappa_a_N * r²
kappa_a_E = rates.kappa_a_E * r²
kappa_s   = rates.kappa_s   * r²
kappa_tr  = kappa_a_E + kappa_s
```

The option defaults to false, which returns the stored coefficients unchanged.
Use `ghl_m1_compute_neutrino_spectral_opacities` to evaluate the closure.

## Physics and range contract

The closure scales the distinct number and energy absorption coefficients
and the elastic scattering coefficient. Material recoil already included
in the stored scattering coefficient is carried through the same scaling.
Emissivities, equilibrium targets, and pair coefficients stay fixed.

The `r²` law is exact for an energy-squared kernel at fixed dimensionless
spectral shape, such as point coherent scattering. For energy-dependent
capture thresholds, blocking, and free-nucleon recoil it is a grey
approximation to the change in opacity as the spectrum shifts. A rounded-zero
baseline opacity stays zero.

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

The coupled radiation-dependent source solver remains necessary when these
opacities depend on the evolving number/energy states. Its historical
`spectral_solve` name does not imply an energy quadrature. Changes to opacity
physics can change timestep solutions and iteration work; instantaneous
source timings do not establish timestep performance or astrophysical accuracy.

Implementation: `ghl_m1_neutrino_spectral_opacity.c`,
`ghl_m1_neutrino_spectral_solve.c`, the source and transport-opacity callers,
and the public `ghl_m1.h` contract.
