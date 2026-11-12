# Transported-spectrum opacity averaging

Set `ghl_m1_neutrino_parameters.transported_spectrum` to enable one-dimensional
spectral averaging. The default is false. The GRHayLM1 host exposes the same
choice as `transported_spectrum_opacities`, default `no`.

## Spectrum and moments

The material provider supplies immutable spectral data alongside its LTE
coefficients: temperature, equilibrium neutrino degeneracy, electron chemical
potential, reaction shift, blocked nucleon targets and scattering weights.
The optional coherent-nucleus weight is separate from the neutron/proton
weights, so free-nucleon weak-magnetism factors do not modify the nuclear
kernel. Its energy dependence is exactly E² in this approximation. A pure
nuclear scattering bundle therefore uses the analytical ratio `r²` without
quadrature; mixed kernels reuse the existing spectral integration nodes.
At a radiation trial, let

```
r = (J/n_com) / mean_energy_LTE
T_nu = r * T_matter
f(E) = 1 / (1 + exp(E/T_nu - eta_LTE)).
```

Thus the transported mean energy changes the spectral temperature while the
equilibrium degeneracy fixes the assumed spectral shape. This is an assumed
grey spectrum; the moments do not determine a unique distribution. It does
not reproduce nuX's full thin/thick distribution reconstruction.

For a reduced monochromatic kernel K, the integration returns

```
<K>_N = integral(E^2 f K dE) / integral(E^2 f dE)
<K>_E = integral(E^3 f K dE) / integral(E^3 f dE).
```

Charged-current number and energy absorption use their respective averages.
Elastic nucleon scattering uses the energy average. The charged-current
kernel is the stimulated relaxation coefficient j+chi: the canonical shifted
charged-lepton phase space multiplies the sum of the absorption target times
the electron/positron vacancy and the emission target times its occupation.
The charged-lepton mass and weak-magnetism build options select the same
canonical helpers as the material provider. Material electron blocking is
evaluated at the matter temperature, independently of the radiation temperature.
Scattering integrates E squared with the neutron and proton weights and their
enabled weak-magnetism corrections.

Each coefficient is anchored to its existing material value:

```
kappa(T_nu) = kappa_LTE * <K>(T_nu) / <K>(T_matter).
```

This preserves the provider normalization and its Fermi-integral convention,
and recovers the baseline exactly at LTE. It is a compatibility normalization,
so absolute coefficients need not equal a separate library that uses different
LTE moments or nucleon physics. There is no additional mean-energy-squared
multiplier. Material emissivities remain fixed at fixed matter.

A rounded-zero LTE charged-current coefficient is not evidence that the
reaction is disabled. The physical provider also stores an absolute
logarithmic microscopic normalization, `log(C*n_b*t0)`, with its active target
weights. When an active LTE coefficient has underflowed, the transported
coefficient is reconstructed from that normalization and the transported
kernel average. The exact spectral FD normalization is divided by the
provider's fitted FD normalization so the established convention is retained.
An intentionally disabled reaction has zero target weights and remains off.
Custom bundles with an active zero coefficient must supply
`has_absorption_scale` and `log_absorption_scale`; otherwise an off-LTE
evaluation returns `ghl_error_m1_microphysics_failure` transactionally.

The logarithm of the final opacity determines representability. A correction
ratio larger than `DBL_MAX` is permitted when its product with the LTE
coefficient is representable. The diagnostic absorption/scattering factors
saturate at `DBL_MAX`; their saturation does not limit the physical opacity.
True final-opacity overflow remains an error without publishing outputs.

Only single-energy charged-current and elastic-scattering kernels are
integrated. Pair, thermal and inelastic channels retain their existing models;
electron-flavor partner extinction is added separately. No neutrino-energy
redistribution integral is introduced.

An explicit mean-field/effective-mass packet supplies absolute quasiparticle
masses and kinetic chemical potentials. Its finite response integrates the
nucleon momentum occupations and uses their momentum dependent gap inside
charged-lepton phase space. Transported averaging changes the neutrino
weighting temperature while keeping this material response fixed. Target
populations are included once inside the response. Optional nucleon decay and
inverse decay use the same momentum dependent gap and are supported together
with transported averaging on this finite branch. Scalar decay without the
quasiparticle packet retains its existing unsupported-combination error.

## Source and transport integration

`ghl_m1_compute_neutrino_spectral_opacities` publishes effective coefficients
without changing the provider bundle. Source evaluations recompute them from
the current trial's comoving J and number density. The implicit endpoint path
solves E, all flux components and N together, with a finite-difference Jacobian
of the complete spectrum-dependent source and the existing retry schedule.
Frozen-coefficient source shortcuts and thermalized-number projection are
incompatible with this mode. The ordinary solver is used only as a predictor.

`ghl_m1_compute_neutrino_transport_opacities_from_states` evaluates each prepared
endpoint and adds the existing partner-dependent pair extinction. The host
averages endpoint coefficients at a face and keeps its material-rate cache
independent of radiation. Its collision stiffness diagnostic uses the effective
transport coefficient when the option is enabled.

Quadrature and repeated trial evaluations cost more than the former algebraic
correction. The integral is one dimensional and shares nodes between moments.
composite Gauss-Legendre panels resolve the material Fermi edge, and the first
charged-current panel removes the square-root threshold onset by substitution.
Logarithmic accumulation retains suppressed contributions. A finite panel bound
rejects domains that exceed the integration budget.
This does not establish a measured runtime overhead or numerical accuracy over
a particular EOS table. Historical validation of the squared-mean-energy
proposal does not validate this integration path.

## Domain and compatibility

The empty state J=n_com=0 uses the LTE opacity convention. A state with only
one of these moments zero is rejected because its inferred spectrum is
undefined. Missing required material metadata, invalid integrals and
nonrepresentable results are errors. There is no rescaling fallback.

The public rate and neutrino-parameter structures grow. Rebuild library and
callers together, and zero-initialize these structures. Custom providers can
omit spectral metadata when the option is disabled; enabling averaging with
active absorption or scattering requires consistent metadata. With the option
disabled the existing coefficient and solver paths remain selected.
The optional absolute absorption normalization is part of the spectral data;
rebuild callers when its layout changes and initialize absent metadata to zero.

Implementation: `ghl_m1_neutrino_spectral_kernel.c`,
`ghl_m1_neutrino_spectral_opacity.c` and `ghl_m1_neutrino_spectral_solve.c`
under `GRHayL/Radiation/Neutrinos/`.
