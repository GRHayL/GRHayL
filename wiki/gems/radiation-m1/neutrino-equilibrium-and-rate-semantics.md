# Neutrino equilibrium and rate semantics

> Weak equilibrium, rate units and binary64 limits for grey M1. · Status: confirmed
> Up: [Radiation M1](../radiation-m1.md)

## Summary

The M1 kernels consume a frozen, per-species rate bundle. The provider's
equilibrium targets and the Radiation source equations are related, but they
are different responsibilities: the provider computes microphysics and
targets, while Radiation validates and applies the grey operator.

## Detail

### Provider-side weak equilibrium

The production provider uses the weak-equilibrium chemical-potential convention

```text
mu_nu_e      = mu_e + mu_p - mu_n
mu_anti_nu_e = -mu_nu_e
mu_nu_x      = 0.
```

The table-backed NRPyLeakage provider receives the EOS chemical-potential
state and forms the electron-flavor equilibrium degeneracies directly from the
EOS-provided chemical potentials,

```text
eta_nu_e      = (mu_e - muhat) / T
eta_anti_nu_e = -eta_nu_e
eta_nu_x      = 0,
```

using `muhat = mu_n - mu_p` as supplied by the EOS. These degeneracies match
the retained grey equilibrium-neutrino degeneracies in the
[leakage EOS chemical-potential convention](../neutrinos/eos-inputs-and-chemical-potentials.md).
The provider consumes `muhat` directly rather than reconstructing it from
separately referenced `mu_n` and `mu_p` fields.
The [provider](rate-provider-contract.md#channels) passes this composition to
the [material API](api-build-boundary.md#material-api-prerequisite) before the
source solve. The source solver holds those inputs fixed.

`n_eq` and `J_eq` are the provider's comoving grey equilibrium number and
energy targets. They are not the photon-LTE expression `a_R T^4`. The public
bundle also carries a positive `mean_energy` satisfying

```text
J_eq = n_eq * mean_energy.
```

The exact public field meanings are documented in
[`ghl_m1_neutrino.h`](../../../GRHayL/include/ghl_m1_neutrino.h), while provider
ownership and backend selection are in
[`ghl_neutrino_rate_provider.h`](../../../GRHayL/include/ghl_neutrino_rate_provider.h).

The provider also stores the material degeneracy in `spectral.eta`.
Use the supplied moments and mean energy, especially for a dilute species.

### Dilute electron flavors

Let `eta_min = -abs((mu_e-muhat)/T)`. For `eta_min < -40` the backend
estimates the minority energy target using the Boltzmann limit
`F3 = 6 exp(eta_min)`. If this energy in code units lies below `DBL_MIN`,
both electron bundles carry `dilute_lte`. The minority number comes from
the logarithmic LTE moment with the volume conversion inside the exponential.
Its mean energy is `3 T` converted from MeV and its energy target is the
product of that mean and the projected number. Either target can round to
zero. The backend requests `NRPyLeakage_compute_prepared_material_rates_log_lte`
for this dilute regime. The [recoil domain](neutrino-interaction-channels.md#recoil-at-large-lte-degeneracy)
remains a separate constraint.

Evidence (descriptive behavior): `ghl_m1_neutrino_rate_backend.c::ghl_m1_neutrino_rate_backend_assemble_with_medium`; corroboration: `ghl_m1_neutrino_rate_backend.c::NRPyLeakage_compute_prepared_material_rates_log_lte`.

For enabled inverse plasmon and bremsstrahlung reactions the
backend forms the LTE quotients in logarithms before projection. It stores
`inverse_number` and `inverse_energy` in code volume per code time.
Multiply them by `n_e n_a` and `J_s n_partner` respectively to get the
losses. Dividing again by rounded LTE targets would corrupt the
[shared number reaction](neutrino-pair-source-model.md#shared-number-reaction).
A disabled inverse contributes zero. Forward annihilation keeps its own
[logarithmic blocking calculation](neutrino-pair-source-model.md#forward-annihilation-and-blocking).

Evidence (scientific/interface requirement): `ghl_m1_neutrino.h::ghl_m1_neutrino_rates.inverse_number`; corroboration: `unit_test_m1_interaction_boundaries.c::check_dilute_plasmon`.

### Fermi–Dirac reconstruction

Inelastic scattering uses a massless, isotropic
Fermi–Dirac ansatz for the comoving spectrum. For a reference temperature
`T` in energy units, divide the physical number and energy densities by
`g A T³` and `g A T⁴` respectively, where `g` is the multiplicity and
`A = 1 / (2 π² (ℏ c)³)`. The dimensionless moments obey

```text
n = theta³ F2(eta),    J = theta⁴ F3(eta),    theta = T_nu / T
Fk(eta) = integral from 0 to infinity of x^k / (1 + exp(x - eta)) dx.
```

At fixed number, setting `theta = 1` gives the thermal target.
Reconstructing a trial spectrum instead uses both moments. The private
solver works in logarithms with bracketed Newton steps and bisection.
Exact vacuum gives `(theta, eta) = (0, -infinity)`. At the zero-temperature
Pauli limit `J_min = (3 n)^(4/3) / 4`, within roundoff, the result is
`(0, +infinity)`. Energies below the allowed band fail.

Evidence (descriptive behavior): `ghl_m1_neutrino_fermi_dirac.c::ghl_m1_neutrino_fermi_dirac_reconstruct`; corroboration: `ghl_m1_neutrino_fermi_dirac.h::ghl_m1_neutrino_fermi_dirac_equilibrium`.

[Inelastic scattering](neutrino-interaction-closures.md#inelastic-neutrinoelectron-and-positron-scattering)
has a separate table domain and a heavy-flavor omission policy.

### Separate number and energy data

The bundle carries separate number and energy coefficients:

```text
eta_N,    kappa_a_N       number emissivity and absorption opacity
eta_E,    kappa_a_E       energy emissivity and absorption opacity
eta_N_cc, kappa_a_N_cc    charged-current number subset
kappa_s                  isoenergetic scattering opacity
kappa_tr                 transport opacity.
```

The aggregate one-body identities enforced by the current validator are

```text
eta_N    = kappa_a_N    n_eq,
eta_E    = kappa_a_E    J_eq,
eta_N_cc = kappa_a_N_cc n_eq,
kappa_tr = kappa_a_E + kappa_s.
```

The validator compares a nonzero binary64 result within
`128 DBL_EPSILON max(|supplied|, |expected|)`. A product of nonzero
factors that rounds to zero requires an exact zero and increments
`rate_product_underflows` on successful validation with diagnostics.
[Channel validation](neutrino-interaction-channels.md#validation-identities)
also checks the allowed fields for each species.

Evidence (descriptive behavior): `ghl_m1_neutrino_rates.c::rate_expected_product`; corroboration: `ghl_m1_neutrino_rates.c::rate_close`.

Number and energy therefore do not share a hidden fixed mean-energy closure.
The number source uses `kappa_a_N` and the endpoint number-current
normalization, while the E/F source uses `kappa_a_E`, `kappa_s`, `J`, and `H`.
For a single species with fixed material opacities and elastic scattering,
the grey source is

```text
N_source = eta_N - kappa_a_N * N / Gamma_N,
Q        = eta_E - kappa_a_E * J,
S_E      = Q W + kappa_tr H_n,
S_i      = Q W V_i - kappa_tr H_i.
```

With these coefficients the backward-Euler number update uses the endpoint normalization,

```text
N_new = (N_old + alpha*dt*eta_N)
        / (1 + alpha*dt*kappa_a_N/Gamma_N_new).
```

`Gamma_N` is the radiation number-current normalization, not the fluid Lorentz
factor. The equations and the endpoint update are implemented in
[`ghl_m1_neutrino_sources.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_sources.c)
and [`ghl_m1_neutrino_number_flux.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_number_flux.c).
For trial-dependent opacity and the inelastic energy and momentum terms,
see the [source equations](m1-neutrino-source-equations.md#aggregate-energymomentum-source).

### Pair fields and one-species rates

The scalar identities apply to the one-body coefficients. For each
electron-flavor pair process, the two number emissivities agree while the
energy emissivities can differ. Use the [paired solver](neutrino-pair-source-model.md)
for these processes. The material bremsstrahlung emissivity stays fixed
during a source solve. The inverse energy opacity depends on the partner's
comoving number density.

### What equilibrium means here

At a grey equilibrium fixed point for an independent one-body source,

```text
J = J_eq,  N/Gamma_N = n_eq,  H_i = 0,
```

and the corresponding collision source vanishes. This is a relaxation
statement about the supplied grey targets. It is not a claim of a resolved
Fermi-Dirac spectrum, exact angular equilibrium, or exact detailed balance for
every unresolved reaction channel.

The [pair balance conditions](neutrino-pair-source-model.md#energy-and-momentum-after-number)
depend on which inverse processes are enabled. Forward-only reactions
can give a nonzero pair source at the same targets.

## Sources

- [M1 rate fields](../../../GRHayL/include/ghl_m1_neutrino.h)
- [Material LTE moments](../../../GRHayL/include/ghl_nrpyleakage_material.h)
- [Backend assembly](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
- [Scalar rate validation](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rates.c)
- [Fermi–Dirac units and boundary states](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_fermi_dirac.h)
- [Moment inversion and initial guesses](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_fermi_dirac.c)
- [Dilute plasmon tests](../../../Unit_Tests/unit_test_m1_interaction_boundaries.c)

## See Also

- Depends on: [Rate provider](rate-provider-contract.md)
- Validated by: [M1 tests and fixtures](tests-and-fixtures.md)
