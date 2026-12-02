# Neutrino equilibrium and rate semantics

The M1 kernels consume a frozen, per-species rate bundle. The provider's
equilibrium targets and the Radiation source equations are related, but they
are different responsibilities: the provider computes microphysics and
targets, while Radiation validates and applies the grey operator.

## Provider-side weak equilibrium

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
This is provider-side behavior in
[`ghl_neutrino_rate_provider.c`](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c),
[`ghl_m1_nrpyleakage_kernel.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_nrpyleakage_kernel.c),
and
[`ghl_m1_neutrino_rate_backend.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c),
not a Radiation callback that recomputes chemical equilibrium during a source
solve.

`n_eq` and `J_eq` are the provider's comoving grey equilibrium number and
energy targets. They are not the photon-LTE expression `a_R T^4`. The public
bundle also carries a positive `mean_energy` satisfying

```text
J_eq = n_eq * mean_energy.
```

The exact public field meanings are documented in
[`ghl_m1.h`](../../../GRHayL/include/ghl_m1.h), while provider
ownership and backend selection are in
[`ghl_neutrino_rate_provider.h`](../../../GRHayL/include/ghl_neutrino_rate_provider.h).

The chemical-potential relation is useful physical context. The current
interface does not expose a neutrino chemical
potential field; downstream code should use the validated targets rather than
re-deriving them from an assumed EOS convention.

## Separate number and energy data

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

The comparisons use the repository's binary64 validation rules; a product that
underflows to exactly zero is reported diagnostically rather than replaced by
an arbitrary floor. Public bundle validation and the stricter single-species
source validation are distinguished in
[interaction-channel validation](neutrino-interaction-channels.md#validation-identities).
See
[`ghl_m1_neutrino_rates.c`](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rates.c).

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

## Pair fields are not ordinary one-species rates

`eta_N_pair[c]` and `eta_E_pair[c]` are process-resolved emissivities for the
electron-flavor pair operation. They are not to be added independently to a
single-species source call. The private single-species validator
`ghl_m1_neutrino_validate_single_species_rates` rejects an electron bundle
with nonzero pair fields, since a single-species source call has no partner;
the public `ghl_m1_validate_neutrino_rates` accepts the same valid pair data
for the coupled pair operation. The joint operation uses the two electron
states and the partner occupancy; see the
[pair-source leaf](neutrino-pair-source-model.md) and the
[pair source contract](../../../docs/raw/Radiation_pair_source_model.md).

The separate fields are physically important: the emitted number and energy
averages may differ. The implementation deliberately does not force

```text
eta_E_pair / eta_N_pair = J_eq / n_eq.
```

The number emissivity is shared by the electron pair, while each species keeps
its raw energy emissivity. The provider mapping preserves this distinction in
[`ghl_neutrino_rate_provider.c`](../../../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c).

## What equilibrium means here

At a grey equilibrium fixed point for an independent one-body source,

```text
J = J_eq,  N/Gamma_N = n_eq,  H_i = 0,
```

and the corresponding collision source vanishes. This is a relaxation
statement about the supplied grey targets. It is not a claim of a resolved
Fermi-Dirac spectrum, exact angular equilibrium, or exact detailed balance for
every unresolved reaction channel.

At the material targets, inverse plasmon decay and inverse bremsstrahlung balance their forward number emission. Their energy sources also balance for vanishing comoving flux. Electron–positron annihilation can supply forward number and energy at those same targets, so a pair source that includes it can be positive.
[`Radiation_pair_source_model.md`](../../../docs/raw/Radiation_pair_source_model.md#shared-number-reaction).

## Evidence

Use [`unit_test_m1_rate_provider.c`](../../../Unit_Tests/unit_test_m1_rate_provider.c)
for equilibrium/rate construction and
[`unit_test_m1_neutrino_source_update.c`](../../../Unit_Tests/unit_test_m1_neutrino_source_update.c)
for independent pair source oracles and equilibrium behavior. The scoped test
entry point is [`run_tests.sh`](../../../.github/run_tests.sh).
