# Lightweight electron-flavor pair rates and transport opacity

## Purpose

`NRPyLeakage_compute_pair_sources` evaluates the instantaneous isotropic grey
inverse-pair model from supplied comoving electron-neutrino and antineutrino
populations. Electron–positron annihilation uses energy weighting and
bounds forward and inverse number blocking using the supplied peak occupations. The helper
returns one shared number reaction, two energy reactions,
partner-dependent energy extinction and completed transport opacities. It does
not evolve radiation or provide a general angular annihilation/momentum source.

The interface is additive and explicit. Historical leakage calls and their
configurable/medium variants keep their existing behavior. The pair model is
not enabled implicitly in cooling, luminosities or optical-depth updates.
Source authority is `GRHayL/include/ghl_nrpyleakage.h`,
`GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_pair_sources.c` and the combined
leakage source in that directory.

## Coefficients and moments

`ghl_nrpyleakage_pair_coefficients` stores free material emissivities in process
order electron-positron annihilation, plasmon decay, nucleon bremsstrahlung.
`eta_N[c]` is common to both pair members. `eta_E[s][c]` allows distinct member
energy emissivities; the legacy coefficient extractor supplies the same
per-member energy emissivity to both species. Species order is `{nue, anue}`.

Obtain these coefficients using
`NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients`.
It reuses the existing combined call's EOS, selected emissivities and equilibrium
phase-space intermediates. It accepts the same optional config and medium as
the configurable call. An electron pair/plasmon switch disables both members'
corresponding coefficients; the bremsstrahlung switch controls its pair slot.
Heavy-flavor selection and multiplicity do not alter this electron-only packet.

The packet is caller-owned. Reuse it only while EOS identity/generation,
material state, optical depths, config, optional medium and build-time model
selection remain identical. It is not a persistent/global cache. The targets
`n_eq` and `J_eq` retain leakage's optical-depth-interpolated degeneracy
prescription; they are not asserted to equal the separate M1 provider's targets
or every microscopic pair-only equilibrium distribution.

`ghl_nrpyleakage_pair_radiation` must contain actual comoving number and energy
densities for both members. Standalone leakage cannot determine these from
optical depth alone. A host using Eulerian conserved radiation variables must
supply the appropriate current/closure projection first. Guessing that each
population equals its material target is a separate physical approximation.

## Units and ordinary-grey equations

The sums below give the plasmon and bremsstrahlung contributions. Add the
electron–positron terms described under
[Energy-weighted inverse annihilation](#energy-weighted-inverse-annihilation).

All material and radiation fields are cgs except temperature/particle energy
in MeV. Specifically, `n`, `n_eq` are cm^-3; `J`, `J_eq` are MeV cm^-3;
`eta_N` is cm^-3 s^-1 and `eta_E` is MeV cm^-3 s^-1. For species s with partner p,

```
R_pair = sum_c eta_N[c] * (1 - n_e*n_a/(n_eq_e*n_eq_a))
K_s    = sum_c (eta_E[s][c]/J_eq_s) * n_p/n_eq_p
Q_s    = sum_c eta_E[s][c] - K_s*J_s
```

The output `number_source` is the same signed radiation number rate for both
members, preserving the pair channel's electron-lepton difference. The pair
channel has no direct matter Ye source. `energy_source[s]` is a signed radiation
energy source; a host accounts for the opposite material exchange consistently
with its chosen integrator. `extinction[s]` is K_s in s^-1.

The helper copies the supplied base opacities and adds
`NRPyLeakage_units_geom_to_cgs_L * K_s / NRPyLeakage_c_light` to the electron
energy slots `[1]`. All number-opacity slots `[0]` and both nux slots pass
through. The base must exclude this added inverse-pair contribution. A host
can use the completed opacity for its existing face/stencil construction;
optical depths must be recomputed consistently when that opacity changes.
No optical-depth sweep occurs inside either new entry point.

## Example

Include `ghl_radiation.h` as for existing leakage calls. With initialized EOS,
material inputs, optical depths and actual comoving `radiation`,

```c
ghl_nrpyleakage_pair_coefficients coefficients;
ghl_neutrino_opacities base_opacities, transport_opacities;
ghl_nrpyleakage_pair_sources pair;
double R_legacy, Q_legacy;
ghl_error_codes_t error =
      NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
            NULL, NULL, &eos, rho, Ye, T, &tau, &base_opacities,
            &R_legacy, &Q_legacy, &coefficients);
if(error == ghl_success) {
  error = NRPyLeakage_compute_pair_sources(
        &coefficients, &radiation, &base_opacities, &pair, &transport_opacities);
}
```

Do not combine partially initialized outputs after an error. Config/medium can
be supplied in place of the example's NULL defaults.

## Source integration and limitations

**Do not add the net pair block wholesale to the legacy matter source.**
Legacy leakage already contains forward pair, plasmon and bremsstrahlung
emission. The new coefficient call leaves those legacy R/Q outputs unchanged.
A production host must define which contribution its pair operator replaces,
how absorption heats matter, and how trapping/diffusion and transport are
combined. Diffusion suppression is nonlinear in the positive free-emission
rate: signed net pair rates must not be substituted into that loss-time formula.
No automatic subtraction/replacement of leakage cooling is implemented here.

At the declared targets the number and energy rates cancel algebraically.
For plasmon decay and bremsstrahlung, number equilibrium is the product condition
`n_e*n_a = n_eq_e*n_eq_a`; an integrator must preserve the original number
difference rather than independently resetting each member to its target.
An empty partner has zero inverse loss, while forward production remains.
Nonnegative opacity and instantaneous rates do not guarantee positivity after
a large explicit timestep. The host owns timestep stability, realizability,
conservative matter exchange and rollback.

This model is isotropic and grey. It does not establish a full spectral or
angular annihilation kernel, an irradiation reconstruction for standalone
leakage, or the same behavior as the full M1 coupled timestep update. Obtaining
host moments and advancing them must be included when measuring an end-to-end
operation. Historical benchmark percentages are not a cost guarantee for this
new production interface.

## Error behavior

All pointers are required except the coefficient entry's optional config and
medium. Distinct restrict-qualified operands must not overlap. For the pure helper, negative or
nonfinite coefficient/population/opacity data and missing active equilibrium targets return
`ghl_error_nrpyleakage_pair_invalid`. Inactive terms may have zero targets.
Unrepresentable calculated outputs return
`ghl_error_nrpyleakage_nonfinite_output`; the pure helper does not replace them
with floors. It publishes sources and completed opacity only on success.

The coefficient entry stages legacy and coefficient outputs and leaves all of
them untouched on any error, including a legacy sanitization error. Existing
entry points retain their documented sanitization/publication rules. The pure
helper has no EOS or HDF5 dependency; coefficient extraction retains the
combined leakage call's usual EOS and build-mode requirements.

## Energy-weighted inverse annihilation

Both `NRPyLeakage_compute_pair_sources` and the explicit
`NRPyLeakage_compute_energy_weighted_pair_sources` use the fixed-shape
energy-weighted approximation. Let
`u[s]=n[s]/n_eq[s]`, `v[s]=J[s]/J_eq[s]`, and `r[s]=v[s]/u[s]`.
Electron–positron annihilation multiplies its ordinary energy extinction
by `r[e]*r[a]`. For two occupied species in weakly degenerate matter, the
interpolation for inverse number loss is
`q * v[e]*v[a] * (1 + a*h*h)`, where `q` is the LTE number emissivity,
`P = r[e]*r[a]`, and `h = max(0, 1 - 1/P)`. The provider obtains
`a = max(0, q_free/q - 1)` from the isotropic unblocked inverse kernel
`q_free = (beta*C1pC2/9) * J_eq[e] * J_eq[a]` in cgs/MeV units.
The square interpolates smoothly from the LTE value to the hard-spectrum
limit while preserving the slope at LTE. This interpolation approximates
final-state electron and positron blocking. A manually constructed packet
with both `annihilation_number_unblocking_excess` and `inverse_annihilation`
set to zero uses fixed energy weighting.

The default material packet also bounds final-state electron and positron
blocking for the isotropic massless kernel. In cgs/MeV units let
`M_k(s) = ∫ E^k f_s(E) dE`, `C = 4π/(hc)^3`, `n_s = C M_2(s)`,
and `J_s = C M_3(s)`. Use the supplied peak `p_s` or the universal
fermion ceiling of one. At fixed `M_0`, filling the lowest energies to
`p_s` minimizes `M_2`, giving `U_s = cbrt(3 M_2(s) p_s²) ≥ M_0(s)`.
The inverse number loss is the larger of the interpolation above and

```
L_free (1 - B),       L_free = (beta*C1pC2/9) J_e J_a
B = 3 T⁴ F3(|mu_e|/T) [M_2(e) U_a + M_2(a) U_e] / [M_3(e) M_3(a)].
```

The missing fraction of the final-state vacancy product is at most the sum
of the two charged-lepton occupations. Bound each by the thermal occupation
with chemical potential `|mu_e|`. Write `t` for the electron's share of
the pair energy and `u = min(E,E')/(E+E')`. On the folded half interval
the positive Pons monopole polynomial is bounded by
`(8/3) t³ [u²+(1-u)²]`. Its unblocked integral is
`(8/9) u³(1-u)³`. Integrating the thermal upper envelope and dividing
by that integral bounds the blocked fraction by
`3 T⁴ F3 (E²+E'²)/(E³ E'³)`. Averaging with the unblocked spectral
weight `E³ E'³ f_e(E) f_a(E')` gives the moment expression above.

The provider evaluates a polynomial upper bound at `x = |mu_e|/T`,
using `d⁴F3/dx⁴ = 6/(1+exp(-x)) ≤ 6` for the unnormalized Fermi integral.

```
F3(x) ≤ 7π⁴/120 + (9/2) ζ(3) x + (π²/4) x² + ln(2) x³ + x⁴/4.
```

It stores the fourth root of the material coefficient in
`annihilation_number_blocking_scale`. This avoids spectral quadrature
during a source call. Custom packets supplying a positive unblocking excess
for an active annihilation number rate must supply a positive material scale.
The absolute inverse coefficient described below also uses this scale.
A vacant member has zero inverse loss.

Material packets supply the unblocked vacuum limit for the weighted
forward annihilation source. The provider reuses the charged-lepton Fermi
integrals for the shared number rate and the two distinct energy rates.
Each neutrino vacancy approaches one as that member's number density
goes to zero. The correction returns to the original forward gain at
joint LTE. Inverse plasmon and bremsstrahlung use the number-occupancy
prescription. The shared pair reaction leaves electron lepton number
unchanged.

When a caller knows an upper bound `p` on the dimensionless comoving
occupation at every energy of species `s`, it can supply
`radiation.max_occupation[s] = p` with `0 < p <= 1`. For equilibrium
blocking odds `b` at the representative energy, the relative vacancy is
`(1-f)*(1+b)`. The forward annihilation gain on that leg must therefore
be at least `(1-p)*(1+b)`. The source applies this lower bound to its
density-based estimate. Zero selects the density-based estimate alone.
The two grey moments by themselves do not determine a spectral maximum.

A caller with a resolved comoving spectrum can set
`radiation.spectral_width[s] = n[s]*M2[s]/J[s]^2`, where `M2` is
the second energy moment of the number spectrum. A zero width selects
the usual closure. A supplied width must be finite and at least one.
The inverse energy factor scales by the supplied width
divided by the material LTE width. Above the LTE sum of mean energies,
the same factor approaches the analytic weak-blocking inverse kernel
as the incident spectra harden. A vacant member uses the existing
extinction limit. Width changes inverse energy removal and transport
opacity. In degenerate matter two narrow spectra also constrain the charged-lepton
vacancy in the inverse number reaction. Rebuild consumers with the library because
the material and radiation packet layouts carry additional fields.

Enabled annihilation requires positive equilibrium number and energy
targets for both species and consistent actual vacuum moments. A vacant
partner gives zero absorption. The test-particle extinction at exact self
vacuum uses the self equilibrium mean energy. Normalization at joint LTE
is preserved. The closure evaluates scalar functions of comoving moments.

### Degenerate electrons and positrons

For hard incident neutrinos in degenerate matter the outgoing charged lepton
must find an empty state above the Fermi surface. The material packet carries
the signed electron chemical potential, temperature, and absolute unblocked
number rate evaluated at the equilibrium neutrino energy densities. This rate
can remain finite when the forward emissivity underflows. M1 and leakage
use the same inverse coefficients for the number sink and energy extinction.
The forward emissivities still determine the gains. Select or disable the
channel when building the material packet. A caller constructing its own
coefficients can zero the entire annihilation contribution, including
`inverse_annihilation`.

For isotropic, equal-temperature Maxwell–Boltzmann incident spectra the
massless kernel can be evaluated with the charged-lepton legs interchanged
with the neutrino legs. Energy conservation factorizes the exponential into
one factor per outgoing leg. Each charged-lepton energy then has event density
proportional to `E³ exp(−E/T*)`. For a sharp Fermi surface at `|mu_e|` let
`x=|mu_e|/T*`. The number vacancy is `Q4=exp(−x)(1+x+x²/2+x³/6)`.
Weighting the degenerate leg by its energy adds `exp(−x)x⁴/24`. The two
neutrino energy sinks receive the respective chiral shares of this extra
term. The sign of the chemical potential identifies the occupied charge.

For general grey spectra, the model sets `4T*` equal to the chiral-weighted
incident reaction mean, using the zero-degeneracy Fermi–Dirac width for the
unknown spectral shape. A supplied width determines each unblocked energy
moment. If both widths are known, the normalized variance of the two spectra
determines the interpolation to the isotropic equal-energy limit. For equal
incident energies `E`, the probability above the threshold on the upper half
of the outgoing spectrum is `(1−y)⁴(y²+4y+10)/20`, with
`y=|mu_e|/E−1` between zero and one. Reflection gives the lower half.
A symmetric two-point average matches the variance of the thermal Fermi
surface in this narrow-spectrum approximation.

The low-temperature expansion parameter is `pi*T/|mu_e|`. The degenerate
approximation turns on smoothly between `|mu_e|=pi*T` and `2*pi*T`.
For `h=max(0,1−1/P)` as defined above, the weight `h²(3−2h)` interpolates
from the LTE coefficient to the blocked free rate. This preserves the LTE
value and first derivative. The analytic lower bound on inverse number loss
still applies. These are grey approximations to the isotropic massless
kernel. Different spectra with the same supplied moments can give different
microscopic rates. Rebuild callers when updating the public rate structures.
