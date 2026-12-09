# Lightweight electron-flavor pair rates and transport opacity

## Purpose

`NRPyLeakage_compute_pair_sources` evaluates instantaneous grey electron-flavor
pair sources from comoving neutrino and antineutrino populations. Electron–positron
annihilation emits one member of each flavor. Final-state neutrino vacancies
can modify the gain. Plasmon decay and nucleon bremsstrahlung also supply
selectable inverse number and energy losses. The helper returns the shared
number source, each flavor's energy source and the completed transport opacities.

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

The coefficient extractor uses a logarithmic extension when ordinary
annihilation intermediates lose floating-point range. The existing number
and energy fields still report the rounded, blocked LTE rates. The
extension also retains the forward emissivities and equilibrium log odds
needed to recover emission for the supplied radiation. Copy or cache the
whole packet. When constructing an ordinary packet directly, zero-initialize
the extension. Rebuild callers and the library together for the extended
packet layout. The legacy R/Q and opacity outputs retain their original
arithmetic and sanitization.

For an ordinary packet, the evaluator scales the vacancy factors and
emissivities together if a standalone vacancy product would overflow. This
preserves representable sources, including the number source in caller-selected
units. An unrepresentable result leaves both outputs unchanged.

Set the medium's `pair_inverse` flags before extracting coefficients. Inverse plasmon decay and inverse bremsstrahlung can each be disabled while retaining forward emission. The forward annihilation vacancy and energy split have separate controls. \ref ghl_nrpyleakage_medium.h "Selectors and defaults"

Store the packet in the calling code. Reuse it only while EOS identity/generation,
material state, optical depths, config, optional medium and build-time model
selection remain identical. It is not a persistent/global cache. The targets
`n_eq` and `J_eq` use leakage's optical-depth-interpolated degeneracies.

`ghl_nrpyleakage_pair_radiation` must contain actual comoving number and energy
densities for both members. Standalone leakage cannot determine these from
optical depth alone. A host using Eulerian conserved radiation variables must
supply the appropriate current/closure projection first. Guessing that each
population equals its material target is a separate physical approximation.

## Units and ordinary-grey equations

Number densities are in cm⁻³, energy densities in MeV cm⁻³ and rates are per second. Let `u_s = n_s/n_eq_s` and let `I_c` be one when the inverse of process `c` is enabled and zero otherwise. The sums run over plasmon decay and bremsstrahlung. The factors `g_N` and `g_s` multiply the forward annihilation emissivities in slot zero.

```text
R_pair = g_N * eta_N[0] + sum_c eta_N[c] * (1 - I_c*u_e*u_a)
K_s    = (n_p/n_eq_p) * sum_c I_c*eta_E[s][c]/J_eq_s
Q_s    = g_s * eta_E[s][0] + sum_c eta_E[s][c] - K_s*J_s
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

At the declared targets the reciprocal plasmon and bremsstrahlung terms balance when enabled. Forward annihilation can still emit both number and energy at these targets.
For plasmon decay and bremsstrahlung, number equilibrium is the product condition
`n_e*n_a = n_eq_e*n_eq_a`; an integrator must preserve the original number
difference rather than independently resetting each member to its target.
An empty partner has zero inverse loss, while forward production remains.
Nonnegative opacity and instantaneous rates do not guarantee positivity after
a large explicit timestep. The host enforces timestep stability, realizability,
conservative matter exchange and rollback.

## Error behavior

All pointers are required except the coefficient entry's optional config and
medium. Distinct restrict-qualified operands must not overlap. For the pure helper, negative or
nonfinite coefficient/population/opacity data and missing active equilibrium targets return
`ghl_error_nrpyleakage_pair_invalid`. Inactive terms may have zero targets.
Unrepresentable calculated outputs return
`ghl_error_nrpyleakage_nonfinite_output`; the pure helper does not replace them
with floors. It publishes sources and completed opacity only on success.

For a different number-source unit, call
`NRPyLeakage_compute_pair_sources_with_number_scale` with a finite positive
conversion factor. It applies the conversion before final rounding so a cgs
result outside the normal binary64 range can still be converted. Energy,
extinction, and transport opacity retain their original units. If the
converted number rate cannot be represented at a nonunit scale, the evaluator returns
`ghl_error_nrpyleakage_pair_number_range` and leaves both outputs unchanged.
A scale of one uses the unscaled CGS error convention. Unrepresentable energy,
extinction, or transport opacity takes precedence over converted number overflow.

The coefficient entry requires finite, nonnegative optical depths and returns
`ghl_error_nrpyleakage_pair_invalid` for an invalid depth. It stages legacy
and coefficient outputs and leaves them untouched on any error. Existing
entry points retain their documented sanitization/publication rules. The pure
helper has no EOS or HDF5 dependency; coefficient extraction retains the
combined leakage call's usual EOS and build-mode requirements.

## Forward annihilation and neutrino vacancy

For each member with equilibrium blocking odds `b_s = f_eq/(1−f_eq)`, the default forward vacancy relative to LTE is `1 + b_s*(1−min(1,u_s))`. The product of the two vacancy factors gives `g_N`. The evaluator can apply an opposite energy shift to the two members in `g_s`. The charge-weighted mean electron and positron energies set that split.

For the logarithmic form, let `l = log(b)`, `v = 1/(1+b)`, and
`d = 1 - min(1,u)` for each member. Multiplying the relative gain by the
LTE vacancy gives the absolute vacancy `v + d*(1-v)`. The evaluator
combines the two logarithmic vacancies with the vacuum emissivity before
rounding the forward rate. This also handles an LTE vacancy below
binary64 range and a finite vacuum gain. The vacancy veto fixes each
member at its LTE vacancy. The energy split still uses the supplied
dilutions and its independent veto.

When a caller knows an upper bound `p` on the dimensionless comoving
occupation at every energy of species `s`, it can supply
`radiation.max_occupation[s] = p` with `0 < p <= 1`. For equilibrium
blocking odds `b` at the representative energy, the relative vacancy is
`(1-f)*(1+b)`. The forward annihilation gain on that leg must therefore
be at least `(1-p)*(1+b)`. The source applies this lower bound to its
density-based estimate. Zero selects the density-based estimate alone.
The two grey moments by themselves do not determine a spectral maximum.

Active annihilation requires positive equilibrium number and energy densities for both flavors. The leakage helper accepts an actual vacuum with `n = J = 0`.

## Inverse annihilation limits

The inverse reaction νₑ + ν̄ₑ → e⁻ + e⁺ depends on the incident spectra and
the vacancy of the final electron and positron states. Equal grey moments can
yield different microscopic losses in degenerate matter. Use the forward
electron–positron term where inverse losses are negligible, such as a state
with an empty incident partner. Cold irradiated material can sustain strong
inverse losses even at low radiation occupation because forward emission
is thermally suppressed. Optical depth alone cannot determine that limit.
A stiff implicit collision update requires a model for the omitted inverse
reaction and a solver that preserves the appropriate equilibrium.
`Unit_Tests/nrpyleakage_reference/README.md`
