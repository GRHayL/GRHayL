# Inelastic neutrino scattering on electrons and positrons

## Physics contract

The default M1 provider enables `ghl_neutrino_rate_channel_inelastic_scattering`
for the aggregate `nu_x` field. The explicit NRPyLeakage initializer uses the
leakage channels alone. To enable electron-flavor scattering, add
`ghl_neutrino_rate_channel_nue_inelastic_scattering` and/or
`ghl_neutrino_rate_channel_anue_inelastic_scattering` to the provider mask.
The combined electron-flavor flag selects both. Each electron flavor uses its
own NuRates kernel and reconstructs its spectrum from its own comoving
number and energy, with multiplicity one.

The four heavy species (`nu_mu`, `anti-nu_mu`, `nu_tau`, `anti-nu_tau`) are
assumed to have equal spectra. Divide aggregate comoving number and energy
by four for reconstruction, average the heavy neutrino and antineutrino
kernel coefficients, and apply that intensive rate to the aggregate moments.
This cannot model separate heavy neutrino and antineutrino spectra in an
electron-degenerate medium.

The grey closure reconstructs an isotropic Fermi–Dirac spectrum from comoving
number `n=N/Gamma_N` and energy `J`. With species multiplicity `g` and
unnormalized Fermi integrals,
`n/g=A*Tnu^3*F2(eta_nu)` and `J/g=A*Tnu^4*F3(eta_nu)`.
At matter temperature `T`, solve `F2(eta_eq)=n/(g*A*T^3)` and define
`J_eq_number=g*A*T^4*F3(eta_eq)`. Scattering thermalizes at fixed number;
this target need not equal the provider's weak-equilibrium energy.

The collision terms are `Q=lambda*(J_eq_number-J)` and `dN/dtau=0`.
The positive companion drag `Gamma_H` is the energy-weighted stimulated
extinction of the same zeroth angular kernel, not an arbitrary copy of
`lambda`. The four-force is `Q*u^mu-Gamma_H*H^mu`. The existing projections
supply Eulerian energy/momentum sources and the existing exchange packet
supplies equal and opposite matter increments. Pure scattering changes
neither electron fraction nor charged-current lepton number.

The exact isotropic kernel satisfies `Q+Gamma_H*J>=0`. The runtime protects
that relation against interpolation error by requiring the cooling drag to
be at least `-Q/J`; coefficient diagnostics expose use of the bound.

## Runtime domain and source routing

The shipped log-rate maps support electron degeneracy `mu_e/T` in
`[-10,64]` for the heavy group and `[-10,30]` for either electron flavor,
fixed-number equilibrium degeneracy in `[-12,12]`, and reconstructed
`Tnu/T` in `[0.25,4]` for the heavy group or `[0.0625,4]` for either
electron flavor. These are the tabulated reference axes, not
universal physical validity bounds. The lookup allows the numerical
uncertainty of the moment inversion at the temperature-ratio endpoints.

The default provider omits heavy-lepton scattering outside its material
electron-degeneracy interval. At evaluation, its active heavy packets also
omit scattering for a radiation spectrum outside the table domain,
including the exact zero-temperature Fermi limit, or for zero number with
a positive numerical energy floor. The resulting
coefficients carry `omitted_outside_radiation_domain`. Other interactions
use their usual rates in that cell. The explicit NRPyLeakage initializer uses strict lookup when scattering is
enabled. Clear `omit_heavy_inelastic_outside_material_domain` on a default
provider to select strict heavy-group lookup and vacuum checks. Exact vacuum returns zero scattering
coefficients. Invalid states, including spectra below the Pauli minimum
energy at fixed number, still return errors.

The implicit Jacobian samples the same scattering branch as the current
residual. At a lookup boundary it uses a one-sided difference when the
opposite perturbation changes whether scattering is omitted. The line
search evaluates the full source at each trial.

The provider calibrates the FD number and energy lookup units from its
published equilibrium moments. Its LTE state has zero inelastic energy
exchange. Packets without calibration use the ordinary FD units.

The heavy-group lookup interpolates the two log rates quadratically in
electron degeneracy and linearly in equilibrium degeneracy and log temperature
ratio. Each node stores both log rates together. The electron-flavor lookup
uses separate projected tables refined by factors of four, two, and two
along the three axes. It reads eight nodes and interpolates two log
coefficients quantized in units of 1/4096. The cold and warm electron tables
share their plane at `Tnu/T = 0.25`. The two electron flavors use about 30 MiB
of read-only coefficient data.

The guarded direct inverse map covers the tabulated interior. Ambiguous
and out-of-range coordinates fall back to seeded, safeguarded FD inversions
with the original moment checks. The solver owns a private workspace keyed
by comoving energy and number, matter temperature, and electron chemical
potential. Cached requests still validate
the packet. A failed coefficient evaluation leaves cached entries intact.

Active scattering selects the coupled five-variable implicit source route.
Frozen-coefficient thin/thick shortcuts and thermalized-number projection
are not applied. Newton tolerances, physical state checks, line search and
substep fallback remain in force; failed trials cannot publish partial
radiation or matter changes. Pure scattering retains Eulerian number exactly.

The frozen-rate initial guess uses the analytic four-variable Jacobian on the
regular Minerbo branch. It falls back to finite differences when the analytic
matrix is unavailable and retries the existing finite-difference predictor
if the analytic predictor fails.

Use `ghl_m1_compute_neutrino_transport_opacities_from_states` to include the
state-dependent drag. The legacy transport-opacity interface and private
E/F-only source calls lack the moments needed to reconstruct this channel and
reject active packets. `ghl_m1_compute_neutrino_spectral_opacities` describes
the separate dilation of energy-squared opacity contributions. Its
`transported_spectrum` activation remains independent of inelastic scattering;
those two closures use different spectral assumptions.

Provider scalar emissivities, ordinary opacities and equilibrium targets are
unchanged when the channel is selected. The combined provider entry
`ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients` accepts
the three species' comoving moments. It publishes rates and coefficients
together on success, with zero coefficients for each disabled flavor. Pass a
persistent caller-owned provider cache to reuse material rates when the
evaluated matter state and provider provenance match exactly. The call
evaluates scattering at the supplied radiation moments even on a material
cache hit. At the provider's equilibrium number and energy, the calibrated
scattering source vanishes. Away from that state its energy target follows
the supplied neutrino number at the matter temperature.

## Reference and physical limitations

The offline numerical coefficients derive from the relativistic-electron
zeroth angular kernel in [nuX_NuRates](https://github.com/jaykalinani/nuX/tree/80dbfa9a819a21bd217c6c1ab250346947e921d6/nuX_NuRates/src).
Independent test code integrates that two-energy kernel; production does not
perform runtime spectral quadrature. Agreement establishes the numerical
approximation to that reference, not the validity of an arbitrary spectrum
reconstructed from two moments.

Finite electron mass, higher angular redistribution moments,
separate heavy spectra, and arbitrary nonthermal
spectra are omitted. A cold-state timing or numerical agreement does not
validate the relativistic-electron approximation in nonrelativistic matter.
The source solve freezes matter primitives; the host owns EOS feedback,
matter recovery, coupled limiters and time staging. This is not a coupled
matter-temperature/radiation equilibrium solve.

## Validation and cost

The focused integration test is
[`unit_test_m1_heavy_inelastic.c`](../../Unit_Tests/unit_test_m1_heavy_inelastic.c).
The independent microscopic oracle and reproduction instructions live in
[`neps_reference`](../../Unit_Tests/neps_reference/).
The timing comparison gives the increment for heavy-flavor scattering in
units of a complete public NRPyLeakage call. The benchmark describes the EOS
states and how to time rate evaluation and the implicit source update.
[Heavy-flavor timings](../../wiki/gems/neutrinos/interaction-development-decisions.md#heavy-lepton-inelastic-scattering-on-electrons-and-positrons) · [Benchmark instructions](../../Unit_Tests/benchmarks/hf_inelastic/README.md#reproduce)
No binary ABI compatibility is promised after extending the rate struct;
rebuild the library and consumers together. No BNS simulation or observable
improvement is demonstrated by these local tests or timings.
