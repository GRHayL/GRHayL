# Neutrinos Implementation Flow

> Built `GRHayL/Neutrinos/NRPyLeakage/` source files, minimal link sets, shared error and sanitizer boundaries, and per-file execution flows. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

## Per-Call Interaction Selection

The `_with_config` entry points select contributions before free rates and
opacities enter diffusion suppression. The historical and `_with_medium` entry
points delegate with the all-enabled selection. The source-private
[selection helper](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_interactions.h)
filters capture and optional decay moments using the existing kernels. See the
[runtime interaction contract](runtime-interactions.md) for the complete map.

## Build List

## Detail

### Build Manifest And Smallest Link Sets

Every `.c` file listed in `GRHayL/Neutrinos/NRPyLeakage/make.code.defn` matches a public declaration in `GRHayL/include/ghl_nrpyleakage.h`, with no unbuilt `.c` files in the directory. The installed implementation headers `ghl_nrpyleakage_nucleon_blocking.h` and `ghl_nrpyleakage_rate_helpers.h` serve the EOS-dependent entry points and the M1 rate provider. Individual operations require narrower link sets than the full module:

The same manifest records `NRPyLeakage_nucleon_blocking.h` and
`NRPyLeakage_rate_helpers.h` through `#! INCS`. These source-private headers
are not installed public headers and add no public functions. Both headers
serve every EOS-dependent routine.

## Smallest File Sets And Data Dependencies

The manifest entries do not form one indivisible link unit. Current
source has these narrower boundaries:

| Requested operation | Required implementation files | Additional current-GRHayL dependencies | Not required by that entry point |
| --- | --- | --- | --- |
| Fermi-Dirac approximation | `NRPyLeakage_Fermi_Dirac_integrals.c` | Radiation/leakage headers, GRHayL error enum, math functions | EOS, HDF5, opacity, depth, source, luminosity files |
| Opacities only | `NRPyLeakage_compute_neutrino_opacities.c`, `NRPyLeakage_nucleon_blocking.h`, `NRPyLeakage_rate_helpers.h`, and `NRPyLeakage_Fermi_Dirac_integrals.c` | Radiation structs, leakage constants/macros, tabulated-EOS callback, GRHayL errors/HDF5 guard, math functions | Combined source/opacity, optical-depth, and luminosity files |
| GRMHD sources plus opacities | `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c`, `NRPyLeakage_nucleon_blocking.h`, `NRPyLeakage_rate_helpers.h`, and `NRPyLeakage_Fermi_Dirac_integrals.c` | Same EOS, type, constant, error/HDF5, and math adapter | Standalone-opacity, optical-depth, and luminosity files |
| One path-of-least-resistance depth update | `NRPyLeakage_optical_depths_PathOfLeastResistance.c` | Opacity/depth struct definitions and math functions | EOS, HDF5, Fermi helper, source, standalone-opacity, and luminosity files |
| Pointwise luminosities | `NRPyLeakage_compute_neutrino_luminosities.c`, `NRPyLeakage_nucleon_blocking.h`, `NRPyLeakage_rate_helpers.h`, and `NRPyLeakage_Fermi_Dirac_integrals.c` | Radiation structs, leakage constants/macros, tabulated-EOS callback, GRHayL errors/HDF5 guard, metric inputs, math functions | Source, standalone-opacity, and optical-depth implementation files |

These are link and call boundaries, not a complete simulation workflow. The
optical-depth routine needs opacity and neighbor-depth *data*, but does not
call the standalone-opacity routine. Source/opacity and luminosity routines
consume optical-depth data, but do not call the optical-depth implementation.
The combined routine owns a separate generated opacity write path; it does not
delegate to `NRPyLeakage_compute_neutrino_opacities`.

## Feature Configuration

Configured builds select the existing leakage compile-time switches with
`--enable-weak-magnetism-cc`, `--enable-weak-magnetism-scattering`, and
`--enable-charged-lepton-mass`; each defaults off. The switches map to
`NRPyLeakage_enable_weak_magnetism_ab`,
`NRPyLeakage_enable_weak_magnetism_sc`, and
`NRPyLeakage_enable_charged_lepton_mass`, respectively. `configure` generates
`<builddir>/include/ghl/ghl_build_config.h`, and `make install` installs the
same values beside the public headers. This keeps compiled leakage routines
and installed static-inline helpers on one setting. Matching legacy `-D`
definitions in `--cflags` are accepted and recorded; conflicting values fail.

Direct source builds that bypass `configure` use the default-off source-tree
fallback header and may still define the macros globally. Apply the same
definitions to every library and consumer translation unit. A source-tree
consumer of a configured library must search the generated build include
directory before `GRHayL/include`; installed consumers should use the installed
`include/ghl` directory. The separate low-level
`NRPyLeakage_cc_free_nucleon_kinematics` option remains available to direct
builds and is not selected by these configure switches.

For a host with its own EOS and hydrodynamics, retain the private blocking and
rate headers and the Fermi helper for each EOS-dependent entry point. Port the
optical-depth file independently if its six-neighbor update is wanted. The
exact ABI, callback, error, HDF5, and unit substitutions are mapped in
[API And Data](api-and-data.md).

## Generator Versus Current Source Authority

The separate
[Tabulated_EOS_IllinoisGRMHD repository](https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD)
contains NRPy/Python development material absent from this tree.
[Generator Provenance](generator-provenance.md) preserves the notebook roles,
output paths, unit construction, `tmp_*` origin, and generator
coverage.
Use it for ancestry only. Current repo-local C, headers, manifests, and tests
remain authority; generate into a disposable directory, compare formulas and
constants, and deliberately reapply the GRHayL ABI, EOS, error, and unit
adapter before replacing any current file.

## Shared Failure Boundary

The EOS-dependent routines return immediately with
`ghl_error_used_disabled_hdf5` in no-HDF5 builds. With HDF5, they return the
tabulated EOS error unchanged. The blocking helper then validates finite,
positive cgs density and temperature; finite free fractions in `[0,1]`, apart
from endpoint excursions within the interpolation forward-error bound; and
finite, bounded inversion and overlap results. Failure returns
`ghl_error_nrpyleakage_blocking`. The shifted beta-moment evaluators also
return that status for invalid or nonfinite inputs/results, before public
writeback. Generated Fermi calls return an invalid-key
error through `NRPYLEAKAGE_FD_OR_RETURN`. Output writes occur only after these
calls, so all these error exits leave caller outputs unchanged. The routines
do not check null pointers, EOS initialization, or table bounds independently
of the EOS call.

After roundoff normalization, a both-zero free-nucleon state returns the
neutral blocking result. At an exactly-one-zero state, occupied-species
scattering and non-beta channels remain active while charged-current products
take their analytic zero limit. The code does not form the divergent endpoint
degeneracy difference or reaction-energy shift.

Final output sanitization is a separate failure boundary: it writes fallback
values and returns `ghl_error_nrpyleakage_nonfinite_output`. Internal
`EnsureFinite` replacements can occur without that status, and finite sibling
outputs remain unchanged. Success alone is not a physical-validity guarantee.

## Shared Nucleon-Blocking Evaluator

`NRPyLeakage_nucleon_blocking.h` reconstructs kinetic degeneracies from cgs
density, temperature, and EOS free-neutron/free-proton fractions. This removes
dependence on the arbitrary common energy zero of `mu_n` and `mu_p`, avoids
counting bound nucleons as free targets, and removes the old equal-population
quotient pole. The shared private evaluator keeps opacity, source, and luminosity paths
on the same blocking model instead of maintaining separate copies.

The evaluator uses piecewise rational fits for inverse $F_{1/2}$ and
$F_{-1/2}$, an `expm1` overlap identity, and an analytic equal-population
limit. It adds no quadrature, iterative root solve, or EOS/table lookup. This
choice keeps blocking cost compatible with a leakage approximation while
retaining finite and population-bound checks. The source header records ILEAS,
FDINT/Fukushima, Sterbenz, and BSD-3 provenance; the exact equations and model
limits are in [Physics And EOS Contract](physics-model-and-sources.md).

The callers retain `muhat` in the grey equilibrium-neutrino degeneracy and use
the helper's kinetic degeneracy difference to form the reaction shift
`q = muhat - T*(eta_n-eta_p)`. Private algebraic moment evaluators apply that
same shift and its particle-energy threshold to the paired charged-current
emission and absorption kernels. This enforces their spectral Kirchhoff
relation without quadrature. It remains a grey leakage approximation: emitted
neutrino vacancy is sampled at the mean energy. Independent physical
qualification characterizes discrepancies at the sampled states; it does not
establish a general model-error bound. See the
[dense-matter limitation](nucleon-blocking-and-eos-conventions.md#effective-mass-limitation).

All leakage finite-value guards use `robust_isfinite` or `robust_isnan`. On
IEEE binary64 platforms the public inline helpers copy the representation with
`memcpy` and classify exponent/fraction bits through `uint64_t`; this is
alias-safe. Unsafe math modes can corrupt earlier arithmetic, so `configure`
rejects documented unsafe flag tokens supplied through `CC` or `--cflags` and
probes final flags for fast/finite-only predefined macros. Direct builds,
including Cactus builds, must enforce the same restriction. Supported builds
also execute a gradual-underflow probe; Intel LLVM uses
`-fp-model=precise -no-ftz`, with `-no-ftz` retained when linking the program
containing `main`. Compile-time representation guards select the C99 predicates
on other platforms. The table-free physics executable directly checks finite
values, infinities, quiet and signaling NaNs, signed zeros, and signed minimum
subnormals.

## `NRPyLeakage_compute_neutrino_luminosities.c`

Public routine: `NRPyLeakage_compute_neutrino_luminosities`.

Flow:

1. Return `ghl_error_used_disabled_hdf5` when `GHL_DISABLE_HDF5` is set.
2. Query tabulated EOS composition and chemical potentials with
   `ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T`; return any EOS
   error directly.
3. Convert `rho` to cgs units through `NRPyLeakage_units_geom_to_cgs_D`, then
   derive scattering and transition populations and the kinetic degeneracy
   difference from `rho_cgs`, `T`, `X_n`, and `X_p`. Return helper errors before
   output writes and normalize only accepted endpoint roundoff for all later
   uses of the fractions.
4. Form `q = muhat - T*(eta_n-eta_p)` and evaluate the paired shifted beta
   emission and absorption moments algebraically when both free populations
   are positive. Exactly-one-zero populations use the analytic zero limit of
   the charged-current products without forming `q`; both-zero populations
   retain neutral moments.
5. Run the remaining source-owned generated formula blocks for emissivity,
   opacity-like denominators, Fermi-Dirac factors, and optical-depth
   suppression. Calls through `NRPYLEAKAGE_FD_OR_RETURN` propagate invalid
   Fermi-Dirac keys.
6. Use metric/lapse/Lorentz input in the luminosity scaling:
   `alpha`, the six spatial metric components, and `W` enter the
   `NRPyLeakage_units_cgs_to_geom_Q` luminosity prefactor before writeback;
   `NRPyLeakage_units_geom_to_cgs_D` is the earlier density conversion.
7. Write `lum->nue`, `lum->anue`, and `lum->nux`.

Finite handling: local `EnsureFinite` wraps selected generated subexpressions
with `robust_isfinite` fallback to a small positive value. After writeback,
`nrpyl_sanitize_luminosities` maps any non-finite luminosity output to the
neutral zero-emission value. A replacement returns
`ghl_error_nrpyleakage_nonfinite_output` with the finite fallback retained.

Nearest tests: [Unit_Tests/unit_test_nrpyleakage_luminosities.c](../../../Unit_Tests/unit_test_nrpyleakage_luminosities.c) directly
checks selected Fermi-Dirac branches, generates luminosity fixtures, recomputes
`NRPyLeakage_compute_neutrino_luminosities`, and reads `nue`, `anue`, and `nux`
fixtures. It consumes all three local `luminosity_pert_test_fail` return values
and aborts with the row index on the first mismatch. Its generator draws each
base state once and evaluates it unperturbed and perturbed before drawing the
next row, so the two files are matched row by row.

## `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c`

Public routine:
`NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms`.

Flow:

1. Return `ghl_error_used_disabled_hdf5` when `GHL_DISABLE_HDF5` is set.
2. Query tabulated EOS composition and chemical potentials with
   `ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T`; return any EOS
   error directly.
3. Convert `rho` to cgs units, then derive scattering and transition
   populations and the kinetic degeneracy difference from `rho_cgs`, `T`,
   `X_n`, and `X_p`. Return helper errors before output writes and normalize
   only accepted endpoint roundoff for all later fraction uses.
4. Form `q = muhat - T*(eta_n-eta_p)` and evaluate paired shifted beta
   emission and absorption moments algebraically when both free populations
   are positive. Exactly-one-zero populations use the analytic zero limit of
   the charged-current products without forming `q`; both-zero populations
   retain neutral moments.
5. Run the remaining source-owned generated formula blocks for rate terms,
   opacity terms, optical-depth limited source terms, and Fermi-Dirac factors.
   Calls through `NRPYLEAKAGE_FD_OR_RETURN` propagate invalid keys.
6. Write `*R_source` and `*Q_source`.
7. Write all six opacity entries: `kappa->nue[0..1]`,
   `kappa->anue[0..1]`, and `kappa->nux[0..1]`.

Finite handling: this file's `EnsureFinite` uses `robust_isfinite` from
[GRHayL/include/ghl_nrpyleakage.h](../../../GRHayL/include/ghl_nrpyleakage.h) and replaces selected non-finite intermediate
terms with a small positive value. After writeback, `nrpyl_sanitize_sources`
maps either non-finite signed source to neutral zero, while
`nrpyl_sanitize_opacities` maps non-finite opacities to the established small
positive cgs inverse-length floor converted to the public geometrized unit.
Any replacement returns `ghl_error_nrpyleakage_nonfinite_output` after both
output groups have been sanitized.

Nearest tests: [Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c](../../../Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c) calls
this routine in its RHS, divides `R_source` and `Q_source` by `rho`, advances
`Y_e` and `eps` with RK4, and reads fixture replay. Its comparison helper also
consumes every `ghl_pert_test_fail` result and aborts with the evolution time
on the first mismatch. Every EOS temperature inversion and the generator's
initial energy lookup are checked with `ghl_abort_if_error`, so a failed lookup
cannot feed a later right-hand side. Opacity writes get execution coverage
there through the same call but are not compared.

## `NRPyLeakage_compute_neutrino_opacities.c`

Public routine: `NRPyLeakage_compute_neutrino_opacities`.

Flow:

1. Return `ghl_error_used_disabled_hdf5` when `GHL_DISABLE_HDF5` is set.
2. Query tabulated EOS composition and chemical potentials with
   `ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T`; return any EOS
   error directly.
3. Convert `rho` to cgs units through `NRPyLeakage_units_geom_to_cgs_D`, then
   derive scattering and transition populations and the kinetic degeneracy
   difference from `rho_cgs`, `T`, `X_n`, and `X_p`. Return helper errors before
   output writes and normalize only accepted endpoint roundoff for all later
   fraction uses.
4. Form `q = muhat - T*(eta_n-eta_p)` and evaluate paired shifted beta
   absorption moments algebraically when both free populations are positive.
   Exactly-one-zero populations use the analytic zero limit of the charged-
   current products without forming `q`; both-zero populations retain neutral
   moments. The electron-neutrino and electron-antineutrino scattering Fermi
   integrals at their degeneracies are evaluated first and handed to
   `nrpyl_compute_beta_absorption_moments_with_fermi`, which uses them as its
   F2 and F3 normalizers. A channel whose neutrino-energy threshold
   `max(0, -sign*q/T)` is zero also reuses all four integrals as its shifted
   moments instead of re-evaluating them at the same argument. The sign of `q`
   guarantees that at least one channel has a zero threshold, and both do when
   `q` is zero; a channel with a nonzero threshold evaluates its shifted
   integrals as before.
5. Run the remaining source-owned generated formula blocks for
   absorption/scattering opacity entries. Calls through
   `NRPYLEAKAGE_FD_OR_RETURN` propagate invalid keys.
6. Write all six opacity entries: `kappa->nue[0..1]`,
   `kappa->anue[0..1]`, and `kappa->nux[0..1]`.
7. Pass all written opacity entries through `nrpyl_sanitize_opacities`; any
   non-finite final value is reset to a small positive value.

Finite handling: local `EnsureFinite` handles selected generated
subexpressions, then `nrpyl_sanitize_opacities` handles non-finite output
entries with the same converted cgs floor used by generated opacity terms. A
replacement returns `ghl_error_nrpyleakage_nonfinite_output`.

The optical-depth routine consumes opacity and neighbor-depth data without calling any opacity routine, and the combined source/opacity routine carries its own opacity write path rather than calling `NRPyLeakage_compute_neutrino_opacities`.

Evidence (descriptive behavior): `GRHayL/Neutrinos/NRPyLeakage/make.code.defn::SRCS`; corroboration: `GRHayL/include/make.code.defn::ghl_nrpyleakage_nucleon_blocking.h`.

### Shared Failure And Finite-Value Boundaries

Every EOS-dependent routine runs the same three checks first, in this order, before writing public outputs: (1) return `ghl_error_used_disabled_hdf5` under `GHL_DISABLE_HDF5`, (2) call `ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T` and return any EOS error unchanged, and (3) convert `rho` to cgs via `NRPyLeakage_units_geom_to_cgs_D` and run `ghl_nrpyleakage_nucleon_blocking.h` validation and inversion (returning `ghl_error_nrpyleakage_blocking` on out-of-range inputs or nonfinite results). The remaining pre-writeback exits, `ghl_error_nrpyleakage_blocking` from the shifted beta-moment helpers and Fermi-Dirac errors from `NRPYLEAKAGE_FD_OR_RETURN`, follow in each routine's own order ([EOS-Dependent Routine Flows](#eos-dependent-routine-flows)): every routine makes some `NRPYLEAKAGE_FD_OR_RETURN` calls before its shifted beta moments and the rest after them. All of these exits leave caller output structs untouched.

After roundoff normalization of `X_n` and `X_p`, both-zero composition takes a neutral path, while an exactly-one-zero state retains occupied-species scattering and non-beta channels and applies the analytic zero limit to charged-current products without constructing divergent $q$. Final-output sanitizers run after ordinary writeback: `nrpyl_sanitize_opacities` replaces nonfinite opacities with the converted cgs inverse-length floor, while `nrpyl_sanitize_sources` and `nrpyl_sanitize_luminosities` replace nonfinite sources or luminosities with `0.0`, returning `ghl_error_nrpyleakage_nonfinite_output` while keeping finite siblings intact. Local `EnsureFinite` wrappers replace selected nonfinite intermediate expressions with a small positive value without setting `ghl_error_nrpyleakage_nonfinite_output`.

All finite-value guards rely on `robust_isfinite` / `robust_isnan` (alias-safe IEEE binary64 `memcpy` bit classification with C99 fallback) paired with `configure`'s rejection of unsafe math / flush-to-zero flags (direct and Cactus builds must preserve `-fp-model=precise -no-ftz` on Intel LLVM).

Evidence (descriptive behavior): `ghl_nrpyleakage_rate_helpers.h::nrpyl_sanitize_opacities`; corroboration: `ghl_nrpyleakage_rate_helpers.h::nrpyl_sanitize_luminosities`.

### EOS-Dependent Routine Flows

- **`NRPyLeakage_compute_neutrino_luminosities.c` (`NRPyLeakage_compute_neutrino_luminosities`):** Runs the shared HDF5/EOS/blocking sequence, evaluates an electron-degeneracy Fermi integral and then the paired shifted beta moments, evaluates generated emissivity, opacity-like denominator, Fermi-Dirac, and optical-depth suppression blocks, applies `alpha`, spatial metric determinant, `W`, and `NRPyLeakage_units_cgs_to_geom_Q` scaling, writes `lum.nue`, `lum.anue`, and `lum.nux`, and runs `nrpyl_sanitize_luminosities`. Covered by `Unit_Tests/unit_test_nrpyleakage_luminosities.c` (row-matched unperturbed/perturbed binary replay aborting with row index on mismatch).
- **`NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c` (`NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms`):** Runs the shared HDF5/EOS/blocking sequence, evaluates electron-degeneracy Fermi integrals and then the paired shifted beta moments, evaluates generated rate, opacity, and optical-depth-limited source blocks, writes `*R_source`, `*Q_source`, and all six `kappa` entries (`nue[0..1]`, `anue[0..1]`, `nux[0..1]`), and runs both `nrpyl_sanitize_sources` and `nrpyl_sanitize_opacities` before returning `ghl_error_nrpyleakage_nonfinite_output` if either group was sanitized. Covered by `Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c` (RK4 evolution of `Y_e` and `eps`, checking every EOS lookup with `ghl_abort_if_error`; opacity outputs are executed there but not compared against reference binaries).
- **`NRPyLeakage_compute_neutrino_opacities.c` (`NRPyLeakage_compute_neutrino_opacities`):** Runs the shared HDF5/EOS/blocking sequence, evaluates $\nu_e$ and $\bar\nu_e$ scattering Fermi integrals $F_2\text{--}F_5$ first, and passes them to `nrpyl_compute_beta_absorption_moments_with_fermi`, reusing $F_2, F_3$ as normalizers for both channels. Any zero-threshold channel ($a = \max(0, -\mathrm{sign}\cdot q/T) = 0$) feeds those four unshifted integrals to `nrpyl_combine_shifted_fermi_moments` to form its $b$-shifted polynomial moments ($b = \max(0, \mathrm{sign}\cdot q/T)$) without re-evaluating Fermi integrals; nonzero-threshold channels evaluate $F_2\text{--}F_5$ at $\eta_\nu - a$. It then evaluates remaining opacity terms, writes all six `kappa` entries, and runs `nrpyl_sanitize_opacities`. Covered by `Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c` (serial check; not covered by source-term tests).

Evidence (descriptive behavior): `NRPyLeakage_compute_neutrino_opacities.c::NRPyLeakage_compute_neutrino_opacities`; corroboration: `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c`.

### Table-Free Routine Flows

- **`NRPyLeakage_Fermi_Dirac_integrals.c` (`NRPyLeakage_Fermi_Dirac_integrals`):** Zeroes `*Fermi_Dirac_integral`, dispatches strictly on `z > 1e-3` (high branch) vs. `z <= 1e-3` (low branch), evaluates keys `0` through `5`, returns `ghl_success` without checking null pointers or output finiteness, and returns `ghl_error_invalid_fermi_dirac_integral_key` (leaving output `0.0`) for other keys. Covered across all valid keys in `unit_test_nrpyleakage_physics.c`, selected keys in `unit_test_nrpyleakage_luminosities.c`, and invalid keys on both branches in `unit_test_code_error.c`.
- **`NRPyLeakage_optical_depths_PathOfLeastResistance.c` (`NRPyLeakage_optical_depths_PathOfLeastResistance`):** Accepts `dxx[0..2]` (`x, y, z`), three-point metric stencils `[minus-one, center, plus-one]` (`stencil_gxx`, `stencil_gyy`, `stencil_gzz`), six neighbor opacity and depth structs (`im1`, `ip1`, `jm1`, `jp1`, `km1`, `kp1`), local opacity, and output depth. It averages face diagonal metrics to compute six face path lengths, averages local and neighbor opacities on each face, forms six candidate optical depths per species and slot, selects the minimum via nested `fmin`, and writes all six `tau_i_j_k` entries.
  Because it returns `void` with no input validation, negative face-averaged metrics enter `sqrt` unguarded and nested `fmin` can mask a NaN candidate if another candidate is finite. Covered by `unit_test_nrpyleakage_constant_density_sphere.c` (including `check_sphere_caller_neighbor_order` with asymmetric x-face metrics) and the all-direction asymmetric stencil in `unit_test_nrpyleakage_physics.c`.

Evidence (descriptive behavior): `NRPyLeakage_optical_depths_PathOfLeastResistance.c::NRPyLeakage_optical_depths_PathOfLeastResistance`; corroboration: `NRPyLeakage_Fermi_Dirac_integrals.c::NRPyLeakage_Fermi_Dirac_integrals`.

## Sources

- [GRHayL/Neutrinos/make.code.defn](../../../GRHayL/Neutrinos/make.code.defn) - `SUBDIRS` routing to `NRPyLeakage`
- [GRHayL/Neutrinos/NRPyLeakage/make.code.defn](../../../GRHayL/Neutrinos/NRPyLeakage/make.code.defn) - `SRCS`, `#! INCS` private header tracking
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_luminosities.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_luminosities.c) - `NRPyLeakage_compute_neutrino_luminosities`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c) - `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities.c) - `NRPyLeakage_compute_neutrino_opacities`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c) - `NRPyLeakage_Fermi_Dirac_integrals`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_optical_depths_PathOfLeastResistance.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_optical_depths_PathOfLeastResistance.c) - `NRPyLeakage_optical_depths_PathOfLeastResistance`
- [GRHayL/include/ghl_nrpyleakage_nucleon_blocking.h](../../../GRHayL/include/ghl_nrpyleakage_nucleon_blocking.h) - `nrpyl_compute_beta_absorption_moments_with_fermi`
- [GRHayL/include/ghl_nrpyleakage_rate_helpers.h](../../../GRHayL/include/ghl_nrpyleakage_rate_helpers.h) - `nrpyl_sanitize_opacities`, `nrpyl_sanitize_sources`, `nrpyl_sanitize_luminosities`
- [GRHayL/include/ghl_nrpyleakage.h](../../../GRHayL/include/ghl_nrpyleakage.h) - `robust_isfinite`, `NRPYLEAKAGE_FD_OR_RETURN`
- [Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c](../../../Unit_Tests/unit_test_nrpyleakage_constant_density_sphere.c) - `check_sphere_caller_neighbor_order`
- [Unit_Tests/unit_test_nrpyleakage_physics.c](../../../Unit_Tests/unit_test_nrpyleakage_physics.c) - table-free routine checks
- [Tabulated_EOS_IllinoisGRMHD Repository](https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD) - ancestral NRPy+ notebooks
- [Tutorial-Leakage_Scheme-Implementation.ipynb](https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD/blob/master/Tutorial-Leakage_Scheme-Implementation.ipynb) - symbolic C-generation provenance

## See Also

- Depends on: [Neutrinos API And Data](api-and-data.md)
- Depends on: [Nucleon Blocking And EOS Conventions](nucleon-blocking-and-eos-conventions.md)
- See also: [Generator Provenance](generator-provenance.md)
- Validated by: [Neutrinos Tests And Reference Data](tests-and-reference-data.md)
