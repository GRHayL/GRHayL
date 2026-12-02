# Neutrinos Implementation Flow

> Built `GRHayL/Neutrinos/NRPyLeakage/` source files, minimal link sets, shared error and sanitizer boundaries, and per-file execution flows. · Status: confirmed
> Up: [Neutrinos](index.md)

## Summary

`GRHayL/Neutrinos/make.code.defn` delegates to `GRHayL/Neutrinos/NRPyLeakage/make.code.defn`, which compiles every public `NRPyLeakage_*` translation unit and tracks the source-private headers (`NRPyLeakage_nucleon_blocking.h`, `NRPyLeakage_rate_helpers.h`) via `#! INCS`. Checked-in C files are authoritative over the external ancestral notebooks ([Generator Provenance](generator-provenance.md)); blocking equations and dense-matter qualification are defined in [Nucleon Blocking And EOS Conventions](nucleon-blocking-and-eos-conventions.md).

## Detail

### Build Manifest And Smallest Link Sets

The library manifest compiles the following operations. When compiling sources
directly, include the GRHayL headers and link the math library. Each material
driver uses the tabulated chemistry callback, the Fermi integrals, and the
blocking and rate helpers. In an HDF5 build with recoil tables enabled,
all three material drivers must link the evaluator in
`NRPyLeakage_nc_recoil.c`, even when the per-call configuration leaves recoil off.

Evidence (descriptive behavior): `NRPyLeakage_interactions.h::nrpyl_select_nc_recoil`; corroboration: `NRPyLeakage_nc_recoil.c::nrpyl_nc_recoil_factors_extended`.

After regenerating the cold recoil table, use a clean build. Changing only
`NRPyLeakage_nc_recoil_cold_table.h` can leave the previous factors in an
incrementally built library. [Cold-table build dependency](../../contradictions.md#contr-0014)

Claim status: stale; contradiction: CONTR-0014.

| Operation | Implementation | Additional inputs or linkage |
| --- | --- | --- |
| Material opacity | `NRPyLeakage_compute_neutrino_opacities.c` | Optical depths and shared material dependencies |
| Material luminosity | `NRPyLeakage_compute_neutrino_luminosities.c` | Optical depths, metric, Lorentz factor and shared material dependencies |
| GRMHD sources, opacities and optional pair coefficients | `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c` | Shared material dependencies plus `NRPyLeakage_pair_corrections.c` for the coefficient packet. (Ev: `NRPyLeakage_pair_corrections.c::NRPyLeakage_pair_vacuum_energy_asymmetry`) |
| Instantaneous electron-pair sources | `NRPyLeakage_compute_pair_sources.c`, `NRPyLeakage_pair_corrections.c` | Supplied coefficients, comoving radiation moments and base opacities. (Ev: `NRPyLeakage_compute_pair_sources.c::NRPyLeakage_compute_pair_sources`) |
| Fermi integrals | `NRPyLeakage_Fermi_Dirac_integrals.c` | Order and degeneracy |
| Optical-depth stencil | `NRPyLeakage_optical_depths_PathOfLeastResistance.c` | Geometry, opacity and neighboring depths |

The include manifest installs the nucleon-blocking and rate-helper headers
through symlinks to their implementations.

Evidence (descriptive behavior): `GRHayL/Neutrinos/NRPyLeakage/make.code.defn::SRCS`; corroboration: `GRHayL/include/make.code.defn::ghl_nrpyleakage_nucleon_blocking.h`.

### Shared Failure And Finite-Value Boundaries

With valid pointers, each material driver returns `ghl_error_used_disabled_hdf5` in a no-HDF5 build. With HDF5 enabled, `nrpyl_prepare_material` calls `ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T`, propagates any EOS error, converts density to cgs and computes the free-nucleon populations. Medium, recoil, Fermi-integral or reaction-moment errors can then end the call before output publication. The pair-coefficient wrapper also checks its required pointers before entering the driver. See [error behavior and writeback](api-and-data.md#error-behavior-and-writeback-guarantees).

After roundoff normalization of `X_n` and `X_p`, both-zero composition takes a neutral path, while an exactly-one-zero state retains occupied-species scattering and non-beta channels and applies the analytic zero limit to charged-current products without constructing divergent $q$. Final-output sanitizers run after ordinary writeback: `nrpyl_sanitize_opacities` replaces nonfinite opacities with the converted cgs inverse-length floor, while `nrpyl_sanitize_sources` and `nrpyl_sanitize_luminosities` replace nonfinite sources or luminosities with `0.0`, returning `ghl_error_nrpyleakage_nonfinite_output` while keeping finite siblings intact. Local `EnsureFinite` wrappers replace selected nonfinite intermediate expressions with a small positive value without setting `ghl_error_nrpyleakage_nonfinite_output`.

All finite-value guards rely on `robust_isfinite` / `robust_isnan` (alias-safe IEEE binary64 `memcpy` bit classification with C99 fallback) paired with `configure`'s rejection of unsafe math / flush-to-zero flags (direct and Cactus builds must preserve `-fp-model=precise -no-ftz` on Intel LLVM).

Evidence (descriptive behavior): `NRPyLeakage_rate_helpers.h::nrpyl_sanitize_opacities`; corroboration: `NRPyLeakage_rate_helpers.h::nrpyl_sanitize_luminosities`.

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

- [Material preparation and recoil dispatch](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_interactions.h)
- [Neutral-current recoil evaluator](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c)
- [Pair corrections](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_pair_corrections.c) - shared vacuum, width and blocking factors
- [Instantaneous pair sources](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_pair_sources.c)
- [Include manifest](../../../GRHayL/include/make.code.defn) - leakage header installation

- [GRHayL/Neutrinos/make.code.defn](../../../GRHayL/Neutrinos/make.code.defn) - `SUBDIRS` routing to `NRPyLeakage`
- [GRHayL/Neutrinos/NRPyLeakage/make.code.defn](../../../GRHayL/Neutrinos/NRPyLeakage/make.code.defn) - `SRCS`, `#! INCS` private header tracking
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_luminosities.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_luminosities.c) - `NRPyLeakage_compute_neutrino_luminosities`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c) - `NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities.c) - `NRPyLeakage_compute_neutrino_opacities`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c) - `NRPyLeakage_Fermi_Dirac_integrals`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_optical_depths_PathOfLeastResistance.c](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_optical_depths_PathOfLeastResistance.c) - `NRPyLeakage_optical_depths_PathOfLeastResistance`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h) - `nrpyl_compute_beta_absorption_moments_with_fermi`
- [GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h) - `nrpyl_sanitize_opacities`, `nrpyl_sanitize_sources`, `nrpyl_sanitize_luminosities`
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
