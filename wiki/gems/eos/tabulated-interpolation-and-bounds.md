# Tabulated Interpolation And Bounds

> Uniform logarithmic grid requirements, direct and auxiliary-inversion interpolation, temperature recovery, bounds-check versus clamp helpers, and `NRPyEOS_tabulated_compute_enthalpy_and_cs2`. · Status: confirmed
> Up: [Equation Of State (EOS)](index.md)

## Summary

GRHayL's tabulated EOS interpolators assume strictly increasing uniform `logrho`, `logtemp`, and `ye` axes, derive inverse spacings from the first interval, and perform eight-point trilinear interpolation. Before direct interpolation, auxiliary wrappers invert temperature via `NRPyEOS_findtemp_from_any` with bisection fallback (`from_eps`, `from_P`, `from_S`) or via `NRPyEOS_findtemp_from_h` (`from_h`), and hard-error table-bound checks are separate from configured-bound clamps.

## Detail

### Uniform Grid Assumption And Caller Input Domain

Interpolation and temperature inversion assume uniform `logrho`, `logtemp`, and `ye` axes (logarithmic physical `rho` and `T`, linear `Y_e`) with at least two points each and take inverse spacings strictly from the first cell; nonuniform grids are unsupported. The loader's uniformity tolerance and index-representability checks are defined in [Tabulated Table Layout](tabulated-table-layout.md#table-keys-read-sequence-and-structural-acceptance-checks).

**Caller preconditions (`NRPyEOS_tabulated_helpers.h`):**
- Supply finite coordinates and auxiliary targets with positive `rho` and `T`: hard-error checks (`NRPyEOS_checkbounds`, `NRPyEOS_checkbounds_kt0_noTcheck`) use ordered comparisons without finiteness checks, so `NaN` can bypass them into cell indexing.
- Auxiliary inversions take `*T` as an in/out initial guess: supply a finite positive in-table seed before `log(*T)`. Pressure and enthalpy targets must be positive; energy targets require `eps + energy_shift > 0` (source rejects negative shifted energy but does not reject exact zero before `log`).
- Supply finite positive `eos->root_finding_precision`. Direct shared-helper callers (`NRPyEOS_from_rho_Ye_T_interpolate_n_quantities`, `NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities`) must pass valid keys and `0 <= n <= NRPyEOS_ntablekeys` (only the upper bound is checked).

Evidence (descriptive behavior): `NRPyEOS_tabulated_helpers.h::NRPyEOS_checkbounds`; corroboration: `NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities.c`.

### Temperature Recovery, Bounds Paths, And Enthalpy/Sound-Speed Mutation

- **Temperature recovery (`NRPyEOS_findtemp_from_any` / `NRPyEOS_bisection`):** Auxiliary wrappers check `(rho, Y_e)` bounds first, solve for `log T` against the transformed auxiliary target `a` (`log P`, `log(eps + energy_shift)`, or untransformed entropy), write `*T`, and then invoke direct `(rho, Y_e, T)` interpolation (applying log/energy-shift conversions for `P`, `h`, `eps`). If the final direct interpolation fails, `*T` stays mutated while other outputs stay unassigned.
- **Inversion acceptance:** `eos->root_finding_precision` (`prec`) is a relative tolerance on the interpolated residual in `a`, not a temperature tolerance: the seed and Newton checks accept `fabs(a_interp - a) < prec*fabs(a)`, and bisection accepts `fabs(a_interp - a) <= fabs(prec*a)`. When the two temperature nodes around the current iterate bracket `a`, the Newton loop returns the linear-in-`log T` cell inversion without a residual test. If bisection is reached and the target is at or below the interpolated value at table minimum temperature, bisection returns `table_T_min = exp(eos->table_logT[0])` (not narrower configured `eos->T_min`) with success status—so success does not guarantee exact inversion at the cold boundary.
- **Enthalpy inversion (`NRPyEOS_findtemp_from_h`):** solves `1 + eps + P/rho = h` with the interpolated `P` and `eps`, the sum that enters the conserved variables. The separately interpolated `ln h` lies above the logarithm of that sum between table points. The search steps from the temperature interval of the seed toward `h` and applies Newton's method in the interval whose two ends enclose `h`; `prec` bounds the last step in units of the interval. Where `h` falls with temperature, several temperatures can give the same `h`, and the seed selects one. An `h` below the table returns `table_T_min` with success. So does an `h` within a relative `prec` of its value at `table_T_min`, if the search reaches the lowest interval. An `h` above the table by more than a relative `prec`, negative, or nonfinite returns `ghl_error_table_bisection`.
- **Hard errors versus clamps:** `NRPyEOS_checkbounds*` check **physical table bounds** and return error codes without mutating inputs. `NRPyEOS_enforce_table_bounds_rho_Ye_{T,eps,S,P}` (`NRPyEOS_enforce_table_bounds.c`) clamp caller variables in place to **configured `ghl_eos_parameters` bounds** (which may be narrower).
- **Enthalpy & sound speed (`NRPyEOS_tabulated_compute_enthalpy_and_cs2.c`):** clamps `prims->rho`, `Y_e`, and `temperature` via `ghl_tabulated_enforce_bounds_rho_Ye_T`, interpolates `press`, `eps`, and `cs2`, and computes/writes enthalpy even if interpolation returns an error (leaving primitive mutations); callers must check the returned status.

Evidence (descriptive behavior): `NRPyEOS_tabulated_helpers.h::NRPyEOS_findtemp_from_any`; corroboration: `NRPyEOS_tabulated_helpers.h::NRPyEOS_bisection`.

Evidence (descriptive behavior): `NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities.c::NRPyEOS_findtemp_from_h`; corroboration: `unit_test_tabulated_eos_compose.c::check_inverses`.

Evidence (descriptive behavior): `NRPyEOS_enforce_table_bounds.c::NRPyEOS_enforce_table_bounds_rho_Ye_T`; corroboration: `NRPyEOS_tabulated_compute_enthalpy_and_cs2.c`.

## Sources

- [GRHayL/include/ghl_nrpyeos_tabulated.h](../../../GRHayL/include/ghl_nrpyeos_tabulated.h) - tabulated wrapper declarations
- [GRHayL/EOS/Tabulated/interpolators/NRPyEOS_tabulated_helpers.h](../../../GRHayL/EOS/Tabulated/interpolators/NRPyEOS_tabulated_helpers.h) - `NRPyEOS_checkbounds`, `NRPyEOS_findtemp_from_any`, `NRPyEOS_bisection`
- [GRHayL/EOS/Tabulated/interpolators/NRPyEOS_from_rho_Ye_T_interpolate_n_quantities.c](../../../GRHayL/EOS/Tabulated/interpolators/NRPyEOS_from_rho_Ye_T_interpolate_n_quantities.c) - direct `(rho,Y_e,T)` helper
- [GRHayL/EOS/Tabulated/interpolators/NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities.c](../../../GRHayL/EOS/Tabulated/interpolators/NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities.c) - auxiliary temperature-recovery helper, `NRPyEOS_findtemp_from_h`
- [GRHayL/EOS/Tabulated/NRPyEOS_enforce_table_bounds.c](../../../GRHayL/EOS/Tabulated/NRPyEOS_enforce_table_bounds.c) - in-place configured-bound clamps
- [GRHayL/EOS/Tabulated/NRPyEOS_tabulated_compute_enthalpy_and_cs2.c](../../../GRHayL/EOS/Tabulated/NRPyEOS_tabulated_compute_enthalpy_and_cs2.c) - tabulated `ghl_compute_h_and_cs2`
- [Unit_Tests/unit_test_tabulated_eos.c](../../../Unit_Tests/unit_test_tabulated_eos.c) - interpolator and bounds tests
- [Unit_Tests/unit_test_tabulated_eos_compose.c](../../../Unit_Tests/unit_test_tabulated_eos_compose.c) - temperature inversions from `eps`, `P`, `S`, and `h`

## See Also

- Depends on: [Tabulated Table Layout](tabulated-table-layout.md)
- Implements: [Tabulated Interpolator Catalog](tabulated-interpolator-catalog.md)
- Validated by: [EOS Tests And Reference Data](tests-and-reference-data.md)
- See also: [CompOSE EOS Leakage Callback](../neutrinos/compose-eos-leakage-callback.md)
