# Tabulated Interpolation And Bounds

> Uniform logarithmic grid requirements, direct and auxiliary-inversion interpolation, temperature recovery, bounds-check versus clamp helpers, and `NRPyEOS_tabulated_compute_enthalpy_and_cs2`. · Status: confirmed
> Up: [Equation Of State (EOS)](index.md)

## Summary

GRHayL interpolates in log density, log temperature and electron fraction. Both forward interpolation and temperature inversion use the same pressure and shifted specific energy to compute specific enthalpy.

## Detail

### Uniform Grid Assumption And Caller Input Domain

Interpolation and temperature inversion assume uniform `logrho`, `logtemp`, and `ye` axes (logarithmic physical `rho` and `T`, linear `Y_e`) with at least two points each and take inverse spacings strictly from the first cell; nonuniform grids are unsupported. The loader's uniformity tolerance and index-representability checks are defined in [Tabulated Table Layout](tabulated-table-layout.md#table-keys-read-sequence-and-structural-acceptance-checks).

The following conditions apply to direct calls.
- Supply finite physical coordinates inside the table. Density and temperature must be positive.
- Initialize the input temperature guess. The inverse bounds a positive finite seed to the search interval and otherwise starts at its logarithmic midpoint. Pressure, shifted energy and enthalpy targets must be positive and finite.
- Supply finite positive precision and valid field keys. Use the array length required by the selected number of fields.

Evidence (descriptive behavior): `NRPyEOS_tabulated_helpers.h::NRPyEOS_checkbounds`; corroboration: `NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities.c`.

### Temperature Recovery, Bounds Paths, And Enthalpy/Sound-Speed Mutation

- The inverse holds density and electron fraction fixed. It first tries the seed cell and nearby Newton steps. The fallback searches temperature cells outward from the seed. Log pressure, log shifted energy and entropy vary linearly in log temperature within a cell. For enthalpy the search splits a cell at an interior minimum of `h = 1 + eps + P/rho` and refines each bracket on a monotone interval.
- The residual tolerance uses `log1p(prec)` for log pressure and log shifted energy, and `prec * max(1, abs(target))` for entropy. The enthalpy tolerance scales with the smaller of the target and the absolute log-temperature derivative. Each check includes a roundoff allowance. Only a verified low target with a minimum at the cold boundary can saturate there in the ordinary non-enthalpy inverse. Noble can separately request a projection on the configured temperature interval.
- **Hard errors versus clamps:** `NRPyEOS_checkbounds*` check **physical table bounds** and return error codes without mutating inputs. `NRPyEOS_enforce_table_bounds_rho_Ye_{T,eps,S,P}` (`NRPyEOS_enforce_table_bounds.c`) clamp caller variables in place to **configured `ghl_eos_parameters` bounds** (which may be narrower).
- **Enthalpy & sound speed (`NRPyEOS_tabulated_compute_enthalpy_and_cs2.c`):** rejects nonfinite coordinates before clamping `prims->rho`, `Y_e` and `temperature`. It returns immediately on lookup failure and publishes only positive finite enthalpy with finite `cs2`. Primitive bounds can change even on failure.

Evidence (descriptive behavior): `NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities.c::NRPyEOS_findtemp_from_any` and `NRPyEOS_tabulated_helpers.h::NRPyEOS_on_plane`.

Evidence (descriptive behavior): `NRPyEOS_enforce_table_bounds.c::NRPyEOS_enforce_table_bounds_rho_Ye_T`; corroboration: `NRPyEOS_tabulated_compute_enthalpy_and_cs2.c`.

## Sources

- [GRHayL/include/ghl_nrpyeos_tabulated.h](../../../GRHayL/include/ghl_nrpyeos_tabulated.h) - tabulated wrapper declarations
- [GRHayL/EOS/Tabulated/interpolators/NRPyEOS_tabulated_helpers.h](../../../GRHayL/EOS/Tabulated/interpolators/NRPyEOS_tabulated_helpers.h) - `NRPyEOS_checkbounds`, `NRPyEOS_on_plane`
- [GRHayL/EOS/Tabulated/interpolators/NRPyEOS_from_rho_Ye_T_interpolate_n_quantities.c](../../../GRHayL/EOS/Tabulated/interpolators/NRPyEOS_from_rho_Ye_T_interpolate_n_quantities.c) - direct `(rho,Y_e,T)` helper
- [GRHayL/EOS/Tabulated/interpolators/NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities.c](../../../GRHayL/EOS/Tabulated/interpolators/NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities.c) - auxiliary temperature-recovery helper
- [GRHayL/EOS/Tabulated/NRPyEOS_enforce_table_bounds.c](../../../GRHayL/EOS/Tabulated/NRPyEOS_enforce_table_bounds.c) - in-place configured-bound clamps
- [GRHayL/EOS/Tabulated/NRPyEOS_tabulated_compute_enthalpy_and_cs2.c](../../../GRHayL/EOS/Tabulated/NRPyEOS_tabulated_compute_enthalpy_and_cs2.c) - tabulated `ghl_compute_h_and_cs2`
- [Unit_Tests/unit_test_tabulated_eos.c](../../../Unit_Tests/unit_test_tabulated_eos.c) - interpolator and bounds tests

## See Also

- Depends on: [Tabulated Table Layout](tabulated-table-layout.md)
- Implements: [Tabulated Interpolator Catalog](tabulated-interpolator-catalog.md)
- Validated by: [EOS Tests And Reference Data](tests-and-reference-data.md)
- See also: [CompOSE EOS Leakage Callback](../neutrinos/compose-eos-leakage-callback.md)
