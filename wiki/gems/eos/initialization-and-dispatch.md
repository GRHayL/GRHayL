# EOS Initialization And Dispatch

> Simple, hybrid, and tabulated `ghl_eos_parameters` setup, caller validation rules, rectangular extrema, and `tau_atm`. · Status: confirmed
> Up: [Equation Of State (EOS)](index.md)

## Summary

GRHayL initializes `ghl_eos_parameters` (`ghl_eos_simple`, `ghl_eos_hybrid`, `ghl_eos_tabulated`) via public `*_functions_and_params` wrappers or low-level parameter initializers backed by process-wide function-pointer globals ([Core EOS Dispatch](../../core/eos-dispatch.md)). Simple and hybrid setup construct local candidates leaving destinations untouched on failure, whereas tabulated setup transfers heap allocations and requires freeing live tables before reinitialization.

## Detail

### Family Parameter Setup And Validation Rules

All families require finite inputs and positive atmosphere density within the inclusive runtime limits. The initializers check reversed ranges before atmosphere membership. Simple and Hybrid use zero for a disabled density floor and `1e300` for a disabled ceiling. They set unused atmosphere composition and temperature to zero and `tau_atm = rho_atm * eps_atm`.

- **Simple** requires `Gamma > 1` and nonnegative atmosphere pressure inside the resolved pressure limits. The minimum energy and entropy pair minimum pressure with maximum density, and the maxima pair maximum pressure with minimum density. A disabled pressure ceiling or zero density floor gives `DBL_MAX` maxima unless maximum pressure is zero.
- **Hybrid** requires `1 <= neos <= MAX_EOS_PARAMS`, positive `K_ppoly0`, thermal and first cold exponents above one, and strictly increasing positive density transitions. Other cold exponents must be positive and unequal to one. Pressure transitions use the true breakpoints, including those outside the runtime density limits. Disabled limits give `-DBL_MAX` or `DBL_MAX` for the corresponding derived extrema.
- **Tabulated** intersects density, electron fraction and temperature limits with the table and rejects an atmosphere outside any resulting interval. Temperature must be positive. The initializer computes atmosphere pressure, specific internal energy and entropy by interpolation, sets `tau_atm = rho_min * eps_min` and assigns `root_finding_precision = 1e-10`. The public wrapper uses StellarCollapse with sound-speed cleaning and neural-network guesses disabled.

Evidence (descriptive behavior): `initialize_eos.c::ghl_initialize_hybrid_eos`; corroboration: `initialize_eos.c::ghl_initialize_simple_eos` and `initialize_eos.c::ghl_initialize_tabulated_eos`.

For process-wide function-pointer storage (`ghl_eos_functions_declaration.h`), `ghl_initialize_eos_functions` stage ordering, no-rollback wrapper behavior, deprecated `ghl_calculate_HLLE_fluxes_dirn*` globals, and `GHL_DISABLE_HDF5` dispatch divergence, see [Core EOS Dispatch](../../core/eos-dispatch.md).

## Sources

- [GRHayL/GRHayL_Core/initialize_eos.c](../../../GRHayL/GRHayL_Core/initialize_eos.c) - simple, hybrid, and tabulated initializers and validation rules
- [GRHayL/include/ghl.h](../../../GRHayL/include/ghl.h) - `ghl_eos_parameters`, `ghl_eos_t`, `ghl_eos_table_t`
- [docs/raw/EOS.dox](../../../docs/raw/EOS.dox) - EOS overview documentation

## See Also

- Depends on: [EOS Dispatch](../../core/eos-dispatch.md)
- Implements: [Hybrid Piecewise-Polytrope EOS](hybrid-piecewise-polytrope.md)
- Implements: [Tabulated Table Layout](tabulated-table-layout.md)
- See also: [Tabulated Interpolator Catalog](tabulated-interpolator-catalog.md)
