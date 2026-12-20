# Con2Prim Limits And Conversions

> Pre-recovery conservative limits, ordinary primitive guesses, post-recovery primitive limits/`u0`, `utilde` limiting, contractions, and primitive-to-conservative conversion. · Status: confirmed
> Up: [Con2Prim](index.md)

## Summary

Con2Prim separates recovery-side helpers (`ghl_apply_conservative_limits`, `ghl_guess_primitives`, `ghl_enforce_primitive_limits_and_compute_u0`, `ghl_limit_utilde_and_compute_v`, `ghl_compute_SU_Bsq_Ssq_BdotS`) from forward primitive-to-conservative routines (`ghl_compute_conservs`, `ghl_compute_conservs_and_Tmunu`). Callers must match densitized versus undensitized conservative inputs and check error returns before consuming updated primitives.

## Detail

### Pre-Recovery Limits And Ordinary Primitive Guesses

- `ghl_apply_conservative_limits_checked` in `apply_conservative_limits.c` commits densitized `tau` and `SD` only on success. The legacy void wrapper aborts on failure. For a table, the floor is `D_tilde * eps_min + sqrt_detgamma * B² / 2`. Both sides of `psi6threshold` use the total momentum ceiling `D_tilde + tau_tilde` after flooring. Hybrid and Simple retain their atmosphere, weak-field and interior prescriptions. `tau_fix` and `Stilde_fix` accumulate actual changes.
- **`ghl_guess_primitives` (`guess_primitives.c`):** expects **undensitized** `cons_undens` (and `prims->BU` for tabulated EOS); takes no diagnostics pointer:
  - Hybrid seeds pressure and energy from the cold curve. Simple uses bounded density and atmosphere pressure with the ideal-fluid energy.
  - A tabulated energy guess uses the same local corrections as the energy solvers. For negative table minima the undensitized floor is `D * eps_min`. Otherwise the solver uses `tau_atm`. Apply it before clipping momentum, then compute `q`. The algebraic guess accepts signed nonzero `x` and reconstructs velocity with `Z = x D`. Invalid arithmetic gives an atmosphere seed. Inversion failure alone preserves bounded density, composition and energy with `T_max` and atmosphere pressure and entropy.

Evidence (descriptive behavior): `apply_conservative_limits.c::ghl_apply_conservative_limits`; corroboration: `guess_primitives.c::ghl_guess_primitives` and `tabulated_primitive_guess_helpers.c::set_tabulated_atmosphere_guess`.

### Post-Recovery Limits, `utilde` Limiter, And Forward Conversions

- **`ghl_enforce_primitive_limits_and_compute_u0` (`enforce_primitive_limits_and_compute_u0.c`):** takes initialized in/out OR accumulator `*speed_limited`:
  - *Hybrid:* clamps `rho`, floors `press >= P_cold`, applies a pressure ceiling only when bounded `rho < 100 * rho_atm` or `sqrt_detgamma > psi6threshold` (`1e5 * P_cold` in high-`psi6` branch, `100 * P_cold` otherwise; no ceiling at higher density outside high-`psi6`), recomputes `eps`, and recomputes `entropy` when `evolve_entropy` is true.
  - *Simple:* clamps `rho` and `press`, recomputes `eps` (and `entropy` if `evolve_entropy`).
  - *Tabulated:* ignores `params->evolve_temp`; clamps `(rho, Y_e, temperature)` and recomputes `press`, `eps` (and `entropy` if `evolve_entropy`), or returns `ghl_error_used_disabled_hdf5` under `GHL_DISABLE_HDF5`.
  - Runs `ghl_limit_v_and_compute_u0` only after thermodynamic updates succeed; errors do not roll back earlier field edits.
- `ghl_limit_utilde_and_compute_v_checked` in `limit_utilde_and_compute_v.c` validates the norm, Lorentz factor, lapse and returned velocity and reports speed limiting separately from errors. The public Boolean wrapper aborts on invalid arithmetic.
- **Contractions & forward conversions:** `ghl_compute_SU_Bsq_Ssq_BdotS` (`compute_SU_Bsq_Ssq_BdotS.c`, declared in `ghl.h`) computes raised `SU`, `Bsq`, `Ssq`, `BdotS` from undensitized conservatives and `BU`, rescaling only a local copy of `SD`. `ghl_compute_conservs` (`compute_conservs.c`) and `ghl_compute_conservs_and_Tmunu` (`compute_conservs_and_Tmunu.c`, writing the ten upper-triangle `T4` components inline without calling `ghl_compute_TDNmunu`) require valid `prims->eps` and `prims->u0` and emit densitized conservatives.

Evidence (descriptive behavior): `enforce_primitive_limits_and_compute_u0.c::ghl_enforce_primitive_limits_and_compute_u0`; corroboration: `limit_utilde_and_compute_v.c` and `compute_SU_Bsq_Ssq_BdotS.c`.

## Sources

- [GRHayL/include/ghl_con2prim.h](../../../GRHayL/include/ghl_con2prim.h) - limit and conversion declarations
- [GRHayL/Con2Prim/apply_conservative_limits.c](../../../GRHayL/Con2Prim/apply_conservative_limits.c) - conservative floor/momentum limits
- [GRHayL/Con2Prim/guess_primitives.c](../../../GRHayL/Con2Prim/guess_primitives.c) - ordinary simple/hybrid/tabulated guesses
- [GRHayL/Con2Prim/Tabulated/tabulated_primitive_guess_helpers.c](../../../GRHayL/Con2Prim/Tabulated/tabulated_primitive_guess_helpers.c) - shared tabulated guess completion and atmosphere fallback
- [GRHayL/Con2Prim/enforce_primitive_limits_and_compute_u0.c](../../../GRHayL/Con2Prim/enforce_primitive_limits_and_compute_u0.c) - post-recovery limits and `u0`
- [GRHayL/Con2Prim/limit_utilde_and_compute_v.c](../../../GRHayL/Con2Prim/limit_utilde_and_compute_v.c) - `utilde` speed limiting
- [GRHayL/Con2Prim/compute_SU_Bsq_Ssq_BdotS.c](../../../GRHayL/Con2Prim/compute_SU_Bsq_Ssq_BdotS.c) - shared magnetic/momentum contractions
- [GRHayL/Con2Prim/compute_conservs.c](../../../GRHayL/Con2Prim/compute_conservs.c) - forward conservative conversion
- [GRHayL/Con2Prim/compute_conservs_and_Tmunu.c](../../../GRHayL/Con2Prim/compute_conservs_and_Tmunu.c) - combined conservative + `T_{\mu\nu}` conversion

## See Also

- Depends on: [Velocity And `u0`](../../core/velocity-u0.md)
- Depends on: [Stress-Energy And `smallb`](../../core/stress-energy-smallb.md)
- See also: [Recovery Flow](recovery-flow.md)
- See also: [Neural-Network Primitive Guess](neural-network-primitive-guess.md)
