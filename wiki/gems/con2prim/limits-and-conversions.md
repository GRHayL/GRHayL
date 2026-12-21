# Con2Prim Limits And Conversions

> Pre-recovery conservative limits, ordinary primitive guesses, post-recovery primitive limits/`u0`, `utilde` limiting, contractions, and primitive-to-conservative conversion. · Status: confirmed
> Up: [Con2Prim](index.md)

## Summary

Con2Prim separates recovery-side helpers (`ghl_apply_conservative_limits`, `ghl_guess_primitives`, `ghl_enforce_primitive_limits_and_compute_u0`, `ghl_limit_utilde_and_compute_v`, `ghl_compute_SU_Bsq_Ssq_BdotS`) from forward primitive-to-conservative routines (`ghl_compute_conservs`, `ghl_compute_conservs_and_Tmunu`). Callers must match densitized versus undensitized conservative inputs and check error returns before consuming updated primitives.

## Detail

### Pre-Recovery Limits And Ordinary Primitive Guesses

- **`ghl_apply_conservative_limits_checked`** in `apply_conservative_limits.c` requires finite positive densitized density and volume element, finite energy, momentum and magnetic field, and finite contractions. It uses only `prims->BU` from primitives. It can repair a finite deficient total energy. Failure leaves all fields and flags unchanged. The `ghl_apply_conservative_limits` wrapper warns on failure.
  - *Tabulated* matter uses the floor `cons->rho * eos->eps_min + sqrt_detgamma * B2 / 2` at every field strength. The momentum norm may reach the corrected densitized total energy. Above this bound the squared target is `0.999999` times the squared total energy. Negative binding energy is allowed.
  - *Simple and Hybrid* retain the numerical `tau_atm` floor and a single pass through the magnetic correction. Zero field or `B2 < press_atm * 1e-32` selects the weak-field momentum limit. Otherwise the fluid estimate and momentum limit apply only for `sqrt_detgamma > psi6threshold`. The magnetic correction sets the finite Gram determinant `B² S² − (B·S)²` to zero whenever it is at most `32 * DBL_EPSILON * max(B² S², (B·S)²)`. This includes all negative values and small positive roundoff.
- **Palenzuela and Newman** require finite positive undensitized `D` and `D + tau`. Before limiting local momentum they floor `tau` at `D * eps_min` for a negative tabulated minimum and at `tau_atm` otherwise. If the momentum norm exceeds the corrected total energy, they rescale to a squared norm of `0.9999` times its square. Internal retries reuse this local state.

Evidence (descriptive behavior): `apply_conservative_limits.c::ghl_apply_conservative_limits_checked`; corroboration: `apply_conservative_limits.c::magnetic_correction`, `compute_SU_Bsq_Ssq_BdotS.c::ghl_prepare_1D_recovery` and `recovery.h::limit_total_momentum`.

- **`ghl_guess_primitives` (`guess_primitives.c`):** expects **undensitized** `cons_undens` (and `prims->BU` for tabulated EOS); takes no diagnostics pointer:
  - *Simple/hybrid:* leaves primitives unchanged for nonpositive or nonfinite density. Otherwise it sets `rho` from undensitized density, `u0 = 1`, `vU = -betaU`, and cold `press`/`eps`; leaves `BU`, `entropy`, `Y_e`, and `temperature` untouched.
  - *Tabulated:* calls `ghl_compute_SU_Bsq_Ssq_BdotS`, seeds temperature at `T_max`, enforces `(rho, Y_e, eps)` bounds via `ghl_tabulated_enforce_bounds_rho_Ye_eps`, inverts `eps` for `(press, entropy, temperature)`, and runs `ghl_limit_utilde_and_compute_v`. Invalid/nonfinite algebraic inputs fall back to the atmosphere guess of `set_tabulated_atmosphere_guess` (shared with `ghl_c2p_nn_guess_primitives`), whose electron fraction is `cons_undens->Y_e / cons_undens->rho` (conserved `D Y_e` divided by `D`) clamped to `[Y_e_min, Y_e_max]` when `D` is finite and positive and the quotient is finite, and `Y_e_atm` otherwise; an EOS-inversion failure preserves bounded `(rho, Y_e, eps)`, keeps `T_max`, substitutes finite atmosphere `press`/`entropy`, and completes velocities unless a later quantity is nonfinite.

Evidence (descriptive behavior): `guess_primitives.c::ghl_guess_primitives`; corroboration: `tabulated_primitive_guess_helpers.c::set_tabulated_atmosphere_guess`.

### Post-Recovery Limits, `utilde` Limiter, And Forward Conversions

- **`ghl_enforce_primitive_limits_and_compute_u0` (`enforce_primitive_limits_and_compute_u0.c`):** takes initialized in/out OR accumulator `*speed_limited`:
  - *Hybrid:* clamps `rho`, floors `press >= P_cold`, applies a pressure ceiling only when bounded `rho < 100 * rho_atm` or `sqrt_detgamma > psi6threshold` (`1e5 * P_cold` in high-`psi6` branch, `100 * P_cold` otherwise; no ceiling at higher density outside high-`psi6`), recomputes `eps`, and recomputes `entropy` when `evolve_entropy` is true.
  - *Simple:* clamps `rho` and `press`, recomputes `eps` (and `entropy` if `evolve_entropy`).
  - *Tabulated:* ignores `params->evolve_temp`; clamps `(rho, Y_e, temperature)` and recomputes `press`, `eps` (and `entropy` if `evolve_entropy`), or returns `ghl_error_used_disabled_hdf5` under `GHL_DISABLE_HDF5`.
  - Runs `ghl_limit_v_and_compute_u0` only after thermodynamic updates succeed; errors do not roll back earlier field edits.
- **`ghl_limit_utilde_and_compute_v` (`limit_utilde_and_compute_v.c`):** unchecked internal helper taking valid ADM metric, finite `utU[3]`, and finite `max_Lorentz_factor >= 1`; rescales `utU` only when the factor is `< 1` (never increasing speed), writes `prims->u0` and `prims->vU`, and returns whether rescaling occurred (without certifying finiteness).

Evidence (descriptive behavior): `enforce_primitive_limits_and_compute_u0.c::ghl_enforce_primitive_limits_and_compute_u0`; corroboration: `limit_utilde_and_compute_v.c::ghl_limit_utilde_and_compute_v`.

- **Contractions** — `ghl_compute_SU_Bsq_Ssq_BdotS` computes raised `SU`, `Bsq`, `Ssq` and `BdotS` from undensitized conservatives and `BU`. It limits a local copy of `SD` using the raw total energy. For a nonzero vector with a squared norm below the normal range, `recovery_norm_squared` rescales the vector and recomputes the norm. If either squared norm rounds to zero, `BdotS` is zero. Invalid inputs or contractions give NaN outputs.

Evidence (descriptive behavior): `compute_SU_Bsq_Ssq_BdotS.c::ghl_compute_SU_Bsq_Ssq_BdotS`; corroboration: `compute_SU_Bsq_Ssq_BdotS.c::compute_contractions` and `recovery.h::recovery_norm_squared`.

- **Normalized projection** — `normalize_recovery` sets `t` to zero when `s = B²/D` rounds to zero. Palenzuela and tabulated primitive guesses also set `t` to zero when `r = S²/D²` rounds to zero. Newman energy skips `r`. Newman entropy skips normalization.

Evidence (descriptive behavior): `recovery.h::normalize_recovery`; corroboration: `compute_SU_Bsq_Ssq_BdotS.c::ghl_prepare_1D_recovery` and `tabulated_primitive_guess_helpers.c::ghl_tabulated_compute_primitive_guess_auxiliaries`.

- **Forward conversions** — `ghl_compute_conservs` (`compute_conservs.c`) and `ghl_compute_conservs_and_Tmunu` (`compute_conservs_and_Tmunu.c`, writing the ten upper-triangle `T4` components inline without calling `ghl_compute_TDNmunu`) require valid `prims->eps` and `prims->u0` and emit densitized conservatives.

Evidence (descriptive behavior): `compute_conservs.c::ghl_compute_conservs`; corroboration: `compute_conservs_and_Tmunu.c::ghl_compute_conservs_and_Tmunu`.

## Sources

- [GRHayL/include/ghl_con2prim.h](../../../GRHayL/include/ghl_con2prim.h) - limit and conversion declarations
- [GRHayL/Con2Prim/apply_conservative_limits.c](../../../GRHayL/Con2Prim/apply_conservative_limits.c) - conservative floor/momentum limits
- [GRHayL/Con2Prim/recovery.h](../../../GRHayL/Con2Prim/recovery.h) - squared norms, momentum limiting and normalized contractions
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
