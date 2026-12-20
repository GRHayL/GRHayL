# Con2Prim Internal Numerics And Root-Finding

> Internal Brent root-finding, Noble Newton-Raphson convergence and velocity-limit closure, Palenzuela `evolve_temp` callbacks, Font1D cycle detection, Newman iteration counters, and archival Cerda-Duran status. · Status: confirmed
> Up: [Con2Prim](index.md)

## Summary

Con2Prim solvers rely on distinct internal numerical engines: `ghl_brent` for Palenzuela, `ghl_general_newton_raphson` for hybrid/tabulated Noble, fixed-point density iteration with Brent cycle detection for Font1D, and local iterative pressure updates for tabulated Newman1D. Each solver records `diagnostics->n_iter` with its own scope, and `con2prim_CerdaDuran3D.cc` remains unbuilt archival code.

## Detail

### Brent Root-Finder (`ghl_brent`) And Palenzuela Internal Route

- **`ghl_brent` (`roots.h`, `brent.c`):** records `routine_name` and caller bounds `a`, `b` in `roots_params` before any swap (preserving metadata on early returns), checks endpoint roots, rejects unbracketed intervals (`ghl_error_root_not_bracketed`), and rejects nonfinite bounds, residuals, or iterates (`ghl_error_c2p_singular`; width-based termination still requires a finite residual). Resets `rparams.n_iters = 0` per invocation; retries report only their own count.
- The shared `ghl_solve_Palenzuela1D` in `hybrid_Palenzuela1D.c` brackets positive `x = h W`, checks the Brent residual and reconstructs velocity with `Z = x D`. EOS density bounds affect the lookup independently of `D/W`. The entropy and prescribed-temperature closures use raw momentum and ignore energy.
- Both tabulated Palenzuela variants bound the supplied `Y_e`. With `evolve_temp` enabled they invert energy or entropy using one temperature seed per Brent attempt and may retry from `T_min`. Otherwise they require the prescribed temperature inside runtime bounds. Newman and Noble always invert temperature.

Evidence (descriptive behavior): `brent.c::ghl_brent`; corroboration: `tabulated_Palenzuela1D.c`.

### Noble Newton Loop, Validation, And Stagnation Guards

`utils_Noble.h` and `Hybrid/Noble/` implement the shared Newton engine:
- **`initialize_Noble.c`:** copies `params->con2prim_max_iterations` and `con2prim_solver_tolerance`, rejects nonfinite/nonpositive conserved density (`ghl_error_neg_rho`), and builds scalar seeds (`Noble1D_entropy2` admits finite seeds up to `max_Lorentz_factor`; older `Noble1D_entropy` keeps its historical seed ceiling).
- The Newton driver evaluates both residuals after each accepted two-dimensional trial. It reduces the step for invalid trial coordinates or a retryable domain error from the built-in tabulated EOS. Each attempt starts at the accepted point and restores its temperature seed. Other callback failures propagate.
- Both two-dimensional methods project squared velocity onto `[0, 1 - 1e-15]` while keeping the trial enthalpy density within its positive domain. The error estimate uses raw corrections. Hybrid permits a stationary upper velocity bound when the scaled residual also passes.

Evidence (descriptive behavior): `general_newton_raphson.c::ghl_general_newton_raphson`; corroboration: `validate_x.c::ghl_validate_2D`.

### Noble Closure Under Speed Limiting And Tabulated Noble2D

- **`finalize_Noble.c` & hybrid wrappers (`Hybrid/Noble/Noble1D/`, `Noble2D/`):** When ordinary hybrid Noble finalization limits velocity, it recomputes `rho = D / W_final` and enthalpy density `w = Z / W_final^2`, preserving exact `Z = rho h W_final^2` closure rather than mixing pre-limit `W` with post-limit `rho`. Near the cold-pressure boundary, subtraction amplification of roundoff in `w` can make pressure sign toolchain-sensitive and expose `ghl_error_neg_pressure`; configure a robust backup (such as `Font1D`) when marginal states must recover. `Noble1D_entropy` and `Noble1D_entropy2` (`func_rho2.c`) require `neos == 1` and `Gamma_th == Gamma_ppoly[0]`. Finalization writes `speed_limited` before the pressure check; `n_iter` and `which_routine` are written only after pressure passes.
- Tabulated Noble2D uses `h = Z/(D W)` and inverts the reconstructed enthalpy. The finalizer recomputes the Lorentz factor after velocity limiting and searches the configured temperature interval if needed. Changes in density or electron fraction, enthalpy projection and a material pressure change on switching roots set `thermodynamic_limited`. An unlimited built-in recovery must satisfy both scaled Noble equations at the returned pressure and velocity. Failed final lookups return `ghl_error_table_bisection`.

Evidence (descriptive behavior): `finalize_Noble.c`; corroboration: `tabulated_Noble2D.c`.

### Font1D, Newman1D, Diagnostics Scope, And Archival Cerda-Duran

- Font1D evaluates the analytic Hybrid cold curve at the actual density. Each inner solve checks convergence within a polytropic piece and detects cycles with geometrically spaced checkpoints. Only completed solves supply retry seeds. `n_iter` sums outer iterations across retries and remains zero on the small-momentum shortcut.
- Both Newman methods use a scaled magnetic Gram difference in the pressure cubic. The roundoff estimate for negative differences accounts for inverse metric conditioning. Tabulated entropy methods divide by `D` in mass-weighted mode and by `W` otherwise. The entropy method still requires valid energy. Aitken extrapolation retains only recent pressures. A repeating pair of pressures within roundoff of the cubic coefficient requires a forward conservative check before acceptance. The solver checks unlimited solutions against forward mass, momentum and the selected energy or entropy equation. A retry from `T_min` has its own iteration budget and `n_iter` reports the converged attempt.
- **Archival Cerda-Duran (`GRHayL/Con2Prim/Tabulated/con2prim_CerdaDuran3D.cc`):** intentionally omitted from `Tabulated/make.code.defn`, `Doxyfile`, selectors, public headers, and tests; uses obsolete non-compiling API identifiers and supplies no C++ build/link evidence.

Evidence (descriptive behavior): `hybrid_Font1D_loop.c`; corroboration: `tabulated_Newman1D_energy.c` and `con2prim_CerdaDuran3D.cc`.

## Sources

- [GRHayL/Con2Prim/roots.h](../../../GRHayL/Con2Prim/roots.h) - `fparams_struct`, `roots_params`, `ghl_brent` declaration
- [GRHayL/Con2Prim/brent.c](../../../GRHayL/Con2Prim/brent.c) - `ghl_brent` implementation
- [GRHayL/Con2Prim/utils_Noble.h](../../../GRHayL/Con2Prim/utils_Noble.h) - `harm_aux_vars_struct` and Noble helpers
- [GRHayL/Con2Prim/Hybrid/Noble/initialize_Noble.c](../../../GRHayL/Con2Prim/Hybrid/Noble/initialize_Noble.c) - Noble initialization and seed rules
- [GRHayL/Con2Prim/Hybrid/Noble/general_newton_raphson.c](../../../GRHayL/Con2Prim/Hybrid/Noble/general_newton_raphson.c) - shared Newton-Raphson engine
- [GRHayL/Con2Prim/Hybrid/Noble/validate_x.c](../../../GRHayL/Con2Prim/Hybrid/Noble/validate_x.c) - `ghl_validate_1D`, `ghl_validate_1D_entropy`, `ghl_validate_2D`
- [GRHayL/Con2Prim/Hybrid/Noble/finalize_Noble.c](../../../GRHayL/Con2Prim/Hybrid/Noble/finalize_Noble.c) - speed-limited closure `w = Z / W_final^2`
- [GRHayL/Con2Prim/Tabulated/Noble2D/tabulated_Noble2D.c](../../../GRHayL/Con2Prim/Tabulated/Noble2D/tabulated_Noble2D.c) - tabulated Noble2D solver
- [GRHayL/Con2Prim/utils_Palenzuela1D.h](../../../GRHayL/Con2Prim/utils_Palenzuela1D.h) - shared Palenzuela helper declarations
- [GRHayL/Con2Prim/Tabulated/Palenzuela1D/tabulated_Palenzuela1D.c](../../../GRHayL/Con2Prim/Tabulated/Palenzuela1D/tabulated_Palenzuela1D.c) - tabulated thermodynamics and final forward lookup
- [GRHayL/Con2Prim/Hybrid/Palenzuela1D/hybrid_Palenzuela1D.c](../../../GRHayL/Con2Prim/Hybrid/Palenzuela1D/hybrid_Palenzuela1D.c) - shared Brent solve and Hybrid or Simple thermodynamics
- [GRHayL/Con2Prim/Hybrid/Font1D/hybrid_Font1D_loop.c](../../../GRHayL/Con2Prim/Hybrid/Font1D/hybrid_Font1D_loop.c) - Font1D inner density loop and cycle detection
- [GRHayL/Con2Prim/Tabulated/Newman1D/tabulated_Newman1D_energy.c](../../../GRHayL/Con2Prim/Tabulated/Newman1D/tabulated_Newman1D_energy.c) - Newman1D pressure iteration and `n_iter`
- [GRHayL/Con2Prim/Tabulated/con2prim_CerdaDuran3D.cc](../../../GRHayL/Con2Prim/Tabulated/con2prim_CerdaDuran3D.cc) - unbuilt archival reference

## See Also

- Depends on: [Solver Matrix](solver-matrix.md)
- Depends on: [Recovery Flow](recovery-flow.md)
- Validated by: [Con2Prim Tests And Reference Data](tests-and-reference-data.md)
