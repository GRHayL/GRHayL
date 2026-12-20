#include "../../utils_Palenzuela1D.h"

static void tabulated_thermodynamics(
      double x,
      const ghl_eos_parameters *eos,
      const ghl_conservative_quantities *cons,
      fparams_struct *f,
      ghl_primitive_quantities *p) {
  const double rho = p->rho;
  // Every evaluation in one Brent attempt starts on the same temperature branch.
  p->Y_e = f->Y_e;
  p->temperature = f->temperature_seed;
  if(f->closure == ghl_palenzuela_fixed_T) {
    ghl_tabulated_enforce_bounds_rho_Ye_T(eos, &p->rho, &p->Y_e, &p->temperature);
    f->eos_error = ghl_tabulated_compute_P_eps_from_T(
          eos, p->rho, p->Y_e, p->temperature, &p->press, &p->eps);
  }
  else if(f->closure == ghl_palenzuela_entropy) {
    p->entropy = f->target = cons->entropy / (eos->use_mass_weighted_entropy ? cons->rho : f->W);
    ghl_tabulated_enforce_bounds_rho_Ye_S(eos, &p->rho, &p->Y_e, &p->entropy);
    f->projected = p->entropy != f->target;
    f->eos_error = ghl_tabulated_compute_P_eps_T_from_S(
          eos, p->rho, p->Y_e, p->entropy, &p->press, &p->eps, &p->temperature);
  }
  else {
    p->eps = f->target = ghl_palenzuela_eps(x, f->W, f->q, f->r, f->s, f->t);
    if(!isfinite(p->eps)) {
      f->eos_error = ghl_error_c2p_singular;
      return;
    }
    ghl_tabulated_enforce_bounds_rho_Ye_eps(eos, &p->rho, &p->Y_e, &p->eps);
    f->projected = p->eps != f->target;
    f->eos_error = ghl_tabulated_compute_P_T_from_eps(
          eos, p->rho, p->Y_e, p->eps, &p->press, &p->temperature);
  }
  f->projected |= p->rho != rho || p->Y_e != f->Y_e;
}

// Re-evaluate all thermodynamics at the accepted, bounded point. Distinguish
// an exact endpoint root from saturation below the cold end of the table.
ghl_error_codes_t ghl_finish_tabulated_1D(
      const ghl_eos_parameters *eos,
      ghl_palenzuela_closure closure,
      double target,
      ghl_primitive_quantities *p,
      bool *projected) {
  const double T = p->temperature;
  if(!isfinite(T) || T <= 0.0) {
    return ghl_error_c2p_singular;
  }
  ghl_tabulated_enforce_bounds_rho_Ye_T(eos, &p->rho, &p->Y_e, &p->temperature);
  *projected |= T != p->temperature;
  ghl_error_codes_t error = ghl_tabulated_compute_P_eps_S_from_T(
        eos, p->rho, p->Y_e, p->temperature, &p->press, &p->eps, &p->entropy);
  if(error) {
    return error;
  }
  if(!isfinite(p->press) || p->press < 0.0 || !isfinite(p->eps) || !isfinite(p->entropy)
     || !isfinite(1.0 + p->eps + p->press / p->rho)
     || 1.0 + p->eps + p->press / p->rho <= 0.0) {
    return ghl_error_c2p_singular;
  }
  if(closure != ghl_palenzuela_fixed_T && !*projected) {
    const bool entropy = closure == ghl_palenzuela_entropy;
    const double scale
          = entropy ? fmax(1.0, fabs(target)) : fabs(target + eos->energy_shift);
    const double tol = eos->root_finding_precision * scale
                       + 64.0 * DBL_EPSILON * (fabs(target) + scale);
    const double delta = (entropy ? p->entropy : p->eps) - target;
    if(fabs(delta) > tol) {
      if(delta > 0.0 && T <= eos->table_T_min * (1.0 + 32.0 * DBL_EPSILON)) {
        *projected = true;
      }
      else {
        return ghl_error_table_bisection;
      }
    }
  }
  return ghl_success;
}

ghl_error_codes_t ghl_tabulated_Palenzuela1D(
      ghl_palenzuela_closure closure,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_conservative_quantities *restrict cons,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {
  if(!isfinite(cons->rho) || cons->rho <= 0.0) {
    return ghl_error_neg_rho;
  }
  if(!isfinite(prims->Y_e)) {
    return ghl_error_c2p_singular;
  }
  const double T = prims->temperature;
  if(!params->evolve_temp) {
    if(!isfinite(T) || T <= 0.0 || T < eos->T_min || T > eos->T_max) {
      return ghl_error_invalid_eos_parameters;
    }
    closure = ghl_palenzuela_fixed_T;
  }
  fparams_struct f = { .closure = closure,
                       .thermodynamics = tabulated_thermodynamics,
                       .temperature_seed = isfinite(T) && T > 0.0 ? T : eos->T_max,
                       .Y_e = prims->Y_e };
  ghl_primitive_quantities p = *prims;
  ghl_error_codes_t error
        = ghl_solve_Palenzuela1D(&f, params, eos, metric, cons, &p, diagnostics);
  if(error) {
    return error;
  }
  // A hot branch outside the permitted interval gives a different
  // pressure after clipping and cannot solve the entropy equation.
  if(closure == ghl_palenzuela_entropy
     && p.temperature > eos->T_max * (1.0 + eos->root_finding_precision)) {
    return ghl_error_table_max_T;
  }
  error = ghl_finish_tabulated_1D(
        eos, closure, f.target, &p, &f.projected);
  if(error) {
    return error;
  }
  diagnostics->thermodynamic_limited = f.projected;
  *prims = p;
  return ghl_success;
}
