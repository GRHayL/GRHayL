#include "../../utils_Palenzuela1D.h"

// Both EOS families use x = h W and Z = x D, even for a bounded EOS lookup.
static double
froot(double x,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_conservative_quantities *restrict cons,
      fparams_struct *restrict f,
      ghl_primitive_quantities *restrict p) {
  if(!isfinite(x) || x <= 0.0 || !isfinite(x + f->s)) {
    return NAN;
  }
  const double v2 = (f->r + (2.0 * x + f->s) * SQR(f->t / x)) / (x + f->s) / (x + f->s);
  if(!isfinite(v2) || v2 < 0.0) {
    return NAN;
  }
  f->W = 1.0 / sqrt(fmax(1.0 - v2, params->inv_sq_max_Lorentz_factor));
  p->rho = cons->rho / f->W;
  if(!isfinite(p->rho) || p->rho <= 0.0) {
    return NAN;
  }
  f->projected = false;
  f->thermodynamics(x, eos, cons, f, p);
  if(f->eos_error || !isfinite(p->eps) || !isfinite(p->press) || p->press < 0.0) {
    return NAN;
  }
  return x - (1.0 + p->eps + p->press / p->rho) * f->W;
}

static ghl_error_codes_t solve_bracket(
      const ghl_parameters *params,
      const ghl_eos_parameters *eos,
      const ghl_conservative_quantities *cons,
      fparams_struct *f,
      ghl_primitive_quantities *p,
      roots_params *roots) {
  const bool energy = f->closure == ghl_palenzuela_energy;
  const double lower = eos->eos_type == ghl_eos_tabulated ? 1.0 + eos->eps_min : 1.0;
  const double start = lower > 0.0 ? lower : 1.0;
  double a = energy ? fmax(start, 1.0 + f->q - f->s) : start;
  const double upper = energy ? 2.0 * (1.0 + f->q) - f->s : DBL_MAX;
  double b = energy ? fmax(upper, a) : 2.0 * start;

  if(f->closure == ghl_palenzuela_entropy && eos->eos_type == ghl_eos_hybrid) {
    // For a single Gamma, h increases with rho up to rho=D.
    const double gm1 = eos->Gamma_th - 1.0;
    const double K = fmax(eos->K_ppoly[0], cons->entropy / cons->rho);
    const double h
          = 1.0
            + eos->Gamma_th / gm1 * K * (gm1 == 1.0 ? cons->rho : pow(cons->rho, gm1));
    const double bound = hypot(h, sqrt(f->r)) * (1.0 + 32 * DBL_EPSILON);
    if(isfinite(bound)) {
      b = bound;
    }
  }

  // Usually the first bracket works. Do not repeat either endpoint on this path.
  f->eos_error = ghl_success;
  ghl_error_codes_t error = ghl_brent(froot, params, eos, cons, f, p, a, b, roots);
  if(!error) {
    return ghl_success;
  }
  if(roots->n_iters != 0) {
    return f->eos_error ? f->eos_error : error;
  }

  // A high-side inverse miss can exclude a trial without excluding the root.
  // Search toward the valid part of the ray, keeping the first EOS error.
  ghl_error_codes_t cause = f->eos_error;
  double left = 0.0, right = 0.0;
  // Keep the physical energy interval when it is available. Otherwise grow
  // a positive bracket geometrically, bisecting past invalid EOS endpoints.
  double probe = a;
  double invalid_low = 0.0, invalid_high = 0.0;
  for(int k = 0; k < 64; ++k) {
    const double previous = probe;
    f->eos_error = ghl_success;
    const double residual = froot(probe, params, eos, cons, f, p);
    if(!isfinite(residual)) {
      if(!cause) {
        cause = f->eos_error;
      }
      if(left > 0.0) {
        invalid_high = probe;
        probe = left + 0.5 * (invalid_high - left);
      }
      else if(right > 0.0) {
        invalid_low = probe;
        probe = invalid_low + 0.5 * (right - invalid_low);
      }
      else {
        invalid_low = probe;
        if(probe >= upper) {
          break;
        }
        probe = fmin(2.0 * probe, upper);
      }
    }
    else {
      if(residual == 0.0) {
        roots->root = probe;
        roots->n_iters = 0;
        return ghl_success;
      }
      if(residual < 0.0) {
        left = probe;
      }
      else {
        right = probe;
      }
      if(left > 0.0 && right > 0.0) {
        error = ghl_brent(froot, params, eos, cons, f, p, left, right, roots);
        return f->eos_error ? f->eos_error : error;
      }
      if(left > 0.0) {
        if(left >= upper) {
          break;
        }
        probe = invalid_high > left ? left + 0.5 * (invalid_high - left)
                                    : fmin(2.0 * left, upper);
      }
      else if(invalid_low > 0.0) {
        probe = invalid_low + 0.5 * (right - invalid_low);
      }
      else if(right > lower) {
        probe = fmax(lower, 0.5 * right);
      }
      else {
        break;
      }
    }
    if(!isfinite(probe) || probe == previous || probe == left || probe == right) {
      break;
    }
  }
  return cause ? cause : ghl_error_root_not_bracketed;
}

ghl_error_codes_t ghl_solve_Palenzuela1D(
      fparams_struct *restrict f,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_conservative_quantities *restrict cons,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {
  diagnostics->speed_limited = false;
  ghl_conservative_quantities local = *cons;
  ghl_tabulated_primitive_guess_aux aux;
  ghl_error_codes_t error = ghl_prepare_1D_conservatives(
        eos, metric, prims, f->closure == ghl_palenzuela_energy, &local, &aux,
        diagnostics);
  if(error) {
    return error;
  }
  if(f->closure == ghl_palenzuela_entropy && !isfinite(cons->entropy)) {
    return ghl_error_c2p_singular;
  }
  f->q = aux.q;
  f->r = aux.r;
  f->s = aux.s;
  f->t = aux.t;
  roots_params roots = { .tol = 1e-15, .max_iters = 300 };
  error = solve_bracket(params, eos, &local, f, prims, &roots);
#ifndef GHL_DISABLE_HDF5
  if(error && eos->eos_type == ghl_eos_tabulated
     && f->closure != ghl_palenzuela_fixed_T
     && (f->temperature_seed != eos->T_min
         || !ghl_builtin_1D_inversion(f->closure == ghl_palenzuela_entropy, false))) {
    f->temperature_seed = eos->T_min;
    error = solve_bracket(params, eos, &local, f, prims, &roots);
  }
#endif
  if(error) {
    return error;
  }
  diagnostics->n_iter = roots.n_iters;
  const double x = roots.root;
  const double residual = froot(x, params, eos, &local, f, prims);
  if(f->eos_error) {
    return f->eos_error;
  }
  // A sign jump is not a root. W amplifies the final step by up to W^2.
  const double scale = fmax(1.0, x);
  const double tol
        = 128.0 * DBL_EPSILON * f->W * f->W
          + (eos->eos_type == ghl_eos_tabulated ? eos->root_finding_precision : 0.0);
  if(!isfinite(residual) || fabs(residual) > tol * scale) {
    return ghl_error_c2p_singular;
  }
  // Clamping density inside an entropy trial can introduce an extraneous
  // root that changes mass even though the input admits a physical density.
  if(f->closure == ghl_palenzuela_entropy && eos->eos_type == ghl_eos_tabulated
     && ((cons->rho >= eos->rho_min
          && cons->rho / f->W < eos->rho_min * (1.0 - 128 * DBL_EPSILON))
         || (cons->rho / params->max_Lorentz_factor <= eos->rho_max
             && cons->rho / f->W > eos->rho_max * (1.0 + 128 * DBL_EPSILON)))) {
    return ghl_error_root_not_bracketed;
  }
  // A value on the capped W plateau need not solve the momentum equation.
  if(f->closure != ghl_palenzuela_energy && f->W >= params->max_Lorentz_factor
     && (f->r + (2 * x + f->s) * SQR(f->t / x)) / (x + f->s) / (x + f->s) >= 1.0) {
    return ghl_error_invalid_utsq;
  }
  const double Z = x * cons->rho;
  if(!isfinite(Z + aux.B_squared) || Z <= 0.0) {
    return ghl_error_invalid_Z;
  }
  double u[3];
  for(int i = 0; i < 3; ++i) {
    u[i] = f->W * ((aux.SU[i] + (aux.BdotS / Z) * prims->BU[i]) / (Z + aux.B_squared));
  }
  error = ghl_limit_utilde_and_compute_v_checked(
        params, metric, u, prims, &diagnostics->speed_limited);
  if(error) {
    return error;
  }
  const double W = metric->lapse * prims->u0;
  if(fabs(W - f->W) > 128.0 * DBL_EPSILON * f->W * f->W * f->W) {
    return ghl_error_invalid_utsq;
  }
  if(diagnostics->speed_limited) {
    f->W = W;
    prims->rho = cons->rho / W;
    f->projected = false;
    f->thermodynamics(x, eos, &local, f, prims);
    if(f->eos_error) {
      return f->eos_error;
    }
  }
  return ghl_success;
}

static void hybrid_thermodynamics(
      double x,
      const ghl_eos_parameters *eos,
      const ghl_conservative_quantities *cons,
      fparams_struct *f,
      ghl_primitive_quantities *p) {
  const double gm1_rho = (eos->Gamma_th - 1.0) * p->rho;
  double Pc = 0.0, ec = 0.0;
  if(eos->eos_type == ghl_eos_hybrid) {
    ghl_recovery_cold_curve(eos, p->rho, &Pc, &ec);
  }
  if(f->closure == ghl_palenzuela_energy) {
    p->eps = ghl_palenzuela_eps(x, f->W, f->q, f->r, f->s, f->t);
    p->press = Pc + (p->eps - ec) * gm1_rho;
  }
  else {
    p->press = cons->entropy / f->W
               * (eos->Gamma_th == 2.0 ? p->rho : pow(p->rho, eos->Gamma_th - 1.0));
  }
  if(!isfinite(p->press)) {
    f->eos_error = ghl_error_c2p_singular;
    return;
  }
  const double pressure = p->press;
  if(eos->eos_type == ghl_eos_simple) {
    p->press = ghl_clamp(pressure, eos->press_min, eos->press_max);
  }
  else if(p->press < Pc) {
    p->press = Pc;
  }
  f->projected = p->press != pressure;
  p->eps = ec + (p->press - Pc) / gm1_rho;
}

ghl_error_codes_t ghl_hybrid_Palenzuela1D(
      ghl_palenzuela_closure closure,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_conservative_quantities *restrict cons,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {
  if(closure == ghl_palenzuela_entropy
     && (eos->neos != 1 || eos->Gamma_th != eos->Gamma_ppoly[0]
         || eos->Gamma_th <= 1.0)) {
    return ghl_error_invalid_eos_parameters;
  }
  fparams_struct f = { .closure = closure, .thermodynamics = hybrid_thermodynamics };
  ghl_primitive_quantities p = *prims;
  ghl_error_codes_t error
        = ghl_solve_Palenzuela1D(&f, params, eos, metric, cons, &p, diagnostics);
  if(error) {
    return error;
  }
  if(eos->eos_type == ghl_eos_simple && (p.rho < eos->rho_min || p.rho > eos->rho_max)) {
    return ghl_error_c2p_singular;
  }
  p.entropy = ghl_hybrid_compute_entropy_function(eos, p.rho, p.press);
  if(!isfinite(p.entropy) || !isfinite(p.eps)) {
    return ghl_error_c2p_singular;
  }
  diagnostics->thermodynamic_limited = f.projected;
  *prims = p;
  return ghl_success;
}
