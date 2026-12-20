#include "../../utils_Noble.h"

/**
 * @ingroup c2p_internal
 * @brief Runs Newton iteration with a separate budget for each invocation.
 * @details n_iter accumulates attempted iterations, including nested solves
 * and retries. Residual callbacks may set harm_aux->error to propagate a
 * failure before their outputs are used. Nonfinite outputs or iterates return
 * ghl_error_c2p_singular. A nonpositive budget performs no iterations. The
 * residual evaluation that ends each iteration also supplies the next step, so
 * funcd must return the same step, residual, derivative, and error status when
 * called again at the same x. The tabulated residual meets this to within the
 * table's temperature root-finding precision, because it warm-starts from
 * harm_aux->temp_guess. Under that contract and a validate_x that depends only on
 * its arguments, an unconverged iteration whose validated x equals x_old in every
 * component would repeat forever, so it returns ghl_error_c2p_max_iter without
 * spending the rest of the budget.
 */
ghl_error_codes_t ghl_general_newton_raphson(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict harm_aux,
      const int ndim,
      const double indep_var_in,
      double x[],
      void (*validate_x)(
            const harm_aux_vars_struct *restrict harm_aux,
            const double[],
            const double[],
            double[]),
      void (*funcd)(
            const ghl_eos_parameters *restrict,
            harm_aux_vars_struct *restrict,
            const double,
            const double[],
            double[],
            double *restrict,
            double *restrict)) {

  double dx[ndim], x_old[ndim];

  harm_aux->error = ghl_success;
  if(!isfinite(indep_var_in)) {
    return ghl_error_c2p_singular;
  }
  for(int id = 0; id < ndim; id++) {
    if(!isfinite(x[id])) {
      return ghl_error_c2p_singular;
    }
  }

  /* Start the Newton-Raphson iterations. The residual evaluation at the end of
     an iteration already provides the step for the next one. */
  bool have_step = false;
  for(int n_iter = 0; n_iter < harm_aux->max_iterations; n_iter++) {
    harm_aux->n_iter++;
    double f, df;
    if(!have_step) {
      funcd(eos, harm_aux, indep_var_in, x, dx, &f, &df);
      if(harm_aux->error != ghl_success) {
        return harm_aux->error;
      }
      if(!isfinite(f) || !isfinite(df)) {
        return ghl_error_c2p_singular;
      }
    }

    const bool two_d = validate_x == ghl_validate_2D && ndim == 2;
    const double seed = two_d && funcd != ghl_func_2D ? harm_aux->temp_guess : 0.0;
    double raw[ndim];
    for(int id = 0; id < ndim; id++) {
      if(!isfinite(dx[id])) {
        return ghl_error_c2p_singular;
      }
      raw[id] = dx[id];
      x_old[id] = x[id];
    }

    double errx = 0.0;
    for(int backstep = 0;; ++backstep) {
      const double fraction = backstep ? 0.1 * (10 - backstep) : 1.0;
      bool finite = true;
      for(int id = 0; id < ndim; ++id) {
        x[id] = x_old[id] + fraction * raw[id];
        finite &= isfinite(x[id]);
      }
      if(!finite || (two_d && (x[0] <= 0.0 || x[0] > 1e20))) {
        if(two_d && backstep < 9) {
          continue;
        }
        if(finite) {
          return ghl_error_c2p_max_iter;
        }
        return ghl_error_c2p_singular;
      }
      validate_x(harm_aux, raw, x_old, x);
      errx = 0.0;
      for(int id = 0; id < ndim; id++) {
        if(!isfinite(x[id])) {
          return ghl_error_c2p_singular;
        }
        // Only a stationary upper bound in Hybrid has a scaled residual.
        const bool capped = funcd == ghl_func_2D && id == 1 && raw[id] > 0.0
                            && x_old[id] == GHL_NOBLE_VSQ_MAX && x[id] == x_old[id];
        const double step = capped ? 0.0 : fabs(raw[id]);
        errx = fmax(errx, x[id] == 0.0 ? step : step / fabs(x[id]));
      }
      harm_aux->retryable = false;
      funcd(eos, harm_aux, indep_var_in, x, dx, &f, &df);
      if(harm_aux->error == ghl_success) {
        break;
      }
      if(!two_d || !harm_aux->retryable || backstep == 9) {
        return harm_aux->error;
      }
      harm_aux->error = ghl_success;
      harm_aux->temp_guess = seed;
    }
    if(!isfinite(f) || !isfinite(df)) {
      return ghl_error_c2p_singular;
    }
    for(int id = 0; id < ndim; id++) {
      if(!isfinite(dx[id])) {
        return ghl_error_c2p_singular;
      }
    }
    if(errx <= harm_aux->solver_tolerance && fabs(f) <= harm_aux->solver_tolerance) {
      return ghl_success;
    }

    /* Validation that returns every component to x_old makes the next iteration
       an exact repeat of this one, so the remaining budget cannot change the result. */
    bool stalled = true;
    for(int id = 0; id < ndim; id++) {
      stalled = stalled && x[id] == x_old[id];
    }
    if(stalled) {
      return ghl_error_c2p_max_iter;
    }
    have_step = true;
  }

  return ghl_error_c2p_max_iter;
}
