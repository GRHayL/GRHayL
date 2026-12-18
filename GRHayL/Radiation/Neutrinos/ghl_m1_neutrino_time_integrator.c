#include "ghl_m1_neutrino_time_integrator.h"
#include "../ghl_m1_utils.h"
#include "ghl_m1_dense_solver.h"
#include "ghl_m1_neutrino_implicit.h"
#include <float.h>
#include <limits.h>
#include <string.h>

typedef struct {
  const ghl_m1_parameters *params;
  const ghl_metric_quantities *metric;
  const ghl_primitive_quantities *prims;
  const ghl_m1_neutrino_rates *rates;
  ghl_m1_time_integrator_diagnostics *diagnostics;
} time_context;

static ghl_error_codes_t admissible(const time_context *c, const double U[4]) {
  ghl_m1_rad_state state;
  ghl_error_codes_t error = ghl_m1_neutrino_build_trial_state(c->metric, U, &state);
  if(error != ghl_success) {
    return error;
  }
  return ghl_m1_neutrino_check_trial_admissibility(c->params, c->metric, &state);
}

static ghl_error_codes_t
stage(const time_context *c, double h, const double base[4], double out[4]) {
  ghl_error_codes_t error = admissible(c, base);
  if(error != ghl_success) {
    return error;
  }
  ghl_m1_newton_diagnostics d = { 0 };
  bool fallback = false;
  error = ghl_m1_neutrino_attempt_EF_newton_step(
        c->params, c->metric, c->prims, c->rates, h, base, out, &d, &fallback);
  c->diagnostics->projection_observed |= d.used_projection;
  c->diagnostics->closure_fallback_observed |= fallback;
  if(d.iterations > 0) {
    if(ULLONG_MAX - c->diagnostics->newton_iterations < (unsigned int)d.iterations) {
      return ghl_error_m1_implicit_solve_failure;
    }
    c->diagnostics->newton_iterations += (unsigned int)d.iterations;
  }
  if(fallback) {
    return ghl_error_m1_implicit_admissibility;
  }
  if(error != ghl_success) {
    return error;
  }
  return admissible(c, out);
}

static ghl_error_codes_t method_step(
      const time_context *c,
      ghl_m1_time_integrator_method_t method,
      double h,
      const double in[4],
      double out[4]) {
  if(method == ghl_m1_time_integrator_backward_euler) {
    return stage(c, h, in, out);
  }
  const double gamma = 1.0 - 1.0 / sqrt(2.0);
  const double stage_h = gamma * h;
  if(!(stage_h > 0.0)) {
    return ghl_error_m1_implicit_solve_failure;
  }
  double first[4], base[4], residual[4];
  ghl_error_codes_t error = stage(c, stage_h, in, first);
  if(error != ghl_success) {
    return error;
  }
  // With base=trial, residual=-stage_h*f(trial). Use the actual source,
  // not first-in, which would include the nonlinear solve error.
  bool fallback = false;
  error = ghl_m1_neutrino_compute_implicit_residual_with_base_diagnostics(
        c->params, c->metric, c->prims, c->rates, stage_h, first, first, &fallback,
        residual);
  c->diagnostics->closure_fallback_observed |= fallback;
  if(fallback) {
    return ghl_error_m1_implicit_admissibility;
  }
  if(error != ghl_success) {
    return error;
  }
  for(int i = 0; i < 4; ++i) {
    base[i] = in[i] - ((1.0 - gamma) / gamma) * residual[i];
  }
  return stage(c, stage_h, base, out);
}

ghl_error_codes_t ghl_m1_time_integrator_evolve_EF(
      const ghl_m1_parameters *m1_params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims_frozen,
      const ghl_m1_neutrino_rates *rates,
      double dt,
      const double U_in[4],
      double U_out[4],
      const ghl_m1_time_integrator_controls *controls,
      ghl_m1_time_integrator_diagnostics *diagnostics) {
  if(diagnostics != NULL) {
    *diagnostics = (ghl_m1_time_integrator_diagnostics){ 0 };
  }
  if(m1_params == NULL || metric == NULL || prims_frozen == NULL || rates == NULL
     || U_in == NULL || U_out == NULL || controls == NULL || diagnostics == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(dt) || dt < 0.0
     || (controls->method != ghl_m1_time_integrator_backward_euler
         && controls->method != ghl_m1_time_integrator_sdirk2)
     || !isfinite(controls->relative_tolerance) || controls->relative_tolerance <= 0.0
     || !isfinite(controls->absolute_tolerance) || controls->absolute_tolerance < 0.0
     || !isfinite(controls->min_substep_fraction)
     || controls->min_substep_fraction <= 0.0 || controls->min_substep_fraction > 1.0
     || controls->max_step_attempts == 0) {
    return ghl_error_m1_invalid_state;
  }
  if(ghl_m1_pair_number_active(rates) || ghl_m1_pair_energy_active(rates)) {
    return ghl_error_m1_microphysics_failure;
  }
  // Checked boundary validates geometry, state, rates and the initial
  // closure/source model, even for zero duration.
  double residual[4];
  bool fallback = false;
  ghl_error_codes_t error
        = ghl_m1_neutrino_compute_implicit_residual_with_base_diagnostics(
              m1_params, metric, prims_frozen, rates, 0.0, U_in, U_in, &fallback,
              residual);
  diagnostics->closure_fallback_observed = fallback;
  if(fallback) {
    return ghl_error_m1_implicit_admissibility;
  }
  if(error != ghl_success) {
    return error;
  }
  double current[4];
  memcpy(current, U_in, sizeof current);
  const time_context context = { m1_params, metric, prims_frozen, rates, diagnostics };
  // Dyadic fractions avoid a spurious tiny remainder after, for example,
  // eight rounded increments of .1/8 have completed the requested interval.
  double completed_fraction = 0.0, fraction = 1.0;
  const double divisor
        = controls->method == ghl_m1_time_integrator_backward_euler ? 1.0 : 3.0;
  while(dt > 0.0 && completed_fraction < 1.0) {
    if(diagnostics->attempted_steps == controls->max_step_attempts) {
      return ghl_error_m1_implicit_solve_failure;
    }
    const double remaining = 1.0 - completed_fraction;
#if FLT_RADIX != 2
    fraction = fmin(fraction, remaining);
    if(fraction < controls->min_substep_fraction) {
      return ghl_error_m1_implicit_solve_failure;
    }
#endif
    // In binary arithmetic completed_fraction is a multiple of fraction.
    // Halving preserves that invariant, so any nonzero remainder is at
    // least fraction. The retry below checks the minimum before halving.
    const double h = dt * fraction;
    if(!(h > 0.0) || !(completed_fraction + fraction > completed_fraction)) {
      return ghl_error_m1_implicit_solve_failure;
    }
    ++diagnostics->attempted_steps;
    double full[4], half[4], fine[4];
    error = method_step(&context, controls->method, h, current, full);
    if(error == ghl_success && h / 2.0 > 0.0) {
      error = method_step(&context, controls->method, h / 2.0, current, half);
    }
    else if(error == ghl_success) {
      error = ghl_error_m1_implicit_solve_failure;
    }
    if(error == ghl_success) {
      error = method_step(&context, controls->method, h / 2.0, half, fine);
    }
    long double estimate = 0.0L;
    if(error == ghl_success) {
      for(int i = 0; i < 4; ++i) {
        const long double scale = (long double)controls->absolute_tolerance
                                  + (long double)controls->relative_tolerance
                                          * fmax(fabs(current[i]), fabs(fine[i]));
        const long double difference = fabsl((long double)fine[i] - full[i]) / divisor;
        // Successful stages are finite. The product of two doubles plus a
        // double fits when long double has this much exponent range.
#if LDBL_MAX_EXP <= 2 * DBL_MAX_EXP + 1
        if(!isfinite(scale) || !isfinite(difference)) {
          return ghl_error_m1_invalid_state;
        }
#endif
        const long double ratio = scale > 0.0L ? difference / scale
                                               : (difference == 0.0L ? 0.0L : INFINITY);
        estimate = fmaxl(estimate, ratio);
      }
    }
    if(error == ghl_success && estimate <= 1.0L) {
      ++diagnostics->accepted_steps;
      diagnostics->largest_accepted_error
            = fmax(diagnostics->largest_accepted_error, (double)estimate);
      // Step fractions only stay the same or decrease.
      diagnostics->smallest_accepted_step = fraction;
      completed_fraction = fraction == remaining ? 1.0 : completed_fraction + fraction;
      memcpy(current, fine, sizeof current);
      continue;
    }
    ++diagnostics->rejected_steps;
    if(diagnostics->closure_fallback_observed) {
      return ghl_error_m1_implicit_admissibility;
    }
    if(error != ghl_success && !ghl_m1_schedule_error_allows_retry(error)) {
      return error;
    }
    if(fraction / 2.0 < controls->min_substep_fraction) {
      return error == ghl_success ? ghl_error_m1_implicit_solve_failure : error;
    }
    fraction /= 2.0;
  }
  memcpy(U_out, current, sizeof current);
  return ghl_success;
}

/*
 * Complete source stages share the E/F solver above. Number reactions are
 * triangular at frozen grey rates: Gamma_N depends on E/F, not on N.
 */
typedef struct {
  double U[4], N, N_tail;
} source_state;

/*
 * Retain sub-ulp changes until writing the result. Otherwise a near-equilibrium
 * source sees the same rounded N at every stage and integrates a constant
 * imbalance rather than the intended relaxation, even when L is accumulated
 * accurately. TwoSum uses binary64 only; no extended-precision dependency.
 */
static void source_number_add(source_state *s, double increment) {
  const ghl_m1_compensated_pair sum = ghl_m1_compensated_sum(s->N, increment);
  const double tail = sum.lo + s->N_tail;
  s->N = sum.hi + tail;
  s->N_tail = tail - (s->N - sum.hi);
}

/*
 * Keep a common power of two outside eta_N - kappa_a_N * n until the
 * timestep is applied. A tiny opacity times n can round to zero even at
 * unit optical depth. Only scale rates up, preserving the large-rate
 * overflow checks and the compensated N/Gamma correction near equilibrium.
 */
typedef struct {
  double value;
  int exponent;
} number_source;

static number_source source_number_imbalance(
      const ghl_m1_neutrino_rates *rates,
      const source_state *s,
      double Gamma_N) {
  int exponent;
  frexp(fmax(rates->eta_N, rates->kappa_a_N), &exponent);
  if(exponent > 0) {
    exponent = 0;
  }
  const double kappa = scalbn(rates->kappa_a_N, -exponent);
  const double eta = scalbn(rates->eta_N, -exponent);
  const double n = s->N / Gamma_N;
  const double tail = (fma(-n, Gamma_N, s->N) + s->N_tail) / Gamma_N;
  return (number_source){ fma(-kappa, tail, fma(-kappa, n, eta)), exponent };
}

static double source_number_product(number_source source, double factor) {
  if(source.exponent == 0) {
    return source.value * factor;
  }
  int es, ef;
  const double product = frexp(source.value, &es) * frexp(factor, &ef);
  return scalbn(product, es + ef + source.exponent);
}

static ghl_m1_neutrino_state
source_undensitize(const time_context *c, const source_state *s) {
  const double volume = c->metric->sqrt_detgamma;
  return (ghl_m1_neutrino_state){ .E = s->U[0] / volume,
                                  .F = { s->U[1] / volume, s->U[2] / volume,
                                         s->U[3] / volume },
                                  .N = s->N };
}

/*
 * The initial residual check and stage() already check the densitized
 * E/F trial state. Check the closure of the divided E/F state here, since
 * division can round differently from multiplication by the reciprocal.
 */
static ghl_error_codes_t source_current(
      const time_context *c,
      const ghl_m1_neutrino_parameters *nu,
      const source_state *s,
      ghl_m1_neutrino_current *current,
      ghl_m1_closure *closure,
      double V[3],
      double VD[3],
      double *W) {
  const ghl_m1_neutrino_state state = source_undensitize(c, s);
  const ghl_m1_rad_state rad
        = { .E = state.E, .F = { state.F[0], state.F[1], state.F[2] } };
  const ghl_error_codes_t error = ghl_m1_compute_closure_with_primitives(
        c->params, c->metric, c->prims, &rad, closure);
  if(error != ghl_success) {
    return error;
  }
  if(closure->solve_status == ghl_m1_closure_solve_endpoint_fallback
     || closure->solve_status == ghl_m1_closure_solve_iteration_exhausted) {
    c->diagnostics->closure_fallback_observed = true;
    return ghl_error_m1_implicit_admissibility;
  }
  return ghl_m1_neutrino_derive_current_with_velocity(
        c->params, nu, c->metric, c->prims, &state, closure, current, NULL, V, VD, W);
}

static ghl_error_codes_t source_endpoint(
      const time_context *c,
      const ghl_m1_neutrino_parameters *nu,
      const source_state *s) {
  ghl_m1_neutrino_current current;
  double V[3], VD[3], W;
  ghl_m1_closure closure;
  ghl_error_codes_t error = source_current(c, nu, s, &current, &closure, V, VD, &W);
  if(error != ghl_success) {
    return error;
  }
  const ghl_m1_neutrino_state state = source_undensitize(c, s);
  return ghl_m1_neutrino_check_EN_bounds(&state, nu, &current);
}

static ghl_error_codes_t source_stage(
      const time_context *c,
      const ghl_m1_neutrino_parameters *nu,
      double h,
      const source_state *base,
      source_state *out,
      double *number_delta) {
  // Shifted SDIRK bases, like shifted E/F bases, must be admissible. Bounds
  // on the mean energy belong to physical stage endpoints, not shifted bases.
  if(!isfinite(base->N) || base->N < nu->N_floor) {
    return ghl_error_m1_implicit_admissibility;
  }
  ghl_error_codes_t error = stage(c, h, base->U, out->U);
  if(error != ghl_success) {
    return error;
  }
  out->N = base->N;
  out->N_tail = base->N_tail;
  ghl_m1_neutrino_current current;
  double V[3], VD[3], W;
  ghl_m1_closure closure;
  error = source_current(c, nu, out, &current, &closure, V, VD, &W);
  if(error != ghl_success) {
    return c->diagnostics->closure_fallback_observed
                 ? error
                 : ghl_error_m1_implicit_admissibility;
  }
  const double h_alpha = c->metric->lapse * h;
  const double denominator
        = 1.0
          + ghl_m1_scaled_product_ratio(
                h_alpha, c->rates->kappa_a_N, 1., current.Gamma_N, false);
  // The increment also supplies h*f_N(stage) for SDIRK and physical exchange.
  const number_source source = source_number_imbalance(c->rates, base, current.Gamma_N);
  *number_delta = source_number_product(source, h_alpha / denominator);
  source_number_add(out, *number_delta);
  /*
   * Under strong damping the small retained endpoint must not be obtained
   * by subtracting an almost equal decrement from base.N. Reuse the shared
   * scaled BE quotient, retaining the small source-based exchange whenever
   * its intermediates remain representable.
   */
  if(!isfinite(denominator) || !isfinite(*number_delta) || !isfinite(out->N)
     || (denominator > 2.0 && fabs(*number_delta) > base->N / 2.0)) {
    error = ghl_m1_update_neutrino_number_backward_euler(
          nu, c->rates, h_alpha, current.Gamma_N, base->N, &out->N);
    if(error != ghl_success) {
      return ghl_error_m1_implicit_admissibility;
    }
    out->N_tail = 0.0;
    source_number_add(out, base->N_tail / denominator);
    if(!isfinite(denominator) || !isfinite(*number_delta)) {
      *number_delta = out->N - base->N;
    }
  }
  // The current builder below rejects nonfinite N and enforces N_floor.
  // On success the replacement delta above is a difference of finite
  // nonnegative numbers, while the original delta already passed isfinite.
  /*
   * E/F is unchanged by the number solve. The checked current retains the
   * original J,Hn,H^i, so reuse those moments instead of solving closure and
   * transforming them again. Rebuild the NUMBER-dependent current: N/Gamma,
   * zero-N normalization, flux range, floors and transport checks still apply.
   */
  const ghl_m1_comoving moments
        = { .J = current.J,
            .Hn = current.h_n,
            .HU = { current.HU[0], current.HU[1], current.HU[2] } };
  const ghl_m1_neutrino_state state = source_undensitize(c, out);
  error = ghl_m1_neutrino_build_current_with_pressure(
        c->prims, c->metric, nu, &state, &moments, &closure, V, W, &current);
  if(error == ghl_success) {
    error = ghl_m1_neutrino_check_EN_bounds(&state, nu, &current);
  }
  return error == ghl_success ? error : ghl_error_m1_implicit_admissibility;
}

static ghl_error_codes_t source_method_step(
      const time_context *c,
      const ghl_m1_neutrino_parameters *nu,
      ghl_m1_time_integrator_method_t method,
      double h,
      const source_state *in,
      source_state *out,
      double *lepton_delta) {
  double delta;
  if(method == ghl_m1_time_integrator_backward_euler) {
    const ghl_error_codes_t error = source_stage(c, nu, h, in, out, &delta);
    if(error == ghl_success) {
      *lepton_delta = c->rates->lepton_weight * delta;
    }
    return error;
  }
  const double gamma = 1.0 - 1.0 / sqrt(2.0);
  const double stage_h = gamma * h;
  if(!(stage_h > 0.0)) {
    return ghl_error_m1_implicit_solve_failure;
  }
  source_state first, base;
  ghl_error_codes_t error = source_stage(c, nu, stage_h, in, &first, &delta);
  if(error != ghl_success) {
    return error;
  }
  double residual[4];
  bool fallback = false;
  error = ghl_m1_neutrino_compute_implicit_residual_with_base_diagnostics(
        c->params, c->metric, c->prims, c->rates, stage_h, first.U, first.U, &fallback,
        residual);
  c->diagnostics->closure_fallback_observed |= fallback;
  if(fallback) {
    return ghl_error_m1_implicit_admissibility;
  }
  if(error != ghl_success) {
    return error;
  }
  const double off_diagonal = (1.0 - gamma) / gamma;
  for(int i = 0; i < 4; ++i) {
    base.U[i] = in->U[i] - off_diagonal * residual[i];
  }
  const double first_delta = off_diagonal * delta;
  base.N = in->N;
  base.N_tail = in->N_tail;
  source_number_add(&base, first_delta);
  error = source_stage(c, nu, stage_h, &base, out, &delta);
  // For validated single-species electron rates, ALL number reactions are
  // charged current; heavy flavor carries none. The same tableau-weighted
  // increment is therefore the CC quadrature, without endpoint cancellation.
  if(error == ghl_success) {
    *lepton_delta = c->rates->lepton_weight * (first_delta + delta);
  }
  return error;
}

long double ghl_m1_source_error_ratio(
      double fine,
      double coarse,
      double initial,
      double atol,
      double rtol,
      double divisor,
      long double tail_difference) {
  const long double scale
        = (long double)atol + (long double)rtol * fmax(fabs(initial), fabs(fine));
  const long double difference
        = fabsl(((long double)fine - coarse) + tail_difference) / divisor;
  if(!isfinite(difference)) {
    return INFINITY;
  }
  // The state inputs are finite. For lepton exchange, initial is coarse
  // and a finite difference also establishes finite fine and coarse.
#if LDBL_MAX_EXP <= 2 * DBL_MAX_EXP + 1
  if(!isfinite(scale)) {
    return INFINITY;
  }
#endif
  return scale > 0.0L ? difference / scale : (difference == 0.0L ? 0.0L : INFINITY);
}

/*
 * Differentiate the thin/thick spatial pressure construction with the
 * mixing weight held fixed. This is a W approximation, not an exact closure
 * derivative. All vectors below use Eulerian spatial coordinates; the flux
 * unknown is covariant. Frozen volume cancels in d(tilde S)/d(tilde U).
 * Private caller supplies nonnull, validated state/rates/closure inputs.
 */
static ghl_error_codes_t ros2_jacobian(
      const ghl_metric_quantities *metric,
      const ghl_m1_neutrino_rates *rates,
      const ghl_m1_rad_state *state,
      const ghl_m1_closure *closure,
      const double V[3],
      const double VD[3],
      const double W,
      double A[4][4]) {
  double magnitude;
  const ghl_error_codes_t error
        = ghl_m1_scaled_covector_norm_ratio(metric->gammaUU, state->F, 1.0, &magnitude);
  if(error != ghl_success) {
    return error;
  }
  double n[3] = { 0 }, nU[3] = { 0 };
  if(magnitude > 0.0) {
    for(int i = 0; i < 3; ++i) {
      n[i] = state->F[i] / magnitude;
    }
    ghl_raise_lower_vector_3D(metric->gammaUU, n, nU);
  }
  const double W2 = W * W, denominator = 2.0 * W2 + 1.0;
  const double thin = 0.5 * (3.0 * closure->chi - 1.0), thick = 1.0 - thin;
  // At exactly zero flux the thin dyad is zero in the physical closure.
  // Choose its zero W derivative rather than divide by an undefined direction.
  // Away from zero, capping E/|F| is the deliberate cheap approximation.
  const double cap = magnitude > 0.0 ? fmin(state->E / magnitude, 1.0) : 0.0;
  for(int column = 0; column < 4; ++column) {
    const double dE = column == 0 ? 1.0 : 0.0;
    double dF[3] = { 0 };
    if(column > 0) {
      dF[column - 1] = 1.0;
    }
    const double dVF = column > 0 ? V[column - 1] : 0.0;
    /*
     * Pthick_ij = j*(gamma_ij+4W² V_i V_j)
     *              + W*(H_i V_j+V_i H_j),
     * j=((2W²-1)E-2W² V.F)/(2W²+1),
     * H_i=F_i/W+W V_i*((4W²+1)V.F-4W²E)/(2W²+1).
     * This tensor is linear in E,F, so these derivatives are exact.
     */
    const double dj = ((2.0 * W2 - 1.0) * dE - 2.0 * W2 * dVF) / denominator;
    double dH[3];
    for(int i = 0; i < 3; ++i) {
      dH[i] = dF[i] / W
              + W * VD[i] * ((4.0 * W2 + 1.0) * dVF - 4.0 * W2 * dE) / denominator;
    }
    double dP[3][3], dPV[3] = { 0 }, dPVV = 0.0;
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        const double dthin = column == 0
                                   ? n[i] * n[j]
                                   : cap
                                           * (dF[i] * n[j] + n[i] * dF[j]
                                              - 2.0 * n[i] * n[j] * nU[column - 1]);
        const double dthick = dj * (metric->gammaDD[i][j] + 4.0 * W2 * VD[i] * VD[j])
                              + W * (dH[i] * VD[j] + VD[i] * dH[j]);
        dP[i][j] = thin * dthin + thick * dthick;
        dPV[i] += dP[i][j] * V[j];
      }
      dPVV += V[i] * dPV[i];
    }
    const double dJ = W2 * (dE - 2.0 * dVF + dPVV);
    // Equivalent invariant energy-source identity avoids differentiating Hn
    // via another contraction: S_E=W*(eta-ktr*E+ktr*V.F+ks*J).
    A[0][column]
          = metric->lapse * W
            * (-rates->kappa_tr * dE + rates->kappa_tr * dVF + rates->kappa_s * dJ);
    for(int i = 0; i < 3; ++i) {
      const double dHD = W * (dF[i] - dPV[i] - dJ * VD[i]);
      A[i + 1][column] = metric->lapse
                         * (-W * rates->kappa_a_E * VD[i] * dJ - rates->kappa_tr * dHD);
    }
    for(int i = 0; i < 4; ++i) {
      if(!isfinite(A[i][column])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }
  return ghl_success;
}

typedef struct {
  ghl_m1_closure closure;
  double V[3], VD[3], W;
  double rhs[4], Gamma_N;
  number_source number_rhs;
} ros2_evaluation;

/*
 * Evaluate physical stages once: the checked first endpoint is reused as
 * the next substep's initial evaluation. Number retains its low-order tail.
 */
static ghl_error_codes_t ros2_evaluate(
      const time_context *c,
      const ghl_m1_neutrino_parameters *nu,
      const source_state *s,
      ros2_evaluation *e) {
  ghl_error_codes_t error = admissible(c, s->U);
  if(error != ghl_success) {
    return error;
  }
  const ghl_m1_neutrino_state state = source_undensitize(c, s);
  const ghl_m1_rad_state rad
        = { .E = state.E, .F = { state.F[0], state.F[1], state.F[2] } };
  error = ghl_m1_compute_closure_with_primitives(
        c->params, c->metric, c->prims, &rad, &e->closure);
  if(error != ghl_success) {
    return error;
  }
  if(e->closure.solve_status == ghl_m1_closure_solve_endpoint_fallback
     || e->closure.solve_status == ghl_m1_closure_solve_iteration_exhausted) {
    c->diagnostics->closure_fallback_observed = true;
    return ghl_error_m1_implicit_admissibility;
  }
  ghl_m1_comoving moments;
  error = ghl_m1_compute_comoving_moments_with_velocity(
        c->params, c->metric, c->prims, &rad, &e->closure, &moments, e->V, e->VD, &e->W);
  if(error != ghl_success) {
    return error;
  }
  ghl_m1_neutrino_current current;
  error = ghl_m1_neutrino_build_current_with_pressure(
        c->prims, c->metric, nu, &state, &moments, &e->closure, e->V, e->W, &current);
  if(error != ghl_success) {
    return error;
  }
  error = ghl_m1_neutrino_check_EN_bounds(&state, nu, &current);
  if(error != ghl_success) {
    return error;
  }
  e->Gamma_N = current.Gamma_N;
  const double Q = fma(-c->rates->kappa_a_E, moments.J, c->rates->eta_E);
  const double alpha = c->metric->lapse;
  const double scale = alpha * c->metric->sqrt_detgamma;
  ghl_m1_sources sources;
  error = ghl_m1_neutrino_project_EF_sources(
        &moments, e->VD, e->W, c->rates, Q, &sources);
  if(error != ghl_success) {
    return error;
  }
  e->rhs[0] = scale * sources.S_E;
  for(int i = 0; i < 3; ++i) {
    e->rhs[i + 1] = scale * sources.S[i];
  }
  e->number_rhs = source_number_imbalance(c->rates, s, current.Gamma_N);
  for(int i = 0; i < 4; ++i) {
    if(!isfinite(e->rhs[i])) {
      return ghl_error_m1_invalid_state;
    }
  }
  return isfinite(source_number_product(e->number_rhs, alpha))
               ? ghl_success
               : ghl_error_m1_invalid_state;
}

static ghl_error_codes_t ros2_step(
      const time_context *c,
      const ghl_m1_neutrino_parameters *nu,
      double h,
      const source_state *in,
      const ros2_evaluation *initial,
      source_state *out,
      ros2_evaluation *endpoint,
      double *number_delta) {
  const double gamma = 1.0 + 1.0 / sqrt(2.0);
  const ghl_m1_neutrino_state state = source_undensitize(c, in);
  const ghl_m1_rad_state rad
        = { .E = state.E, .F = { state.F[0], state.F[1], state.F[2] } };
  double A[4][4];
  ghl_error_codes_t error = ros2_jacobian(
        c->metric, c->rates, &rad, &initial->closure, initial->V, initial->VD,
        initial->W, A);
  if(error != ghl_success) {
    return error;
  }
  double matrix[4][4];
  size_t pivots[4];
  double k1[4], k2[4];
  for(int i = 0; i < 4; ++i) {
    k1[i] = h * initial->rhs[i];
    for(int j = 0; j < 4; ++j) {
      matrix[i][j] = (i == j ? 1.0 : 0.0) - gamma * h * A[i][j];
      if(!isfinite(matrix[i][j])) {
        return ghl_error_m1_implicit_solve_failure;
      }
    }
  }
  const double denominator
        = 1.0 + gamma * h * c->metric->lapse * c->rates->kappa_a_N / initial->Gamma_N;
  if(!isfinite(denominator)
     || ghl_m1_dense_lu_factor_checked(4, matrix[0], pivots) != ghl_success
     || ghl_m1_dense_lu_solve_checked(4, matrix[0], pivots, k1) != ghl_success) {
    return ghl_error_m1_implicit_solve_failure;
  }
  const double h_alpha = h * c->metric->lapse;
  const double k1N = source_number_product(initial->number_rhs, h_alpha) / denominator;
  source_state stage_state = *in;
  for(int i = 0; i < 4; ++i) {
    stage_state.U[i] += k1[i];
  }
  source_number_add(&stage_state, k1N);
  ros2_evaluation stage_eval;
  error = ros2_evaluate(c, nu, &stage_state, &stage_eval);
  if(error != ghl_success) {
    return error;
  }
  for(int i = 0; i < 4; ++i) {
    k2[i] = h * stage_eval.rhs[i] - 2.0 * k1[i];
  }
  if(ghl_m1_dense_lu_solve_checked(4, matrix[0], pivots, k2) != ghl_success) {
    return ghl_error_m1_implicit_solve_failure;
  }
  const double k2N = (source_number_product(stage_eval.number_rhs, h_alpha) - 2.0 * k1N)
                     / denominator;
  *out = *in;
  for(int i = 0; i < 4; ++i) {
    out->U[i] += 1.5 * k1[i] + 0.5 * k2[i];
  }
  *number_delta = 1.5 * k1N + 0.5 * k2N;
  source_number_add(out, *number_delta);
  return ros2_evaluate(c, nu, out, endpoint);
}

static ghl_error_codes_t validate_local_source_environment(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt) {
  // Single-species validation requires zero pair coefficients for every species.
  const ghl_error_codes_t error
        = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
  if(error != ghl_success) {
    return error;
  }
  if(rates->inelastic_scattering) {
    return ghl_error_m1_microphysics_failure;
  }
  if(!isfinite(metric->sqrt_detgamma) || metric->sqrt_detgamma <= 0.0
     || !isfinite(metric->lapse) || metric->lapse <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }
  return isfinite(dt * metric->lapse) ? ghl_success : ghl_error_m1_invalid_state;
}

ghl_error_codes_t ghl_m1_time_integrator_evolve_source_ros2(
      const ghl_m1_parameters *m1_params,
      const ghl_m1_neutrino_parameters *nu_params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims_frozen,
      const ghl_m1_neutrino_rates *rates,
      double dt,
      double n_b_cons,
      const ghl_m1_neutrino_state *state_in,
      ghl_m1_neutrino_state *state_out,
      ghl_m1_neutrino_exchange *exchange,
      ghl_m1_time_integrator_diagnostics *diagnostics) {
  if(diagnostics != NULL) {
    *diagnostics = (ghl_m1_time_integrator_diagnostics){ 0 };
  }
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims_frozen == NULL
     || rates == NULL || state_in == NULL || state_out == NULL || exchange == NULL
     || diagnostics == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(dt) || dt < 0.0 || !isfinite(n_b_cons) || n_b_cons <= 0.0
     || nu_params->transported_spectrum) {
    return ghl_error_m1_invalid_state;
  }
  ghl_error_codes_t error = validate_local_source_environment(metric, rates, dt);
  if(error != ghl_success) {
    return error;
  }
  const double volume = metric->sqrt_detgamma;
  const ghl_m1_neutrino_state initial_state = *state_in;
  source_state current = { .U = { volume * state_in->E, volume * state_in->F[0],
                                  volume * state_in->F[1], volume * state_in->F[2] },
                           .N = state_in->N };
  const time_context context = { m1_params, metric, prims_frozen, rates, diagnostics };
  ros2_evaluation evaluation;
  error = ros2_evaluate(&context, nu_params, &current, &evaluation);
  if(error != ghl_success) {
    return error;
  }
  double lepton = 0.0, lepton_tail = 0.0;
  if(dt > 0.0) {
    const double h = dt / 2.0;
    if(!(h > 0.0)) {
      return ghl_error_m1_implicit_solve_failure;
    }
    for(int substep = 0; substep < 2; ++substep) {
      ++diagnostics->attempted_steps;
      source_state next;
      ros2_evaluation endpoint;
      double delta;
      error = ros2_step(
            &context, nu_params, h, &current, &evaluation, &next, &endpoint, &delta);
      if(error != ghl_success) {
        ++diagnostics->rejected_steps;
        return error;
      }
      const double increment = rates->lepton_weight * delta;
      error = ghl_m1_accumulate_lepton(increment, &lepton, &lepton_tail);
      if(error != ghl_success) {
        return error;
      }
      current = next;
      evaluation = endpoint;
      ++diagnostics->accepted_steps;
      diagnostics->smallest_accepted_step = 0.5;
    }
  }
  const ghl_m1_neutrino_state candidate
        = dt == 0.0 ? initial_state : source_undensitize(&context, &current);
  ghl_m1_neutrino_exchange candidate_exchange;
  error = ghl_m1_neutrino_assemble_exchange(
        &initial_state, &candidate, rates, lepton + lepton_tail, volume, n_b_cons,
        &candidate_exchange);
  if(error != ghl_success) {
    return error;
  }
  *state_out = candidate;
  *exchange = candidate_exchange;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_time_integrator_evolve_source(
      const ghl_m1_parameters *m1_params,
      const ghl_m1_neutrino_parameters *nu_params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims_frozen,
      const ghl_m1_neutrino_rates *rates,
      double dt,
      double n_b_cons,
      const ghl_m1_neutrino_state *state_in,
      ghl_m1_neutrino_state *state_out,
      ghl_m1_neutrino_exchange *exchange,
      const ghl_m1_source_integrator_controls *controls,
      ghl_m1_time_integrator_diagnostics *diagnostics) {
  if(diagnostics != NULL) {
    *diagnostics = (ghl_m1_time_integrator_diagnostics){ 0 };
  }
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims_frozen == NULL
     || rates == NULL || state_in == NULL || state_out == NULL || exchange == NULL
     || controls == NULL || diagnostics == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_m1_time_integrator_controls *time = &controls->time;
  if(!isfinite(dt) || dt < 0.0 || !isfinite(n_b_cons) || n_b_cons <= 0.0
     || (time->method != ghl_m1_time_integrator_backward_euler
         && time->method != ghl_m1_time_integrator_sdirk2)
     || !isfinite(time->relative_tolerance) || time->relative_tolerance <= 0.0
     || !isfinite(time->absolute_tolerance) || time->absolute_tolerance < 0.0
     || !isfinite(time->min_substep_fraction) || time->min_substep_fraction <= 0.0
     || time->min_substep_fraction > 1.0 || time->max_step_attempts == 0
     || !isfinite(controls->number_absolute_tolerance)
     || controls->number_absolute_tolerance < 0.0
     || !isfinite(controls->lepton_absolute_tolerance)
     || controls->lepton_absolute_tolerance < 0.0 || nu_params->transported_spectrum) {
    return ghl_error_m1_invalid_state;
  }
  ghl_error_codes_t error = validate_local_source_environment(metric, rates, dt);
  if(error != ghl_success) {
    return error;
  }
  const double volume = metric->sqrt_detgamma;
  source_state current = { .U = { volume * state_in->E, volume * state_in->F[0],
                                  volume * state_in->F[1], volume * state_in->F[2] },
                           .N = state_in->N };
  const time_context context = { m1_params, metric, prims_frozen, rates, diagnostics };
  // Reuse the checked residual boundary for Newton/metric/rate validation,
  // including zero duration. A separate current check covers N and bounds.
  double residual[4];
  bool fallback = false;
  error = ghl_m1_neutrino_compute_implicit_residual_with_base_diagnostics(
        m1_params, metric, prims_frozen, rates, 0.0, current.U, current.U, &fallback,
        residual);
  diagnostics->closure_fallback_observed = fallback;
  if(fallback) {
    return ghl_error_m1_implicit_admissibility;
  }
  if(error != ghl_success) {
    return error;
  }
  error = source_endpoint(&context, nu_params, &current);
  if(error != ghl_success) {
    return error;
  }
  const ghl_m1_neutrino_state initial = *state_in;
  double completed = 0.0, fraction = 1.0;
  double lepton = 0.0, lepton_tail = 0.0;
  const double divisor = time->method == ghl_m1_time_integrator_backward_euler ? 1 : 3;
  while(dt > 0.0 && completed < 1.0) {
    if(diagnostics->attempted_steps == time->max_step_attempts) {
      return ghl_error_m1_implicit_solve_failure;
    }
    const double remaining = 1.0 - completed;
#if FLT_RADIX != 2
    fraction = fmin(fraction, remaining);
    if(fraction < time->min_substep_fraction) {
      return ghl_error_m1_implicit_solve_failure;
    }
#endif
    const double h = dt * fraction;
    if(!(h > 0.0) || !(completed + fraction > completed)) {
      return ghl_error_m1_implicit_solve_failure;
    }
    ++diagnostics->attempted_steps;
    source_state full, half, fine;
    double full_lepton, half_lepton, fine_lepton;
    error = source_method_step(
          &context, nu_params, time->method, h, &current, &full, &full_lepton);
    if(error == ghl_success && h / 2.0 > 0.0) {
      error = source_method_step(
            &context, nu_params, time->method, h / 2.0, &current, &half, &half_lepton);
    }
    else if(error == ghl_success) {
      error = ghl_error_m1_implicit_solve_failure;
    }
    if(error == ghl_success) {
      error = source_method_step(
            &context, nu_params, time->method, h / 2.0, &half, &fine, &fine_lepton);
    }
    long double estimate = INFINITY;
    if(error == ghl_success) {
      fine_lepton += half_lepton;
      estimate = 0.0L;
      for(int i = 0; i < 4; ++i) {
        estimate = fmaxl(
              estimate,
              ghl_m1_source_error_ratio(
                    fine.U[i], full.U[i], current.U[i], time->absolute_tolerance,
                    time->relative_tolerance, divisor, 0));
      }
      estimate = fmaxl(
            estimate,
            ghl_m1_source_error_ratio(
                  fine.N, full.N, current.N, controls->number_absolute_tolerance,
                  time->relative_tolerance, divisor,
                  (long double)fine.N_tail - full.N_tail));
      estimate = fmaxl(
            estimate, ghl_m1_source_error_ratio(
                            fine_lepton, full_lepton, full_lepton,
                            controls->lepton_absolute_tolerance,
                            time->relative_tolerance, divisor, 0));
    }
    if(error == ghl_success && estimate <= 1.0L) {
      error = ghl_m1_accumulate_lepton(fine_lepton, &lepton, &lepton_tail);
      if(error != ghl_success) {
        return error;
      }
      ++diagnostics->accepted_steps;
      diagnostics->largest_accepted_error
            = fmax(diagnostics->largest_accepted_error, (double)estimate);
      diagnostics->smallest_accepted_step = fraction;
      current = fine;
      completed = fraction == remaining ? 1.0 : completed + fraction;
      continue;
    }
    ++diagnostics->rejected_steps;
    if(diagnostics->closure_fallback_observed) {
      return ghl_error_m1_implicit_admissibility;
    }
    if(error != ghl_success && !ghl_m1_schedule_error_allows_retry(error)) {
      return error;
    }
    if(fraction / 2.0 < time->min_substep_fraction) {
      return error == ghl_success ? ghl_error_m1_implicit_solve_failure : error;
    }
    fraction /= 2.0;
  }
  const ghl_m1_neutrino_state candidate
        = dt == 0.0 ? initial : source_undensitize(&context, &current);
  ghl_m1_neutrino_exchange candidate_exchange;
  error = ghl_m1_neutrino_assemble_exchange(
        &initial, &candidate, rates, lepton + lepton_tail, volume, n_b_cons,
        &candidate_exchange);
  if(error != ghl_success) {
    return error;
  }
  *state_out = candidate;
  *exchange = candidate_exchange;
  return ghl_success;
}
