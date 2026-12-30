#ifndef GHL_M1_COMOVING_MINERBO_H_
#define GHL_M1_COMOVING_MINERBO_H_

#include "ghl_m1_utils.h"
#include <float.h>
#include <string.h>

/*
 * In the fluid rest frame set L/J = a I + b h h, h = H/J, x = |h|.
 * Write F for F^i/E below, X = 1 - v.F and y = (F - v)/X.
 * Boosting the time column of the stress tensor gives
 *   J/E = X/(1+p), p = v.h,
 *   (1+p)y = a v + (1+b p) w, w = W h_perp + h_parallel.
 * Dot with v to solve a quadratic for p at fixed x. The only remaining
 * equation is x^2 = w.w/W^2 + p^2. No Eulerian flux direction is needed.
 */
typedef struct {
  double X, q, v2, r, F[3], y[3], small_F[3];
} comoving_data;

static inline comoving_data comoving_inputs(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const ghl_m1_collision_geometry *g) {
  comoving_data d;
  d.q = 1.0 / g->W2;
  d.v2 = ghl_m1_compensated_dot3(g->VU, g->VD);
  double F[3], small[3] = { 0 };
  for(int i = 0; i < 3; ++i) {
    F[i] = state->F[i] / state->E;
    // Keep a subnormal reduced flux in dimensional units through the boost.
    if(fabs(F[i]) < DBL_MIN) {
      small[i] = state->F[i];
      F[i] = 0.;
    }
  }
  ghl_raise_lower_vector_3D(metric->gammaUU, small, d.small_F);
  d.X = 1.0 - ghl_m1_compensated_dot3(F, g->VU);
  // Resolve small positive gaps without reviving a singular boost.
  if(d.X > 0.0 && d.X < 0.25) {
    d.X = ghl_m1_beam_factor(metric, prims, state, g->VU);
  }
  for(int i = 0; i < 3; ++i) {
    d.F[i] = ghl_m1_compensated_dot3(metric->gammaUU[i], F);
    d.y[i] = (d.F[i] - g->VU[i]) / d.X;
  }
  d.r = d.q < 0.25 ? d.q / d.X - 1.0 : ghl_m1_compensated_dot3(d.y, g->VD);
  return d;
}

static inline ghl_m1_comoving_trial comoving_evaluate(
      const ghl_metric_quantities *metric,
      const ghl_m1_collision_geometry *g,
      const comoving_data *d,
      const double z) {
  const double x = 1.0 - z;
  ghl_m1_comoving_trial t;
  t.b = (3.0 - x + 3.0 * x * x) / 5.0;
  t.a = z * (5.0 + x * (5.0 + x * (2.0 + 3.0 * x))) / 15.0;
  t.db = (6.0 * x - 1.0) / 5.0;
  t.da = -x * (2.0 * t.b + x * t.db) / 3.0;
  // Solve for u = 1+p in counterflow. Factor 1-b-a v^2 at x=1.
  const double c = SQR(z) * (1.0 + 5.0 * x + 3.0 * x * x) / 15.0 + t.a * d->q;
  const double one_minus_b = z * (2.0 + 3.0 * x) / 5.0;
  const double linear = 2.0 * one_minus_b - d->q / d->X;
  t.slope = sqrt(linear * linear + 4.0 * t.b * c);
  t.u = linear > 0.0 ? 2.0 * c / (linear + t.slope) : (t.slope - linear) / (2.0 * t.b);
  t.p = 2.0 * (d->r - t.a * d->v2) / (1.0 - d->r + t.slope);
  // b'+a' vanishes at x=1. Keep its small difference for p near -1.
  const double dab
        = z * (2.0 * (1.0 + 5.0 * x + 3.0 * x * x) - z * (5.0 + 6.0 * x)) / 15.0;
  t.dp = -(t.p < -0.5 ? dab - t.da * d->q - t.db * t.u * (2.0 - t.u)
                      : t.db * t.p * t.p + t.da * d->v2)
         / t.slope;
  t.k = one_minus_b + t.b * t.u;
  for(int i = 0; i < 3; ++i) {
    t.w[i] = (t.u * d->y[i] - t.a * g->VU[i]) / t.k;
    t.dw[i] = (t.dp * d->y[i] - t.da * g->VU[i] - (t.db * t.p + t.b * t.dp) * t.w[i])
              / t.k;
  }
  ghl_raise_lower_vector_3D(metric->gammaDD, t.w, t.gradient);
  const double qw2 = d->q * ghl_m1_compensated_dot3(t.w, t.gradient);
  t.norm = sqrt(qw2 + t.p * t.p);
  t.residual = t.p < -0.5 ? (t.u * (2.0 - t.u) - qw2 - z * (2.0 - z)) / (x + t.norm)
                          : x - t.norm;
  t.derivative = x - t.p * t.dp - d->q * ghl_m1_compensated_dot3(t.gradient, t.dw);
  return t;
}

static void comoving_pressure(
      const ghl_metric_quantities *metric,
      const ghl_m1_rad_state *state,
      const ghl_m1_collision_geometry *g,
      const comoving_data d,
      const ghl_m1_comoving_trial t,
      double P[3][3]) {
  const double J = d.X / t.u;
  // At fixed x and p, J delta(w^i) = delta(F^i)/k in dimensional units.
  // Restore the terms linear in the small flux in both symmetric indices.
  double weight[3];
  for(int i = 0; i < 3; ++i) {
    weight[i] = g->VU[i] + t.b * d.q * t.w[i] / t.k;
  }
  // Obtain the isotropic pressure from the massless trace. This avoids
  // amplifying the root's rounding error by J/E for a boosted counterflow.
  const double iso
        = (2.0 * d.X - d.q
           - J * t.b * d.q * ghl_compute_vec2_from_vec3D(metric->gammaDD, t.w))
          / (2.0 + d.q);
  for(int i = 0; i < 3; ++i) {
    for(int j = i; j < 3; ++j) {
      const double A = d.F[i] * g->VU[j] + g->VU[i] * (d.F[j] - g->VU[j]);
      const double B = metric->gammaUU[i][j] - g->VU[i] * g->VU[j];
      const double C = d.q * t.w[i] * t.w[j];
      P[i][j] = P[j][i] = state->E * (A + iso * B + J * t.b * C)
                          + d.small_F[i] * weight[j] + d.small_F[j] * weight[i];
    }
  }
}

static ghl_error_codes_t comoving_minerbo(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      double x,
      ghl_m1_closure *out,
      ghl_m1_collision_geometry *geometry,
      ghl_m1_collision_species_prepared *species) {
  ghl_m1_collision_geometry local = { 0 };
  ghl_m1_collision_geometry *g = geometry ? geometry : &local;
  if(!g->valid) {
    const ghl_error_codes_t err = ghl_m1_compute_eulerian_velocity_validated(
          metric, prims, g->VU, g->VD, &g->W);
    if(err != ghl_success) {
      return err;
    }
    g->W2 = g->W * g->W;
    g->valid = true;
  }
  ghl_m1_closure result = { .chi = 1.0 / 3.0,
                            .four_point_compatibility = true,
                            .comoving_minerbo = true,
                            .solve_status = ghl_m1_closure_solve_converged };
  if(state->E == 0.0) {
    if(species && !geometry) {
      memset(species->thinDD, 0, sizeof species->thinDD);
      memset(species->thickDD, 0, sizeof species->thickDD);
    }
    *out = result;
    return ghl_success;
  }
  const comoving_data d = comoving_inputs(metric, prims, state, g);
  // Iterate on z = 1-x to retain the distance to streaming in a strong boost.
  ghl_m1_comoving_bracket bracket = { .z = 1.0 - fmin(x, 1.0), .hi = 1.0 };
  ghl_m1_comoving_trial t;
  do {
    t = comoving_evaluate(metric, g, &d, bracket.z);
    x = 1.0 - bracket.z;
    const ghl_error_codes_t error
          = ghl_m1_comoving_root_step(params, &t, &bracket, &result);
    if(error != ghl_success) {
      return error;
    }
  } while(!bracket.converged);
  if(result.root_residual > params->closure_root_residual_tolerance) {
    return ghl_error_m1_closure_residual_too_large;
  }
  result.xi = x;
  result.chi = 1.0 - 2.0 * t.a;
  const double J = d.X / t.u;
  // At rest and for a null beam the anisotropic term is b F^i F^j/E.
  // Keep the dimensional flux so a small transverse component survives
  // even when F^i/E underflows. A beam has no transverse pressure.
  const bool at_rest = g->VU[0] == 0.0 && g->VU[1] == 0.0 && g->VU[2] == 0.0;
  if(at_rest || (x == 1.0 && ghl_m1_is_null_beam(metric, state))) {
    double F[3];
    for(int i = 0; i < 3; ++i) {
      F[i] = ghl_m1_compensated_dot3(metric->gammaUU[i], state->F);
    }
    for(int i = 0; i < 3; ++i) {
      for(int j = i; j < 3; ++j) {
        result.P[i][j] = result.P[j][i]
              = state->E * t.a * metric->gammaUU[i][j]
                + ghl_m1_scaled_product_ratio(F[i], F[j], t.b, state->E, false);
      }
    }
  }
  else {
    comoving_pressure(metric, state, g, d, t, result.P);
  }
  if(ghl_m1_validate_closure_tensor(metric, state, &result) != ghl_success
     || ghl_m1_validate_closure_covariance_psd(metric, state, &result) != ghl_success) {
    return ghl_error_m1_invalid_state;
  }
  if(species && !geometry) {
    // Only the decomposition diagnostic requests the separate basis tensors.
    double thin[3][3], thick[3][3];
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        const double A = d.F[i] * g->VU[j] + g->VU[i] * (d.F[j] - g->VU[j]);
        const double B = metric->gammaUU[i][j] - g->VU[i] * g->VU[j];
        const double adv = d.small_F[i] * g->VU[j] + d.small_F[j] * g->VU[i];
        thick[i][j] = state->E * (A + J * B / 3.0) + adv;
        thin[i][j] = x > 0.0
                           ? state->E * (A + J * d.q * (t.w[i] / x) * (t.w[j] / x)) + adv
                                   + (d.q / t.k)
                                           * (d.small_F[i] * (t.w[j] / x)
                                              + d.small_F[j] * (t.w[i] / x))
                                           / x
                           : thick[i][j];
      }
    }
    ghl_m1_lower_spatial_tensor(metric, thin, species->thinDD);
    ghl_m1_lower_spatial_tensor(metric, thick, species->thickDD);
  }
  *out = result;
  return ghl_success;
}

/* Differentiate the quadratic and the flux-factor equation at fixed v.
 * The pressure is homogeneous of degree one, so evaluate at E = 1. */
static bool comoving_derivatives(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      double x,
      const ghl_m1_collision_geometry *g,
      double dP[4][3][3]) {
  ghl_m1_collision_geometry local;
  if(!g) {
    if(ghl_m1_compute_eulerian_velocity_validated(
             metric, prims, local.VU, local.VD, &local.W)
       != ghl_success) {
      return false;
    }
    local.W2 = local.W * local.W;
    g = &local;
  }
  const comoving_data d = comoving_inputs(metric, prims, state, g);
  // Restore the low bits of 1-x lost in a strong counterflow.
  double z = 1.0 - x;
  ghl_m1_comoving_trial t = comoving_evaluate(metric, g, &d, z);
  for(int i = 0; t.u < 0.25 && fabs(t.residual) > 8.0 * DBL_EPSILON * t.u; ++i) {
    if(i == 6) {
      return false;
    }
    z += t.residual * t.norm / (t.derivative - t.residual);
    if(!(z >= 0.0 && z <= 1.0)) {
      return false;
    }
    t = comoving_evaluate(metric, g, &d, z);
  }
  const double J = d.X / t.u;
  double candidate[4][3][3];
  for(int col = 0; col < 4; ++col) {
    const double de = col == 0;
    const double dX = col ? -g->VU[col - 1] : 1.0;
    double df[3], dy[3], dw[3];
    for(int i = 0; i < 3; ++i) {
      df[i] = col ? metric->gammaUU[i][col - 1] : 0.0;
      dy[i] = (df[i] - de * g->VU[i] - dX * d.y[i]) / d.X;
    }
    const double dr = d.q / d.X * (de - dX / d.X);
    const double dp = t.u * dr / t.slope;
    for(int i = 0; i < 3; ++i) {
      dw[i] = (t.u * dy[i] + dp * (d.y[i] - t.b * t.w[i])) / t.k;
    }
    // At isotropy the x derivative of the pressure vanishes.
    const double dx = x > 8.0 * DBL_EPSILON
                            ? (d.q * ghl_m1_compensated_dot3(t.gradient, dw) + t.p * dp)
                                    / t.derivative
                            : 0.0;
    const double dJ = (dX - J * (dp + dx * t.dp)) / t.u;
    for(int i = 0; i < 3; ++i) {
      dw[i] += dx * t.dw[i];
    }
    for(int i = 0; i < 3; ++i) {
      for(int j = i; j < 3; ++j) {
        const double dA = df[i] * g->VU[j] + g->VU[i] * (df[j] - de * g->VU[j]);
        const double B = metric->gammaUU[i][j] - g->VU[i] * g->VU[j];
        const double value = dA + (dJ * t.a + J * t.da * dx) * B
                             + d.q
                                     * ((dJ * t.b + J * t.db * dx) * t.w[i] * t.w[j]
                                        + J * t.b * (dw[i] * t.w[j] + t.w[i] * dw[j]));
        if(!isfinite(value)) {
          return false;
        }
        candidate[col][i][j] = candidate[col][j][i] = value;
      }
    }
  }
  memcpy(dP, candidate, sizeof candidate);
  return true;
}
#endif
