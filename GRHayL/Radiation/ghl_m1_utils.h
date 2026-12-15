#ifndef GHL_M1_UTILS_H_
#define GHL_M1_UTILS_H_

#if defined(__clang__)
/* Keep cancellation-sensitive M1 arithmetic on a consistent operation path
 * across the translation units that include this private header. */
#pragma clang fp contract(off)
#endif

#include "ghl_m1.h"
#include <float.h>

/* Range recovery for a validated product divided by one factor. The limiter
 * uses the capped form to avoid materializing a possibly overflowing ratio. */
static inline double ghl_m1_scaled_product_ratio(
      const double a,
      const double b,
      const double c,
      const double denominator,
      const bool cap_at_one) {
  int e_a, e_b, e_c, e_denominator;
  const double m_a = frexp(a, &e_a);
  const double m_b = frexp(b, &e_b);
  const double m_c = frexp(c, &e_c);
  const double m_denominator = frexp(denominator, &e_denominator);
  const double mantissa = m_a * m_b * m_c / m_denominator;
  const int exponent = e_a + e_b + e_c - e_denominator;
  if(cap_at_one) {
    int adjustment;
    const double normalized = frexp(mantissa, &adjustment);
    return exponent + adjustment >= 1 ? 1.0 : scalbn(normalized, exponent + adjustment);
  }
  return scalbn(mantissa, exponent);
}

/* Densitize a source or its time integral. A subnormal intermediate
 * weight can lose significant bits even when the final increment is normal. */
static inline double ghl_m1_densitized_source(
      const ghl_metric_quantities *restrict metric,
      const double dt,
      const double source) {
  const double h = dt * metric->lapse;
  const double weight = h * metric->sqrt_detgamma;
  if((isnormal(h) && isnormal(weight)) || dt == 0.0) {
    return weight * source;
  }
  int et, ea, ev, es;
  const double product = frexp(dt, &et) * frexp(metric->lapse, &ea)
                         * frexp(metric->sqrt_detgamma, &ev) * frexp(source, &es);
  return scalbn(product, et + ea + ev + es);
}

/* TwoSum stores the rounded sum in hi and its rounding error in lo. */
typedef struct {
  double hi, lo;
} ghl_m1_compensated_pair;

static inline ghl_m1_compensated_pair ghl_m1_compensated_sum(double a, double b) {
  const double s = a + b, v = s - a;
  return (ghl_m1_compensated_pair){ s, (a - (s - v)) + (b - v) };
}

/* Accumulate a product and its rounding error in a compensated sum. */
static inline void ghl_m1_add_product(ghl_m1_compensated_pair *sum, double x, double y) {
  const double product = x * y;
  const ghl_m1_compensated_pair next = ghl_m1_compensated_sum(sum->hi, product);
  sum->lo += next.lo + fma(x, y, -product);
  sum->hi = next.hi;
}

/* Preserve small normal components when metric products cancel. */
static inline double ghl_m1_compensated_dot3(const double a[3], const double b[3]) {
  ghl_m1_compensated_pair sum = { 0 };
  for(int i = 0; i < 3; ++i) {
    ghl_m1_add_product(&sum, a[i], b[i]);
  }
  return sum.hi + sum.lo;
}

/* Accumulate a triple product without rounding away the low part of x*y. */
static inline void
ghl_m1_add_triple_product(ghl_m1_compensated_pair *sum, double x, double y, double z) {
  const double xy = x * y;
  if(fabs(xy) < DBL_MIN && x != 0.0 && y != 0.0 && isfinite(z)) {
    /* A small shift product can underflow before the pressure restores
     * its scale, including during a compensated energy contraction. */
    ghl_m1_add_product(sum, ghl_m1_scaled_product_ratio(x, y, z, 1.0, false), 1.0);
    return;
  }
  ghl_m1_add_product(sum, xy, z);
  sum->lo += fma(x, y, -xy) * z;
}

/* Evaluate 1 - F_i F^i/E^2 for positive energy. Common binary
 * scaling keeps the terms in range and preserves near-beam deficits. */
static inline double ghl_m1_flux_squared_deficit(
      const ghl_metric_quantities *metric,
      const ghl_m1_rad_state *state) {
  int exponent;
  const double energy = frexp(state->E, &exponent);
  double flux[3];
  for(int i = 0; i < 3; ++i) {
    flux[i] = scalbn(state->F[i], -exponent);
  }
  ghl_m1_compensated_pair gap = { 0 };
  ghl_m1_add_product(&gap, -energy, energy);
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      ghl_m1_add_triple_product(&gap, flux[i], metric->gammaUU[i][j], flux[j]);
    }
  }
  return -(gap.hi + gap.lo) / SQR(energy);
}

static inline bool
ghl_m1_is_null_beam(const ghl_metric_quantities *metric, const ghl_m1_rad_state *state) {
  return state->E > 0.0 && ghl_m1_flux_squared_deficit(metric, state) == 0.0;
}

/* A comoving isotropic field has J = 3 E / (4 W^2 - 1) and
 * F_i = (E + J/3) V_i. Check the unboosted data at roundoff. */
static inline double ghl_m1_isotropic_energy_from_flux(
      const ghl_m1_rad_state *rad,
      const double VD[3],
      double W) {
  /* Once the equilibrium flux is indistinguishable from a null
   * beam, retain the general pressure and beam checks. */
  if(1.0 / SQR(W) <= 32.0 * DBL_EPSILON) {
    return 0.0;
  }
  const double J = rad->E / ((4.0 * SQR(W) - 1.0) / 3.0);
  const double enthalpy = rad->E + J / 3.0;
  if(!isfinite(enthalpy) || !(J > 0.0)) {
    return 0.0;
  }
  for(int i = 0; i < 3; ++i) {
    const double flux = enthalpy * VD[i];
    if(!isfinite(flux) || fabs(rad->F[i] - flux) > 4.0 * DBL_EPSILON * fabs(flux)) {
      return 0.0;
    }
  }
  return J;
}

/* Match the Eulerian zero-flux pressure construction exactly. A caller
 * can supply an anisotropic pressure even when the flux vanishes. */
static inline bool ghl_m1_is_eulerian_isotropic(
      const ghl_metric_quantities *metric,
      const ghl_m1_rad_state *rad,
      const ghl_m1_closure *closure) {
  for(int i = 0; i < 3; ++i) {
    if(rad->F[i] != 0.0) {
      return false;
    }
    for(int j = 0; j < 3; ++j) {
      if(closure->P[i][j] != rad->E * (metric->gammaUU[i][j] / 3.0)) {
        return false;
      }
    }
  }
  return true;
}

/* Only the pressure is required of a supplied closure. Verify the dyad
 * before using a null-beam identity, even when the flux factor rounds to one. */
static inline bool ghl_m1_matches_beam_pressure(
      const ghl_m1_rad_state *state,
      const ghl_m1_closure *closure,
      const double F_con[3]) {
  for(int i = 0; i < 3; ++i) {
    for(int j = i; j < 3; ++j) {
      const double Pij = F_con[i] * (F_con[j] / state->E);
      if(!isfinite(Pij)
         || fabs(Pij - closure->P[i][j]) > 8.0 * DBL_EPSILON * fabs(Pij)) {
        return false;
      }
    }
  }
  return true;
}

static inline bool ghl_m1_get_beam_flux(
      const ghl_metric_quantities *metric,
      const ghl_m1_rad_state *state,
      const ghl_m1_closure *closure,
      double F_con[3]) {
  if(!ghl_m1_is_null_beam(metric, state)) {
    return false;
  }
  for(int i = 0; i < 3; ++i) {
    F_con[i] = ghl_m1_compensated_dot3(metric->gammaUU[i], state->F);
  }
  return ghl_m1_matches_beam_pressure(state, closure, F_con);
}

/* Retain the rounding error of V = (v + beta)/alpha. In a nearly
 * parallel beam it can be comparable to the entire Doppler factor. */
static inline double ghl_m1_velocity_remainder(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const double VU[3],
      const int i) {
  const ghl_m1_compensated_pair u
        = ghl_m1_compensated_sum(prims->vU[i], metric->betaU[i]);
  return (fma(-VU[i], metric->lapse, u.hi) + u.lo) / metric->lapse;
}

/* Evaluate (E - F_i V^i)/E in units of a common binary energy scale. */
static inline double ghl_m1_beam_factor(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const double VU[3]) {
  int exponent;
  const double energy = frexp(state->E, &exponent);
  ghl_m1_compensated_pair gap = { energy, 0.0 };
  for(int i = 0; i < 3; ++i) {
    const double flux = scalbn(state->F[i], -exponent);
    ghl_m1_add_product(&gap, -VU[i], flux);
    gap.lo -= ghl_m1_velocity_remainder(metric, prims, VU, i) * flux;
  }
  return (gap.hi + gap.lo) / energy;
}

/* Recover the roundoff in E = gamma_ij P^ij (or gamma^ij P_ij). */
static inline double
ghl_m1_pressure_trace_gap(double E, const double gamma[3][3], const double P[3][3]) {
  ghl_m1_compensated_pair gap = { E, 0.0 };
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      ghl_m1_add_product(&gap, -gamma[i][j], P[i][j]);
    }
  }
  return gap.hi + gap.lo;
}

/* Compensated a^2 E - 2 a F.v + P(v,v) for nearly cancelling boosts
 * (a = 1) and covariant stress-energy (a = lapse). */
static inline double ghl_m1_energy_contraction(
      const ghl_m1_rad_state *rad_state,
      const double P_DD[3][3],
      const double v[3],
      const double a) {
  ghl_m1_compensated_pair sum = { 0.0, 0.0 };
  ghl_m1_add_triple_product(&sum, a, a, rad_state->E);
  for(int i = 0; i < 3; ++i) {
    ghl_m1_add_triple_product(&sum, -2.0 * a, v[i], rad_state->F[i]);
    for(int j = 0; j < 3; ++j) {
      ghl_m1_add_triple_product(&sum, v[i], v[j], P_DD[i][j]);
    }
  }
  return sum.hi + sum.lo;
}

/* Scale E and F by the same power of two near either range limit. */
static inline int ghl_m1_energy_exponent(double E) {
  int exponent = 0;
  if(E > sqrt(DBL_MAX) || E < sqrt(DBL_MIN)) {
    frexp(E, &exponent);
  }
  return exponent;
}

/* J_thick = 3 [E (1 + V^2) - 2 F.V] / (2 + 1/W^2).
 * In a nearly parallel beam the bracket is much smaller than E.
 * Keep the product errors through the full contraction in that case. */
static inline double ghl_m1_thick_energy(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const double V[3],
      double W,
      double E,
      const double F[3]) {
  const double q = 1.0 / SQR(W);
  const double gap = E - ghl_m1_compensated_dot3(F, V);
  double bracket = 2.0 * gap - q * E;
  if(fabs(bracket) < sqrt(DBL_EPSILON) * E) {
    ghl_m1_compensated_pair sum = { E, 0.0 };
    double remainder[3];
    for(int i = 0; i < 3; ++i) {
      remainder[i] = ghl_m1_velocity_remainder(metric, prims, V, i);
    }
    for(int i = 0; i < 3; ++i) {
      ghl_m1_add_product(&sum, -2.0 * V[i], F[i]);
      ghl_m1_compensated_pair gradient = { -F[i], 0.0 };
      for(int j = 0; j < 3; ++j) {
        const double pressure = E * metric->gammaDD[i][j];
        const double error = fma(E, metric->gammaDD[i][j], -pressure);
        ghl_m1_add_triple_product(&sum, V[i], V[j], pressure);
        sum.lo += error * V[i] * V[j];
        /* For r = (v + beta)/alpha - V add 2 r.(E V - F) + E r.r.
         * Even the quadratic correction matters for a parallel null beam. */
        if(remainder[i] != 0.0) {
          ghl_m1_add_product(&gradient, pressure, V[j]);
          gradient.lo += error * V[j] + 0.5 * pressure * remainder[j];
        }
      }
      sum.lo += 2.0 * remainder[i] * (gradient.hi + gradient.lo);
    }
    bracket = sum.hi + sum.lo;
  }
  return (3.0 / (2.0 + q)) * bracket;
}

/* A value at the rounded densitized floor can divide to the previous
 * representable energy. Only restore that one-step round trip. */
static inline double ghl_m1_undensitize_energy(
      const ghl_m1_parameters *params,
      double volume,
      double densitized) {
  const double energy = densitized / volume;
  if(params->state_admission == ghl_m1_state_admission_configured_floor
     && energy < params->E_floor && energy > 0.0
     && densitized >= volume * params->E_floor
     && energy == nextafter(params->E_floor, 0.0)) {
    return params->E_floor;
  }
  return energy;
}

/* Radiation-private Newton entry point with a separate initial iterate. */
ghl_error_codes_t ghl_m1_newton_solve_4d_with_initial_guess(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_newton_callbacks *restrict callbacks,
      const void *restrict context,
      const double U_base[4],
      const double U_initial[4],
      double U_out[4],
      ghl_m1_newton_diagnostics *restrict diagnostics);

/* Physical E/F and number fluxes use alpha*current - beta*state. A finite
 * coordinate flux can survive overflow of both products; the public
 * physical-flux regression in unit_test_m1_error_handling exercises this.
 * The fast path retains ordinary rounding; the fallback aligns binary
 * exponents before multiplying and restores the scale after subtraction.
 * All mantissas and FMA residuals remain double; callers reject a nonfinite
 * final flux before publishing any output. */
static inline double ghl_m1_difference_of_products(
      const double a,
      const double b,
      const double c,
      const double d) {
  const double cd = c * d;
  const double direct = a * b - cd;
  if(isfinite(direct) && fabs(direct) < 0.5 * fabs(cd)) {
    /* Recover the low part of the subtrahend after the fused difference. */
    return fma(a, b, -cd) - fma(c, d, -cd);
  }
  if(isfinite(direct) || !isfinite(a) || !isfinite(b) || !isfinite(c) || !isfinite(d)) {
    return direct;
  }
  int ea, eb, ec, ed;
  const double ma = frexp(a, &ea), mb = frexp(b, &eb);
  const double mc = frexp(c, &ec), md = frexp(d, &ed);
  const int exponent_ab = ea + eb, exponent_cd = ec + ed;
  const int exponent = exponent_ab > exponent_cd ? exponent_ab : exponent_cd;
  const double product_ab = ma * mb, product_cd = mc * md;
  const double low_ab = fma(ma, mb, -product_ab);
  const double low_cd = fma(mc, md, -product_cd);
  const double high = scalbn(product_ab, exponent_ab - exponent)
                      - scalbn(product_cd, exponent_cd - exponent);
  const double low = scalbn(low_ab, exponent_ab - exponent)
                     - scalbn(low_cd, exponent_cd - exponent);
  return scalbn(high + low, exponent);
}

/* Private Jacobi operations. A sweep reports convergence before rotating;
 * the driver retains the PSD validator's existing 32-sweep work bound. */
void ghl_m1_jacobi_iteration_driver(void *workspace, bool (*sweep)(void *));
void ghl_m1_jacobi_eigenvalues(double matrix[3][3]);

/* Radiation-private physical-flux variant for a caller that has already
 * validated the supplied closure tensor for this state. It performs the same
 * arithmetic and the same finiteness checks as the public entry point, and
 * does not repeat the closure tensor validation. */
ghl_error_codes_t ghl_m1_compute_physical_flux_validated(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      double *restrict flux_E,
      double flux_F[3]);

/* Radiation-private variant that returns the Eulerian velocity quantities
 * already computed while transforming the radiation moments. */
ghl_error_codes_t ghl_m1_compute_comoving_moments_with_velocity(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving,
      double VU[3],
      double VD[3],
      double *restrict W_out);

/* Same transformation under a distinct symbol for in-tree callers that must not
 * go through the interposable entry point above. */
ghl_error_codes_t ghl_m1_compute_comoving_moments_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving,
      double VU[3],
      double VD[3],
      double *restrict W_out);

/* A metric pair can exceed the double range even when its product
 * with the tensor component is normal. Keep the usual rounding order
 * for ordinary products and combine exponents at the range limits. */
static inline double ghl_m1_tensor_term(double a, double b, double component) {
  if(!isfinite(a) || !isfinite(b) || !isfinite(component)) {
    return NAN;
  }
  if(a == 0.0 || b == 0.0 || component == 0.0) {
    return 0.0;
  }
  if(fabs(a) <= sqrt(DBL_MAX) && fabs(b) <= sqrt(DBL_MAX) && fabs(a) >= sqrt(DBL_MIN)
     && fabs(b) >= sqrt(DBL_MIN)) {
    return a * b * component;
  }
  return ghl_m1_scaled_product_ratio(a, b, component, 1.0, false);
}

static inline void ghl_m1_lower_spatial_tensor(
      const ghl_metric_quantities *restrict metric,
      const double tensor_UU[3][3],
      double tensor_DD[3][3]) {

  for(int i = 0; i < 3; i++) {
    for(int j = 0; j < 3; j++) {
      double sum = 0.0;
      for(int k = 0; k < 3; k++) {
        for(int l = 0; l < 3; l++) {
          sum += ghl_m1_tensor_term(
                metric->gammaDD[i][k], metric->gammaDD[j][l], tensor_UU[k][l]);
        }
      }
      tensor_DD[i][j] = sum;
    }
  }
}

/* All U values are densitized. Energy resolves source coupling even when
 * the perturbed flux component is zero or much smaller than the energy. */
static inline double ghl_m1_compute_fd_delta(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const double U_base,
      const double U,
      const double U_energy_base,
      const double U_energy) {

  const double E_floor_scale = metric->sqrt_detgamma * m1_params->E_floor;
  const double energy_scale
        = fmax(fmax(fabs(U_energy), fabs(U_energy_base)), E_floor_scale);
  const double component_scale = fmax(fmax(fabs(U), fabs(U_base)), energy_scale);
  return m1_params->fd_epsilon_rel * component_scale
         + m1_params->fd_epsilon_abs * E_floor_scale;
}

static inline bool
ghl_m1_fd_error_allows_one_sided_fallback(const ghl_error_codes_t error) {

  return error == ghl_error_m1_implicit_admissibility;
}

static inline bool ghl_m1_schedule_error_allows_retry(const ghl_error_codes_t error) {

  return error == ghl_error_m1_implicit_admissibility
         || error == ghl_error_m1_invalid_implicit_jacobian
         || error == ghl_error_m1_implicit_solve_failure;
}

/* Callers supply local diagnostics or validate the output pointer first. */
static inline void ghl_m1_initialize_implicit_solve_diagnostics(
      ghl_m1_implicit_solve_diagnostics *restrict diagnostics) {
  *diagnostics = (ghl_m1_implicit_solve_diagnostics){ .fallback_substeps = 1,
                                                      .residual_max_norm = INFINITY,
                                                      .residual_scaled_norm = INFINITY };
}

/* Restore a normalized norm with validated positive finite operand scales.
 * The computed norm remains checked: cancellation or range failures must not
 * publish an invalid ratio. A result that is not representable in double is
 * rejected with ghl_error_m1_invalid_state. */
ghl_error_codes_t ghl_m1_finish_scaled_norm_ratio(
      double x_scale,
      double A_scale,
      double denom,
      double scaled_norm,
      double *ratio);

/* Restore the binary scale of ||L^T x|| after diagonal equilibration.
 * For nonzero x, a zero normalized norm signals loss of the contraction.
 * The final ratio itself may legitimately round to zero. */
static inline ghl_error_codes_t ghl_m1_finish_equilibrated_norm_ratio(
      const double scaled_norm,
      const int exponent,
      const double denom,
      double *restrict ratio) {
  int e;
  const double fraction = frexp(denom, &e);
  const double result = scalbn(scaled_norm / fraction, exponent - e);
  if(!isfinite(result) || scaled_norm == 0.0) {
    return ghl_error_m1_invalid_state;
  }
  *ratio = result;
  return ghl_success;
}

/* Evaluate sqrt(x^T A x)/denom without materializing an overflow- or
 * underflow-prone quadratic form. A is assumed finite SPD and denom positive. */
static inline ghl_error_codes_t ghl_m1_scaled_norm_ratio(
      const double A[3][3],
      const double x[3],
      const double denom,
      double *restrict ratio) {

  if(!isfinite(denom) || denom <= 0.0 || ratio == NULL) {
    return ghl_error_m1_invalid_state;
  }

  double x_scale = 0.0;
  double A_scale = 0.0;
  for(int i = 0; i < 3; ++i) {
    if(!isfinite(x[i])) {
      return ghl_error_m1_invalid_state;
    }
    x_scale = fmax(x_scale, fabs(x[i]));
    for(int j = 0; j < 3; ++j) {
      if(!isfinite(A[i][j])) {
        return ghl_error_m1_invalid_metric;
      }
      A_scale = fmax(A_scale, fabs(A[i][j]));
    }
  }
  if(x_scale == 0.0) {
    *ratio = 0.0;
    return ghl_success;
  }
  if(A_scale == 0.0) {
    return ghl_error_m1_invalid_metric;
  }

  /* Uniform scaling can turn a small positive diagonal into zero. In
   * that case use A = D B D with binary diagonal D and factor B instead.
   * Normalize D x by a common power of two before forming its norm. */
  const double min_diagonal = fmin(A[0][0], fmin(A[1][1], A[2][2]));
  if(min_diagonal <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }
  const bool equilibrate = min_diagonal < DBL_MIN * A_scale;
  int axis[3], exponent = 0;
  double normalized[3];
  if(equilibrate) {
    exponent = 2 * (DBL_MIN_EXP - DBL_MANT_DIG);
    for(int i = 0; i < 3; ++i) {
      axis[i] = ilogb(A[i][i]) / 2;
      if(x[i] != 0.0) {
        const int power = ilogb(fabs(x[i])) + axis[i];
        if(power > exponent) {
          exponent = power;
        }
      }
    }
    for(int i = 0; i < 3; ++i) {
      normalized[i] = scalbn(x[i], axis[i] - exponent);
    }
  }
  else {
    for(int i = 0; i < 3; ++i) {
      normalized[i] = x[i] / x_scale;
    }
  }

  /* Cholesky turns the contraction into a sum of squares. */
  double L[3][3] = { { 0.0 } };
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j <= i; ++j) {
      double value
            = equilibrate ? scalbn(A[i][j], -axis[i] - axis[j]) : A[i][j] / A_scale;
      for(int k = 0; k < j; ++k) {
        value -= L[i][k] * L[j][k];
      }
      if(i == j) {
        if(!isfinite(value) || value <= 0.0) {
          return ghl_error_m1_invalid_metric;
        }
        L[i][j] = sqrt(value);
      }
      else {
        /* The positive pivots of the normalized SPD factor bound this ratio. */
        L[i][j] = value / L[j][j];
      }
    }
  }

  double LT_x[3] = { 0.0, 0.0, 0.0 };
  for(int i = 0; i < 3; ++i) {
    for(int j = i; j < 3; ++j) {
      LT_x[i] += L[j][i] * normalized[j];
    }
  }
  const double scaled_norm
        = sqrt(LT_x[0] * LT_x[0] + LT_x[1] * LT_x[1] + LT_x[2] * LT_x[2]);
  if(equilibrate) {
    return ghl_m1_finish_equilibrated_norm_ratio(scaled_norm, exponent, denom, ratio);
  }
  return ghl_m1_finish_scaled_norm_ratio(x_scale, A_scale, denom, scaled_norm, ratio);
}

static inline ghl_error_codes_t ghl_m1_scaled_covector_norm_ratio(
      const double gammaUU[3][3],
      const double F_cov[3],
      const double E,
      double *restrict flux_factor) {
  return ghl_m1_scaled_norm_ratio(gammaUU, F_cov, E, flux_factor);
}

static inline ghl_error_codes_t ghl_m1_scaled_vector_norm(
      const double gammaDD[3][3],
      const double V_con[3],
      double *restrict magnitude) {
  return ghl_m1_scaled_norm_ratio(gammaDD, V_con, 1.0, magnitude);
}

static inline ghl_error_codes_t
ghl_m1_validate_direction(const ghl_m1_direction_t direction) {

  /* The directions are contiguous from zero. Unsigned comparison also
   * rejects negative casts, regardless of the enum's underlying signedness. */
  if((unsigned)direction > (unsigned)ghl_m1_dirn2) {
    return ghl_error_m1_invalid_state;
  }

  return ghl_success;
}

static inline ghl_error_codes_t ghl_m1_lorentz_factor(
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const double VU[3],
      double *restrict W_out) {
  double V_mag;
  const ghl_error_codes_t norm_error
        = ghl_m1_scaled_vector_norm(metric->gammaDD, VU, &V_mag);
  if(norm_error != ghl_success || V_mag > 1.0 + 1.0e-4) {
    return ghl_error_u0_singular;
  }
  double inverse_W2 = (1.0 - V_mag) * (1.0 + V_mag);
  if(inverse_W2 < 1.0e-4) {
    /* Evaluate alpha^2 - gamma_ij (v+beta)^i (v+beta)^j before
     * division can move the velocity across the light cone. A common
     * binary scale keeps the lapse square in range. Face velocities
     * supplied directly in the Eulerian frame have unit scale. */
    const int exponent = prims ? ilogb(metric->lapse) : 0;
    const double alpha = prims ? scalbn(metric->lapse, -exponent) : 1.0;
    ghl_m1_compensated_pair u[3];
    for(int i = 0; i < 3; ++i) {
      if(prims) {
        u[i] = ghl_m1_compensated_sum(prims->vU[i], metric->betaU[i]);
        u[i].hi = scalbn(u[i].hi, -exponent);
        u[i].lo = scalbn(u[i].lo, -exponent);
      }
      else {
        u[i] = (ghl_m1_compensated_pair){ VU[i], 0.0 };
      }
    }
    ghl_m1_compensated_pair gap = { 0.0, 0.0 };
    ghl_m1_add_product(&gap, alpha, alpha);
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        const double g = metric->gammaDD[i][j];
        ghl_m1_add_triple_product(&gap, -u[i].hi, g, u[j].hi);
        if(u[i].lo != 0.0) {
          ghl_m1_add_triple_product(&gap, -2.0 * u[i].lo, g, u[j].hi);
          ghl_m1_add_triple_product(&gap, -u[i].lo, g, u[j].lo);
        }
      }
    }
    inverse_W2 = (gap.hi + gap.lo) / SQR(alpha);
    if(!isfinite(inverse_W2) || inverse_W2 <= 0.0 || inverse_W2 > 1.0) {
      return ghl_error_u0_singular;
    }
  }
  *W_out = 1.0 / sqrt(inverse_W2);
  return ghl_success;
}

static inline ghl_error_codes_t ghl_m1_compute_eulerian_velocity_validated(
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      double VU[3],
      double VD[3],
      double *restrict W_out) {

  const double alpha = metric->lapse;
  if(!isfinite(alpha) || alpha <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }

  for(int i = 0; i < 3; i++) {
    if(!isfinite(prims->vU[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  for(int i = 0; i < 3; i++) {
    /* Direct division keeps a numerator equal to the lapse exactly
     * luminal, even if alpha * (1/alpha) rounds below one. */
    VU[i] = (prims->vU[i] + metric->betaU[i]) / alpha;
  }

  if(VD != NULL) {
    for(int i = 0; i < 3; ++i) {
      VD[i] = ghl_m1_compensated_dot3(metric->gammaDD[i], VU);
    }
  }

  return ghl_m1_lorentz_factor(metric, prims, VU, W_out);
}

/* Same check, also exposing the unsquared flux factor it computes so a caller
 * (for example the admissibility-fallback pressure construction) can reuse
 * the validated norm instead of recomputing the identical value. */
static inline ghl_error_codes_t ghl_m1_validate_realizability_state_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const double tol_factor,
      double *restrict flux_factor_sq_out,
      double *restrict flux_factor_out) {

  const bool positive = m1_params->state_admission == ghl_m1_state_admission_positive;
  if(!isfinite(rad_state->E)
     || (positive ? rad_state->E < 0.0 : rad_state->E < m1_params->E_floor)) {
    return ghl_error_m1_invalid_state;
  }
  for(int i = 0; i < 3; i++) {
    if(!isfinite(rad_state->F[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  const bool vacuum = positive && rad_state->E == 0.0;
  if(vacuum
     && (rad_state->F[0] != 0.0 || rad_state->F[1] != 0.0 || rad_state->F[2] != 0.0)) {
    return ghl_error_m1_invalid_state;
  }
  /* A unit denominator at exact vacuum preserves the metric checks without
   * dividing by zero. The flux norm is exactly zero there. */
  double flux_factor;
  const ghl_error_codes_t error = ghl_m1_scaled_covector_norm_ratio(
        metric->gammaUU, rad_state->F, vacuum ? 1.0 : rad_state->E, &flux_factor);
  if(error != ghl_success) {
    return error;
  }
  const double cone_factor = 1.0 - m1_params->epsilon_c;
  const double permitted_flux_factor = sqrt(cone_factor);
  const double scale = fmax(flux_factor, permitted_flux_factor);
  if(flux_factor > permitted_flux_factor
     && flux_factor - permitted_flux_factor > tol_factor * DBL_EPSILON * scale) {
    return ghl_error_m1_invalid_state;
  }

  if(flux_factor_sq_out != NULL) {
    *flux_factor_sq_out = flux_factor * flux_factor;
  }
  if(flux_factor_out != NULL) {
    *flux_factor_out = flux_factor;
  }

  return ghl_success;
}

static inline ghl_error_codes_t ghl_m1_validate_realizability_state(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const double tol_factor,
      double *restrict flux_factor_sq_out) {
  return ghl_m1_validate_realizability_state_flux(
        m1_params, metric, rad_state, tol_factor, flux_factor_sq_out, NULL);
}

/* Write gamma = D g D with binary diagonal D. Scaling each axis
 * separately keeps the Cholesky pivots in range for stretched grids. */
static inline bool ghl_m1_scale_pressure_metric(
      const ghl_metric_quantities *metric,
      int axis[3],
      double g[3][3]) {
  const double largest = fmax(
        metric->gammaDD[0][0], fmax(metric->gammaDD[1][1], metric->gammaDD[2][2]));
  const double smallest = fmin(
        metric->gammaDD[0][0], fmin(metric->gammaDD[1][1], metric->gammaDD[2][2]));
  const bool equilibrate = smallest < 4.0 * DBL_MIN * largest;
  for(int i = 0; i < 3; ++i) {
    const double diagonal = metric->gammaDD[i][i];
    if(!isfinite(diagonal) || diagonal <= 0.0) {
      return false;
    }
    axis[i] = ilogb(equilibrate ? diagonal : largest) / 2;
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      g[i][j] = scalbn(metric->gammaDD[i][j], -axis[i] - axis[j]);
      if(!isfinite(g[i][j])) {
        return false;
      }
    }
  }
  return true;
}

/* A metric congruence tests a covariant tensor in an orthonormal basis.
 * minimum_eigen_scale accounts for cancellation in a normalized covariance;
 * pressure uses zero to retain its tensor-relative tolerance and zero gate. */
static inline ghl_error_codes_t ghl_m1_validate_lowered_tensor_psd(
      const double g[3][3],
      const int axis[3],
      const double A[3][3],
      const double minimum_eigen_scale) {

  double scale = 0.0;
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      if(!isfinite(A[i][j])) {
        return ghl_error_m1_invalid_state;
      }
      scale = fmax(scale, fabs(A[i][j]));
    }
  }
  if(scale <= 0.0) {
    return minimum_eigen_scale > 0.0 ? ghl_success : ghl_error_m1_invalid_state;
  }

  /* A congruence preserves positive semidefiniteness and the metric Cholesky
   * factor provides a numerically well-scaled representative. */
  double L[3][3] = { { 0.0 } };
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j <= i; ++j) {
      double value = g[i][j];
      for(int k = 0; k < j; ++k) {
        value -= L[i][k] * L[j][k];
      }
      if(i == j) {
        if(!isfinite(value) || value <= 0.0) {
          return ghl_error_m1_invalid_state;
        }
        L[i][j] = sqrt(value);
      }
      else {
        /* Normalized entries and the preceding positive pivots bound all
         * off-diagonal factors of this 3x3 Cholesky decomposition. */
        L[i][j] = value / L[j][j];
      }
    }
  }
  /* Range-safe lowering can now succeed even for a metric whose
   * determinant cannot be represented. Check det(gamma) from the
   * normalized Cholesky pivots without cubing the metric scale. */
  const int exponent = axis[0] + axis[1] + axis[2];
  /* Each scaled diagonal is below four, so det(g) < 2^6. */
  if(exponent >= DBL_MAX_EXP / 2 - 3) {
    const double log_det
          = 2.0 * (exponent * log(2.0) + log(L[0][0]) + log(L[1][1]) + log(L[2][2]));
    if(log_det > log(DBL_MAX)) {
      return ghl_error_m1_invalid_state;
    }
  }
  double Linv[3][3] = { { 0.0 } };
  for(int col = 0; col < 3; ++col) {
    Linv[col][col] = 1.0 / L[col][col];
    for(int row = col + 1; row < 3; ++row) {
      double value = 0.0;
      for(int k = col; k < row; ++k) {
        value -= L[row][k] * Linv[k][col];
      }
      Linv[row][col] = value / L[row][row];
    }
  }
  double B[3][3] = { { 0.0 } };
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      for(int k = 0; k < 3; ++k) {
        for(int l = 0; l < 3; ++l) {
          B[i][j] += Linv[i][k] * A[k][l] * Linv[j][l];
        }
      }
    }
  }

  double eigen_scale = minimum_eigen_scale;
  for(int i = 0; i < 3; ++i) {
    for(int j = i + 1; j < 3; ++j) {
      const double symmetric = 0.5 * (B[i][j] + B[j][i]);
      B[i][j] = symmetric;
      B[j][i] = symmetric;
    }
    for(int j = 0; j < 3; ++j) {
      /* B entries are accumulated products of the finite validated A entries
       * and the inverse Cholesky factors of the same SPD metric.  Products of
       * finite factors alone do not prove the accumulated B entry stays
       * representable. */
      if(!isfinite(B[i][j])) {
        return ghl_error_m1_invalid_state;
      }
      eigen_scale = fmax(eigen_scale, fabs(B[i][j]));
    }
  }
  if(eigen_scale <= 0.0) {
    return ghl_error_m1_invalid_state;
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      B[i][j] /= eigen_scale;
    }
  }

  /* Pressure uses its tensor norm. Covariance also uses its normalized
   * energy scale so subtraction roundoff near the streaming limit does not
   * become order-one after normalization by a nearly zero covariance. */
  const double eigenvalue_tolerance = 1024.0 * DBL_EPSILON;
  ghl_m1_jacobi_eigenvalues(B);
  for(int i = 0; i < 3; ++i) {
    /* The finite Jacobi rotations preserve finite diagonal entries. */
    if(B[i][i] < -eigenvalue_tolerance) {
      return ghl_error_m1_invalid_state;
    }
  }
  return ghl_success;
}

/* Check pressure alone, retaining the existing nonzero-tensor contract. */
static inline ghl_error_codes_t ghl_m1_validate_closure_tensor_psd(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_closure *restrict closure) {

  int axis[3];
  double g[3][3], A[3][3];
  if(!ghl_m1_scale_pressure_metric(metric, axis, g)) {
    return ghl_error_m1_invalid_state;
  }
  ghl_m1_lower_spatial_tensor(metric, closure->P, A);
  /* A common positive scale leaves the relative pressure test unchanged. */
  if(axis[0] != axis[1] || axis[0] != axis[2]) {
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        A[i][j] = scalbn(A[i][j], -axis[i] - axis[j]);
      }
    }
  }
  return ghl_m1_validate_lowered_tensor_psd(g, axis, A, 0.0);
}

/* Form the covariance in the scaled basis using D P D / E and
 * D^{-1} F / E. Combining exponents avoids overflowing either ratio. */
static inline ghl_error_codes_t ghl_m1_validate_closure_covariance_psd(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure) {

  if(!isfinite(rad_state->E) || rad_state->E <= 0.0) {
    return ghl_error_m1_invalid_state;
  }
  int axis[3], energy_exponent;
  double g[3][3], pressure[3][3], flux[3];
  if(!ghl_m1_scale_pressure_metric(metric, axis, g)) {
    return ghl_error_m1_invalid_state;
  }
  const double energy_mantissa = frexp(rad_state->E, &energy_exponent);
  for(int i = 0; i < 3; ++i) {
    if(!isfinite(rad_state->F[i])) {
      return ghl_error_m1_invalid_state;
    }
    int flux_exponent;
    const double flux_mantissa = frexp(rad_state->F[i], &flux_exponent);
    flux[i] = scalbn(
          flux_mantissa / energy_mantissa, flux_exponent - energy_exponent - axis[i]);
    if(!isfinite(flux[i])) {
      return ghl_error_m1_invalid_state;
    }
    for(int j = 0; j < 3; ++j) {
      if(!isfinite(closure->P[i][j])) {
        return ghl_error_m1_invalid_state;
      }
      int pressure_exponent;
      const double pressure_mantissa = frexp(closure->P[i][j], &pressure_exponent);
      pressure[i][j] = scalbn(
            pressure_mantissa / energy_mantissa,
            pressure_exponent + axis[i] + axis[j] - energy_exponent);
      if(!isfinite(pressure[i][j])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }
  double covariance[3][3] = { { 0.0 } };
  for(int i = 0; i < 3; ++i) {
    for(int j = i; j < 3; ++j) {
      double lowered_pressure = 0.0;
      for(int k = 0; k < 3; ++k) {
        for(int l = 0; l < 3; ++l) {
          lowered_pressure += ghl_m1_tensor_term(g[i][k], g[j][l], pressure[k][l]);
        }
      }
      covariance[i][j] = covariance[j][i] = lowered_pressure - flux[i] * flux[j];
    }
  }
  return ghl_m1_validate_lowered_tensor_psd(g, axis, covariance, 1.0);
}

static inline ghl_error_codes_t ghl_m1_validate_closure_tensor(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure) {

  for(int i = 0; i < 3; i++) {
    for(int j = 0; j < 3; j++) {
      if(!isfinite(closure->P[i][j])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }

  double traceP = 0.0;
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      traceP += metric->gammaDD[i][j] * closure->P[i][j];
    }
  }
  const double trace_scale = fmax(fabs(traceP), fabs(rad_state->E));
  if(!isfinite(traceP)
     || fabs(traceP - rad_state->E) > 128.0 * DBL_EPSILON * trace_scale) {
    return ghl_error_m1_invalid_state;
  }

  for(int i = 0; i < 3; ++i) {
    for(int j = i + 1; j < 3; ++j) {
      const double pair_scale = fmax(fabs(closure->P[i][j]), fabs(closure->P[j][i]));
      if(fabs(closure->P[i][j] - closure->P[j][i]) > 64.0 * DBL_EPSILON * pair_scale) {
        return ghl_error_m1_invalid_state;
      }
    }
  }

  return ghl_success;
}

static inline ghl_error_codes_t ghl_m1_validate_transport_velocity(
      const ghl_metric_quantities *restrict metric,
      const double velocity[3]) {

  double magnitude;
  const ghl_error_codes_t error
        = ghl_m1_scaled_vector_norm(metric->gammaDD, velocity, &magnitude);
  if(error != ghl_success) {
    return error;
  }
  if(magnitude > 1.0 + 128.0 * DBL_EPSILON) {
    return ghl_error_m1_invalid_state;
  }
  return ghl_success;
}

/* Private production decomposition used by closure diagnostics and unit
 * oracles. Outputs are contravariant spatial tensors and are transactional. */
ghl_error_codes_t ghl_m1_compute_minerbo_decomposition(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      double Pthin[3][3],
      double Pthick[3][3]);

/* Same closure under a distinct symbol for in-tree callers that must not go
 * through the interposable public entry point. */
ghl_error_codes_t ghl_m1_compute_closure_minerbo_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure *restrict closure);

#endif // GHL_M1_UTILS_H_
