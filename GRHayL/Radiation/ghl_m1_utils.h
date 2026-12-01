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

/* Shared two-limb compensated addition for the Radiation flux, number-flux,
 * and neutrino residual expansions. sum is the exact TwoSum of a+b; add
 * retains both low limbs through the final renormalization. */
typedef struct {
  double hi, lo;
} ghl_m1_compensated_pair;

static inline ghl_m1_compensated_pair ghl_m1_compensated_sum(double a, double b) {
  const double s = a + b, v = s - a;
  return (ghl_m1_compensated_pair){ s, (a - (s - v)) + (b - v) };
}

static inline ghl_m1_compensated_pair
ghl_m1_compensated_add(ghl_m1_compensated_pair a, ghl_m1_compensated_pair b) {
  const ghl_m1_compensated_pair s = ghl_m1_compensated_sum(a.hi, b.hi);
  return ghl_m1_compensated_sum(s.hi, (s.lo + a.lo) + b.lo);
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
  const double direct = a * b - c * d;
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
      double V_con[3],
      double V_cov[3],
      double *restrict W);

/* Same transformation under a distinct symbol for in-tree callers that must not
 * go through the interposable entry point above. */
ghl_error_codes_t ghl_m1_compute_comoving_moments_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving,
      double V_con[3],
      double V_cov[3],
      double *restrict W);

static inline void ghl_m1_lower_spatial_tensor(
      const ghl_metric_quantities *restrict metric,
      const double tensor_UU[3][3],
      double tensor_DD[3][3]) {

  for(int i = 0; i < 3; i++) {
    for(int j = 0; j < 3; j++) {
      double sum = 0.0;
      for(int k = 0; k < 3; k++) {
        for(int l = 0; l < 3; l++) {
          sum += metric->gammaDD[i][k] * metric->gammaDD[j][l] * tensor_UU[k][l];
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

static inline void ghl_m1_initialize_implicit_solve_diagnostics(
      ghl_m1_implicit_solve_diagnostics *restrict diagnostics) {

  if(diagnostics == NULL) {
    return;
  }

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

  /* Factor the uniformly scaled SPD matrix and evaluate ||L^T x||_2.
   * Summing x^T A x directly is range-safe after scaling, but can still lose
   * its small positive result through cancellation for an ill-conditioned
   * metric.  Cholesky turns the contraction into a sum of squares. */
  double L[3][3] = { { 0.0 } };
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j <= i; ++j) {
      double value = A[i][j] / A_scale;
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
      LT_x[i] += L[j][i] * (x[j] / x_scale);
    }
  }
  /* Each normalized component is bounded by the unit-scaled Cholesky factor, so
   * the sum of squares cannot overflow. */
  const double scaled_norm
        = sqrt(LT_x[0] * LT_x[0] + LT_x[1] * LT_x[1] + LT_x[2] * LT_x[2]);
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

static inline ghl_error_codes_t ghl_m1_compute_eulerian_velocity_validated(
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      double V_con[3],
      double V_cov[3],
      double *restrict W_out) {

  const double alpha = metric->lapse;
  if(!isfinite(alpha) || alpha <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }
  const double inv_alpha = 1.0 / alpha;

  for(int i = 0; i < 3; i++) {
    if(!isfinite(prims->vU[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  for(int i = 0; i < 3; i++) {
    V_con[i] = (prims->vU[i] + metric->betaU[i]) * inv_alpha;
  }

  if(V_cov != NULL) {
    ghl_raise_lower_vector_3D(metric->gammaDD, V_con, V_cov);
  }

  /* The Eulerian velocity is already available above.  Computing W from it
   * avoids cancellation in g00 + 2 g0i v^i + gij v^i v^j at Eulerian rest. */
  double V_mag;
  const ghl_error_codes_t norm_error
        = ghl_m1_scaled_vector_norm(metric->gammaDD, V_con, &V_mag);
  if(norm_error != ghl_success || V_mag >= 1.0) {
    return ghl_error_u0_singular;
  }
  const double W = 1.0 / sqrt((1.0 - V_mag) * (1.0 + V_mag));
  /* The successful norm is finite and nonnegative, and V_mag < 1.
   * Double spacing below one bounds W well below overflow. */

  *W_out = W;
  return ghl_success;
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

  if(!isfinite(rad_state->E) || rad_state->E < m1_params->E_floor) {
    return ghl_error_m1_invalid_state;
  }
  for(int i = 0; i < 3; i++) {
    if(!isfinite(rad_state->F[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  double flux_factor;
  const ghl_error_codes_t error = ghl_m1_scaled_covector_norm_ratio(
        metric->gammaUU, rad_state->F, rad_state->E, &flux_factor);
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

/* A metric congruence tests a covariant tensor in an orthonormal basis.
 * minimum_eigen_scale accounts for cancellation in a normalized covariance;
 * pressure uses zero to retain its tensor-relative tolerance and zero gate. */
static inline ghl_error_codes_t ghl_m1_validate_lowered_tensor_psd(
      const ghl_metric_quantities *restrict metric,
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
  double gamma_scale = 0.0;
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      gamma_scale = fmax(gamma_scale, fabs(metric->gammaDD[i][j]));
    }
  }
  /* The finite, nonzero lowered tensor above requires a finite, nonzero
   * metric scale. A zero/nonfinite metric was already rejected through A. */
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j <= i; ++j) {
      double value = metric->gammaDD[i][j] / gamma_scale;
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
       * representable. Retain this finite guard in the coverage denominator. */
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

  double A[3][3] = { { 0.0 } };
  ghl_m1_lower_spatial_tensor(metric, closure->P, A);
  return ghl_m1_validate_lowered_tensor_psd(metric, A, 0.0);
}

/* Eulerian moments require C^{ij} = P^{ij} - F^i F^j/E to be PSD.
 * F is stored covariantly. Form C_ij/(E*gamma_scale) using normalized
 * metric and moments before the dyad or metric products. The shared
 * congruence then yields C in an orthonormal basis divided by E.
 * Binary scaling avoids materializing E*gamma_scale or F_i*F_j. */
static inline ghl_error_codes_t ghl_m1_validate_closure_covariance_psd(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure) {

  if(!isfinite(rad_state->E) || rad_state->E <= 0.0) {
    return ghl_error_m1_invalid_state;
  }
  double gamma_scale = 0.0;
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      if(!isfinite(metric->gammaDD[i][j])) {
        return ghl_error_m1_invalid_state;
      }
      gamma_scale = fmax(gamma_scale, fabs(metric->gammaDD[i][j]));
    }
  }
  if(gamma_scale <= 0.0) {
    return ghl_error_m1_invalid_state;
  }
  int energy_exponent, metric_exponent, root_exponent;
  const double energy_mantissa = frexp(rad_state->E, &energy_exponent);
  const double metric_mantissa = frexp(gamma_scale, &metric_exponent);
  const double root_mantissa = frexp(sqrt(gamma_scale), &root_exponent);
  double g[3][3], pressure[3][3], flux[3];
  for(int i = 0; i < 3; ++i) {
    if(!isfinite(rad_state->F[i])) {
      return ghl_error_m1_invalid_state;
    }
    int flux_exponent;
    const double flux_mantissa = frexp(rad_state->F[i], &flux_exponent);
    flux[i] = scalbn(
          flux_mantissa / (energy_mantissa * root_mantissa),
          flux_exponent - energy_exponent - root_exponent);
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
            pressure_mantissa * metric_mantissa / energy_mantissa,
            pressure_exponent + metric_exponent - energy_exponent);
      if(!isfinite(pressure[i][j])) {
        return ghl_error_m1_invalid_state;
      }
      g[i][j] = metric->gammaDD[i][j] / gamma_scale;
    }
  }
  double covariance[3][3] = { { 0.0 } };
  for(int i = 0; i < 3; ++i) {
    for(int j = i; j < 3; ++j) {
      double lowered_pressure = 0.0;
      for(int k = 0; k < 3; ++k) {
        for(int l = 0; l < 3; ++l) {
          lowered_pressure += g[i][k] * g[j][l] * pressure[k][l];
        }
      }
      covariance[i][j] = covariance[j][i] = lowered_pressure - flux[i] * flux[j];
    }
  }
  return ghl_m1_validate_lowered_tensor_psd(metric, covariance, 1.0);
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
  if(fabs(traceP - rad_state->E) > 128.0 * DBL_EPSILON * trace_scale) {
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
