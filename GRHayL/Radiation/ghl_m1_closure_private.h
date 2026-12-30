#ifndef GHL_M1_CLOSURE_PRIVATE_H_
#define GHL_M1_CLOSURE_PRIVATE_H_

#include "ghl_m1.h"
#include <float.h>

/*
 * Private closure machinery shared with radiation kernels and focused tests.
 * This header is not installed and is not part of the public M1 API.
 */
/*
 * Fixed-fluid derivatives used by the coupled collision linearization.
 * false requests finite differences for a branch or unrepresentable result.
 */
bool ghl_m1_closure_private_radiation_derivatives(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const ghl_m1_closure *closure,
      double dP[4][3][3]);

ghl_error_codes_t ghl_m1_closure_private_prepare(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      ghl_m1_collision_geometry *geometry,
      ghl_m1_collision_species_prepared *species);

bool ghl_m1_comoving_minerbo_projection(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const ghl_m1_closure *closure,
      const ghl_m1_collision_geometry *g,
      double *J,
      double projected[3]);

bool ghl_m1_eulerian_minerbo_projection(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *rad,
      const ghl_m1_closure *closure,
      const double V[3],
      double W,
      double f,
      const double F[3],
      double *J,
      double projected[3]);

/*
 * Exact-trial preparation shared by the coupled grey source and Jacobian.
 * Implemented in ghl_m1_comoving_moments.c; declared here so general M1
 * kernels and the neutrino coupled source agree on its signature.
 */
ghl_error_codes_t ghl_m1_compute_comoving_moments_prepared(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const ghl_m1_closure *closure,
      const ghl_m1_collision_geometry *geometry,
      ghl_m1_comoving *moments);
bool ghl_m1_closure_private_prepared_derivatives(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const ghl_m1_collision_geometry *geometry,
      const ghl_m1_collision_species_prepared *species,
      double dP[4][3][3]);

typedef struct {
  double a, b, p, u, k, slope, w[3], norm, residual, da, db, dp, dw[3], gradient[3],
        derivative;
} ghl_m1_comoving_trial;

typedef struct {
  double z, lo, hi;
  bool converged;
} ghl_m1_comoving_bracket;

/* Take one safeguarded step on x - |H|/J, with z = 1-x. */
static inline ghl_error_codes_t ghl_m1_comoving_root_step(
      const ghl_m1_parameters *params,
      const ghl_m1_comoving_trial *t,
      ghl_m1_comoving_bracket *bracket,
      ghl_m1_closure *result) {
  if(!isfinite(t->residual) || !(t->k > 0.0 && t->u > 0.0)) {
    return ghl_error_m1_invalid_state;
  }
  const double z = bracket->z;
  result->root_residual = fabs(t->residual) * ((1.0 - z) + t->norm);
  const double tol = fmin(params->closure_root_tolerance, 8.0 * DBL_EPSILON);
  bracket->converged
        = fabs(t->residual) <= tol * fmin(1.0, t->u) || (z == 0.0 && t->residual < 0.0);
  if(bracket->converged) {
    return ghl_success;
  }
  if(result->root_iterations >= params->closure_root_max_iterations) {
    return ghl_error_m1_closure_residual_too_large;
  }
  if(t->residual > 0.0) {
    bracket->lo = z;
  }
  else {
    bracket->hi = z;
  }
  const double slope = t->derivative - t->residual;
  const double next = slope > 0.0 ? z + t->residual * t->norm / slope : 1.0 - t->norm;
  bracket->z = next > bracket->lo && next < bracket->hi
                     ? next
                     : 0.5 * (bracket->lo + bracket->hi);
  ++result->root_iterations;
  return ghl_success;
}

typedef struct {
  double P[3][3];
  double chi;
  double residual;
  double normalized_residual;
  double physical_xi;
} ghl_m1_closure_evaluation;

typedef struct {
  double xi;
  int iterations;
  ghl_m1_closure_solve_status_t status;
  ghl_m1_closure_evaluation evaluation;
} ghl_m1_closure_root_result;

typedef ghl_error_codes_t (*ghl_m1_closure_evaluator)(
      void *context,
      double xi,
      ghl_m1_closure_evaluation *evaluation);

ghl_error_codes_t ghl_m1_closure_private_evaluate_invariant(
      double J,
      double H2,
      double scale,
      double xi,
      double *H2_clipped,
      double *residual,
      double *normalized_residual,
      double *physical_xi);

ghl_error_codes_t ghl_m1_closure_private_finalize_fallback(
      ghl_error_codes_t conversion_error,
      const ghl_m1_comoving *comoving,
      const ghl_m1_closure *candidate,
      ghl_m1_closure *closure);

/*
 * Check the fallback tensor before writing any output.
 * Kept separate from pressure construction so rejection is directly testable.
 */
ghl_error_codes_t ghl_m1_closure_private_publish_fallback(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *rad_state,
      ghl_m1_closure *candidate,
      ghl_m1_closure *closure);

ghl_error_codes_t ghl_m1_closure_private_eulerian_pressure(
      const ghl_metric_quantities *metric,
      const ghl_m1_rad_state *rad_state,
      const double flux_factor,
      double P[3][3],
      double *restrict chi_out);

ghl_error_codes_t ghl_m1_closure_private_construct_eulerian_pressure(
      double energy,
      const double gammaUU[3][3],
      double flux_factor,
      const double direction[3],
      double P[3][3],
      double *chi);

ghl_error_codes_t ghl_m1_closure_private_check_residual_gate(
      double normalized_residual,
      double residual_tolerance);

ghl_error_codes_t ghl_m1_closure_private_solve_root(
      const ghl_m1_parameters *params,
      ghl_m1_closure_evaluator evaluate,
      void *context,
      ghl_m1_closure_root_result *root);

#endif // GHL_M1_CLOSURE_PRIVATE_H_
