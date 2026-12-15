#include "ghl_m1_transport.h"
#include "ghl_m1_utils.h"

/* Strict-cone admissibility and retained actual-face factor protocol for the
 * conservative low-order-anchor M1 transport correction. These routines are
 * host-independent: they carry no ownership, redistribution composition, or
 * stage/time semantics. The flat (identity-metric) norm uses the exact
 * hypot chain of the commissioned limiter so Minkowski results are bitwise
 * identical away from the cone boundary; the metric path reuses the validated
 * uniformly scaled SPD Cholesky norm of ghl_m1_utils.h. */

/* Validate the cell metric used by the strict cone and report whether it is
 * exactly the identity. The inverse spatial metric gammaUU must be finite,
 * symmetric to rounding, and positive definite. This check runs for every
 * state, including a zero flux (whose scaled-norm short-circuit would
 * otherwise skip the factorization), so it is performed explicitly here.
 * Returns ghl_success and sets *is_identity on a valid metric; returns
 * ghl_error_m1_invalid_metric otherwise. Both pointers are caller-local and
 * checked at the public boundary. */
static ghl_error_codes_t ghl_m1_transport_validate_cone_metric(
      const ghl_metric_quantities *restrict metric,
      int *restrict is_identity) {

  double A_scale = 0.0;
  int identity = 1;
  static const double unit[3] = { 1.0, 0.0, 0.0 };

  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      if(!isfinite(metric->gammaUU[i][j])) {
        return ghl_error_m1_invalid_metric;
      }
      A_scale = fmax(A_scale, fabs(metric->gammaUU[i][j]));
      if(metric->gammaUU[i][j] != (i == j ? 1.0 : 0.0)) {
        identity = 0;
      }
    }
  }
  if(!(A_scale > 0.0)) {
    return ghl_error_m1_invalid_metric;
  }

  for(int i = 0; i < 3; ++i) {
    for(int j = i + 1; j < 3; ++j) {
      if(fabs(metric->gammaUU[i][j] - metric->gammaUU[j][i])
         > 64.0 * DBL_EPSILON * A_scale) {
        return ghl_error_m1_invalid_metric;
      }
    }
  }

  double probe_ratio = 0.0;
  if(ghl_m1_scaled_norm_ratio(metric->gammaUU, unit, 1.0, &probe_ratio) != ghl_success) {
    return ghl_error_m1_invalid_metric;
  }
  *is_identity = identity;
  return ghl_success;
}

/* Admissibility of one M1 state in the strict cone
 *
 *     norm_F <= beam_factor * E,   E >= E_floor (> 0 if E_floor == 0).
 *
 * beam_factor is sqrt(1 - epsilon_c). is_identity selects the exact flat
 * hypot chain (1) or the shared scaled-Cholesky metric norm (0). This
 * predicate guards EVERY trial it sees: a blended (E, F) produced by logical
 * interpolation may be nonfinite or have a norm that overflows even when the
 * endpoints are finite, so it returns 0 (inadmissible) for any nonfinite
 * E or norm rather than letting such a state pass the floor test. The
 * scaled norm checks F directly and hypot propagates nonfinite F. The public
 * entry point handles invalid metrics before evaluating trials. */
static int ghl_m1_transport_state_admissible(
      const double beam_factor,
      const double E_floor,
      const ghl_metric_quantities *restrict metric,
      const int is_identity,
      const double E,
      const double F[3]) {

  double norm_F = 0.0;

  if(!isfinite(E)) {
    return 0;
  }
  if(E_floor > 0.0 ? !(E >= E_floor) : !(E > 0.0)) {
    return 0;
  }

  /* A rounded subnormal norm can hide a superluminal flux. */
  static const double flat[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
  const double (*inverse)[3] = is_identity ? flat : metric->gammaUU;
  const double bound = beam_factor * E;
  if(bound < DBL_MIN) {
    return ghl_m1_scaled_covector_norm_ratio(inverse, F, E, &norm_F) == ghl_success
           && norm_F <= beam_factor;
  }

  if(!is_identity) {
    if(ghl_m1_scaled_norm_ratio(metric->gammaUU, F, 1.0, &norm_F) != ghl_success) {
      return 0;
    }
  }
  else {
    norm_F = hypot(F[0], hypot(F[1], F[2]));
    if(!isfinite(norm_F)) {
      return 0;
    }
  }
  if(norm_F > bound) {
    return 0;
  }
  /* At the rounded boundary also require the strict comparison used by
   * the collision solver. The two evaluation orders can differ by ulps. */
  if(bound - norm_F <= 8.0 * DBL_EPSILON * bound) {
    double factor;
    return ghl_m1_scaled_covector_norm_ratio(inverse, F, E, &factor) == ghl_success
           && factor <= beam_factor;
  }
  return 1;
}

ghl_error_codes_t ghl_m1_compute_covariant_flux_norm(
      const ghl_metric_quantities *restrict metric,
      const double F[3],
      double *restrict norm) {
  if(metric == NULL || F == NULL || norm == NULL) {
    return ghl_error_m1_null_pointer;
  }
  int is_identity;
  const ghl_error_codes_t error
        = ghl_m1_transport_validate_cone_metric(metric, &is_identity);
  if(error != ghl_success) {
    return error;
  }
  if(!isfinite(F[0]) || !isfinite(F[1]) || !isfinite(F[2])) {
    return ghl_error_m1_invalid_state;
  }
  double candidate;
  if(is_identity) {
    candidate = hypot(F[0], hypot(F[1], F[2]));
    if(!isfinite(candidate)) {
      return ghl_error_m1_invalid_state;
    }
  }
  else {
    const ghl_error_codes_t norm_error
          = ghl_m1_scaled_norm_ratio(metric->gammaUU, F, 1.0, &candidate);
    if(norm_error != ghl_success) {
      return norm_error;
    }
  }
  *norm = candidate;
  return ghl_success;
}

/* Bracket an admissible fraction at 0 and an inadmissible one at 1.
 * Stop when the midpoint rounds to either endpoint. */
static inline ghl_error_codes_t bisect_admissible_fraction(
      int (*probe)(double, void *),
      void *context,
      double *fraction) {
  double inside = 0.0;
  double outside = 1.0;
  for(;;) {
    const double midpoint = inside + 0.5 * (outside - inside);
    if(midpoint == inside || midpoint == outside) {
      *fraction = inside;
      return ghl_success;
    }
    const int status = probe(midpoint, context);
    if(status == 1) {
      inside = midpoint;
    }
    else if(status == 0) {
      outside = midpoint;
    }
    else {
      return ghl_error_m1_microphysics_failure;
    }
  }
}

typedef struct {
  const ghl_metric_quantities *metric;
  const double *low_F;
  const double *candidate_F;
  double beam_factor;
  double energy_floor;
  double low_E;
  double candidate_E;
  double dE;
  double dF[3];
  int is_identity;
  bool weighted;
} cone_search;

static int probe_cone_fraction(const double fraction, void *context) {
  const cone_search *search = context;
  double E, F[3];
  if(search->weighted) {
    const double complement = 1.0 - fraction;
    E = complement * search->low_E + fraction * search->candidate_E;
    for(int i = 0; i < 3; ++i) {
      F[i] = complement * search->low_F[i] + fraction * search->candidate_F[i];
    }
  }
  else {
    E = search->low_E + fraction * search->dE;
    for(int i = 0; i < 3; ++i) {
      F[i] = search->low_F[i] + fraction * search->dF[i];
    }
  }
  return ghl_m1_transport_state_admissible(
        search->beam_factor, search->energy_floor, search->metric, search->is_identity,
        E, F);
}

ghl_error_codes_t ghl_m1_transport_cone_blend_factor(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      double energy_floor,
      double low_E,
      const double low_F[3],
      double candidate_E,
      const double candidate_F[3],
      double *restrict theta) {

  double beam_factor = 0.0;
  int is_identity = 1;

  if(m1_params == NULL || low_F == NULL || candidate_F == NULL || theta == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(m1_params->epsilon_c) || m1_params->epsilon_c < 0.0
     || m1_params->epsilon_c >= 1.0) {
    return ghl_error_m1_invalid_epsilon_c;
  }
  if(!isfinite(energy_floor) || energy_floor < 0.0) {
    return ghl_error_m1_invalid_E_floor;
  }
  if(metric != NULL) {
    const ghl_error_codes_t error
          = ghl_m1_transport_validate_cone_metric(metric, &is_identity);
    if(error != ghl_success) {
      return error;
    }
  }
  if(!isfinite(low_E) || !isfinite(low_F[0]) || !isfinite(low_F[1])
     || !isfinite(low_F[2]) || !isfinite(candidate_E) || !isfinite(candidate_F[0])
     || !isfinite(candidate_F[1]) || !isfinite(candidate_F[2])) {
    return ghl_error_m1_invalid_state;
  }

  beam_factor = sqrt(1.0 - m1_params->epsilon_c);

  /* The low-order anchor must itself be admissible. */
  if(!ghl_m1_transport_state_admissible(
           beam_factor, energy_floor, metric, is_identity, low_E, low_F)) {
    return ghl_error_m1_implicit_admissibility;
  }

  /* An admissible candidate uses the full correction; a candidate whose state
   * is nonfinite or whose norm overflows is simply inadmissible and engages
   * the search rather than failing the factor. */
  if(ghl_m1_transport_state_admissible(
           beam_factor, energy_floor, metric, is_identity, candidate_E, candidate_F)) {
    *theta = 1.0;
    return ghl_success;
  }

  cone_search search = { .metric = metric,
                         .low_F = low_F,
                         .candidate_F = candidate_F,
                         .beam_factor = beam_factor,
                         .energy_floor = energy_floor,
                         .low_E = low_E,
                         .candidate_E = candidate_E,
                         .dE = candidate_E - low_E,
                         .is_identity = is_identity };
  for(int i = 0; i < 3; ++i) {
    search.dF[i] = candidate_F[i] - low_F[i];
  }
  /* A finite convex combination can survive an overflowing difference. */
  search.weighted = !isfinite(search.dE) || !isfinite(search.dF[0])
                    || !isfinite(search.dF[1]) || !isfinite(search.dF[2]);
  return bisect_admissible_fraction(probe_cone_fraction, &search, theta);
}

typedef struct {
  double upper[3];
  double trial[3];
  ghl_m1_transport_admissibility_probe probe;
  void *context;
  size_t *evaluations;
} retained_face_search;

static int probe_retained_face_fraction(const double fraction, void *context) {
  retained_face_search *search = context;
  for(int s = 0; s < 3; ++s) {
    search->trial[s] = search->upper[s] * fraction;
  }
  const int status = search->probe(search->trial, search->context);
  ++*search->evaluations;
  return status;
}

ghl_error_codes_t ghl_m1_transport_retained_actual_face_factor(
      double theta[3],
      ghl_m1_transport_admissibility_probe probe,
      void *context,
      size_t *restrict probe_evaluations,
      double *restrict factor) {

  int status = 0;

  if(theta == NULL || probe == NULL || probe_evaluations == NULL || factor == NULL) {
    return ghl_error_m1_null_pointer;
  }
  *probe_evaluations = 0;
  for(int s = 0; s < 3; ++s) {
    if(!isfinite(theta[s]) || theta[s] < 0.0 || theta[s] > 1.0) {
      return ghl_error_m1_invalid_state;
    }
  }

  status = probe(theta, context);
  ++*probe_evaluations;
  if(status != 0 && status != 1) {
    return ghl_error_m1_microphysics_failure;
  }
  if(status == 1) {
    *factor = 1.0;
    return ghl_success;
  }

  retained_face_search search
        = { .probe = probe, .context = context, .evaluations = probe_evaluations };
  status = probe(search.trial, context);
  ++*probe_evaluations;
  if(status != 0 && status != 1) {
    return ghl_error_m1_microphysics_failure;
  }
  if(status != 1) {
    return ghl_error_m1_implicit_admissibility;
  }

  memcpy(search.upper, theta, sizeof(search.upper));
  double inside;
  const ghl_error_codes_t error
        = bisect_admissible_fraction(probe_retained_face_fraction, &search, &inside);
  if(error != ghl_success) {
    return error;
  }

  status = probe_retained_face_fraction(inside, &search);
  if(status != 0 && status != 1) {
    return ghl_error_m1_microphysics_failure;
  }
  if(status != 1) {
    return ghl_error_m1_implicit_admissibility;
  }

  memcpy(theta, search.trial, sizeof(search.trial));
  *factor = inside;
  return ghl_success;
}
