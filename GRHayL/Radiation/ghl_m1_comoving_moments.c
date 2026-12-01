#include "ghl_m1.h"
#include "ghl_m1_utils.h"
#include "ghl_m1_closure_private.h"

static ghl_error_codes_t ghl_m1_validate_inputs(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure) {

  ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(m1_params, metric, rad_state, 64.0, NULL);
  if(error != ghl_success) {
    return error;
  }

  return ghl_m1_validate_closure_tensor(metric, rad_state, closure);
}

static ghl_error_codes_t ghl_m1_compute_comoving_moments_internal(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving,
      double V_con[3],
      double V_cov[3],
      double *restrict W_out,
      const ghl_m1_collision_geometry *geometry) {
  if(m1_params == NULL || metric == NULL || prims == NULL || rad_state == NULL
     || closure == NULL || comoving == NULL || V_con == NULL || V_cov == NULL
     || W_out == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_error_codes_t error
        = ghl_m1_validate_inputs(m1_params, metric, rad_state, closure);
  if(error != ghl_success) {
    return error;
  }

  double W = 0.0;
  if(geometry && geometry->valid) {
    W = geometry->W;
    for(int i = 0; i < 3; ++i) {
      V_con[i] = geometry->VU[i];
      V_cov[i] = geometry->VD[i];
    }
  }
  else {
    error = ghl_m1_compute_eulerian_velocity_validated(metric, prims, V_con, NULL, &W);
    if(error != ghl_success) {
      return error;
    }
    ghl_raise_lower_vector_3D(metric->gammaDD, V_con, V_cov);
  }

  double F_con[3];
  ghl_raise_lower_vector_3D(metric->gammaUU, rad_state->F, F_con);
  const double FdotV = rad_state->F[0] * V_con[0] + rad_state->F[1] * V_con[1]
                       + rad_state->F[2] * V_con[2];

  double P_DD[3][3];
  ghl_m1_lower_spatial_tensor(metric, closure->P, P_DD);
  const double PVV = ghl_compute_vec2_from_vec3D(P_DD, V_con);

  ghl_m1_comoving candidate = { 0 };
  double J = SQR(W) * (rad_state->E - 2.0 * FdotV + PVV);
  if(!isfinite(J)) {
    /* Evaluate the same contraction in units of its largest input. The
     * unscaled 2*FdotV can overflow even when the signed sum is finite. */
    double scale = fabs(rad_state->E);
    for(int i = 0; i < 3; ++i) {
      scale = fmax(scale, fabs(rad_state->F[i]));
      for(int j = 0; j < 3; ++j) {
        scale = fmax(scale, fabs(P_DD[i][j]));
      }
    }
    /* Realizability established E > 0 and finite F; closure validation
     * already checked this same lowered pressure tensor for finiteness. */
    double scaled_FdotV = 0.0, scaled_PVV = 0.0;
    for(int i = 0; i < 3; ++i) {
      scaled_FdotV += (rad_state->F[i] / scale) * V_con[i];
      for(int j = 0; j < 3; ++j) {
        scaled_PVV += (P_DD[i][j] / scale) * V_con[i] * V_con[j];
      }
    }
    const double scaled_J = (rad_state->E / scale - 2.0 * scaled_FdotV) + scaled_PVV;
    J = (scaled_J * W) * W * scale;
  }
  // Keep this admissibility guard in all builds: negative/non-finite comoving
  // energy density is unphysical and must be rejected deterministically.
  if(!isfinite(J) || J < 0.0) {
    return ghl_error_m1_invalid_state;
  }
  candidate.J = J;

  for(int i = 0; i < 3; i++) {
    const double PijVj = closure->P[i][0] * V_cov[0] + closure->P[i][1] * V_cov[1]
                         + closure->P[i][2] * V_cov[2];
    candidate.HU[i] = W * (F_con[i] - PijVj - J * V_con[i]);
    if(!isfinite(candidate.HU[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  ghl_raise_lower_vector_3D(metric->gammaDD, candidate.HU, candidate.HD);
  for(int i = 0; i < 3; i++) {
    if(!isfinite(candidate.HD[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  candidate.Hn
        = -(V_cov[0] * candidate.HU[0] + V_cov[1] * candidate.HU[1]
            + V_cov[2] * candidate.HU[2]);
  if(!isfinite(candidate.Hn)) {
    return ghl_error_m1_invalid_state;
  }

  *comoving = candidate;
  *W_out = W;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_comoving_moments_with_velocity(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving,
      double V_con[3],
      double V_cov[3],
      double *restrict W_out) {
  return ghl_m1_compute_comoving_moments_internal(
        m1_params, metric, prims, rad_state, closure, comoving, V_con, V_cov, W_out,
        NULL);
}

ghl_error_codes_t ghl_m1_compute_comoving_moments_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving,
      double V_con[3],
      double V_cov[3],
      double *restrict W_out) {
  return ghl_m1_compute_comoving_moments_internal(
        m1_params, metric, prims, rad_state, closure, comoving, V_con, V_cov, W_out,
        NULL);
}

ghl_error_codes_t ghl_m1_compute_comoving_moments(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving) {
  double V_con[3], V_cov[3], W;
  return ghl_m1_compute_comoving_moments_with_velocity(
        m1_params, metric, prims, rad_state, closure, comoving, V_con, V_cov, &W);
}

ghl_error_codes_t ghl_m1_compute_comoving_moments_prepared(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const ghl_m1_closure *closure,
      const ghl_m1_collision_geometry *geometry,
      ghl_m1_comoving *moments) {
  double VU[3], VD[3], W;
  return ghl_m1_compute_comoving_moments_internal(
        params, metric, prims, state, closure, moments, VU, VD, &W, geometry);
}
