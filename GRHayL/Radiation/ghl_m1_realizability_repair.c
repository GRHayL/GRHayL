#include "ghl_m1.h"
#include "ghl_m1_utils.h"

ghl_error_codes_t ghl_m1_apply_energy_floor(
      const ghl_m1_parameters *restrict m1_params,
      const double E_in,
      double *restrict E_out,
      bool *restrict floor_applied) {
  if(m1_params == NULL || E_out == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(m1_params->E_floor) || m1_params->E_floor <= 0.0) {
    return ghl_error_m1_invalid_E_floor;
  }
  if(!isfinite(E_in)) {
    return ghl_error_m1_invalid_state;
  }
  const bool applied = m1_params->state_admission == ghl_m1_state_admission_positive
                             ? E_in < 0.0
                             : E_in < m1_params->E_floor;
  *E_out = applied ? m1_params->E_floor : E_in;
  if(floor_applied != NULL) {
    *floor_applied = applied;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_realizability_repair(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      ghl_m1_rad_state *restrict rad_state) {

  if(m1_params == NULL || metric == NULL || rad_state == NULL) {
    return ghl_error_m1_null_pointer;
  }

  ghl_error_codes_t error;

  if(!isfinite(rad_state->E) || !isfinite(rad_state->F[0]) || !isfinite(rad_state->F[1])
     || !isfinite(rad_state->F[2])) {
    return ghl_error_m1_invalid_state;
  }

  double E_local;
  error = ghl_m1_apply_energy_floor(m1_params, rad_state->E, &E_local, NULL);
  if(error != ghl_success) {
    return error;
  }
  double F_local[3] = { rad_state->F[0], rad_state->F[1], rad_state->F[2] };
  if(E_local == 0.0) {
    error = ghl_m1_validate_realizability_state(m1_params, metric, rad_state, 0.0, NULL);
    if(error == ghl_success) {
      rad_state->E = 0.0;
    }
    return error;
  }
  const double cone_factor = 1.0 - m1_params->epsilon_c;
  /* The canonical repair uses the squared-ratio flux rescale. */
  /* The factor below is a norm ratio.  The squared-ratio rescale places the
   * repaired state at or below sqrt(cone_factor), not cone_factor itself. */
  const double permitted_flux_factor = sqrt(cone_factor);

  /* The ratio rejects a non-finite or non-SPD gammaUU through its own scaled
   * Cholesky checks. */
  double flux_factor;
  error = ghl_m1_scaled_covector_norm_ratio(
        metric->gammaUU, F_local, E_local, &flux_factor);
  if(error != ghl_success) {
    return error;
  }
  const bool flux_rescaled = flux_factor > permitted_flux_factor;
  if(flux_rescaled) {
    const double applied_scale = (cone_factor / flux_factor) / flux_factor;
    /* The squared scale can underflow even when the repaired flux
     * is normal. Divide each component by the flux factor twice. */
    for(int i = 0; i < 3; ++i) {
      if(applied_scale < DBL_MIN) {
        F_local[i] = ((F_local[i] / flux_factor) * cone_factor) / flux_factor;
      }
      else {
        F_local[i] *= applied_scale;
      }
    }

    /* Same metric and energy as above; the rescaled flux is finite because
     * applied_scale is in [0,1]. Retain the norm recheck after rounding the
     * scaled components; complete underflow gives a zero ratio. */
    error = ghl_m1_scaled_covector_norm_ratio(
          metric->gammaUU, F_local, E_local, &flux_factor);
    if(error != ghl_success) {
      return error;
    }

    if(flux_factor > permitted_flux_factor + 64.0 * DBL_EPSILON) {
      return ghl_error_m1_invalid_state;
    }
    /* A rounded rescale can still lie just above the strict boundary
     * used by the number current. Move inward and verify before publishing. */
    if(flux_factor > permitted_flux_factor) {
      const double inward = nextafter(permitted_flux_factor / flux_factor, 0.0);
      for(int i = 0; i < 3; ++i) {
        F_local[i] *= inward;
      }
      error = ghl_m1_scaled_covector_norm_ratio(
            metric->gammaUU, F_local, E_local, &flux_factor);
      if(error != ghl_success || flux_factor > permitted_flux_factor) {
        return ghl_error_m1_invalid_state;
      }
    }
  }

  const ghl_m1_rad_state repaired
        = { .E = E_local, .F = { F_local[0], F_local[1], F_local[2] } };
  *rad_state = repaired;
  return ghl_success;
}
