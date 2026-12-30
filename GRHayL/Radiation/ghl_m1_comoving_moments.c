#include "ghl_m1.h"
#include "ghl_m1_closure_private.h"
#include "ghl_m1_utils.h"

static ghl_error_codes_t ghl_m1_validate_inputs(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      double *restrict flux_factor) {

  ghl_error_codes_t error = ghl_m1_validate_realizability_state_flux(
        m1_params, metric, rad_state, 64.0, NULL, flux_factor);
  if(error != ghl_success) {
    return error;
  }

  return ghl_m1_validate_closure_tensor(metric, rad_state, closure);
}

/*
 * Near streaming, boosting the rounded Eulerian pressure can give
 * |H| > J. Use the longitudinal and transverse eigenvalues of
 * C = P/E - F F/E^2 before rounding P. Callers may supply any pressure,
 * so verify the Eulerian Minerbo tensor before using this identity.
 */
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
      double projected[3]) {
  double pressure[3][3], chi;
  if(ghl_m1_closure_private_eulerian_pressure(metric, rad, f, pressure, &chi)
     != ghl_success) {
    return false;
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      if(pressure[i][j] != closure->P[i][j]) {
        return false;
      }
    }
  }

  const double D = ghl_m1_flux_squared_deficit(metric, rad);
  if(!(D > 0.0 && D < 1.0)) {
    return false;
  }
  const double A = ghl_m1_beam_factor(metric, prims, rad, V);
  const double q = 1.0 / SQR(W);
  // Factor chi - f^2 at its double root f = 1.
  const double longitudinal = SQR(D / (1.0 + f)) * (6.0 * f * f + 10.0 * f + 5.0) / 15.0;
  const double transverse = 0.5 * (D - longitudinal);
  const double parallel2 = SQR(1.0 - A) / (1.0 - D);
  const double perpendicular2 = (A * (2.0 - A) - D) / (1.0 - D) - q;
  // J/E = W^2 (A^2 + V.C.V), F - P.V = A F - E C.V.
  *J = rad->E * ((SQR(A) + longitudinal * parallel2 + transverse * perpendicular2) / q);
  const double weight = A + (transverse - longitudinal) * (1.0 - A) / (1.0 - D);
  for(int i = 0; i < 3; ++i) {
    projected[i] = fma(weight, F[i], -transverse * rad->E * V[i]);
  }
  return true;
}

static ghl_error_codes_t ghl_m1_compute_comoving_moments_internal(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving,
      double VU[3],
      double VD[3],
      double *restrict W_out,
      const ghl_m1_collision_geometry *geometry) {
  if(m1_params == NULL || metric == NULL || prims == NULL || rad_state == NULL
     || closure == NULL || comoving == NULL || VU == NULL || VD == NULL
     || W_out == NULL) {
    return ghl_error_m1_null_pointer;
  }
  double flux_factor;
  ghl_error_codes_t error
        = ghl_m1_validate_inputs(m1_params, metric, rad_state, closure, &flux_factor);
  if(error != ghl_success) {
    return error;
  }

  double W = 0.0;
  if(geometry && geometry->valid) {
    W = geometry->W;
    for(int i = 0; i < 3; ++i) {
      VU[i] = geometry->VU[i];
      VD[i] = geometry->VD[i];
    }
  }
  else {
    error = ghl_m1_compute_eulerian_velocity_validated(metric, prims, VU, VD, &W);
    if(error != ghl_success) {
      return error;
    }
  }

  double F_con[3];
  for(int i = 0; i < 3; ++i) {
    F_con[i] = ghl_m1_compensated_dot3(metric->gammaUU[i], rad_state->F);
  }

  const bool beam = fabs(flux_factor - 1.0) <= 8.0 * DBL_EPSILON
                    && ghl_m1_is_null_beam(metric, rad_state)
                    && ghl_m1_matches_beam_pressure(rad_state, closure, F_con);
  const bool at_rest = VU[0] == 0.0 && VU[1] == 0.0 && VU[2] == 0.0;
  if(!at_rest && !beam) {
    const double isotropic_J = ghl_m1_isotropic_energy_from_flux(rad_state, VD, W);
    bool isotropic = isotropic_J > 0.0;
    // A transverse perturbation of P can leave J and F unchanged.
    // Check the pressure itself before discarding H. In equilibrium
    // P^ij = F^i V^j + (J/3) gamma^ij.
    for(int i = 0; i < 3 && isotropic; ++i) {
      for(int j = 0; j < 3 && isotropic; ++j) {
        const double adv = F_con[i] * VU[j];
        const double pressure = (isotropic_J / 3.0) * metric->gammaUU[i][j];
        // The trace correction can move even a small transverse
        // component by a few ulps of E in an orthonormal frame.
        const double tol = ghl_m1_tensor_term(
              sqrt(metric->gammaUU[i][i]), sqrt(metric->gammaUU[j][j]),
              4.0 * DBL_EPSILON * rad_state->E);
        isotropic = fabs(closure->P[i][j] - (adv + pressure)) <= tol;
      }
    }
    if(isotropic) {
      *comoving = (ghl_m1_comoving){ .J = isotropic_J };
      *W_out = W;
      return ghl_success;
    }
  }

  double J, projected[3];
  bool projected_pressure = false;
  if(!beam && W > 2.0 && flux_factor > 0.5
     && ghl_m1_compensated_dot3(rad_state->F, VU) > 0.5 * rad_state->E) {
    const ghl_m1_collision_geometry g = {
      .W = W, .W2 = W * W, .VU = { VU[0], VU[1], VU[2] }, .VD = { VD[0], VD[1], VD[2] }
    };
    projected_pressure = (m1_params->comoving_minerbo
                          && ghl_m1_comoving_minerbo_projection(
                                metric, prims, rad_state, closure, &g, &J, projected))
                         || ghl_m1_eulerian_minerbo_projection(
                               metric, prims, rad_state, closure, VU, W, flux_factor,
                               F_con, &J, projected);
  }
  // For a null beam P^ij = F^i F^j/E. Contract the dyad before
  // rounding its components: J = E W^2 (1 - F.V/E)^2.
  double beam_factor = 0.0;
  if(beam) {
    beam_factor = ghl_m1_beam_factor(metric, prims, rad_state, VU);
    J = rad_state->E * SQR(W * beam_factor);
  }
  else if(!projected_pressure) {
    const double FdotV = ghl_m1_compensated_dot3(rad_state->F, VU);

    double P_DD[3][3];
    ghl_m1_lower_spatial_tensor(metric, closure->P, P_DD);
    const double PVV = ghl_compute_vec2_from_vec3D(P_DD, VU);

    double contraction = rad_state->E - 2.0 * FdotV + PVV;
    if(fabs(contraction) < sqrt(DBL_EPSILON) * rad_state->E) {
      contraction = ghl_m1_energy_contraction(rad_state, P_DD, VU, 1.0);
      // Near a parallel beam the longitudinal pressure can round to E.
      // Recover its low bits using P_parallel = E - P_transverse. Only
      // correct trace roundoff, not a resolved discrepancy in supplied P.
      const double remainder
            = ghl_m1_pressure_trace_gap(rad_state->E, metric->gammaDD, closure->P);
      if(fabs(remainder) <= 4.0 * DBL_EPSILON * rad_state->E) {
        contraction = fma(1.0 - 1.0 / SQR(W), remainder, contraction);
      }
    }
    J = SQR(W) * contraction;
    if(!isfinite(J)) {
      // Evaluate the same contraction in units of its largest input. The
      // unscaled 2*FdotV can overflow even when the signed sum is finite.
      double scale = fabs(rad_state->E);
      for(int i = 0; i < 3; ++i) {
        scale = fmax(scale, fabs(rad_state->F[i]));
        for(int j = 0; j < 3; ++j) {
          scale = fmax(scale, fabs(P_DD[i][j]));
        }
      }
      // Realizability established E > 0 and finite F; closure validation
      // already checked this same lowered pressure tensor for finiteness.
      double scaled_FdotV = 0.0, scaled_PVV = 0.0;
      for(int i = 0; i < 3; ++i) {
        scaled_FdotV += (rad_state->F[i] / scale) * VU[i];
        for(int j = 0; j < 3; ++j) {
          scaled_PVV += (P_DD[i][j] / scale) * VU[i] * VU[j];
        }
      }
      const double scaled_J = (rad_state->E / scale - 2.0 * scaled_FdotV) + scaled_PVV;
      J = (scaled_J * W) * W * scale;
    }
  }
  ghl_m1_comoving candidate = { 0 };
  // Keep this admissibility guard in all builds: negative/non-finite comoving
  // energy density is unphysical and must be rejected deterministically.
  if(!isfinite(J) || J < 0.0) {
    return ghl_error_m1_invalid_state;
  }
  candidate.J = J;
  const bool isotropic_pressure
        = ghl_m1_is_eulerian_isotropic(metric, rad_state, closure);

  for(int i = 0; i < 3; i++) {
    if(isotropic_pressure) {
      candidate.HU[i] = -W * (J * VU[i] + (rad_state->E / 3.0) * VU[i]);
    }
    else if(beam) {
      candidate.HU[i] = W * fma(beam_factor, F_con[i], -J * VU[i]);
    }
    else if(projected_pressure) {
      candidate.HU[i] = W * fma(-J, VU[i], projected[i]);
    }
    else {
      // Retain the transverse residual when the advective terms cancel.
      ghl_m1_compensated_pair residual = { F_con[i], 0.0 };
      for(int j = 0; j < 3; ++j) {
        ghl_m1_add_product(&residual, -closure->P[i][j], VD[j]);
      }
      ghl_m1_add_product(&residual, -J, VU[i]);
      candidate.HU[i] = W * (residual.hi + residual.lo);
    }
    if(!isfinite(candidate.HU[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  for(int i = 0; i < 3; i++) {
    // At rest H_i is F_i. A round trip through the inverse metric
    // can erase a small covariant component.
    // Lower the velocity before scaling to retain small components.
    if(isotropic_pressure) {
      candidate.HD[i] = -W * (J * VD[i] + (rad_state->E / 3.0) * VD[i]);
    }
    else {
      candidate.HD[i]
            = at_rest ? rad_state->F[i]
                      : ghl_m1_compensated_dot3(metric->gammaDD[i], candidate.HU);
    }
    if(!isfinite(candidate.HD[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  candidate.Hn = -ghl_m1_compensated_dot3(VD, candidate.HU);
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
      double VU[3],
      double VD[3],
      double *restrict W_out) {
  return ghl_m1_compute_comoving_moments_internal(
        m1_params, metric, prims, rad_state, closure, comoving, VU, VD, W_out, NULL);
}

ghl_error_codes_t ghl_m1_compute_comoving_moments_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving,
      double VU[3],
      double VD[3],
      double *restrict W_out) {
  return ghl_m1_compute_comoving_moments_internal(
        m1_params, metric, prims, rad_state, closure, comoving, VU, VD, W_out, NULL);
}

ghl_error_codes_t ghl_m1_compute_comoving_moments(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving) {
  double VU[3], VD[3], W;
  return ghl_m1_compute_comoving_moments_with_velocity(
        m1_params, metric, prims, rad_state, closure, comoving, VU, VD, &W);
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
