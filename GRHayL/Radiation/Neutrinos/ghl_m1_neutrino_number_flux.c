#include "../ghl_m1_closure_private.h"
#include "../ghl_m1_utils.h"
#include "ghl_m1.h"
#include "ghl_m1_neutrino_implicit.h"
#include <float.h>

static inline double projected_component(
      const ghl_metric_quantities *metric,
      const ghl_m1_closure *closure,
      const double flux[3],
      const double V_con[3],
      const double remainder[3],
      int i,
      int exponent) {
  ghl_m1_compensated_pair numerator = { 0 };
  for(int j = 0; j < 3; ++j) {
    ghl_m1_add_product(&numerator, metric->gammaUU[i][j], flux[j]);
    const double pressure = scalbn(closure->P[i][j], -exponent);
    for(int k = 0; k < 3; ++k) {
      ghl_m1_add_triple_product(&numerator, -pressure, metric->gammaDD[j][k], V_con[k]);
      if(remainder[k] != 0.0) {
        ghl_m1_add_triple_product(
              &numerator, -pressure, metric->gammaDD[j][k], remainder[k]);
      }
    }
  }
  return numerator.hi + numerator.lo;
}

/* Return E - F.V and F^i - P^ij V_j in common binary units. */
double ghl_m1_neutrino_projected_flux(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *rad,
      const ghl_m1_closure *closure,
      const double V_con[3],
      double W,
      int exponent,
      double F_con[3]) {
  const double energy = scalbn(rad->E, -exponent);
  ghl_m1_compensated_pair gap = { energy, 0.0 };
  double flux[3], remainder[3];
  for(int i = 0; i < 3; ++i) {
    flux[i] = scalbn(rad->F[i], -exponent);
    remainder[i] = ghl_m1_velocity_remainder(metric, prims, V_con, i);
    ghl_m1_add_product(&gap, -flux[i], V_con[i]);
    gap.lo -= flux[i] * remainder[i];
  }
  const double denominator = gap.hi + gap.lo;
  double f, J, projected[3];
  const bool aligned
        = W > 2.0 && denominator < 0.5 * energy
          && ghl_m1_scaled_covector_norm_ratio(metric->gammaUU, rad->F, rad->E, &f)
                   == ghl_success
          && f > 0.5;
  if(aligned) {
    for(int i = 0; i < 3; ++i) {
      F_con[i] = ghl_m1_compensated_dot3(metric->gammaUU[i], rad->F);
    }
  }
  if(aligned
     && ghl_m1_eulerian_minerbo_projection(
           metric, prims, rad, closure, V_con, W, f, F_con, &J, projected)) {
    for(int i = 0; i < 3; ++i) {
      F_con[i] = scalbn(projected[i], -exponent);
    }
  }
  else {
    for(int i = 0; i < 3; ++i) {
      F_con[i]
            = projected_component(metric, closure, flux, V_con, remainder, i, exponent);
    }
  }
  return denominator;
}

ghl_error_codes_t ghl_m1_neutrino_build_current_with_pressure(
      const ghl_primitive_quantities *restrict prims,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_comoving *restrict comoving,
      const ghl_m1_closure *restrict closure,
      const double V_con[3],
      const double W,
      ghl_m1_neutrino_current *restrict current) {

  if((closure != NULL && prims == NULL) || metric == NULL || nu_params == NULL
     || state == NULL || comoving == NULL || V_con == NULL || current == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(nu_params->N_floor) || nu_params->N_floor < 0.0
     || !isfinite(nu_params->J_floor) || nu_params->J_floor < 0.0
     || !isfinite(nu_params->Gamma_N_floor) || nu_params->Gamma_N_floor < 0.0
     || !isfinite(state->N) || state->N < nu_params->N_floor) {
    return ghl_error_m1_invalid_state;
  }

  if(!isfinite(W) || W < 1.0 || !isfinite(comoving->J) || !isfinite(comoving->Hn)) {
    return ghl_error_m1_invalid_state;
  }
  if(!(comoving->J > nu_params->J_floor)) {
    // The admitted exact vacuum has no number current or radiation-frame
    // velocity. Keep the source normalization defined without J division.
    if(nu_params->J_floor == 0.0 && state->N == 0.0 && state->E == 0.0
       && state->F[0] == 0.0 && state->F[1] == 0.0 && state->F[2] == 0.0
       && comoving->J == 0.0 && comoving->Hn == 0.0 && comoving->HU[0] == 0.0
       && comoving->HU[1] == 0.0 && comoving->HU[2] == 0.0) {
      *current = (ghl_m1_neutrino_current){ .Gamma_N = W };
      return ghl_success;
    }
    return ghl_error_m1_invalid_state;
  }
  const double gamma_floor = nu_params->Gamma_N_floor == 0.0 ? 64.0 * DBL_EPSILON
                                                             : nu_params->Gamma_N_floor;
  /*
   * Counter-streaming radiation can leave Gamma_N much smaller than
   * either term in W - Hn/J. Eliminate H using the Eulerian moments:
   * Gamma_N = W (E - F.V)/J, v_N^i = (F^i - P^ij V_j)/(E - F.V).
   * Use a common binary scale so the two differences retain low bits.
   */
  const double hn_over_J = comoving->Hn / comoving->J;
  const bool counterflow = closure != NULL && hn_over_J > 0.5 * W;
  double Gamma_N = W - hn_over_J;
  double denominator = 0.0, F_con[3];
  // For a beam both the numerator and denominator of v_N contain
  // E - F.V. Cancel that factor analytically, including in counterflow.
  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(state);
  const bool beam
        = closure != NULL && ghl_m1_get_beam_flux(metric, &rad, closure, F_con);
  int exponent = 0;
  if(beam) {
    Gamma_N = 1.0 / (W * ghl_m1_beam_factor(metric, prims, &rad, V_con));
  }
  else if(counterflow) {
    frexp(state->E, &exponent);
    // Use the same unrounded F - P.V as the comoving boost. Near
    // streaming the rounded pressure can make the current spacelike.
    denominator = ghl_m1_neutrino_projected_flux(
          metric, prims, &rad, closure, V_con, W, exponent, F_con);
    Gamma_N = W * (denominator / scalbn(comoving->J, -exponent));
  }
  ghl_m1_neutrino_current candidate = { 0 };
  candidate.J = comoving->J;
  candidate.h_n = comoving->Hn;
  for(int i = 0; i < 3; i++) {
    if(!isfinite(comoving->HU[i])) {
      return ghl_error_m1_invalid_state;
    }
    candidate.HU[i] = comoving->HU[i];
  }

  /*
   * N=0 carries no number current.  Gamma_N is only needed to define the
   * velocity of a nonzero number current; in the zero-density limit that
   * velocity is undefined and a singular Gamma_N must not reject an otherwise
   * valid E/F state.  Keep the nonzero-N path strict and fail closed.
   */
  if(!isfinite(Gamma_N) || !(Gamma_N > gamma_floor)) {
    if(state->N != 0.0) {
      return ghl_error_m1_invalid_state;
    }
    // W is a finite positive normalization for the zero-density limit.  It
    // keeps terms such as N/Gamma_N defined while the
    // physical number current remains exactly zero.
    candidate.Gamma_N = W;
    candidate.n_com = 0.0;
    for(int i = 0; i < 3; i++) {
      candidate.number_transport_velocity[i] = 0.0;
      candidate.number_flux[i] = 0.0;
    }
    *current = candidate;
    return ghl_success;
  }

  const double n_com = state->N / Gamma_N;
  if(!isfinite(n_com)) {
    return ghl_error_m1_invalid_state;
  }
  candidate.Gamma_N = Gamma_N;
  candidate.n_com = n_com;
  for(int i = 0; i < 3; i++) {
    double reduced_flux = 0.0;
    if(beam) {
      candidate.number_transport_velocity[i] = F_con[i] / state->E;
    }
    else if(counterflow) {
      candidate.number_transport_velocity[i] = F_con[i] / denominator;
    }
    else {
      reduced_flux = comoving->HU[i] / comoving->J;
      candidate.number_transport_velocity[i] = (W * V_con[i] + reduced_flux) / Gamma_N;
    }
    candidate.number_flux[i] = state->N * candidate.number_transport_velocity[i];
    if((counterflow || beam) && state->N > 0.0
       && fabs(candidate.number_transport_velocity[i]) < DBL_MIN) {
      if(!beam && V_con[i] == 0.0) {
        // Transverse to the fluid, the flux is simply n_com H^i/J.
        if(comoving->HU[i] != 0.0) {
          candidate.number_flux[i] = ghl_m1_scaled_product_ratio(
                n_com, comoving->HU[i], 1.0, comoving->J, false);
        }
      }
      else if(beam || fabs(F_con[i]) >= DBL_MIN || exponent <= 0) {
        candidate.number_flux[i] = ghl_m1_scaled_product_ratio(
              state->N, F_con[i], 1.0, beam ? state->E : denominator, false);
      }
      else {
        // The common energy scale may have erased this component of F - P.V.
        // Recover it in its original units before multiplying by N.
        double remainder[3];
        for(int j = 0; j < 3; ++j) {
          remainder[j] = ghl_m1_velocity_remainder(metric, prims, V_con, j);
        }
        const double component
              = projected_component(metric, closure, state->F, V_con, remainder, i, 0);
        int e;
        const double fraction = frexp(component, &e) / denominator;
        candidate.number_transport_velocity[i] = scalbn(fraction, e - exponent);
        candidate.number_flux[i]
              = ghl_scaled_to_double_times(fraction, e - exponent, state->N);
      }
    }
    // H^i/J can underflow even when n_com H^i/J is normal. Retain
    // that contribution separately from the fluid advection term.
    if(!beam && !counterflow && comoving->HU[i] != 0.0 && fabs(reduced_flux) < DBL_MIN) {
      const double diffusive = ghl_m1_scaled_product_ratio(
            n_com, comoving->HU[i], 1.0, comoving->J, false);
      candidate.number_flux[i] = fma(n_com, W * V_con[i], diffusive);
    }
    if(!isfinite(candidate.number_transport_velocity[i])
       || !isfinite(candidate.number_flux[i])) {
      return ghl_error_m1_invalid_state;
    }
  }
  const ghl_error_codes_t error = ghl_m1_validate_transport_velocity(
        metric, candidate.number_transport_velocity);
  if(error != ghl_success) {
    return error;
  }
  *current = candidate;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_derive_current_with_velocity(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure_in,
      ghl_m1_neutrino_current *restrict current,
      ghl_m1_closure *restrict closure_out,
      double VU[3],
      double VD[3],
      double *restrict W) {

  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || state == NULL || current == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(nu_params->N_floor) || nu_params->N_floor < 0.0
     || !isfinite(nu_params->J_floor) || nu_params->J_floor < 0.0
     || !isfinite(nu_params->Gamma_N_floor) || nu_params->Gamma_N_floor < 0.0
     || !isfinite(state->N) || state->N < nu_params->N_floor) {
    return ghl_error_m1_invalid_state;
  }

  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(state);
  ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(m1_params, metric, &rad, 0.0, NULL);
  if(error != ghl_success) {
    return error;
  }

  ghl_m1_closure computed_closure;
  const ghl_m1_closure *closure = closure_in;
  if(closure == NULL) {
    error = ghl_m1_compute_closure_with_primitives(
          m1_params, metric, prims, &rad, &computed_closure);
    if(error != ghl_success) {
      return error;
    }
    closure = &computed_closure;
  }

  ghl_m1_comoving comoving;
  error = ghl_m1_compute_comoving_moments_with_velocity(
        m1_params, metric, prims, &rad, closure, &comoving, VU, VD, W);
  if(error != ghl_success) {
    return error;
  }
  error = ghl_m1_neutrino_build_current_with_pressure(
        prims, metric, nu_params, state, &comoving, closure, VU, *W, current);
  if(error == ghl_success && closure_out != NULL) {
    *closure_out = *closure;
  }
  return error;
}

static ghl_error_codes_t derive_current(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure_in,
      ghl_m1_neutrino_current *restrict current) {
  double VU[3], VD[3], W;
  return ghl_m1_neutrino_derive_current_with_velocity(
        m1_params, nu_params, metric, prims, state, closure_in, current, NULL, VU, VD,
        &W);
}

ghl_error_codes_t ghl_m1_compute_neutrino_comoving_number_density(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      double *restrict n_com) {
  if(n_com == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_current current;
  const ghl_error_codes_t error
        = derive_current(m1_params, nu_params, metric, prims, state, NULL, &current);
  if(error != ghl_success) {
    return error;
  }
  *n_com = current.n_com;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_derive_current(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      ghl_m1_neutrino_current *restrict current) {
  return derive_current(m1_params, nu_params, metric, prims, state, NULL, current);
}

ghl_error_codes_t ghl_m1_neutrino_derive_current_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_neutrino_current *restrict current) {
  if(closure == NULL || current == NULL) {
    return ghl_error_m1_null_pointer;
  }
  return derive_current(m1_params, nu_params, metric, prims, state, closure, current);
}

ghl_error_codes_t ghl_m1_compute_neutrino_comoving_number_density_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      double *restrict n_com) {
  if(n_com == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_current current;
  const ghl_error_codes_t error = ghl_m1_neutrino_derive_current_from_closure(
        m1_params, nu_params, metric, prims, state, closure, &current);
  if(error != ghl_success) {
    return error;
  }
  *n_com = current.n_com;
  return ghl_success;
}

double ghl_m1_neutrino_coordinate_number_flux(
      const ghl_metric_quantities *metric,
      const ghl_m1_neutrino_state *state,
      const int direction,
      const double flux,
      const double velocity[3]) {
  double candidate = ghl_m1_difference_of_products(
        metric->lapse, flux, metric->betaU[direction], state->N);
  if(state->N != 0.0 && state->E > 0.0 && flux == state->N * velocity[direction]) {
    // At Eulerian rest and for beams, v_N^d = F^d/E. Subtract the
    // shift before dividing to preserve a stationary current.
    const double normal = ghl_m1_compensated_dot3(metric->gammaUU[direction], state->F);
    if(velocity[direction] != normal / state->E || fabs(velocity[direction]) < DBL_MIN) {
      // An isotropic comoving field moves with the fluid. If the fluid
      // is stationary in these coordinates, v_N^d = beta^d / alpha.
      if(velocity[direction] == metric->betaU[direction] / metric->lapse
         && velocity[direction] != 0.0) {
        double W, VD[3];
        const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(state);
        if(ghl_m1_lorentz_factor(metric, NULL, velocity, &W) == ghl_success) {
          ghl_raise_lower_vector_3D(metric->gammaDD, velocity, VD);
          if(ghl_m1_isotropic_energy_from_flux(&rad, VD, W) > 0.0) {
            return 0.0;
          }
        }
      }
      return candidate;
    }
    // A common binary scale keeps the energy flux in range even
    // when number and energy have very different magnitudes.
    int exponent;
    const double energy = frexp(state->E, &exponent);
    const double scaled_normal = scalbn(normal, -exponent);
    const double energy_flux = ghl_m1_difference_of_products(
          metric->lapse, scaled_normal, metric->betaU[direction], energy);
    if(isfinite(energy_flux) && fabs(scaled_normal) >= DBL_MIN) {
      candidate = ghl_m1_scaled_product_ratio(energy_flux, state->N, 1.0, energy, false);
    }
  }
  return candidate;
}

ghl_error_codes_t ghl_m1_neutrino_physical_number_flux_from_current(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_neutrino_current *restrict current,
      const ghl_m1_direction_t direction,
      double *restrict physical_number_flux) {
  if(metric == NULL || state == NULL || current == NULL
     || physical_number_flux == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_error_codes_t direction_error = ghl_m1_validate_direction(direction);
  if(direction_error != ghl_success) {
    return direction_error;
  }
  if(!isfinite(state->N)) {
    return ghl_error_m1_invalid_state;
  }
  for(int i = 0; i < 3; ++i) {
    if(!isfinite(current->number_flux[i])
       || !isfinite(current->number_transport_velocity[i])) {
      return ghl_error_m1_invalid_state;
    }
  }
  const ghl_error_codes_t velocity_error
        = ghl_m1_validate_transport_velocity(metric, current->number_transport_velocity);
  if(velocity_error != ghl_success) {
    return velocity_error;
  }
  const double candidate = ghl_m1_neutrino_coordinate_number_flux(
        metric, state, direction, current->number_flux[direction],
        current->number_transport_velocity);
  if(!isfinite(candidate)) {
    return ghl_error_m1_invalid_state;
  }
  *physical_number_flux = candidate;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_number_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      double number_flux[3],
      double number_transport_velocity[3]) {
  if(number_flux == NULL || number_transport_velocity == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_current current;
  const ghl_error_codes_t error = ghl_m1_neutrino_derive_current(
        m1_params, nu_params, metric, prims, state, &current);
  if(error != ghl_success) {
    return error;
  }
  for(int i = 0; i < 3; i++) {
    number_flux[i] = current.number_flux[i];
    number_transport_velocity[i] = current.number_transport_velocity[i];
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_number_flux_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      double number_flux[3],
      double number_transport_velocity[3]) {
  if(closure == NULL || number_flux == NULL || number_transport_velocity == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_current current;
  const ghl_error_codes_t error = ghl_m1_neutrino_derive_current_from_closure(
        m1_params, nu_params, metric, prims, state, closure, &current);
  if(error != ghl_success) {
    return error;
  }
  for(int i = 0; i < 3; i++) {
    number_flux[i] = current.number_flux[i];
    number_transport_velocity[i] = current.number_transport_velocity[i];
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_physical_number_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_direction_t direction,
      double *restrict physical_number_flux) {
  if(metric == NULL || state == NULL || physical_number_flux == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_current current;
  const ghl_error_codes_t error = ghl_m1_neutrino_derive_current(
        m1_params, nu_params, metric, prims, state, &current);
  if(error != ghl_success) {
    return error;
  }
  return ghl_m1_neutrino_physical_number_flux_from_current(
        metric, state, &current, direction, physical_number_flux);
}

ghl_error_codes_t ghl_m1_compute_neutrino_physical_number_flux_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      const ghl_m1_direction_t direction,
      double *restrict physical_number_flux) {
  if(closure == NULL || physical_number_flux == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_current current;
  const ghl_error_codes_t error = ghl_m1_neutrino_derive_current_from_closure(
        m1_params, nu_params, metric, prims, state, closure, &current);
  if(error != ghl_success) {
    return error;
  }
  return ghl_m1_neutrino_physical_number_flux_from_current(
        metric, state, &current, direction, physical_number_flux);
}
