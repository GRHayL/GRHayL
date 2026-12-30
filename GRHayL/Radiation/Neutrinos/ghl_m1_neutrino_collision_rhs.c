#include "../ghl_m1_utils.h"
#include "ghl_m1_neutrino_pair_extinction.h"
#include "ghl_pair_number_source.h"

#include <math.h>
#include <string.h>

ghl_error_codes_t ghl_m1_neutrino_validate_collision_rates(
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]) {
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    const ghl_error_codes_t error
          = ghl_m1_validate_neutrino_rates(&rates[species], NULL);
    if(error != ghl_success) {
      return error;
    }
    if(rates[species].species != (ghl_m1_neutrino_species_t)species
       || !ghl_m1_ordinary_number_rates_valid(&rates[species])) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  return ghl_m1_pair_number_rates_agree(rates) ? ghl_success
                                               : ghl_error_m1_microphysics_failure;
}

static ghl_error_codes_t ghl_m1_neutrino_collision_rhs_core(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs rhs[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_prepared *prepared,
      const ghl_m1_collision_species_prepared *probe) {
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || state == NULL || rates == NULL || rhs == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const ghl_error_codes_t rates_error = ghl_m1_neutrino_validate_collision_rates(rates);
  if(rates_error != ghl_success) {
    return rates_error;
  }

  const bool pair_number_active = ghl_m1_pair_number_active(&rates[0]);
  const bool pair_energy_active
        = ghl_m1_pair_energy_active(&rates[0]) || ghl_m1_pair_energy_active(&rates[1]);

  // Share the same validated frame for all species even when the caller
  // does not retain it for the Jacobian. Only the geometry needs clearing.
  ghl_m1_neutrino_collision_prepared local;
  if(!prepared) {
    local.geometry = (ghl_m1_collision_geometry){ 0 };
    prepared = &local;
  }
  ghl_m1_neutrino_current current[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_collision_rhs candidate[ghl_m1_neutrino_species_count] = { { 0 } };
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    const bool pair_current
          = (pair_number_active || pair_energy_active) && species != ghl_m1_neutrino_nux;
    // Compare every earlier species in this trial, including signed zeros.
    // Number densities and weak rates always retain their own species.
    const ghl_m1_collision_species_prepared *same_moments = NULL;
    for(int prior = 0; !probe && prior < species; ++prior) {
      if(!memcmp(&state[species].E, &state[prior].E, sizeof(double))
         && !memcmp(state[species].F, state[prior].F, sizeof state[species].F)) {
        same_moments = &prepared->species[prior];
        break;
      }
    }
    const ghl_error_codes_t error = ghl_m1_neutrino_prepare_species_current(
          m1_params, &nu_params[species], metric, prims, &state[species], pair_current,
          probe ? probe + species : same_moments, &prepared->geometry,
          &prepared->species[species], &current[species]);
    if(error != ghl_success) {
      return error;
    }
  }

  ghl_m1_neutrino_inelastic_coefficients electron[2];
  const ghl_error_codes_t neps
        = ghl_m1_neutrino_electron_inelastic(rates, current, electron);
  if(neps != ghl_success) {
    return neps;
  }
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    ghl_m1_sources ordinary_EF;
    double ordinary_N;
    const ghl_error_codes_t error
          = ghl_m1_neutrino_project_interaction_sources_validated(
                &nu_params[species], &state[species], &rates[species],
                &prepared->species[species].comoving, &current[species],
                prepared->geometry.VD, prepared->geometry.W, &ordinary_EF, &ordinary_N,
                species < 2 ? &electron[species] : NULL, NULL);
    if(error != ghl_success) {
      return error;
    }
    candidate[species].N_rad_rhs = ordinary_N;
    candidate[species].E_rad_rhs = ordinary_EF.S_E;
    // The validated electron number source is purely charged current
    // until the shared pair source is added below.
    candidate[species].L_rad_cc_rhs = species == ghl_m1_neutrino_nux
                                            ? 0.0
                                            : rates[species].lepton_weight * ordinary_N;
    for(int direction = 0; direction < 3; ++direction) {
      candidate[species].F_rad_rhs[direction] = ordinary_EF.S[direction];
    }
  }

  double forward[3] = { 1., 1., 1. };
  ghl_m1_neutrino_rates corrected[2];
  const ghl_m1_neutrino_rates *trial = rates;
  if(rates[0].log_annihilation.active) {
    const ghl_error_codes_t error
          = ghl_m1_pair_prepare_log_rates(nu_params, current, rates, corrected);
    if(error != ghl_success) {
      return error;
    }
    trial = corrected;
  }
  else if(pair_number_active || pair_energy_active) {
    const ghl_error_codes_t error
          = ghl_m1_pair_forward_factors(nu_params, current, rates, forward);
    if(error != ghl_success) {
      return error;
    }
  }

  if(rates[0].block_brems) {
    ghl_m1_block_brems(current, rates, corrected);
    trial = corrected;
  }
  // Pair emission and the reciprocal reactions add the same
  // signed number source to both electron flavors.
  if(pair_number_active) {
    double pair_number_source;
    if(ghl_m1_precomputed_inverse(trial)) {
      const double gain
            = ghl_m1_pair_forward_number(trial[0].eta_N_pair, forward[0], 1.0);
      // Rate validation and the two current builders already established
      // finite nonnegative factors. Keep the product scaled through subtraction.
      ghl_scaled_positive loss = ghl_m1_inverse_number(trial);
      for(int s = 0; s < 2; ++s) {
        loss = ghl_scaled_positive_multiply(
              loss, ghl_scaled_positive_from_double(current[s].n_com));
      }
      pair_number_source = ghl_scaled_positive_difference(
            ghl_scaled_positive_from_double(gain), loss);
    }
    else {
      pair_number_source = ghl_pair_moment_source(
            trial[0].pair_inverse, trial[0].eta_N_pair, forward[0], current[0].n_com,
            current[1].n_com, rates[0].n_eq, rates[1].n_eq);
    }
    if(!isfinite(pair_number_source)) {
      return ghl_error_m1_invalid_state;
    }
    const double nue_number
          = candidate[ghl_m1_neutrino_nue].N_rad_rhs + pair_number_source;
    const double anue_number
          = candidate[ghl_m1_neutrino_anue].N_rad_rhs + pair_number_source;
    if(!isfinite(nue_number) || !isfinite(anue_number)) {
      return ghl_error_m1_invalid_state;
    }
    candidate[ghl_m1_neutrino_nue].N_rad_rhs = nue_number;
    candidate[ghl_m1_neutrino_anue].N_rad_rhs = anue_number;
  }

  // Pair spectra affect E and F through the partner-dependent effective
  // absorption; they have no one-species number or charged-current lepton
  // contribution.
  if(pair_energy_active) {
    for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
      const int partner = species == ghl_m1_neutrino_nue ? ghl_m1_neutrino_anue
                                                         : ghl_m1_neutrino_nue;
      ghl_m1_neutrino_rates effective_rates;
      ghl_m1_pair_emission emission;
      const ghl_error_codes_t error = ghl_m1_pair_make_effective_rates(
            &trial[species], current[partner].n_com, rates[partner].n_eq,
            forward[species + 1], &effective_rates, &emission);
      if(error != ghl_success) {
        return error;
      }
      // Reuse the exact moments computed in the ordinary source pass.
      ghl_m1_sources pair_EF = { 0 };
      const ghl_m1_comoving *moments = &prepared->species[species].comoving;
      const ghl_m1_collision_geometry *geometry = &prepared->geometry;
      const ghl_error_codes_t source_error = ghl_m1_neutrino_project_EF_sources(
            moments, geometry->VD, geometry->W, &effective_rates,
            ghl_m1_pair_energy_source(&effective_rates, moments->J, &emission),
            &emission.tiny_extinction, &pair_EF);
      if(source_error != ghl_success) {
        return source_error;
      }
      const double pair_energy = candidate[species].E_rad_rhs + pair_EF.S_E;
      if(!isfinite(pair_energy)) {
        return ghl_error_m1_invalid_state;
      }
      candidate[species].E_rad_rhs = pair_energy;
      for(int direction = 0; direction < 3; ++direction) {
        const double pair_momentum
              = candidate[species].F_rad_rhs[direction] + pair_EF.S[direction];
        if(!isfinite(pair_momentum)) {
          return ghl_error_m1_invalid_state;
        }
        candidate[species].F_rad_rhs[direction] = pair_momentum;
      }
    }
  }

  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    // Ordinary sources and every pair addition were checked before storing
    // them above. Negation preserves their finite representability.
    candidate[species].E_matter_rhs = -candidate[species].E_rad_rhs;
    candidate[species].L_matter_cc_rhs = -candidate[species].L_rad_cc_rhs;
    for(int direction = 0; direction < 3; ++direction) {
      candidate[species].S_matter_rhs[direction]
            = -candidate[species].F_rad_rhs[direction];
    }
  }

  // Write rhs for all three species together. An error leaves rhs unchanged.
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    rhs[species] = candidate[species];
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_collision_rhs(
      const ghl_m1_parameters *restrict params,
      const ghl_m1_neutrino_parameters nu[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs rhs[ghl_m1_neutrino_species_count]) {
  return ghl_m1_neutrino_collision_rhs_core(
        params, nu, metric, prims, state, rates, rhs, NULL, NULL);
}

ghl_error_codes_t ghl_m1_compute_neutrino_collision_rhs_prepared(
      const ghl_m1_parameters *restrict params,
      const ghl_m1_neutrino_parameters nu[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs rhs[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_prepared *restrict prepared) {
  if(prepared == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_collision_prepared candidate = { 0 };
  const ghl_error_codes_t error = ghl_m1_neutrino_collision_rhs_core(
        params, nu, metric, prims, state, rates, rhs, &candidate, NULL);
  if(error == ghl_success) {
    *prepared = candidate;
  }
  return error;
}

/*
 * Directional derivative of the comoving moments at fixed Eulerian E,F.
 * Write J = W^2(E - 2 V.F + V.P.V), H_i = W(F_i - P_ij V^j - J V_i).
 * First differentiate at fixed thin weight w, then propagate dw through
 * z J^2 - H^2 = 0, z = xi^2. Only the thick basis depends on velocity.
 */
static bool matter_moment_tangent(
      const ghl_metric_quantities *metric,
      const ghl_m1_collision_geometry *g,
      const ghl_m1_neutrino_state *state,
      const ghl_m1_collision_species_prepared *s,
      const double dv[3],
      const double dvd[3],
      ghl_m1_comoving *out) {
  const double x = s->closure.xi;
  const ghl_m1_comoving *m = &s->comoving;
  if(s->closure.solve_status != ghl_m1_closure_solve_converged
     || !s->closure.four_point_compatibility || !(x > 1.e-6 && x < 1.0 - 1.e-6)
     || !(m->J > sqrt(DBL_MIN) && m->J < sqrt(DBL_MAX))) {
    return false;
  }
  const double z = x * x, w = (3.0 * s->closure.chi - 1.0) * 0.5;
  const double wz = (3.0 - 1.5 * x + 6.0 * z) / 5.0;
  const double W = g->W, q = 1.0 / g->W2;
  const double vdv = ghl_m1_compensated_dot3(g->VD, dv);
  const double df = ghl_m1_compensated_dot3(state->F, dv);
  const double E = state->E, fv = ghl_m1_compensated_dot3(state->F, g->VU);
  const double p = ((2.0 - q) * E - 2.0 * fv) / (2.0 + q);
  const double dp = (2.0 * (E + p) * vdv - 2.0 * df) / (2.0 + q);
  double dPV[3] = { 0 }, weightPV[3] = { 0 };
  double dJ = 2.0 * g->W2 * (m->J * vdv - df);
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      const double diff = s->thinDD[i][j] - s->thickDD[i][j];
      const double P = s->thickDD[i][j] + w * diff;
      const double dP = (1.0 - w)
                        * (dp * (metric->gammaDD[i][j] - g->VD[i] * g->VD[j])
                           + (state->F[i] - (E + p) * g->VD[i]) * dvd[j]
                           + (state->F[j] - (E + p) * g->VD[j]) * dvd[i]);
      dPV[i] += dP * g->VU[j] + P * dv[j];
      weightPV[i] += diff * g->VU[j];
      dJ += g->W2 * g->VU[i] * (dP * g->VU[j] + 2.0 * P * dv[j]);
    }
  }
  const double jw = g->W2 * ghl_m1_compensated_dot3(weightPV, g->VU);
  double dh[3], hw[3];
  for(int i = 0; i < 3; ++i) {
    dh[i] = g->W2 * vdv * m->HD[i] - W * (dPV[i] + dJ * g->VD[i] + m->J * dvd[i]);
    hw[i] = -W * (weightPV[i] + jw * g->VD[i]);
  }
  const double dhn
        = -ghl_m1_compensated_dot3(dv, m->HD) - ghl_m1_compensated_dot3(g->VU, dh);
  const double hwn = -ghl_m1_compensated_dot3(g->VU, hw);
  const double partial
        = z * m->J * dJ - ghl_m1_compensated_dot3(m->HU, dh) + m->Hn * dhn;
  const double weight = z * m->J * jw - ghl_m1_compensated_dot3(m->HU, hw) + m->Hn * hwn;
  const double denominator = m->J * m->J + 2.0 * wz * weight;
  if(!(denominator > 0.1 * m->J * m->J)) {
    return false;
  }
  const double dw = -2.0 * wz * partial / denominator;
  out->J = m->J + (dJ + dw * jw);
  out->Hn = m->Hn + (dhn + dw * hwn);
  for(int i = 0; i < 3; ++i) {
    out->HD[i] = m->HD[i] + (dh[i] + dw * hw[i]);
  }
  ghl_raise_lower_vector_3D(metric->gammaUU, out->HD, out->HU);
  return isfinite(out->J) && out->J > 0 && isfinite(out->Hn) && isfinite(out->HU[0])
         && isfinite(out->HU[1]) && isfinite(out->HU[2]);
}

bool ghl_m1_neutrino_collision_matter_probe(
      const ghl_m1_parameters *params,
      const ghl_m1_neutrino_parameters nu[3],
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_state state[3],
      const ghl_m1_neutrino_rates rates[3],
      const ghl_m1_neutrino_collision_prepared *base,
      ghl_m1_neutrino_collision_rhs rhs[3]) {
  if(!params || !nu || !metric || !prims || !state || !rates || !base || !rhs
     || params->comoving_minerbo || !base->geometry.valid
     || !base->geometry.moments_valid || base->geometry.W > 1.25) {
    return false;
  }
  ghl_m1_neutrino_collision_prepared trial = *base;
  ghl_m1_collision_geometry *g = &trial.geometry;
  if(ghl_m1_compute_eulerian_velocity_validated(metric, prims, g->VU, g->VD, &g->W)
     != ghl_success) {
    return false;
  }
  double dv[3], dvd[3];
  for(int i = 0; i < 3; ++i) {
    dv[i] = g->VU[i] - base->geometry.VU[i];
    dvd[i] = g->VD[i] - base->geometry.VD[i];
  }
  // Restrict the omitted quadratic terms to binary64 roundoff.
  const double norm = ghl_m1_compensated_dot3(dv, dvd);
  if(!(norm >= 0.0 && norm <= DBL_EPSILON)) {
    return false;
  }
  if(dv[0] != 0 || dv[1] != 0 || dv[2] != 0) {
    for(int s = 0; s < 3; ++s) {
      if(!matter_moment_tangent(
               metric, &base->geometry, state + s, base->species + s, dv, dvd,
               &trial.species[s].comoving)) {
        return false;
      }
      // The tangent updates J and H, but retains the base pressure.
      // Counterflow currents need the perturbed pressure as well.
      const ghl_m1_comoving *m = &trial.species[s].comoving;
      if(m->Hn > 0.5 * g->W * m->J) {
        return false;
      }
    }
  }
  ghl_m1_neutrino_collision_prepared result;
  result.geometry = *g;
  return ghl_m1_neutrino_collision_rhs_core(
               params, nu, metric, prims, state, rates, rhs, &result, trial.species)
         == ghl_success;
}
