#include "ghl_pair_number_source.h"
#include "../ghl_m1_utils.h"
#include "ghl_m1_neutrino_pair_extinction.h"

#include <math.h>

ghl_error_codes_t ghl_m1_neutrino_validate_collision_rates(
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]) {
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    const ghl_error_codes_t error
          = ghl_m1_validate_neutrino_rates(&rates[species], NULL);
    if(error != ghl_success) {
      return error;
    }
    if(rates[species].species != (ghl_m1_neutrino_species_t)species) {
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
      ghl_m1_neutrino_collision_prepared *prepared) {
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || state == NULL || rates == NULL || rhs == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const ghl_error_codes_t rates_error = ghl_m1_neutrino_validate_collision_rates(rates);
  if(rates_error != ghl_success) {
    return rates_error;
  }

  bool pair_number_active = false;
  bool pair_energy_active = false;
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    pair_number_active |= rates[ghl_m1_neutrino_nue].eta_N_pair[process] != 0.0;
    pair_energy_active |= rates[ghl_m1_neutrino_nue].eta_E_pair[process] != 0.0
                          || rates[ghl_m1_neutrino_anue].eta_E_pair[process] != 0.0;
  }

  ghl_m1_collision_geometry pair_geometry;
  if(!prepared && (pair_number_active || pair_energy_active)) {
    pair_geometry = (ghl_m1_collision_geometry){ 0 };
  }
  ghl_m1_neutrino_current current[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_collision_rhs candidate[ghl_m1_neutrino_species_count] = { { 0 } };
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    /* Ordinary (charged-current plus scattering) sources use species-local
     * rates with the coupled pair fields excluded; the shared pair number
     * reaction and the pair energy absorption are added below for the electron
     * flavors.  nux carries only its ordinary channels. */
    ghl_m1_neutrino_rates ordinary_rates = rates[species];
    if(species != ghl_m1_neutrino_nux) {
      ghl_m1_pair_zero_fields(&ordinary_rates);
    }
    const bool pair_current
          = (pair_number_active || pair_energy_active) && species != ghl_m1_neutrino_nux;
    ghl_m1_sources ordinary_EF = { 0 };
    double ordinary_N = 0.0;
    ghl_error_codes_t error;
    if(prepared || pair_current) {
      ghl_m1_collision_species_prepared pair_species;
      error = ghl_m1_neutrino_prepare_species_sources(
            m1_params, &nu_params[species], metric, prims, &state[species],
            &ordinary_rates, pair_current, prepared ? &prepared->geometry : &pair_geometry,
            prepared ? &prepared->species[species] : &pair_species, &current[species],
            &ordinary_EF, &ordinary_N);
    }
    else {
      error = ghl_m1_compute_neutrino_interaction_sources(
            m1_params, &nu_params[species], metric, prims, &state[species],
            &ordinary_rates, &ordinary_EF, &ordinary_N);
    }
    if(error != ghl_success) {
      return error;
    }

    candidate[species].N_rad_rhs = ordinary_N;
    candidate[species].E_rad_rhs = ordinary_EF.S_E;
    /* The single-species ordinary call rejects non-CC electron number
     * coefficients. After clearing pair fields, ordinary_N is exactly the
     * unsigned charged-current source for electron flavors. The validated
     * nux lepton weight is zero. Reuse that finite result before adding pairs
     * instead of repeating closure/current/absorption evaluation. */
    candidate[species].L_rad_cc_rhs = species == ghl_m1_neutrino_nux
                                            ? 0.0
                                            : rates[species].lepton_weight * ordinary_N;
    for(int direction = 0; direction < 3; ++direction) {
      candidate[species].F_rad_rhs[direction] = ordinary_EF.S[direction];
    }
  }

  double forward[3];
  if(pair_number_active || pair_energy_active) {
    const ghl_error_codes_t error = ghl_m1_pair_forward_factors(nu_params, current, rates, forward);
    if(error != ghl_success) {
      return error;
    }
  }

  /* Pair emission and the reciprocal plasmon/brems reactions add the same
   * signed number source to both electron flavors. */
  if(pair_number_active) {
    const double pair_number_source = ghl_pair_number_source(
          rates[0].pair_inverse, rates[0].eta_N_pair, forward[0], current[0].n_com,
          current[1].n_com, rates[0].n_eq, rates[1].n_eq);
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

  /* Pair spectra affect E and F through the partner-dependent effective
   * absorption; they have no one-species number or charged-current lepton
   * contribution. */
  if(pair_energy_active) {
    for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
      const int partner = species == ghl_m1_neutrino_nue ? ghl_m1_neutrino_anue
                                                         : ghl_m1_neutrino_nue;
      ghl_m1_neutrino_rates effective_rates;
      ghl_scaled_positive scaled_emission;
      const ghl_error_codes_t error = ghl_m1_pair_make_effective_rates(
            &rates[species], current[partner].n_com, rates[partner].n_eq,
            forward[species + 1], &effective_rates,
            &scaled_emission);
      if(error != ghl_success) {
        return error;
      }
      const ghl_m1_rad_state rad_state
            = ghl_m1_neutrino_project_rad_state(&state[species]);
      ghl_m1_sources pair_EF = { 0 };
      /* Both paths use exactly the same local effective pair rates. */
      const ghl_m1_comoving *moments
            = prepared ? &prepared->species[species].comoving : NULL;
      const ghl_error_codes_t source_error
            = moments
                    ? ghl_m1_neutrino_project_EF_sources(
                            moments, prepared->geometry.VD, prepared->geometry.W,
                            &effective_rates,
                            ghl_m1_pair_energy_source(
                                  &effective_rates, moments->J, &scaled_emission),
                            &pair_EF)
                    : ghl_m1_neutrino_compute_EF_interaction_sources_with_closure_validated(
                            m1_params, metric, prims, &rad_state, &effective_rates, NULL,
                            &pair_EF, NULL, &scaled_emission);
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
    /* Ordinary sources and every pair addition were checked before storing
     * them above. Negation preserves their finite representability. */
    candidate[species].E_matter_rhs = -candidate[species].E_rad_rhs;
    candidate[species].L_matter_cc_rhs = -candidate[species].L_rad_cc_rhs;
    for(int direction = 0; direction < 3; ++direction) {
      candidate[species].S_matter_rhs[direction]
            = -candidate[species].F_rad_rhs[direction];
    }
  }

  /* Publish the three species together; every earlier return preserves rhs. */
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
        params, nu, metric, prims, state, rates, rhs, NULL);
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
        params, nu, metric, prims, state, rates, rhs, &candidate);
  if(error == ghl_success) {
    *prepared = candidate;
  }
  return error;
}
