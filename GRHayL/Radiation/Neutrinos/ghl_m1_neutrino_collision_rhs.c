#include "../ghl_m1_utils.h"
#include "ghl_m1_neutrino_pair_extinction.h"

#include <math.h>

/* q*(1-R), R=n_e*n_a/(n_eq_e*n_eq_a), evaluated without materializing
 * range-limited q, R or q*R. The caller has validated the emissivities and
 * positive equilibrium targets and derived finite nonnegative currents.
 * Scaled products retain ordinary double rounding, not extra precision.
 * Align before subtraction so representable cancellation survives even when
 * q or absorption is outside double range. Final underflow may round to zero. */
static ghl_error_codes_t ghl_m1_collision_pair_number_source(
      const ghl_m1_neutrino_current current[2],
      const ghl_m1_neutrino_rates rates[2],
      const ghl_m1_pair_weight *dilation,
      const double forward,
      double *restrict source) {
  const double *eta_number = rates[0].eta_N_pair;
  const double nue_n_com = current[0].n_com, anue_n_com = current[1].n_com;
  const double nue_n_eq = rates[0].n_eq, anue_n_eq = rates[1].n_eq;
  /* For normal products, power-of-two normalization gives the same
   * arithmetic. Use scaled evaluation when a factor or result loses range. */
  const double inverse_anchor = dilation->separate_inverse
                                      ? dilation->inverse_emissivity
                                      : eta_number[ghl_m1_neutrino_pair_process_pair];
  const double weight = dilation->normal;
  if(weight != 0.0) {
    const double ann = eta_number[ghl_m1_neutrino_pair_process_pair];
    const double plasmon = eta_number[ghl_m1_neutrino_pair_process_plasmon];
    const double bremsstrahlung
          = eta_number[ghl_m1_neutrino_pair_process_bremsstrahlung];
    const double forward_ann = ann * forward, inverse_ann = inverse_anchor * weight;
    const double q = (forward_ann + plasmon) + bremsstrahlung;
    if(isnormal(q) && (ann == 0.0 || isnormal(forward_ann))
       && (inverse_anchor == 0.0 || isnormal(inverse_ann))) {
      if(nue_n_com == 0.0 || anue_n_com == 0.0) {
        *source = q;
        return ghl_success;
      }
      const double numerator = nue_n_com * anue_n_com;
      const double denominator = nue_n_eq * anue_n_eq;
      if(isnormal(numerator) && isnormal(denominator)) {
        const double ratio = numerator / denominator;
        const double inverse = (inverse_ann + plasmon) + bremsstrahlung;
        const double absorbed = inverse * ratio;
        const double net = q - absorbed;
        if(isnormal(ratio) && isnormal(absorbed) && (net == 0.0 || isnormal(net))) {
          *source = net;
          return ghl_success;
        }
      }
    }
  }
  const int ann = ghl_m1_neutrino_pair_process_pair;
  ghl_m1_scaled_positive annihilation, q;
  ghl_m1_scaled_positive_from_validated_double(eta_number[ann], &annihilation);
  q = annihilation;
  if(forward != 1.0) {
    ghl_m1_scaled_positive weight;
    ghl_m1_scaled_positive_from_validated_double(forward, &weight);
    ghl_m1_scaled_positive_multiply(&annihilation, &weight, &q);
  }
  for(int process = ghl_m1_neutrino_pair_process_plasmon;
      process < ghl_m1_neutrino_pair_process_count; ++process) {
    ghl_m1_scaled_positive term, sum;
    ghl_m1_scaled_positive_from_validated_double(eta_number[process], &term);
    ghl_m1_scaled_positive_add(&q, &term, &sum);
    q = sum;
  }
  const double numbers[2] = { nue_n_com, anue_n_com };
  const double equilibria[2] = { nue_n_eq, anue_n_eq };
  ghl_m1_scaled_positive numerator, denominator, absorption;
  ghl_m1_scaled_positive_product(numbers, 2, &numerator);
  ghl_m1_scaled_positive_product(equilibria, 2, &denominator);
  const ghl_m1_scaled_positive ratio = ghl_scaled_positive_ratio(numerator, denominator);
  ghl_m1_scaled_positive inverse = q;
  if(dilation->normal != forward || inverse_anchor != eta_number[ann]) {
    inverse = ghl_scaled_positive_multiply(
          ghl_scaled_positive_from_double(inverse_anchor),
          ghl_m1_pair_weight_scaled(dilation));
    for(int process = ghl_m1_neutrino_pair_process_plasmon;
        process < ghl_m1_neutrino_pair_process_count; ++process) {
      const ghl_m1_scaled_positive term
            = ghl_scaled_positive_from_double(eta_number[process]);
      inverse = ghl_scaled_positive_add(inverse, term);
    }
  }
  ghl_m1_scaled_positive_multiply(&inverse, &ratio, &absorption);
  const double value = ghl_scaled_positive_difference(q, absorption);
  if(!isfinite(value)) {
    return ghl_error_m1_invalid_state;
  }
  *source = value;
  return ghl_success;
}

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

  bool pair_number_active = rates[0].inverse_annihilation.unblocked_number != 0.0;
  bool pair_energy_active = pair_number_active;
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    pair_number_active |= rates[ghl_m1_neutrino_nue].eta_N_pair[process] != 0.0;
    pair_energy_active |= rates[ghl_m1_neutrino_nue].eta_E_pair[process] != 0.0
                          || rates[ghl_m1_neutrino_anue].eta_E_pair[process] != 0.0;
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
    if(!prepared && pair_current) {
      const ghl_error_codes_t error = ghl_m1_neutrino_derive_current(
            m1_params, &nu_params[species], metric, prims, &state[species],
            &current[species]);
      if(error != ghl_success) {
        return error;
      }
    }
    ghl_m1_sources ordinary_EF = { 0 };
    double ordinary_N = 0.0;
    const ghl_error_codes_t error
          = prepared
                  ? ghl_m1_neutrino_prepare_species_sources(
                          m1_params, &nu_params[species], metric, prims, &state[species],
                          &ordinary_rates, pair_current, &prepared->geometry,
                          &prepared->species[species], &current[species], &ordinary_EF,
                          &ordinary_N)
                  : ghl_m1_compute_neutrino_interaction_sources(
                          m1_params, &nu_params[species], metric, prims, &state[species],
                          &ordinary_rates, &ordinary_EF, &ordinary_N);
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

  ghl_m1_pair_weight dilation[3];
  double forward[3];
  if(pair_number_active || pair_energy_active) {
    const ghl_error_codes_t error = ghl_m1_pair_annihilation_dilation(
          nu_params, current, rates, dilation, forward, NULL);
    if(error != ghl_success) {
      return error;
    }
  }

  /* One shared pair production/annihilation number reaction is applied to both
   * electron flavors.  The scaled mantissa/exponent evaluation keeps q, its
   * ratio product, and the absorption scaled while recovering the representable
   * signed equilibrium source q * (1 - ratio). */
  if(pair_number_active) {
    ghl_m1_pair_unblock_number(nu_params, current, rates, &dilation[0]);
    double pair_number_source = 0.0;
    const ghl_error_codes_t error = ghl_m1_collision_pair_number_source(
          current, rates, &dilation[0], forward[0], &pair_number_source);
    if(error != ghl_success) {
      return error;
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
            &dilation[species + 1], forward[species + 1], &effective_rates,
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
