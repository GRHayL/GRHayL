/* Focused trial-state collision API regression, extracted from the validated
 * candidate source-update tests. Existing oracle tolerances are retained.
 * Pair E/F assembly checks share a GRHayL evaluator and are not an independent
 * physical-grid reference. */
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "ghl_m1.h"
#include "m1_test_prng.h"
#include <math.h>
#include <stdint.h>
#include <string.h>
static void require_condition(
      const bool condition,
      const char *restrict message,
      const int case_index) {
  if(!condition) {
    ghl_error("M1 source-update case %d: %s\n", case_index, message);
  }
}

static void require_error(
      const ghl_error_codes_t actual,
      const ghl_error_codes_t expected,
      const char *restrict operation,
      const int case_index) {
  if(actual != expected) {
    ghl_error(
          "M1 source-update case %d: %s returned %d, expected %d\n", case_index,
          operation, (int)actual, (int)expected);
  }
}

static bool close_value(
      const double actual,
      const double expected,
      const double relative_tolerance,
      const double absolute_tolerance) {
  return isfinite(actual) && isfinite(expected)
         && fabs(actual - expected)
                  <= absolute_tolerance
                           + relative_tolerance * fmax(fabs(actual), fabs(expected));
}

static void require_close(
      const double actual,
      const double expected,
      const double relative_tolerance,
      const double absolute_tolerance,
      const char *restrict quantity,
      const int case_index) {
  if(!close_value(actual, expected, relative_tolerance, absolute_tolerance)) {
    ghl_error(
          "M1 source-update case %d: %s mismatch (got %.17e, expected %.17e)\n",
          case_index, quantity, actual, expected);
  }
}

static void make_metric(
      m1_test_rng *restrict rng,
      const double lapse,
      ghl_metric_quantities *restrict metric) {
  /* Powers of two keep the diagonal inverse and unit determinant exact while
   * still varying the spatial geometry and all direction components. */
  const double diagonal_choices[3] = { 0.5, 1.0, 2.0 };
  const double g0 = diagonal_choices[m1_test_rng_next_u64(rng) % 3];
  const double g1 = diagonal_choices[m1_test_rng_next_u64(rng) % 3];
  const double g2 = 1.0 / (g0 * g1);

  *metric = (ghl_metric_quantities){ 0 };
  metric->lapse = lapse;
  metric->lapseinv = 1.0 / lapse;
  metric->lapseinv2 = metric->lapseinv * metric->lapseinv;
  metric->detgamma = 1.0;
  metric->sqrt_detgamma = 1.0;
  metric->gammaDD[0][0] = g0;
  metric->gammaDD[1][1] = g1;
  metric->gammaDD[2][2] = g2;
  metric->gammaUU[0][0] = 1.0 / g0;
  metric->gammaUU[1][1] = 1.0 / g1;
  metric->gammaUU[2][2] = 1.0 / g2;
}

static void make_primitives(ghl_primitive_quantities *restrict prims) {
  *prims = (ghl_primitive_quantities){ 0 };
  prims->rho = 1.0;
  prims->press = 0.1;
  prims->eps = 0.1;
  prims->Y_e = 0.5;
  prims->temperature = 1.0;
  prims->entropy = 1.0;
  /* vU is the coordinate three-velocity plus shift in the M1 convention. */
  prims->vU[0] = 0.0;
  prims->vU[1] = 0.0;
  prims->vU[2] = 0.0;
}

static void make_state(
      m1_test_rng *restrict rng,
      const ghl_metric_quantities *restrict metric,
      ghl_m1_neutrino_state *restrict state) {
  double direction[3]
        = { m1_test_rng_between(rng, -1.0, 1.0), m1_test_rng_between(rng, -1.0, 1.0),
            m1_test_rng_between(rng, -1.0, 1.0) };
  double direction_norm = sqrt(
        direction[0] * direction[0] + direction[1] * direction[1]
        + direction[2] * direction[2]);
  if(direction_norm == 0.0) {
    direction[0] = direction_norm = 1.0;
  }
  for(int i = 0; i < 3; ++i) {
    direction[i] /= direction_norm;
  }

  state->N = m1_test_rng_between(rng, 0.25, 1.75);
  state->E = m1_test_rng_between(rng, 0.5, 2.5);
  const double flux_factor = m1_test_rng_between(rng, 0.02, 0.68);
  const double covector_scale = state->E * flux_factor;
  for(int i = 0; i < 3; ++i) {
    state->F[i] = covector_scale * sqrt(metric->gammaDD[i][i]) * direction[i];
  }
}

static void make_neutrino_parameters(ghl_m1_neutrino_parameters *restrict nu_params) {
  *nu_params = (ghl_m1_neutrino_parameters){
    .N_floor = 1.0e-12,
    .mean_energy_min = 0.0,
    .mean_energy_max = 0.0,
    .enforce_mean_energy_bounds = 0,
    .J_floor = 1.0e-14,
    .Gamma_N_floor = 1.0e-12
  };
}

static void make_rates(
      const ghl_m1_neutrino_species_t species,
      const double kappa_a_N,
      const double kappa_a_E,
      const double kappa_s,
      const double n_eq,
      const double mean_energy,
      const double pair_number,
      const double pair_energy,
      ghl_m1_neutrino_rates *restrict rates) {
  *rates = (ghl_m1_neutrino_rates){ 0 };
  rates->species = species;
  rates->kappa_a_N = kappa_a_N;
  rates->kappa_a_E = kappa_a_E;
  rates->kappa_s = kappa_s;
  rates->kappa_tr = kappa_a_E + kappa_s;
  rates->n_eq = n_eq;
  rates->mean_energy = mean_energy;
  rates->J_eq = n_eq * mean_energy;
  rates->eta_N = kappa_a_N * n_eq;
  rates->eta_E = kappa_a_E * rates->J_eq;
  if(species == ghl_m1_neutrino_nue) {
    rates->lepton_weight = 1.0;
    rates->kappa_a_N_cc = kappa_a_N;
    rates->eta_N_cc = rates->eta_N;
  }
  else if(species == ghl_m1_neutrino_anue) {
    rates->lepton_weight = -1.0;
    rates->kappa_a_N_cc = kappa_a_N;
    rates->eta_N_cc = rates->eta_N;
  }
  else {
    rates->lepton_weight = 0.0;
  }
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    rates->eta_N_pair[process] = pair_number;
    rates->eta_E_pair[process] = pair_energy;
  }
}

static void test_trial_state_collision_rhs(
      const ghl_m1_parameters *restrict m1_params) {
  const int case_index = 3100;
  m1_test_rng rng = { .state = UINT64_C(0x434f55504c4544) };
  ghl_metric_quantities metric;
  make_metric(&rng, 0.63, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  make_neutrino_parameters(&nu_params[ghl_m1_neutrino_nue]);
  make_neutrino_parameters(&nu_params[ghl_m1_neutrino_anue]);
  make_neutrino_parameters(&nu_params[ghl_m1_neutrino_nux]);
  make_state(&rng, &metric, &state[ghl_m1_neutrino_nue]);
  make_state(&rng, &metric, &state[ghl_m1_neutrino_anue]);
  make_state(&rng, &metric, &state[ghl_m1_neutrino_nux]);
  make_rates(ghl_m1_neutrino_nue, 0.2, 0.3, 0.1, 1.1, 2.0, 0.0, 0.0,
             &rates[ghl_m1_neutrino_nue]);
  make_rates(ghl_m1_neutrino_anue, 0.15, 0.25, 0.05, 0.9, 2.5, 0.0, 0.0,
             &rates[ghl_m1_neutrino_anue]);
  make_rates(ghl_m1_neutrino_nux, 0.1, 0.2, 0.2, 0.8, 1.5, 0.0, 0.0,
             &rates[ghl_m1_neutrino_nux]);

  ghl_m1_neutrino_collision_rhs rhs[ghl_m1_neutrino_species_count] = { 0 };
  require_error(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, nu_params, &metric, &prims, state, rates, rhs),
        ghl_success, "pair-disabled trial collision RHS", case_index);
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    ghl_m1_sources ordinary_EF;
    double ordinary_N;
    require_error(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &nu_params[species], &metric, &prims, &state[species],
                &rates[species], &ordinary_EF, &ordinary_N),
          ghl_success, "ordinary source oracle", case_index + species);
    require_close(rhs[species].N_rad_rhs, ordinary_N, 0.0, 0.0,
                  "pair-disabled number equality", case_index + species);
    require_close(rhs[species].E_rad_rhs, ordinary_EF.S_E, 0.0, 0.0,
                  "pair-disabled energy equality", case_index + species);
    require_close(rhs[species].E_matter_rhs, -rhs[species].E_rad_rhs, 0.0, 0.0,
                  "equal-opposite matter energy", case_index + species);
    require_close(rhs[species].L_matter_cc_rhs, -rhs[species].L_rad_cc_rhs, 0.0, 0.0,
                  "equal-opposite matter lepton", case_index + species);
    for(int direction = 0; direction < 3; ++direction) {
      require_close(rhs[species].F_rad_rhs[direction], ordinary_EF.S[direction], 0.0,
                    0.0, "pair-disabled momentum equality", case_index + species);
      require_close(rhs[species].S_matter_rhs[direction],
                    -rhs[species].F_rad_rhs[direction], 0.0, 0.0,
                    "equal-opposite matter momentum", case_index + species);
    }
    ghl_m1_neutrino_current current;
    require_error(
          ghl_m1_neutrino_derive_current(
                m1_params, &nu_params[species], &metric, &prims, &state[species],
                &current),
          ghl_success, "trial current for CC source", case_index + species);
    double n_com = -1.0;
    require_error(ghl_m1_compute_neutrino_comoving_number_density(
          m1_params, &nu_params[species], &metric, &prims, &state[species], &n_com),
          ghl_success, "public comoving number density", case_index + species);
    require_close(n_com, current.n_com, 0.0, 0.0,
                  "density accessor reuses collision current", case_index + species);
    ghl_m1_neutrino_state invalid_state = state[species];
    invalid_state.N = -1.0;
    require_error(ghl_m1_compute_neutrino_comoving_number_density(
          m1_params, &nu_params[species], &metric, &prims, &invalid_state, &n_com),
          ghl_error_m1_invalid_state, "density accessor rejects invalid current",
          case_index + species);
    require_close(n_com, current.n_com, 0.0, 0.0,
                  "density accessor preserves output on error", case_index + species);
    require_error(ghl_m1_compute_neutrino_comoving_number_density(
          m1_params, &nu_params[species], &metric, &prims, &state[species], NULL),
          ghl_error_m1_null_pointer, "density accessor rejects null output",
          case_index + species);
    double absorption_cc = 0.0;
    require_condition(
          ghl_m1_neutrino_absorption_number(
                rates[species].kappa_a_N_cc, state[species].N, current.Gamma_N,
                &absorption_cc),
          "CC absorption oracle failed", case_index + species);
    require_close(rhs[species].L_rad_cc_rhs,
                  rates[species].lepton_weight
                        * (rates[species].eta_N_cc - absorption_cc),
                  0.0, 0.0, "trial Gamma_N charged-current source",
                  case_index + species);
  }
  require_close(rhs[ghl_m1_neutrino_nux].L_rad_cc_rhs, 0.0, 0.0, 0.0,
                "nu_x has no charged-current lepton source", case_index);

  ghl_m1_neutrino_rates pair_rates[ghl_m1_neutrino_species_count];
  memcpy(pair_rates, rates, sizeof(pair_rates));
  const double pair_number[ghl_m1_neutrino_pair_process_count] = { 0.02, 0.01, 0.03 };
  const double pair_energy[2][ghl_m1_neutrino_pair_process_count]
        = { { 0.12, 0.04, 0.03 }, { 0.07, 0.08, 0.02 } };
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    pair_rates[ghl_m1_neutrino_nue].eta_N_pair[process] = pair_number[process];
    pair_rates[ghl_m1_neutrino_anue].eta_N_pair[process] = pair_number[process];
    pair_rates[ghl_m1_neutrino_nue].eta_E_pair[process] = pair_energy[0][process];
    pair_rates[ghl_m1_neutrino_anue].eta_E_pair[process] = pair_energy[1][process];
  }
  ghl_m1_neutrino_collision_rhs paired_rhs[ghl_m1_neutrino_species_count];
  require_error(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, nu_params, &metric, &prims, state, pair_rates, paired_rhs),
        ghl_success, "active pair trial collision RHS", case_index + 10);
  double q_pair = 0.0;
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    q_pair += pair_number[process];
  }
  for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
    const int partner = species == ghl_m1_neutrino_nue ? ghl_m1_neutrino_anue
                                                       : ghl_m1_neutrino_nue;
    ghl_m1_neutrino_current current, partner_current;
    require_error(
          ghl_m1_neutrino_derive_current(
                m1_params, &nu_params[species], &metric, &prims, &state[species], &current),
          ghl_success, "paired trial current", case_index + species);
    require_error(
          ghl_m1_neutrino_derive_current(
                m1_params, &nu_params[partner], &metric, &prims, &state[partner],
                &partner_current),
          ghl_success, "paired partner trial current", case_index + species);
    const double pair_term = q_pair
                             * (1.0 - current.n_com / pair_rates[species].n_eq
                                        * partner_current.n_com
                                        / pair_rates[partner].n_eq);
    require_close(paired_rhs[species].N_rad_rhs - rhs[species].N_rad_rhs, pair_term,
                  2.0e-14, 2.0e-15, "shared pair number reaction",
                  case_index + species);
    require_close(paired_rhs[species].L_rad_cc_rhs, rhs[species].L_rad_cc_rhs, 0.0, 0.0,
                  "pair source does not enter charged-current lepton source",
                  case_index + species);
    require_close(paired_rhs[species].E_matter_rhs, -paired_rhs[species].E_rad_rhs,
                  0.0, 0.0, "paired equal-opposite matter energy", case_index + species);
    require_close(paired_rhs[species].L_matter_cc_rhs,
                  -paired_rhs[species].L_rad_cc_rhs, 0.0, 0.0,
                  "paired equal-opposite matter lepton", case_index + species);
    ghl_m1_neutrino_rates effective_rates = pair_rates[species];
    effective_rates.eta_N = 0.0;
    effective_rates.kappa_a_N = 0.0;
    effective_rates.eta_E = 0.0;
    effective_rates.kappa_a_E = 0.0;
    effective_rates.kappa_s = 0.0;
    effective_rates.kappa_tr = 0.0;
    for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
      effective_rates.eta_E += pair_rates[species].eta_E_pair[process];
      effective_rates.eta_N_pair[process] = 0.0;
      effective_rates.eta_E_pair[process] = 0.0;
    }
    /* The private effective bundle and this oracle share the exposed pure
     * partner-dependent extinction formula (verified directly below). */
    require_error(
          ghl_m1_neutrino_pair_energy_extinction(
                &pair_rates[species], partner_current.n_com, pair_rates[partner].n_eq,
                &effective_rates.kappa_a_E),
          ghl_success, "oracle pair energy extinction", case_index + species);
    effective_rates.kappa_tr = effective_rates.kappa_a_E;
    const ghl_m1_rad_state rad_state
          = ghl_m1_neutrino_project_rad_state(&state[species]);
    ghl_m1_sources expected_pair_EF = { 0 };
    require_error(
          ghl_m1_neutrino_compute_EF_interaction_sources_validated(
                m1_params, &metric, &prims, &rad_state, &effective_rates, NULL,
                &expected_pair_EF),
          ghl_success, "effective pair E/F component check", case_index + species);
    require_close(paired_rhs[species].E_rad_rhs - rhs[species].E_rad_rhs,
                  expected_pair_EF.S_E, 2.0e-14, 2.0e-15,
                  "pair spectral energy source", case_index + species);
    for(int direction = 0; direction < 3; ++direction) {
      require_close(paired_rhs[species].F_rad_rhs[direction] - rhs[species].F_rad_rhs[direction],
                    expected_pair_EF.S[direction], 2.0e-14, 2.0e-15,
                    "pair spectral momentum source", case_index + species);
      require_close(paired_rhs[species].S_matter_rhs[direction],
                    -paired_rhs[species].F_rad_rhs[direction], 0.0, 0.0,
                    "paired equal-opposite matter momentum", case_index + species);
    }
  }

  /* Verify a moving-fluid, pair-active isotropic comoving equilibrium. The
   * Eulerian moments below are a boost of J_eq and n_eq in a flat metric; test
   * the library current and closure reconstruction before using them as an
   * equilibrium oracle. */
  ghl_metric_quantities equilibrium_metric = { 0 };
  equilibrium_metric.lapse = 1.0;
  equilibrium_metric.lapseinv = 1.0;
  equilibrium_metric.lapseinv2 = 1.0;
  equilibrium_metric.detgamma = 1.0;
  equilibrium_metric.sqrt_detgamma = 1.0;
  for(int direction = 0; direction < 3; ++direction) {
    equilibrium_metric.gammaDD[direction][direction] = 1.0;
    equilibrium_metric.gammaUU[direction][direction] = 1.0;
  }
  ghl_primitive_quantities equilibrium_prims;
  make_primitives(&equilibrium_prims);
  const double fluid_speed = 0.35;
  equilibrium_prims.vU[0] = fluid_speed;
  const double fluid_lorentz = 1.0 / sqrt(1.0 - fluid_speed * fluid_speed);
  const double eq_n[2] = { 0.8, 1.2 };
  const double eq_mean_energy[2] = { 2.0, 2.7 };
  ghl_m1_neutrino_parameters eq_nu_params[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_state eq_state[ghl_m1_neutrino_species_count] = { { 0 } };
  ghl_m1_neutrino_rates eq_rates[ghl_m1_neutrino_species_count];
  for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
    make_neutrino_parameters(&eq_nu_params[species]);
    const int pair_species = species == ghl_m1_neutrino_nue ? 0 : 1;
    make_rates((ghl_m1_neutrino_species_t)species, 0.0, 0.0, 0.0,
               eq_n[pair_species], eq_mean_energy[pair_species], 0.0, 0.0,
               &eq_rates[species]);
    const double J_eq = eq_rates[species].J_eq;
    eq_state[species].N = fluid_lorentz * eq_n[pair_species];
    eq_state[species].E = fluid_lorentz * fluid_lorentz * J_eq
                          * (1.0 + fluid_speed * fluid_speed / 3.0);
    eq_state[species].F[0] = (4.0 / 3.0) * fluid_lorentz * fluid_lorentz * J_eq
                             * fluid_speed;
    for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
      eq_rates[species].eta_N_pair[process] = pair_number[process];
      eq_rates[species].eta_E_pair[process]
            = (0.03 + 0.01 * process + 0.02 * pair_species) * J_eq;
    }
    ghl_m1_closure closure;
    require_error(
          ghl_m1_compute_neutrino_closure(
                m1_params, &equilibrium_metric, &equilibrium_prims, &eq_state[species],
                &closure),
          ghl_success, "moving equilibrium closure", case_index + 40 + species);
    ghl_m1_comoving comoving;
    require_error(
          ghl_m1_compute_neutrino_comoving_moments(
                m1_params, &equilibrium_metric, &equilibrium_prims, &eq_state[species],
                &closure, &comoving),
          ghl_success, "moving equilibrium comoving moments", case_index + 40 + species);
    require_close(comoving.J, J_eq, 2.0e-11, 2.0e-13,
                  "moving equilibrium comoving energy", case_index + 40 + species);
    for(int direction = 0; direction < 3; ++direction) {
      require_close(comoving.HU[direction], 0.0, 0.0, 2.0e-12,
                    "moving equilibrium comoving flux", case_index + 40 + species);
    }
    ghl_m1_neutrino_current current;
    require_error(
          ghl_m1_neutrino_derive_current(
                m1_params, &eq_nu_params[species], &equilibrium_metric,
                &equilibrium_prims, &eq_state[species], &current),
          ghl_success, "moving equilibrium number current", case_index + 40 + species);
    require_close(current.n_com, eq_n[pair_species], 2.0e-11, 2.0e-13,
                  "moving equilibrium comoving number", case_index + 40 + species);
  }
  make_neutrino_parameters(&eq_nu_params[ghl_m1_neutrino_nux]);
  make_rates(ghl_m1_neutrino_nux, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.0,
             &eq_rates[ghl_m1_neutrino_nux]);
  make_state(&rng, &equilibrium_metric, &eq_state[ghl_m1_neutrino_nux]);
  ghl_m1_neutrino_collision_rhs equilibrium_rhs[ghl_m1_neutrino_species_count];
  require_error(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, eq_nu_params, &equilibrium_metric, &equilibrium_prims,
              eq_state, eq_rates, equilibrium_rhs),
        ghl_success, "moving pair-active equilibrium collision RHS", case_index + 50);
  for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
    require_close(equilibrium_rhs[species].N_rad_rhs, 0.0, 0.0, 2.0e-13,
                  "pair number equilibrium", case_index + 50 + species);
    require_close(equilibrium_rhs[species].E_rad_rhs, 0.0, 0.0, 2.0e-12,
                  "pair energy equilibrium", case_index + 50 + species);
    for(int direction = 0; direction < 3; ++direction) {
      require_close(equilibrium_rhs[species].F_rad_rhs[direction], 0.0, 0.0, 2.0e-12,
                    "pair momentum equilibrium", case_index + 50 + species);
    }
  }

  for(int component = 0; component < 5; ++component) {
    const double base = component == 0 ? rhs[ghl_m1_neutrino_nux].N_rad_rhs
                        : component == 1 ? rhs[ghl_m1_neutrino_nux].E_rad_rhs
                                         : rhs[ghl_m1_neutrino_nux].F_rad_rhs[component - 2];
    const double active = component == 0 ? paired_rhs[ghl_m1_neutrino_nux].N_rad_rhs
                          : component == 1 ? paired_rhs[ghl_m1_neutrino_nux].E_rad_rhs
                                           : paired_rhs[ghl_m1_neutrino_nux].F_rad_rhs[component - 2];
    require_close(active, base, 0.0, 0.0, "pair source leaves nu_x unchanged",
                  case_index + 20 + component);
  }

  ghl_m1_neutrino_collision_rhs sentinels[ghl_m1_neutrino_species_count];
  memset(sentinels, 0xa5, sizeof(sentinels));
  memcpy(rhs, sentinels, sizeof(rhs));
  ghl_m1_neutrino_state invalid_state[ghl_m1_neutrino_species_count];
  memcpy(invalid_state, state, sizeof(invalid_state));
  invalid_state[ghl_m1_neutrino_nux].N = 0.0;
  require_error(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, nu_params, &metric, &prims, invalid_state, rates, rhs),
        ghl_error_m1_invalid_state, "late trial source failure", case_index + 30);
  require_condition(memcmp(rhs, sentinels, sizeof(rhs)) == 0,
                    "failure changed one or more species output packets", case_index + 30);

  ghl_m1_neutrino_rates mismatched_pair_rates[ghl_m1_neutrino_species_count];
  memcpy(mismatched_pair_rates, pair_rates, sizeof(mismatched_pair_rates));
  mismatched_pair_rates[ghl_m1_neutrino_anue].eta_N_pair[0] += 0.01;
  require_error(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, nu_params, &metric, &prims, state, mismatched_pair_rates, rhs),
        ghl_error_m1_microphysics_failure, "mismatched shared pair rate",
        case_index + 31);
  require_condition(memcmp(rhs, sentinels, sizeof(rhs)) == 0,
                    "invalid pair rates changed one or more species output packets",
                    case_index + 31);
}
/* Rest-frame pair laws give independent exact binary-power references. These
 * packets intentionally have number and energy spectra on different scales;
 * mean-energy bounds are disabled, as for the instantaneous public operator. */
static void test_pair_range_and_rest_sources(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu[3];
  ghl_m1_neutrino_state state[3];
  ghl_m1_neutrino_rates rates[3];
  const struct {
    double N[2], equilibrium[2], q[3], expected;
    ghl_error_codes_t error;
  } cases[] = {
    { { 0, 1 }, { 1, 1 }, { 0.125, 0, 0 }, 0.125, ghl_success },
    { { 1, 1 }, { 1, 1 }, { DBL_MAX, DBL_MAX, DBL_MAX }, 0, ghl_success },
    { { 0x1p600, 0x1p600 }, { 1, 1 }, { 0x1p-1000, 0, 0 }, -0x1p200, ghl_success },
    { { 0x1p700, 0x1p-700 }, { 0x1p-400, 0x1p400 }, { 0.25, 0, 0 }, 0, ghl_success },
    { { 1, 2 }, { 1, 1 }, { 0.5, 0, 0 }, -0.5, ghl_success },
    { { 1, 0.5 }, { 1, 1 }, { 0.5, 0, 0 }, 0.25, ghl_success },
    { { 0, 1 }, { 1, 1 }, { 0x0.0000000000001p-1022, 0, 0 },
      0x0.0000000000001p-1022, ghl_success },
    { { 1, 0.5 }, { 1, 1 }, { 0x0.0000000000001p-1022, 0, 0 }, 0, ghl_success },
    { { 0, 1 }, { 1, 1 }, { DBL_MAX, DBL_MAX, DBL_MAX }, 0, ghl_error_m1_invalid_state },
    { { 0x1p600, 0x1p600 }, { 1, 1 }, { 1, 0, 0 }, 0, ghl_error_m1_invalid_state }
  };
  for(size_t c = 0; c < sizeof(cases)/sizeof(cases[0]); ++c) {
    for(int s = 0; s < 3; ++s) {
      make_neutrino_parameters(&nu[s]);
      nu[s].N_floor = 0;
      state[s] = (ghl_m1_neutrino_state){ .N = s < 2 ? cases[c].N[s] : 1, .E = 1 };
      make_rates((ghl_m1_neutrino_species_t)s, 0, 0, 0,
                 s < 2 ? cases[c].equilibrium[s] : 1, 1, 0, 0, &rates[s]);
      if(s < 2) {
        memcpy(rates[s].eta_N_pair, cases[c].q, sizeof(cases[c].q));
      }
    }
    ghl_m1_neutrino_collision_rhs rhs[3], saved[3];
    memset(rhs, 0x5a, sizeof(rhs));
    memcpy(saved, rhs, sizeof(rhs));
    require_error(ghl_m1_compute_neutrino_collision_rhs(
          params, nu, &metric, &prims, state, rates, rhs),
          cases[c].error, "binary-power pair reference", (int)c);
    if(cases[c].error != ghl_success) {
      require_condition(memcmp(rhs, saved, sizeof(rhs)) == 0,
                        "range failure changed output", (int)c);
      continue;
    }
    for(int s = 0; s < 2; ++s) {
      require_close(rhs[s].N_rad_rhs, cases[c].expected, 0, 0,
                    "exact rest-frame pair number law", (int)c);
      require_close(rhs[s].L_rad_cc_rhs, 0, 0, 0, "pair lepton conservation", (int)c);
      require_close(rhs[s].E_rad_rhs + rhs[s].E_matter_rhs, 0, 0, 0,
                    "exact energy exchange cancellation", (int)c);
    }
  }

  /* Independent energy-only pair law: Q_s = eta_s - eta_s*E_s*N_p
   * for J_eq=n_eq=1. Number emissivities are zero, so N and L_cc do not change. */
  for(int s = 0; s < 3; ++s) {
    state[s] = (ghl_m1_neutrino_state){ .N = s == 0 ? 0.25 : 0.5, .E = 2 };
    make_rates((ghl_m1_neutrino_species_t)s, 0, 0, 0, 1, 1, 0, 0, &rates[s]);
    if(s < 2) rates[s].eta_E_pair[0] = s == 0 ? 0.5 : 0.75;
  }
  ghl_m1_neutrino_collision_rhs rhs[3];
  require_error(ghl_m1_compute_neutrino_collision_rhs(
        params, nu, &metric, &prims, state, rates, rhs), ghl_success,
        "energy-only pair sources", 0);
  require_close(rhs[0].E_rad_rhs, 0, 0, 0, "analytic nue pair energy", 0);
  require_close(rhs[1].E_rad_rhs, 0.375, 0, 0, "analytic anue pair energy", 0);
  for(int s = 0; s < 3; ++s) {
    require_close(rhs[s].N_rad_rhs, 0, 0, 0, "energy-only pair number", s);
    require_close(rhs[s].L_rad_cc_rhs, 0, 0, 0, "energy-only pair lepton", s);
    for(int d = 0; d < 3; ++d) {
      require_close(rhs[s].F_rad_rhs[d], 0, 0, 0, "isotropic pair momentum", s);
    }
  }
  rates[0].eta_E_pair[0] = 0;
  require_error(ghl_m1_compute_neutrino_collision_rhs(
        params, nu, &metric, &prims, state, rates, rhs), ghl_success,
        "one-sided pair energy spectrum", 0);
  require_close(rhs[1].E_rad_rhs, 0.375, 0, 0, "one-sided anue pair energy", 0);
}

static void test_collision_rejections(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu[3];
  ghl_m1_neutrino_state state[3];
  ghl_m1_neutrino_rates rates[3];
  ghl_m1_neutrino_collision_rhs rhs[3], saved[3];
  for(int s = 0; s < 3; ++s) {
    make_neutrino_parameters(&nu[s]);
    nu[s].N_floor = 0;
    state[s] = (ghl_m1_neutrino_state){ .N = 1, .E = 1 };
    make_rates((ghl_m1_neutrino_species_t)s, 0, 0, 0, 1, 1, 0, 0, &rates[s]);
  }
  memset(saved, 0x5a, sizeof(saved));
  for(int slot = 0; slot < 7; ++slot) {
    memcpy(rhs, saved, sizeof(rhs));
    require_error(ghl_m1_compute_neutrino_collision_rhs(
          slot == 0 ? NULL : params, slot == 1 ? NULL : nu,
          slot == 2 ? NULL : &metric, slot == 3 ? NULL : &prims,
          slot == 4 ? NULL : state, slot == 5 ? NULL : rates,
          slot == 6 ? NULL : rhs), ghl_error_m1_null_pointer, "null argument", slot);
    require_condition(memcmp(rhs, saved, sizeof(rhs)) == 0, "null output atomicity", slot);
  }

  enum { bad_rates, bad_order, bad_pair_trial, number_overflow_nue,
         number_overflow_anue, pair_emission_overflow, pair_source_overflow,
         energy_sum_overflow, momentum_sum_overflow, rejection_count };
  for(int mode = 0; mode < rejection_count; ++mode) {
    for(int s = 0; s < 3; ++s) {
      state[s] = (ghl_m1_neutrino_state){ .N = 1, .E = 1 };
      make_rates((ghl_m1_neutrino_species_t)s, 0, 0, 0, 1, 1, 0, 0, &rates[s]);
    }
    ghl_error_codes_t expected = ghl_error_m1_invalid_state;
    if(mode == bad_rates) {
      rates[2].kappa_tr = -1;
      expected = ghl_error_m1_microphysics_failure;
    }
    else if(mode == bad_order) {
      rates[0] = rates[1];
      expected = ghl_error_m1_microphysics_failure;
    }
    else if(mode == bad_pair_trial) {
      rates[0].eta_N_pair[0] = rates[1].eta_N_pair[0] = 1;
      state[0].N = -1;
    }
    else if(mode == number_overflow_nue || mode == number_overflow_anue) {
      const int absorbing = mode == number_overflow_nue ? 0 : 1;
      make_rates((ghl_m1_neutrino_species_t)absorbing, DBL_MAX/4, 0, 0,
                 4, 1, 0, 0, &rates[absorbing]);
      state[0].N = state[1].N = 0;
      rates[0].eta_N_pair[0] = rates[1].eta_N_pair[0] = DBL_MAX;
    }
    else if(mode == pair_emission_overflow) {
      for(int s = 0; s < 2; ++s) {
        state[s].N = 0;
        for(int p = 0; p < ghl_m1_neutrino_pair_process_count; ++p) {
          rates[s].eta_E_pair[p] = DBL_MAX;
        }
      }
    }
    else if(mode == pair_source_overflow) {
      state[0].E = DBL_MAX/2;
      make_rates(ghl_m1_neutrino_nue, 0, 0, 0, 0x1p-1020, 1, 0, 0, &rates[0]);
      rates[0].eta_E_pair[0] = 1;
    }
    else if(mode == energy_sum_overflow) {
      for(int s = 0; s < 2; ++s) {
        state[s].N = 0;
        make_rates((ghl_m1_neutrino_species_t)s, 0, DBL_MAX/4, 0,
                   4, 1, 0, 0, &rates[s]);
        rates[s].eta_E_pair[0] = DBL_MAX*0.75;
      }
    }
    else {
      /* Each equilibrium Q=0 but absorption transfers -kappa*F momentum.
       * Two finite -0.75*DBL_MAX contributions cannot be added in double. */
      for(int s = 0; s < 2; ++s) {
        state[s].F[0] = 0.75;
        make_rates((ghl_m1_neutrino_species_t)s, 0, DBL_MAX, 0,
                   1, 1, 0, 0, &rates[s]);
        rates[s].eta_E_pair[0] = DBL_MAX;
      }
    }
    memcpy(rhs, saved, sizeof(rhs));
    require_error(ghl_m1_compute_neutrino_collision_rhs(
          params, nu, &metric, &prims, state, rates, rhs), expected,
          "invalid or nonrepresentable collision packet", mode);
    require_condition(memcmp(rhs, saved, sizeof(rhs)) == 0,
                      "collision failure changed a species packet", mode);
  }
}

/* Focused pure-formula references for the exposed partner-dependent electron
 * inverse-pair energy extinction helper. These inputs are provider-free, so
 * powers of two give exact binary64 expected values. */
static void test_pair_energy_extinction_helper(void) {
  ghl_m1_neutrino_rates rates;
  double kappa = -1.0;

  /* Zero partner occupancy contributes exactly zero absorption. */
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.J_eq = 1.0;
  rates.eta_E_pair[0] = 0.5;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, 0.0, 0.25, &kappa),
                ghl_success, "extinction zero partner", 3200);
  require_close(kappa, 0.0, 0.0, 0.0, "zero partner contributes zero", 3200);

  /* Overdense partner sums each channel once in the direct order. */
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.J_eq = 1.0;
  rates.eta_E_pair[0] = 0.25;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, 2.0, 0.5, &kappa),
                ghl_success, "extinction overdense partner", 3201);
  require_close(kappa, 1.0, 0.0, 0.0, "overdense partner extinction", 3201);

  /* Overflowing per-process quotient recovers through the scaled fallback. */
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.J_eq = 0.25;
  rates.eta_E_pair[0] = DBL_MAX;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, 0.0625, 1.0, &kappa),
                ghl_success, "extinction scaled overflow recovery", 3202);
  require_close(kappa, DBL_MAX / 4.0, 0.0, 0.0, "scaled recovered value", 3202);

  /* A genuinely nonrepresentable infinite quotient stays an error. */
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.J_eq = 0x1p-1022;
  rates.eta_E_pair[0] = DBL_MAX;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, 1.0, 1.0, &kappa),
                ghl_error_m1_invalid_state, "extinction unrepresentable quotient",
                3203);

  /* Summed extinction counts each pair process exactly once and composes with
   * scalar kappa_tr into the host face transport opacity. */
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.kappa_tr = 0.0625;
  rates.J_eq = 2.0;
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 0.5;
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 1.0;
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] = 0.25;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, 0.125, 0.5, &kappa),
                ghl_success, "summed extinction over processes", 3210);
  require_close(kappa, 0x1.Cp-3, 0.0, 0.0, "each pair process once", 3210);
  const double kappa_transport = rates.kappa_tr + kappa;
  require_close(kappa_transport, 0x1.2p-2, 0.0, 0.0, "face transport opacity sum",
                3210);

  /* Negative partner occupancy is rejected and the output is preserved. */
  kappa = 0x1p-4;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, -1.0, 0.5, &kappa),
                ghl_error_m1_invalid_state, "negative partner rejected", 3212);
  require_close(kappa, 0x1p-4, 0.0, 0.0, "failure preserves output", 3212);

  /* Active channel with a zero equilibrium target is invalid (guards against
   * a zero-denominator quotient). */
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.J_eq = 1.0;
  rates.eta_E_pair[0] = 0.5;
  kappa = 0x1p-4;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, 1.0, 0.0, &kappa),
                ghl_error_m1_invalid_state, "active zero n_eq rejected", 3214);
  require_close(kappa, 0x1p-4, 0.0, 0.0, "active zero n_eq preserves output", 3214);

  /* Active channel with a negative equilibrium target is invalid (no negative
   * opacity can be manufactured from an invalid denominator). */
  kappa = 0x1p-4;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, 1.0, -0.5, &kappa),
                ghl_error_m1_invalid_state, "active negative n_eq rejected", 3215);
  require_close(kappa, 0x1p-4, 0.0, 0.0, "active negative n_eq preserves output",
                3215);

  /* Inactive pair channels with a zero equilibrium target contribute zero
   * without any division by n_eq. */
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, 1.0, 0.0, &kappa),
                ghl_success, "inactive channel zero n_eq", 3213);
  require_close(kappa, 0.0, 0.0, 0.0, "inactive zero n_eq contributes zero", 3213);

  /* nu_x has no electron-flavor pair fields, so its extinction is exactly zero
   * and the four-flavor aggregation stays off this electron helper. */
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nux;
  rates.J_eq = 2.0;
  require_error(ghl_m1_neutrino_pair_energy_extinction(&rates, 1.0, 1.0, &kappa),
                ghl_success, "nux has no electron pair extinction", 3211);
  require_close(kappa, 0.0, 0.0, 0.0, "nux aggregate pair extinction is zero", 3211);
}

int main(void) {
  ghl_m1_parameters params;
  const ghl_error_codes_t error = ghl_m1_initialize_with_newton_tolerances(
        1.0e-10, 1.0e-10, 1.0e-6, 1.0e-8, 1.0e-10, 40,
        1.0e-10, 1.0e-12, &params);
  require_error(error, ghl_success, "initialize collision test", 0);
  test_trial_state_collision_rhs(&params);
  test_pair_range_and_rest_sources(&params);
  test_collision_rejections(&params);
  test_pair_energy_extinction_helper();
  return 0;
}
