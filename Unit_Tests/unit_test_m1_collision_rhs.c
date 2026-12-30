/*
 * Check the collision terms at a trial state. The pair energy and flux
 * checks use the same GRHayL evaluator as the source update, so they
 * verify assembly of the terms only.
 */
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_extinction.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "ghl_m1.h"
#include "m1_helpers/m1_neutrino_helpers.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

static void test_trial_state_collision_rhs(const ghl_m1_parameters *restrict m1_params) {
  const int case_index = 3100;
  m1_test_rng rng = { .state = UINT64_C(0x434f55504c4544) };
  ghl_metric_quantities metric;
  make_metric(&rng, 0.63, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    make_neutrino_parameters(&nu_params[s]);
    make_state(&rng, &metric, &state[s]);
  }
  make_rates(
        ghl_m1_neutrino_nue, 0.2, 0.3, 0.1, 1.1, 2.0, 0.0, 0.0,
        &rates[ghl_m1_neutrino_nue]);
  make_rates(
        ghl_m1_neutrino_anue, 0.15, 0.25, 0.05, 0.9, 2.5, 0.0, 0.0,
        &rates[ghl_m1_neutrino_anue]);
  make_rates(
        ghl_m1_neutrino_nux, 0.1, 0.2, 0.2, 0.8, 1.5, 0.0, 0.0,
        &rates[ghl_m1_neutrino_nux]);

  ghl_m1_neutrino_collision_rhs rhs[ghl_m1_neutrino_species_count] = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, nu_params, &metric, &prims, state, rates, rhs),
        ghl_success, "pair-disabled trial collision RHS", case_index);
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    ghl_m1_sources ordinary_EF;
    double ordinary_N;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &nu_params[species], &metric, &prims, &state[species],
                &rates[species], &ordinary_EF, &ordinary_N),
          ghl_success, "ordinary source oracle", case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          rhs[species].N_rad_rhs, ordinary_N, 0.0, 0.0, "pair-disabled number equality",
          case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          rhs[species].E_rad_rhs, ordinary_EF.S_E, 0.0, 0.0,
          "pair-disabled energy equality", case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          rhs[species].E_matter_rhs, -rhs[species].E_rad_rhs, 0.0, 0.0,
          "equal-opposite matter energy", case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          rhs[species].L_matter_cc_rhs, -rhs[species].L_rad_cc_rhs, 0.0, 0.0,
          "equal-opposite matter lepton", case_index + species);
    for(int direction = 0; direction < 3; ++direction) {
      M1_TEST_REQUIRE_CLOSE(
            rhs[species].F_rad_rhs[direction], ordinary_EF.S[direction], 0.0, 0.0,
            "pair-disabled momentum equality", case_index + species);
      M1_TEST_REQUIRE_CLOSE(
            rhs[species].S_matter_rhs[direction], -rhs[species].F_rad_rhs[direction],
            0.0, 0.0, "equal-opposite matter momentum", case_index + species);
    }
    ghl_m1_neutrino_current current;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_derive_current(
                m1_params, &nu_params[species], &metric, &prims, &state[species],
                &current),
          ghl_success, "trial current for CC source", case_index + species);
    double n_com = -1.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_comoving_number_density(
                m1_params, &nu_params[species], &metric, &prims, &state[species],
                &n_com),
          ghl_success, "public comoving number density", case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          n_com, current.n_com, 0.0, 0.0, "density accessor reuses collision current",
          case_index + species);
    ghl_m1_neutrino_state invalid_state = state[species];
    invalid_state.N = -1.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_comoving_number_density(
                m1_params, &nu_params[species], &metric, &prims, &invalid_state, &n_com),
          ghl_error_m1_invalid_state, "density accessor rejects invalid current",
          case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          n_com, current.n_com, 0.0, 0.0, "density accessor preserves output on error",
          case_index + species);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_comoving_number_density(
                m1_params, &nu_params[species], &metric, &prims, &state[species], NULL),
          ghl_error_m1_null_pointer, "density accessor rejects null output",
          case_index + species);
    double absorption_cc = 0.0;
    M1_TEST_REQUIRE(
          ghl_m1_neutrino_absorption_number(
                rates[species].kappa_a_N_cc, state[species].N, current.Gamma_N,
                &absorption_cc),
          "CC absorption oracle failed", case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          rhs[species].L_rad_cc_rhs,
          rates[species].lepton_weight * (rates[species].eta_N_cc - absorption_cc), 0.0,
          0.0, "trial Gamma_N charged-current source", case_index + species);
  }
  M1_TEST_REQUIRE_CLOSE(
        rhs[ghl_m1_neutrino_nux].L_rad_cc_rhs, 0.0, 0.0, 0.0,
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
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, nu_params, &metric, &prims, state, pair_rates, paired_rhs),
        ghl_success, "active pair trial collision RHS", case_index + 10);
  double q_pair = 0.0;
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    q_pair += pair_number[process];
  }
  for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
    const int partner
          = species == ghl_m1_neutrino_nue ? ghl_m1_neutrino_anue : ghl_m1_neutrino_nue;
    ghl_m1_neutrino_current current, partner_current;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_derive_current(
                m1_params, &nu_params[species], &metric, &prims, &state[species],
                &current),
          ghl_success, "paired trial current", case_index + species);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_derive_current(
                m1_params, &nu_params[partner], &metric, &prims, &state[partner],
                &partner_current),
          ghl_success, "paired partner trial current", case_index + species);
    const double occupancy = (current.n_com / pair_rates[species].n_eq)
                             * (partner_current.n_com / pair_rates[partner].n_eq);
    const double pair_term
          = pair_number[0] + (q_pair - pair_number[0]) * (1.0 - occupancy);
    M1_TEST_REQUIRE_CLOSE(
          paired_rhs[species].N_rad_rhs - rhs[species].N_rad_rhs, pair_term, 2.0e-14,
          2.0e-15, "shared pair number reaction", case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          paired_rhs[species].L_rad_cc_rhs, rhs[species].L_rad_cc_rhs, 0.0, 0.0,
          "pair source does not enter charged-current lepton source",
          case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          paired_rhs[species].E_matter_rhs, -paired_rhs[species].E_rad_rhs, 0.0, 0.0,
          "paired equal-opposite matter energy", case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          paired_rhs[species].L_matter_cc_rhs, -paired_rhs[species].L_rad_cc_rhs, 0.0,
          0.0, "paired equal-opposite matter lepton", case_index + species);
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
    effective_rates.kappa_a_E = (pair_energy[species][1] + pair_energy[species][2])
                                / pair_rates[species].J_eq * partner_current.n_com
                                / pair_rates[partner].n_eq;
    effective_rates.kappa_tr = effective_rates.kappa_a_E;
    const ghl_m1_rad_state rad_state
          = ghl_m1_neutrino_project_rad_state(&state[species]);
    ghl_m1_sources expected_pair_EF = { 0 };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_EF_interaction_sources_validated(
                m1_params, &metric, &prims, &rad_state, &effective_rates, NULL,
                &expected_pair_EF),
          ghl_success, "effective pair E/F component check", case_index + species);
    M1_TEST_REQUIRE_CLOSE(
          paired_rhs[species].E_rad_rhs - rhs[species].E_rad_rhs, expected_pair_EF.S_E,
          2.0e-14, 2.0e-15, "pair spectral energy source", case_index + species);
    for(int direction = 0; direction < 3; ++direction) {
      M1_TEST_REQUIRE_CLOSE(
            paired_rhs[species].F_rad_rhs[direction] - rhs[species].F_rad_rhs[direction],
            expected_pair_EF.S[direction], 2.0e-14, 2.0e-15,
            "pair spectral momentum source", case_index + species);
      M1_TEST_REQUIRE_CLOSE(
            paired_rhs[species].S_matter_rhs[direction],
            -paired_rhs[species].F_rad_rhs[direction], 0.0, 0.0,
            "paired equal-opposite matter momentum", case_index + species);
    }
  }

  /*
   * Verify a moving-fluid, pair-active isotropic comoving equilibrium. The
   * Eulerian moments below are a boost of J_eq and n_eq in a flat metric; test
   * the library current and closure reconstruction before using them as an
   * equilibrium calculation.
   */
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
    make_rates(
          (ghl_m1_neutrino_species_t)species, 0.0, 0.0, 0.0, eq_n[pair_species],
          eq_mean_energy[pair_species], 0.0, 0.0, &eq_rates[species]);
    const double J_eq = eq_rates[species].J_eq;
    eq_state[species].N = fluid_lorentz * eq_n[pair_species];
    eq_state[species].E = fluid_lorentz * fluid_lorentz * J_eq
                          * (1.0 + fluid_speed * fluid_speed / 3.0);
    eq_state[species].F[0]
          = (4.0 / 3.0) * fluid_lorentz * fluid_lorentz * J_eq * fluid_speed;
    for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
      eq_rates[species].eta_N_pair[process] = pair_number[process];
      eq_rates[species].eta_E_pair[process]
            = (0.03 + 0.01 * process + 0.02 * pair_species) * J_eq;
    }
    ghl_m1_closure closure;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_closure(
                m1_params, &equilibrium_metric, &equilibrium_prims, &eq_state[species],
                &closure),
          ghl_success, "moving equilibrium closure", case_index + 40 + species);
    ghl_m1_comoving comoving;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_comoving_moments(
                m1_params, &equilibrium_metric, &equilibrium_prims, &eq_state[species],
                &closure, &comoving),
          ghl_success, "moving equilibrium comoving moments", case_index + 40 + species);
    M1_TEST_REQUIRE_CLOSE(
          comoving.J, J_eq, 2.0e-11, 2.0e-13, "moving equilibrium comoving energy",
          case_index + 40 + species);
    for(int direction = 0; direction < 3; ++direction) {
      M1_TEST_REQUIRE_CLOSE(
            comoving.HU[direction], 0.0, 0.0, 2.0e-12,
            "moving equilibrium comoving flux", case_index + 40 + species);
    }
    ghl_m1_neutrino_current current;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_derive_current(
                m1_params, &eq_nu_params[species], &equilibrium_metric,
                &equilibrium_prims, &eq_state[species], &current),
          ghl_success, "moving equilibrium number current", case_index + 40 + species);
    M1_TEST_REQUIRE_CLOSE(
          current.n_com, eq_n[pair_species], 2.0e-11, 2.0e-13,
          "moving equilibrium comoving number", case_index + 40 + species);
  }
  make_neutrino_parameters(&eq_nu_params[ghl_m1_neutrino_nux]);
  make_rates(
        ghl_m1_neutrino_nux, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.0,
        &eq_rates[ghl_m1_neutrino_nux]);
  make_state(&rng, &equilibrium_metric, &eq_state[ghl_m1_neutrino_nux]);
  ghl_m1_neutrino_collision_rhs equilibrium_rhs[ghl_m1_neutrino_species_count];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, eq_nu_params, &equilibrium_metric, &equilibrium_prims, eq_state,
              eq_rates, equilibrium_rhs),
        ghl_success, "moving pair-active equilibrium collision RHS", case_index + 50);
  for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
    M1_TEST_REQUIRE_CLOSE(
          equilibrium_rhs[species].N_rad_rhs, pair_number[0], 0.0, 2.0e-13,
          "forward annihilation number emission at LTE", case_index + 50 + species);
    M1_TEST_REQUIRE_CLOSE(
          equilibrium_rhs[species].E_rad_rhs,
          fluid_lorentz * eq_rates[species].eta_E_pair[0], 0.0, 2.0e-12,
          "forward annihilation energy at LTE", case_index + 50 + species);
    for(int direction = 0; direction < 3; ++direction) {
      M1_TEST_REQUIRE_CLOSE(
            equilibrium_rhs[species].F_rad_rhs[direction],
            direction == 0
                  ? fluid_lorentz * fluid_speed * eq_rates[species].eta_E_pair[0]
                  : 0.0,
            0.0, 2.0e-12, "forward annihilation momentum at LTE",
            case_index + 50 + species);
    }
  }

  for(int component = 0; component < 5; ++component) {
    const double base = component == 0 ? rhs[ghl_m1_neutrino_nux].N_rad_rhs
                        : component == 1
                              ? rhs[ghl_m1_neutrino_nux].E_rad_rhs
                              : rhs[ghl_m1_neutrino_nux].F_rad_rhs[component - 2];
    const double active
          = component == 0   ? paired_rhs[ghl_m1_neutrino_nux].N_rad_rhs
            : component == 1 ? paired_rhs[ghl_m1_neutrino_nux].E_rad_rhs
                             : paired_rhs[ghl_m1_neutrino_nux].F_rad_rhs[component - 2];
    M1_TEST_REQUIRE_CLOSE(
          active, base, 0.0, 0.0, "pair source leaves nu_x unchanged",
          case_index + 20 + component);
  }

  ghl_m1_neutrino_collision_rhs sentinels[ghl_m1_neutrino_species_count];
  memset(sentinels, 0xa5, sizeof(sentinels));
  memcpy(rhs, sentinels, sizeof(rhs));
  ghl_m1_neutrino_state invalid_state[ghl_m1_neutrino_species_count];
  memcpy(invalid_state, state, sizeof(invalid_state));
  invalid_state[ghl_m1_neutrino_nux].N = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, nu_params, &metric, &prims, invalid_state, rates, rhs),
        ghl_error_m1_invalid_state, "late trial source failure", case_index + 30);
  M1_TEST_REQUIRE(
        memcmp(rhs, sentinels, sizeof(rhs)) == 0,
        "failure changed one or more species output packets", case_index + 30);

  ghl_m1_neutrino_rates mismatched_pair_rates[ghl_m1_neutrino_species_count];
  memcpy(mismatched_pair_rates, pair_rates, sizeof(mismatched_pair_rates));
  mismatched_pair_rates[ghl_m1_neutrino_anue].eta_N_pair[0] += 0.01;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              m1_params, nu_params, &metric, &prims, state, mismatched_pair_rates, rhs),
        ghl_error_m1_microphysics_failure, "mismatched shared pair rate",
        case_index + 31);
  M1_TEST_REQUIRE(
        memcmp(rhs, sentinels, sizeof(rhs)) == 0,
        "invalid pair rates changed one or more species output packets",
        case_index + 31);
}
/*
 * Rest-frame pair laws give independent exact binary-power references. These
 * packets have number and energy spectra on different scales;
 * mean-energy bounds are disabled, as for the instantaneous public operator.
 */
static void test_pair_range_and_rest_sources(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu[3];
  ghl_m1_neutrino_state state[3];
  ghl_m1_neutrino_rates rates[3];
  const struct {
    double N[2], equilibrium[2], q[3], expected;
    ghl_error_codes_t error;
  } cases[] = {
    { { 0, 1 }, { 1, 1 }, { 0, 0.125, 0 }, 0.125, ghl_success },
    { { 1, 1 }, { 1, 1 }, { DBL_MAX, DBL_MAX, DBL_MAX }, DBL_MAX, ghl_success },
    { { 0x1p600, 0x1p600 }, { 1, 1 }, { 0, 0x1p-1000, 0 }, -0x1p200, ghl_success },
    { { 0x1p700, 0x1p-700 }, { 0x1p-400, 0x1p400 }, { 0, 0.25, 0 }, 0, ghl_success },
    { { 1, 2 }, { 1, 1 }, { 0, 0.5, 0 }, -0.5, ghl_success },
    { { 1, 0.5 }, { 1, 1 }, { 0, 0.5, 0 }, 0.25, ghl_success },
    // The equilibrium product overflows, or the final occupancy product
    // underflows, while the number source rounds to the emissivity.
    { { 1, 1 }, { 0x1p600, 0x1p600 }, { 0, 1, 0 }, 1, ghl_success },
    { { 0x1p-500, 1 }, { 0x1p300, 0x1p300 }, { 0, 1, 0 }, 1, ghl_success },
    { { 0x1p-500, 0x1p-500 }, { 1, 1 }, { 0, 0x1p-100, 0 }, 0x1p-100, ghl_success },
    // One ulp of excess occupancy leaves a subnormal net absorption.
    { { 1, 0x1.0000000000001p0 }, { 1, 1 }, { 0, DBL_MIN, 0 }, -0x1p-1074, ghl_success },
    { { 1, 1 }, { 1, 1 }, { 0x1p-1074, 1, 0 }, 0x1p-1074, ghl_success },
    { { 4, 1 }, { 1, 1 }, { DBL_MIN, 0, 0 }, DBL_MIN, ghl_success },
    { { 0, 1 },
      { 1, 1 },
      { 0, 0x0.0000000000001p-1022, 0 },
      0x0.0000000000001p-1022,
      ghl_success },
    { { 1, 0.5 }, { 1, 1 }, { 0, 0x0.0000000000001p-1022, 0 }, 0, ghl_success },
    { { 0, 1 }, { 1, 1 }, { DBL_MAX, DBL_MAX, DBL_MAX }, 0, ghl_error_m1_invalid_state },
    { { 0x1p600, 0x1p600 }, { 1, 1 }, { 0, 1, 0 }, 0, ghl_error_m1_invalid_state }
  };
  for(size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
    for(int s = 0; s < 3; ++s) {
      make_neutrino_parameters(&nu[s]);
      nu[s].N_floor = 0;
      state[s] = (ghl_m1_neutrino_state){ .N = s < 2 ? cases[c].N[s] : 1, .E = 1 };
      make_rates(
            (ghl_m1_neutrino_species_t)s, 0, 0, 0, s < 2 ? cases[c].equilibrium[s] : 1,
            1, 0, 0, &rates[s]);
      if(s < 2) {
        memcpy(rates[s].eta_N_pair, cases[c].q, sizeof(cases[c].q));
      }
    }
    ghl_m1_neutrino_collision_rhs rhs[3], saved[3];
    memset(rhs, 0x5a, sizeof(rhs));
    memcpy(saved, rhs, sizeof(rhs));
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs(
                params, nu, &metric, &prims, state, rates, rhs),
          cases[c].error, "binary-power pair reference", (int)c);
    if(cases[c].error != ghl_success) {
      M1_TEST_REQUIRE(
            memcmp(rhs, saved, sizeof(rhs)) == 0, "range failure changed output",
            (int)c);
      continue;
    }
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE_CLOSE(
            rhs[s].N_rad_rhs, cases[c].expected, 0, 0,
            "exact rest-frame pair number law", (int)c);
      M1_TEST_REQUIRE_CLOSE(
            rhs[s].L_rad_cc_rhs, 0, 0, 0, "pair lepton conservation", (int)c);
      M1_TEST_REQUIRE_CLOSE(
            rhs[s].E_rad_rhs + rhs[s].E_matter_rhs, 0, 0, 0,
            "exact energy exchange cancellation", (int)c);
    }
  }

  // Isotropic annihilation gives Q_s = eta_s in the fluid rest frame.
  for(int s = 0; s < 3; ++s) {
    state[s] = (ghl_m1_neutrino_state){ .N = s == 0 ? 0.25 : 0.5, .E = 2 };
    make_rates((ghl_m1_neutrino_species_t)s, 0, 0, 0, 1, 1, 0, 0, &rates[s]);
    if(s < 2) {
      rates[s].eta_E_pair[0] = s == 0 ? 0.5 : 0.75;
    }
  }
  ghl_m1_neutrino_collision_rhs rhs[3];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              params, nu, &metric, &prims, state, rates, rhs),
        ghl_success, "energy-only pair sources", 0);
  M1_TEST_REQUIRE_CLOSE(rhs[0].E_rad_rhs, .5, 0, 0, "analytic nue pair energy", 0);
  M1_TEST_REQUIRE_CLOSE(rhs[1].E_rad_rhs, .75, 0, 0, "analytic anue pair energy", 0);
  for(int s = 0; s < 3; ++s) {
    M1_TEST_REQUIRE_CLOSE(rhs[s].N_rad_rhs, 0, 0, 0, "energy-only pair number", s);
    M1_TEST_REQUIRE_CLOSE(rhs[s].L_rad_cc_rhs, 0, 0, 0, "energy-only pair lepton", s);
    for(int d = 0; d < 3; ++d) {
      M1_TEST_REQUIRE_CLOSE(rhs[s].F_rad_rhs[d], 0, 0, 0, "isotropic pair momentum", s);
    }
  }
  rates[0].eta_E_pair[0] = 0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              params, nu, &metric, &prims, state, rates, rhs),
        ghl_success, "one-sided pair energy spectrum", 0);
  M1_TEST_REQUIRE_CLOSE(rhs[1].E_rad_rhs, .75, 0, 0, "one-sided anue pair energy", 0);

  // At rest, Q = eta * (1 - J/J_eq) when the plasmon partner is at
  // its equilibrium number density. Absorption alone is 2^1024.
  for(int s = 0; s < 2; ++s) {
    state[s] = (ghl_m1_neutrino_state){ .N = 1.0, .E = 2.0 };
    rates[s].eta_E_pair[0] = 0.0;
    rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 0x1p1023;
  }
  ghl_m1_neutrino_collision_prepared prepared;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs_prepared(
              params, nu, &metric, &prims, state, rates, rhs, &prepared),
        ghl_success, "finite plasmon cooling after absorption overflow", 0);
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE_CLOSE(
          rhs[s].E_rad_rhs, -0x1p1023, 0, 0, "rest-frame plasmon cooling", s);
    M1_TEST_REQUIRE_CLOSE(rhs[s].E_matter_rhs, 0x1p1023, 0, 0, "matter heating", s);
    rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 0.0;
  }

  // In dilute radiation the forward vacancy factor rounds to (1+.5)^2.
  // Plasmon and bremsstrahlung emission add .5 and .25.
  const double dilute[] = { 0x1p-100, 0x1p-600 };
  for(int i = 0; i < 2; ++i) {
    for(int s = 0; s < 2; ++s) {
      state[s] = (ghl_m1_neutrino_state){ .N = dilute[i], .E = 1. };
      rates[s].eta_E_pair[0] = 0.;
      rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_pair] = 1.;
      rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_plasmon] = .5;
      rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] = .25;
      rates[s].annihilation_vacuum
            = (ghl_nrpyleakage_pair_vacuum){ .unblocking = { .5, .5 } };
    }
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs(
                params, nu, &metric, &prims, state, rates, rhs),
          ghl_success, "dilute pair sources with final-state blocking", i);
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE_CLOSE(
            rhs[s].N_rad_rhs, 3., 0., 0., "dilute pair number balance", s);
    }
  }
}

static void test_collision_rejections(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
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
  memcpy(rhs, saved, sizeof rhs);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs_prepared(
              params, nu, &metric, &prims, state, rates, rhs, NULL),
        ghl_error_m1_null_pointer, "missing collision preparation output", 0);
  M1_TEST_REQUIRE(
        memcmp(rhs, saved, sizeof rhs) == 0,
        "missing preparation output changed the collision RHS", 0);
  for(int slot = 0; slot < 7; ++slot) {
    memcpy(rhs, saved, sizeof(rhs));
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs(
                slot == 0 ? NULL : params, slot == 1 ? NULL : nu,
                slot == 2 ? NULL : &metric, slot == 3 ? NULL : &prims,
                slot == 4 ? NULL : state, slot == 5 ? NULL : rates,
                slot == 6 ? NULL : rhs),
          ghl_error_m1_null_pointer, "null argument", slot);
    M1_TEST_REQUIRE(memcmp(rhs, saved, sizeof(rhs)) == 0, "null output atomicity", slot);
  }

  enum {
    bad_rates,
    bad_order,
    bad_pair_trial,
    bad_energy,
    bad_pair_energy,
    comoving_energy_overflow,
    low_comoving_energy,
    ordinary_non_cc_number,
    pair_non_cc_number,
    number_overflow_nue,
    number_overflow_anue,
    pair_emission_overflow,
    pair_source_overflow,
    energy_sum_overflow,
    momentum_sum_overflow,
    rejection_count
  };
  for(int mode = 0; mode < rejection_count; ++mode) {
    make_primitives(&prims);
    nu[0].J_floor = 0.0;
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
    else if(mode == bad_energy || mode == bad_pair_energy) {
      state[0].E = -1;
      if(mode == bad_pair_energy) {
        rates[0].eta_N_pair[0] = rates[1].eta_N_pair[0] = 1;
      }
    }
    else if(mode == low_comoving_energy) {
      nu[0].J_floor = state[0].E;
    }
    else if(mode == comoving_energy_overflow) {
      // The Eulerian state admits a pressure tensor, but its energy
      // measured by counterstreaming matter exceeds DBL_MAX.
      prims.vU[0] = 0.75;
      prims.u0 = 1.0 / sqrt(1.0 - 0.75 * 0.75);
      state[0].E = 0x1p1023;
      state[0].F[0] = -0.25 * state[0].E;
    }
    else if(mode == ordinary_non_cc_number || mode == pair_non_cc_number) {
      make_rates(ghl_m1_neutrino_nue, 1, 0, 0, 1, 1, 0, 0, &rates[0]);
      rates[0].kappa_a_N_cc = rates[0].eta_N_cc = 0.0;
      if(mode == pair_non_cc_number) {
        rates[0].eta_N_pair[0] = rates[1].eta_N_pair[0] = 1;
      }
      expected = ghl_error_m1_microphysics_failure;
    }
    else if(mode == number_overflow_nue || mode == number_overflow_anue) {
      const int absorbing = mode == number_overflow_nue ? 0 : 1;
      make_rates(
            (ghl_m1_neutrino_species_t)absorbing, DBL_MAX / 4, 0, 0, 4, 1, 0, 0,
            &rates[absorbing]);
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
      state[0].E = DBL_MAX / 2;
      make_rates(ghl_m1_neutrino_nue, 0, 0, 0, 0x1p-1020, 1, 0, 0, &rates[0]);
      rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 1;
    }
    else if(mode == energy_sum_overflow) {
      for(int s = 0; s < 2; ++s) {
        state[s].N = 0;
        make_rates(
              (ghl_m1_neutrino_species_t)s, 0, DBL_MAX / 4, 0, 4, 1, 0, 0, &rates[s]);
        rates[s].eta_E_pair[0] = DBL_MAX * 0.75;
      }
    }
    else {
      // Each equilibrium Q=0 but absorption transfers -kappa*F momentum.
      // Two finite -0.75*DBL_MAX contributions cannot be added in double.
      for(int s = 0; s < 2; ++s) {
        state[s].F[0] = 0.75;
        make_rates((ghl_m1_neutrino_species_t)s, 0, DBL_MAX, 0, 1, 1, 0, 0, &rates[s]);
        rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = DBL_MAX;
      }
    }
    memcpy(rhs, saved, sizeof(rhs));
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs(
                params, nu, &metric, &prims, state, rates, rhs),
          expected, "invalid or nonrepresentable collision packet", mode);
    M1_TEST_REQUIRE(
          memcmp(rhs, saved, sizeof(rhs)) == 0,
          "collision failure changed a species packet", mode);
    ghl_m1_neutrino_collision_prepared prepared;
    memset(&prepared, 0x5a, sizeof prepared);
    unsigned char before[sizeof prepared];
    memcpy(before, &prepared, sizeof prepared);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs_prepared(
                params, nu, &metric, &prims, state, rates, rhs, &prepared),
          expected, "prepared collision failure", mode);
    M1_TEST_REQUIRE(
          memcmp(rhs, saved, sizeof rhs) == 0
                && memcmp(before, &prepared, sizeof before) == 0,
          "collision failure published partial preparation or sources", mode);
  }
}

/*
 * Focused pure-formula references for the exposed partner-dependent electron
 * inverse-pair energy extinction helper. These inputs are provider-free, so
 * powers of two give exact binary64 expected values.
 */
static void test_pair_energy_extinction_helper(void) {
  ghl_m1_neutrino_rates rates;
  double kappa = -1.0;

  // Zero partner occupancy contributes exactly zero absorption.
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.J_eq = 1.0;
  rates.eta_E_pair[0] = 0.5;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 0.0, 0.25, &kappa), ghl_success,
        "extinction zero partner", 3200);
  M1_TEST_REQUIRE_CLOSE(kappa, 0.0, 0.0, 0.0, "zero partner contributes zero", 3200);

  // Overdense partner sums each channel once in the direct order.
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.J_eq = 1.0;
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 0.25;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 2.0, 0.5, &kappa), ghl_success,
        "extinction overdense partner", 3201);
  M1_TEST_REQUIRE_CLOSE(kappa, 1.0, 0.0, 0.0, "overdense partner extinction", 3201);

  // Overflowing per-process quotient recovers through the scaled fallback.
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.J_eq = 0.25;
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = DBL_MAX;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 0.0625, 1.0, &kappa), ghl_success,
        "extinction scaled overflow recovery", 3202);
  M1_TEST_REQUIRE_CLOSE(kappa, DBL_MAX / 4.0, 0.0, 0.0, "scaled recovered value", 3202);

  // A temporary division by two discards the last bit of eta. The factor
  // of two from the partner density makes the exact result normal again.
  const double eta = nextafter(DBL_MIN, 1.0);
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = eta;
  rates.J_eq = 2.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 2.0, 1.0, &kappa), ghl_success,
        "subnormal emissivity quotient", 3202);
  M1_TEST_REQUIRE_CLOSE(kappa, eta, 0.0, 0.0, "restored emissivity precision", 3202);
  rates.J_eq = 1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 0.5, 0.5, &kappa), ghl_success,
        "subnormal partner product", 3202);
  M1_TEST_REQUIRE_CLOSE(
        kappa, eta, 0.0, 0.0, "restored partner product precision", 3202);

  // A genuinely nonrepresentable infinite quotient stays an error.
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.J_eq = 0x1p-1022;
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = DBL_MAX;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 1.0, 1.0, &kappa),
        ghl_error_m1_invalid_state, "extinction unrepresentable quotient", 3203);

  // Summed extinction counts each pair process exactly once and composes with
  // scalar kappa_tr into the host face transport opacity.
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  rates.kappa_tr = 0.0625;
  rates.J_eq = 2.0;
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 1.5;
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] = 0.25;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 0.125, 0.5, &kappa), ghl_success,
        "summed extinction over processes", 3210);
  M1_TEST_REQUIRE_CLOSE(kappa, 0x1.Cp-3, 0.0, 0.0, "each pair process once", 3210);
  const double kappa_transport = rates.kappa_tr + kappa;
  M1_TEST_REQUIRE_CLOSE(
        kappa_transport, 0x1.2p-2, 0.0, 0.0, "face transport opacity sum", 3210);

  // Active plasmon absorption needs finite positive equilibrium targets
  // and finite nonnegative partner density. Each rejection must preserve kappa.
  memset(&rates, 0, sizeof rates);
  rates.species = ghl_m1_neutrino_nue;
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 0.5;
  const struct {
    double J_eq, n_com, partner_n_eq;
  } invalid[] = { { 1., -1., .5 }, { 1., NAN, .5 }, { NAN, 1., .5 }, { 0., 1., .5 },
                  { 1., 1., NAN }, { 1., 1., 0. },  { 1., 1., -.5 } };
  for(size_t i = 0; i < sizeof invalid / sizeof invalid[0]; ++i) {
    rates.J_eq = invalid[i].J_eq;
    kappa = 0x1p-4;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_pair_energy_extinction(
                &rates, invalid[i].n_com, invalid[i].partner_n_eq, &kappa),
          ghl_error_m1_invalid_state, "invalid pair extinction input", 3212 + (int)i);
    M1_TEST_REQUIRE_CLOSE(
          kappa, 0x1p-4, 0., 0., "failed extinction changed opacity", 3212 + (int)i);
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(NULL, 1., 1., &kappa),
        ghl_error_m1_invalid_state, "missing pair rates", 3212);
  M1_TEST_REQUIRE_CLOSE(kappa, 0x1p-4, 0., 0., "missing rates changed opacity", 3212);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 1., 1., NULL),
        ghl_error_m1_invalid_state, "missing extinction output", 3212);

  // Inactive pair channels with a zero equilibrium target contribute zero
  // without any division by n_eq.
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nue;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 1.0, 0.0, &kappa), ghl_success,
        "inactive channel zero n_eq", 3213);
  M1_TEST_REQUIRE_CLOSE(
        kappa, 0.0, 0.0, 0.0, "inactive zero n_eq contributes zero", 3213);

  rates.inverse_annihilation = true;
  const double bad_inverse[] = { DBL_MAX, -1. };
  for(int i = 0; i < 2; ++i) {
    rates.inverse_energy = bad_inverse[i];
    kappa = 0.25;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_pair_energy_extinction(&rates, 2., 1., &kappa),
          ghl_error_m1_invalid_state, "unrepresentable or negative inverse opacity", i);
    M1_TEST_REQUIRE(kappa == 0.25, "invalid inverse opacity changed output", i);
  }

  // nu_x has no electron-flavor pair fields, so its extinction is exactly zero
  // and the four-flavor aggregation stays off this electron helper.
  memset(&rates, 0, sizeof(rates));
  rates.species = ghl_m1_neutrino_nux;
  rates.J_eq = 2.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates, 1.0, 1.0, &kappa), ghl_success,
        "nux has no electron pair extinction", 3211);
  M1_TEST_REQUIRE_CLOSE(
        kappa, 0.0, 0.0, 0.0, "nux aggregate pair extinction is zero", 3211);
}

static const ghl_m1_neutrino_state jacobian_state[3]
      = { { .N = .6, .E = 1.4, .F = { .27, -.13, .15 } },
          { .N = .7, .E = 1.7, .F = { .32, .18, -.14 } },
          { .N = .9, .E = 2.0, .F = { -.3, .24, .1 } } };
static void
make_collision_rates(ghl_m1_neutrino_parameters nu[3], ghl_m1_neutrino_rates rates[3]) {
  for(int s = 0; s < 3; ++s) {
    make_neutrino_parameters(&nu[s]);
    make_rates(
          s, .2, .3, .1, 1.2, 2.0, s == 2 ? 0.0 : .12, s == 2 ? 0.0 : .2, &rates[s]);
  }
}

static void test_collision_radiation_jacobian(const ghl_m1_parameters *params) {
  const int case_index = 3220;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  prims.vU[0] = .125;
  prims.vU[1] = -.0625;

  ghl_m1_neutrino_parameters nu[3];
  const ghl_m1_neutrino_state *state = jacobian_state;
  ghl_m1_neutrino_rates rates[3];
  make_collision_rates(nu, rates);
  rates[0].annihilation_vacuum = (ghl_nrpyleakage_pair_vacuum){ .unblocking = { .2, .3 },
                                                                .energy_asymmetry = .1 };
  rates[1].annihilation_vacuum = rates[0].annihilation_vacuum;
  ghl_m1_parameters closure_params = *params;
  params = &closure_params;
  for(int mode = 0; mode < 8; ++mode) {
    if(mode == 7) {
      closure_params.comoving_minerbo = true;
      for(int s = 0; s < 2; ++s) {
        rates[s].block_brems = true;
        rates[s].spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                             .temperature_MeV = 1.,
                                                             .sign = s == 0 ? 1 : -1 };
        rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] = .1;
        rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] = .2;
      }
    }
    if(mode >= 5) {
      // Compare trial and frozen log-domain vacancies with the same bound.
      nu[1].pair_max_occupation = 0.;
      for(int s = 0; s < 2; ++s) {
        rates[s].log_annihilation
              = (ghl_m1_neutrino_log_annihilation){ .active = true,
                                                    .use_trial_vacancy = mode == 5,
                                                    .log_number = log(.12 * 1.2 * 1.3),
                                                    .log_energy = log(.2 * 1.2 * 1.3),
                                                    .log_odds = { log(.2), log(.3) } };
      }
    }
    for(int s = 0; s < 2; ++s) {
      rates[s].eta_N_pair[0] = (mode == 0 || mode == 4) ? 0.0 : .12;
      rates[s].eta_E_pair[0] = mode == 0 ? 0.0 : .2;
    }
    if(mode == 2) {
      nu[0].pair_max_occupation = .01; /* One vacancy is held at its bound. */
    }
    if(mode == 3) {
      // Unequal peaks give distinct derivatives on the two density legs.
      nu[1].pair_max_occupation = .25;
    }
    ghl_m1_neutrino_collision_rhs base[3];
    ghl_m1_neutrino_collision_prepared prepared;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs_prepared(
                params, nu, &metric, &prims, state, rates, base, &prepared),
          ghl_success, "prepare exact collision trial", case_index);
    if(mode == 1) {
      // Compare a velocity tangent with a full perturbed closure.
      ghl_primitive_quantities perturbed;
      ghl_m1_neutrino_collision_rhs probe[3], exact[3];
      for(int axis = 0; axis <= 3; ++axis) {
        perturbed = prims;
        if(axis < 3) {
          perturbed.vU[axis] += 0x1p-27;
        }
        M1_TEST_REQUIRE(
              ghl_m1_neutrino_collision_matter_probe(
                    params, nu, &metric, &perturbed, state, rates, &prepared, probe),
              "small matter perturbation", case_index);
        M1_TEST_REQUIRE_ERROR(
              ghl_m1_compute_neutrino_collision_rhs(
                    params, nu, &metric, &perturbed, state, rates, exact),
              ghl_success, "full matter perturbation", case_index);
        for(int s = 0; s < 3; ++s) {
          M1_TEST_REQUIRE_CLOSE(
                probe[s].N_rad_rhs, exact[s].N_rad_rhs, 0., 64 * DBL_EPSILON,
                "matter probe number", s);
          M1_TEST_REQUIRE_CLOSE(
                probe[s].E_rad_rhs, exact[s].E_rad_rhs, 0., 64 * DBL_EPSILON,
                "matter probe energy", s);
          for(int i = 0; i < 3; ++i) {
            M1_TEST_REQUIRE_CLOSE(
                  probe[s].F_rad_rhs[i], exact[s].F_rad_rhs[i], 0., 64 * DBL_EPSILON,
                  "matter probe flux", s);
          }
        }
      }
      perturbed = prims;
      perturbed.vU[2] += 0x1p-27;
      // Only a valid, regular preparation may be reused.
      ghl_m1_neutrino_collision_rhs saved_probe[3];
      memcpy(saved_probe, probe, sizeof probe);
      ghl_m1_parameters comoving = *params;
      comoving.comoving_minerbo = true;
      M1_TEST_REQUIRE(
            !ghl_m1_neutrino_collision_matter_probe(
                  &comoving, nu, &metric, &perturbed, state, rates, &prepared, probe),
            "comoving closure requires a fresh matter probe", case_index);
      for(int i = 0; i < 8; ++i) {
        M1_TEST_REQUIRE(
              !ghl_m1_neutrino_collision_matter_probe(
                    i == 0 ? NULL : params, i == 1 ? NULL : nu, i == 2 ? NULL : &metric,
                    i == 3 ? NULL : &perturbed, i == 4 ? NULL : state,
                    i == 5 ? NULL : rates, i == 6 ? NULL : &prepared,
                    i == 7 ? NULL : probe),
              "missing matter probe input", i);
      }
      for(int i = 0; i < 17; ++i) {
        ghl_m1_neutrino_collision_prepared invalid = prepared;
        if(i == 0) {
          invalid.geometry.valid = false;
        }
        if(i == 1) {
          invalid.geometry.moments_valid = false;
        }
        if(i == 2) {
          invalid.geometry.W = 2.;
        }
        if(i == 3) {
          invalid.species[0].closure.four_point_compatibility = false;
        }
        if(i == 4) {
          invalid.species[0].comoving.J = 0.;
        }
        if(i == 5) {
          invalid.species[0].closure.solve_status
                = ghl_m1_closure_solve_endpoint_fallback;
        }
        ghl_m1_collision_species_prepared *first = &invalid.species[0];
        if(i == 6) {
          first->closure.xi = 1.e-6;
        }
        if(i == 7) {
          first->closure.xi = 1.0 - 1.e-6;
        }
        if(i == 8) {
          first->comoving.J = sqrt(DBL_MAX);
        }
        if(i == 9) {
          invalid.geometry.VD[2] = 1.0; /* Negative squared displacement. */
        }
        if(i == 10) {
          first->thinDD[0][0] = NAN;
        }
        if(i == 11) {
          first->closure.chi = NAN;
        }
        if(i == 12) {
          first->comoving.Hn = first->comoving.J;
        }
        ghl_metric_quantities trial_metric = metric;
        if(i >= 13 && i < 16) {
          trial_metric.gammaUU[i - 13][i - 13] = NAN;
        }
        ghl_m1_neutrino_state trial_state[3];
        memcpy(trial_state, state, sizeof trial_state);
        // An inconsistent base state with a large positive F.dv predicts negative J.
        if(i == 16) {
          trial_state[0].F[2] = 0x1p32;
        }
        M1_TEST_REQUIRE(
              !ghl_m1_neutrino_collision_matter_probe(
                    params, nu, &trial_metric, &perturbed, trial_state, rates, &invalid,
                    probe),
              "unusable matter probe preparation", i);
      }
      // Finite but inconsistent cached moments can overflow the normal
      // projection even with a finite positive tangent energy. With
      // Vx=1/2 and delta Pxx=3, dJ/dw=1 and dHn/dw=W.
      ghl_m1_neutrino_collision_prepared extreme = prepared;
      const double W = 2. / sqrt(3.);
      extreme.geometry = (ghl_m1_collision_geometry){ .valid = true,
                                                      .moments_valid = true,
                                                      .W = W,
                                                      .W2 = W * W,
                                                      .VU = { .5 },
                                                      .VD = { .5 } };
      extreme.species[0] = (ghl_m1_collision_species_prepared){
        .closure = { .solve_status = ghl_m1_closure_solve_converged,
                     .four_point_compatibility = true,
                     .xi = .125,
                     .chi = 1. },
        .comoving = { .J = 1., .HU = { 0., 0., -1.56e307 } },
        .thinDD = { { 3. }, { 0. }, { 0., 0., 0x1p30 } }
      };
      ghl_primitive_quantities shifted = { .vU = { .5, 0., 0x1p-27 } };
      M1_TEST_REQUIRE(
            !ghl_m1_neutrino_collision_matter_probe(
                  params, nu, &metric, &shifted, state, rates, &extreme, probe),
            "overflowing tangent normal projection", case_index);
      perturbed.vU[2] = NAN;
      M1_TEST_REQUIRE(
            !ghl_m1_neutrino_collision_matter_probe(
                  params, nu, &metric, &perturbed, state, rates, &prepared, probe),
            "invalid perturbed velocity", case_index);
      perturbed.vU[2] = .01;
      M1_TEST_REQUIRE(
            !ghl_m1_neutrino_collision_matter_probe(
                  params, nu, &metric, &perturbed, state, rates, &prepared, probe),
            "large matter perturbation requires full closure", case_index);
      M1_TEST_REQUIRE(
            !memcmp(saved_probe, probe, sizeof probe),
            "rejected matter perturbation changed the RHS", case_index);
    }
    ghl_m1_neutrino_collision_rhs fresh[ghl_m1_neutrino_radiation_unknown_count][3];
    ghl_m1_neutrino_collision_rhs reused[ghl_m1_neutrino_radiation_unknown_count][3];
    bool valid[ghl_m1_neutrino_radiation_unknown_count];
    bool reused_valid[ghl_m1_neutrino_radiation_unknown_count];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian(
                params, nu, &metric, &prims, state, rates, fresh, valid),
          ghl_success, "compute fresh collision Jacobian", case_index);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared(
                params, nu, &metric, &prims, state, rates, &prepared, reused,
                reused_valid),
          ghl_success, "reuse exact collision preparation", case_index);

    const double step = cbrt(DBL_EPSILON);
    for(int col = 0; col < ghl_m1_neutrino_radiation_unknown_count; ++col) {
      M1_TEST_REQUIRE(
            valid[col] && reused_valid[col], "smooth collision column must be available",
            case_index + col);
      ghl_m1_neutrino_state trial[3];
      memcpy(trial, state, sizeof trial);
      ghl_m1_neutrino_state *origin = &trial[col / 5];
      double *unknowns[]
            = { &origin->N, &origin->E, &origin->F[0], &origin->F[1], &origin->F[2] };
      double *variable = unknowns[col % 5];
      const double center = *variable;
      ghl_m1_neutrino_collision_rhs plus[3], minus[3];
      *variable = center + step;
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_compute_neutrino_collision_rhs(
                  params, nu, &metric, &prims, trial, rates, plus),
            ghl_success, "positive collision perturbation", case_index + col);
      *variable = center - step;
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_compute_neutrino_collision_rhs(
                  params, nu, &metric, &prims, trial, rates, minus),
            ghl_success, "negative collision perturbation", case_index + col);
      const double spacing = (center + step) - *variable;
      for(int s = 0; s < 3; ++s) {
        const ghl_m1_neutrino_collision_rhs *a = &fresh[col][s], *b = &reused[col][s];
        const double fresh_values[]
              = { a->N_rad_rhs,    a->E_rad_rhs,    a->L_rad_cc_rhs,
                  a->F_rad_rhs[0], a->F_rad_rhs[1], a->F_rad_rhs[2] };
        const double reused_values[]
              = { b->N_rad_rhs,    b->E_rad_rhs,    b->L_rad_cc_rhs,
                  b->F_rad_rhs[0], b->F_rad_rhs[1], b->F_rad_rhs[2] };
        const double differences[] = { plus[s].N_rad_rhs - minus[s].N_rad_rhs,
                                       plus[s].E_rad_rhs - minus[s].E_rad_rhs,
                                       plus[s].L_rad_cc_rhs - minus[s].L_rad_cc_rhs,
                                       plus[s].F_rad_rhs[0] - minus[s].F_rad_rhs[0],
                                       plus[s].F_rad_rhs[1] - minus[s].F_rad_rhs[1],
                                       plus[s].F_rad_rhs[2] - minus[s].F_rad_rhs[2] };
        for(size_t j = 0; j < sizeof differences / sizeof differences[0]; ++j) {
          // Use the full transverse column's finite-difference error budget
          // from unit_test_m1_fd_jacobian.c for both preparation paths.
          const double expected = differences[j] / spacing;
          M1_TEST_REQUIRE_CLOSE(
                fresh_values[j], expected, 5.e-5, 3.e-6,
                "collision Jacobian versus centered difference", case_index + col);
          M1_TEST_REQUIRE_CLOSE(
                reused_values[j], expected, 5.e-5, 3.e-6,
                "prepared collision Jacobian versus centered difference",
                case_index + col);
        }
      }
    }
  }
}

static void test_prepared_source_floors(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities prims = { .u0 = 1. };
  for(int pair = 0; pair < 2; ++pair) {
    ghl_m1_neutrino_state state[3];
    ghl_m1_neutrino_parameters nu[3];
    ghl_m1_neutrino_rates rates[3];
    for(int s = 0; s < 3; ++s) {
      make_neutrino_parameters(&nu[s]);
      state[s] = (ghl_m1_neutrino_state){ .E = 1., .N = 1., .F = { .25, 0., 0. } };
      make_rates(s, 0., 0., 0., 1., 1., s < 2 ? pair : 0., 0., &rates[s]);
    }
    ghl_m1_neutrino_collision_rhs rhs[3];
    ghl_m1_neutrino_collision_prepared prepared;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs_prepared(
                params, nu, &metric, &prims, state, rates, rhs, &prepared),
          ghl_success, "prepare admissible collision sources", 3390);
    unsigned char before_rhs[sizeof rhs], before_prepared[sizeof prepared];
    memcpy(before_rhs, rhs, sizeof rhs);
    memcpy(before_prepared, &prepared, sizeof prepared);
    // Reject the second species after the first one has been prepared.
    double *fields[]
          = { &state[1].N, &nu[1].N_floor, &nu[1].J_floor, &nu[1].Gamma_N_floor };
    const double invalid[] = { NAN, -1. };
    for(int field = 0; field < (pair ? 4 : 2); ++field) {
      const double saved = *fields[field];
      for(size_t i = 0; i < sizeof invalid / sizeof invalid[0]; ++i) {
        *fields[field] = invalid[i];
        M1_TEST_REQUIRE_ERROR(
              ghl_m1_compute_neutrino_collision_rhs_prepared(
                    params, nu, &metric, &prims, state, rates, rhs, &prepared),
              ghl_error_m1_invalid_state, "prepared source floor rejection",
              3390 + field);
        M1_TEST_REQUIRE(
              !memcmp(before_rhs, rhs, sizeof rhs)
                    && !memcmp(before_prepared, &prepared, sizeof prepared),
              "partial publication after invalid source floor", 3390 + field);
      }
      *fields[field] = saved;
    }
  }
}

static void test_brems_equilibrium_blocking(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  ghl_m1_neutrino_parameters nu[3];
  ghl_m1_neutrino_state state[3];
  ghl_m1_neutrino_rates rates[3];
  const int br = ghl_m1_neutrino_pair_process_bremsstrahlung;
  for(int s = 0; s < 3; ++s) {
    make_neutrino_parameters(&nu[s]);
    state[s] = (ghl_m1_neutrino_state){ .E = 1., .N = s + 1. };
    make_rates(s, 0., 0., 0., 1., 1., 0., 0., &rates[s]);
    if(s < 2) {
      rates[s].block_brems = true;
      rates[s].spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                           .temperature_MeV = 1.,
                                                           .sign = s == 0 ? 1 : -1 };
      rates[s].eta_N_pair[br] = rates[s].eta_E_pair[br] = 1.;
    }
  }
  ghl_m1_neutrino_collision_rhs rhs[3], derivatives[15][3];
  bool valid[15];
  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_rhs(
        params, nu, &metric, &rest, state, rates, rhs));
  const double vacancy = 1. / (1. + exp(-NRPyLeakage_Brems_C2 / NRPyLeakage_Brems_C1));
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE_CLOSE(
          rhs[s].N_rad_rhs, vacancy * vacancy, 1.e-14, 0.,
          "bremsstrahlung vacancy at saturation", s);
  }
  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_radiation_jacobian(
        params, nu, &metric, &rest, state, rates, derivatives, valid));
  M1_TEST_REQUIRE(
        !valid[0] && valid[5], "density derivative at and beyond blocking kink", 0);
  ghl_m1_neutrino_state out[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diag[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 } };
  ghl_abort_if_error(ghl_m1_solve_neutrino_pair_source_update(
        params, nu, &metric, &rest, rates, state, state, .25, 1., out, exchange, diag,
        nd));
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE_CLOSE(
          out[s].N - state[s].N, .25 * vacancy * vacancy, 1.e-13, 0.,
          "blocked pair emission", s);
  }
  // With inverse coefficient 1/2, the common increment solves
  // delta = dt * (gain - (N_e+delta)*(N_a+delta)/2).
  for(int s = 0; s < 2; ++s) {
    rates[s].scaled_inverse = true;
    rates[s].inverse_number = 0x1p1023;
  }
  ghl_abort_if_error(ghl_m1_solve_neutrino_pair_source_update(
        params, nu, &metric, &rest, rates, state, state, .25, 1., out, exchange, diag,
        nd));
  const double increment = .25 * (vacancy * vacancy - .5 * out[0].N * out[1].N);
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE_CLOSE(
          out[s].N - state[s].N, increment, 1.e-12, 1.e-15, "scaled inverse pair number",
          s);
  }

  // The vacancy rounds to zero at eta=800, but the blocked emissivity fits.
  const double a = NRPyLeakage_Brems_C2 / NRPyLeakage_Brems_C1;
  const double blocked = exp(a - 200.);
  for(int moment = 0; moment < 2; ++moment) {
    for(int s = 0; s < 2; ++s) {
      rates[s].spectral.eta = s == 0 ? 800. : -800.;
      rates[s].scaled_inverse = false;
      rates[s].inverse_number = 0.;
      rates[s].eta_N_pair[br] = moment == 0 ? exp(600.) : 0.;
      rates[s].eta_E_pair[br] = moment == 1 ? exp(600.) : 0.;
    }
    ghl_abort_if_error(ghl_m1_compute_neutrino_collision_rhs(
          params, nu, &metric, &rest, state, rates, rhs));
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE_CLOSE(
            rhs[s].N_rad_rhs, moment == 0 ? blocked : 0., 1.e-12, 0.,
            "strongly blocked number emission", s);
      M1_TEST_REQUIRE_CLOSE(
            rhs[s].E_rad_rhs, moment == 1 ? blocked : 0., 1.e-12, 0.,
            "strongly blocked energy emission", s);
    }
  }
}

static void test_collision_jacobian_guards(const ghl_m1_parameters *params) {
  const int case_id = 3260;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities prims = { .u0 = 1.0 };
  ghl_m1_neutrino_parameters nu[3];
  const ghl_m1_neutrino_state *state = jacobian_state;
  ghl_m1_neutrino_rates rates[3];
  make_collision_rates(nu, rates);
  const int ncols = ghl_m1_neutrino_radiation_unknown_count;
  ghl_m1_neutrino_collision_rhs derivatives[ghl_m1_neutrino_radiation_unknown_count][3];
  bool column_valid[ghl_m1_neutrino_radiation_unknown_count];
  memset(derivatives, 0, sizeof derivatives);
  for(int i = 0; i < ncols; ++i) {
    derivatives[i][0].E_rad_rhs = 17.0;
    column_valid[i] = true;
  }
  unsigned char before_derivatives[sizeof derivatives];
  unsigned char before_valid[sizeof column_valid];
  memcpy(before_derivatives, derivatives, sizeof before_derivatives);
  memcpy(before_valid, column_valid, sizeof before_valid);

  for(int missing = 0; missing < 8; ++missing) {
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian(
                missing == 0 ? NULL : params, missing == 1 ? NULL : nu,
                missing == 2 ? NULL : &metric, missing == 3 ? NULL : &prims,
                missing == 4 ? NULL : state, missing == 5 ? NULL : rates,
                missing == 6 ? NULL : derivatives, missing == 7 ? NULL : column_valid),
          ghl_error_m1_null_pointer, "collision Jacobian missing input",
          case_id + missing);
    M1_TEST_REQUIRE(
          memcmp(before_derivatives, derivatives, sizeof derivatives) == 0
                && memcmp(before_valid, column_valid, sizeof column_valid) == 0,
          "missing Jacobian input changed its outputs", case_id + missing);
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared(
              params, nu, &metric, &prims, state, rates, NULL, derivatives,
              column_valid),
        ghl_error_m1_null_pointer, "collision Jacobian missing preparation", case_id);
  const double saved_kappa = rates[0].kappa_a_N;
  rates[0].kappa_a_N = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_radiation_jacobian(
              params, nu, &metric, &prims, state, rates, derivatives, column_valid),
        ghl_error_m1_microphysics_failure, "collision Jacobian invalid rates", case_id);
  M1_TEST_REQUIRE(
        memcmp(before_derivatives, derivatives, sizeof derivatives) == 0
              && memcmp(before_valid, column_valid, sizeof column_valid) == 0,
        "invalid Jacobian calls changed outputs", case_id);
  rates[0].kappa_a_N = saved_kappa;

  // The Jacobian can decline analytic columns for invalid fluid velocity,
  // an invalid number current, or radiation-dependent scattering. A
  // material-only scattering coefficient still permits the grey columns.
  for(int mode = 0; mode < 4; ++mode) {
    ghl_primitive_quantities fluid = prims;
    ghl_m1_neutrino_parameters local_nu[3];
    ghl_m1_neutrino_rates local_rates[3];
    memcpy(local_nu, nu, sizeof local_nu);
    memcpy(local_rates, rates, sizeof local_rates);
    if(mode == 0) {
      fluid.vU[0] = 2.;
    }
    else if(mode == 1) {
      local_nu[0].N_floor = 2. * state[0].N;
    }
    else {
      local_nu[0].transported_spectrum = true;
      if(mode == 2) {
        local_rates[0].kappa_s_energy_squared = local_rates[0].kappa_s;
      }
      else {
        local_rates[0].kappa_s_fixed = local_rates[0].kappa_s;
      }
    }
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian(
                params, local_nu, &metric, &fluid, state, local_rates, derivatives,
                column_valid),
          ghl_success, "collision Jacobian availability", case_id + mode);
    for(int col = 0; col < ncols; ++col) {
      M1_TEST_REQUIRE(
            column_valid[col] == (mode == 3), "incorrect analytic availability mask",
            case_id + col);
    }
  }

  ghl_m1_neutrino_collision_rhs rhs_for_preparation[3];
  ghl_m1_neutrino_collision_prepared admitted;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs_prepared(
              params, nu, &metric, &prims, state, rates, rhs_for_preparation, &admitted),
        ghl_success, "prepare collision geometry for Jacobian validation", case_id);
  for(int missing_moments = 0; missing_moments < 2; ++missing_moments) {
    ghl_m1_neutrino_collision_prepared incomplete = admitted;
    incomplete.geometry.valid = missing_moments != 0;
    incomplete.geometry.moments_valid = missing_moments == 0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared(
                params, nu, &metric, &prims, state, rates, &incomplete, derivatives,
                column_valid),
          ghl_success, "incomplete preparation requests numerical derivatives", case_id);
    for(int col = 0; col < ncols; ++col) {
      M1_TEST_REQUIRE(
            !column_valid[col], "incomplete preparation published a derivative",
            case_id + col);
    }
  }
  memcpy(derivatives, before_derivatives, sizeof derivatives);
  memcpy(column_valid, before_valid, sizeof column_valid);

  // The plasmon coefficients can exceed double range with finite rates
  // and currents. Energy extinction affects every column, while a number
  // coefficient only affects the corresponding species.
  for(int energy_overflow = 0; energy_overflow < 2; ++energy_overflow) {
    ghl_m1_neutrino_state trial[3];
    ghl_m1_neutrino_rates packet[3];
    memcpy(trial, state, sizeof trial);
    memcpy(packet, rates, sizeof packet);
    trial[1].N = 100.;
    for(int s = 0; s < 2; ++s) {
      memset(packet[s].eta_N_pair, 0, sizeof packet[s].eta_N_pair);
      memset(packet[s].eta_E_pair, 0, sizeof packet[s].eta_E_pair);
    }
    const int plasmon = ghl_m1_neutrino_pair_process_plasmon;
    if(energy_overflow) {
      packet[0].eta_E_pair[plasmon] = DBL_MAX;
    }
    else {
      packet[0].eta_N_pair[plasmon] = packet[1].eta_N_pair[plasmon] = DBL_MAX;
    }
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian(
                params, nu, &metric, &prims, trial, packet, derivatives, column_valid),
          ghl_success, "unrepresentable plasmon derivative requests finite differences",
          case_id);
    for(int col = 0; col < ncols; ++col) {
      const bool expected = !energy_overflow && col / 5 != ghl_m1_neutrino_nue;
      M1_TEST_REQUIRE(
            column_valid[col] == expected, "unrepresentable plasmon column mask",
            case_id + col);
    }
  }

  // With zero Eulerian flux in moving matter the fallback closure has
  // no regular radiation-pressure derivative. Number-only columns survive.
  const ghl_primitive_quantities moving
        = { .u0 = 1.0 / sqrt(0.96), .vU = { 0.2, 0., 0. } };
  ghl_m1_neutrino_state isotropic[3];
  memcpy(isotropic, state, sizeof isotropic);
  for(int s = 0; s < 3; ++s) {
    memset(isotropic[s].F, 0, sizeof isotropic[s].F);
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_radiation_jacobian(
              params, nu, &metric, &moving, isotropic, rates, derivatives, column_valid),
        ghl_success, "zero-flux collision Jacobian", case_id);
  for(int col = 0; col < ncols; ++col) {
    M1_TEST_REQUIRE(
          column_valid[col] == (col % 5 == 0), "zero-flux pressure fallback column mask",
          case_id + col);
  }

  // n/n_eq = 1/2, b = 1 and p = 1/4 give identical vacancy estimates.
  // Only the electron-neutrino number column crosses the kink at rest.
  rates[0].annihilation_vacuum.unblocking[0] = 1.0;
  rates[1].annihilation_vacuum = rates[0].annihilation_vacuum;
  nu[0].pair_max_occupation = .25;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_radiation_jacobian(
              params, nu, &metric, &prims, state, rates, derivatives, column_valid),
        ghl_success, "occupation bound at the blocking kink", case_id);
  for(int col = 0; col < ncols; ++col) {
    M1_TEST_REQUIRE(
          column_valid[col] == (col != 0), "occupation bound kink column mask",
          case_id + col);
  }
  nu[0].pair_max_occupation = 0.0;
  // At the LTE number density the dilute fraction clips to zero. Its kink
  // affects the number column if either the vacancy gain or the energy
  // split depends on that fraction. Above LTE both slopes vanish.
  for(int mode = 0; mode < 4; ++mode) {
    ghl_m1_neutrino_state trial[3];
    memcpy(trial, state, sizeof trial);
    trial[0].N = mode == 3 ? 2.0 * rates[0].n_eq : rates[0].n_eq;
    rates[0].annihilation_vacuum
          = (ghl_nrpyleakage_pair_vacuum){ .unblocking
                                           = { mode == 0 || mode == 3 ? 1.0 : 0.0, 0.0 },
                                           .energy_asymmetry = mode == 1 ? 0.25 : 0.0 };
    rates[1].annihilation_vacuum = rates[0].annihilation_vacuum;
    nu[0].Gamma_N_floor = 0.0;
    ghl_m1_neutrino_collision_rhs rhs[3];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs(
                params, nu, &metric, &prims, trial, rates, rhs),
          ghl_success, "admit LTE pair occupancy trial", mode);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian(
                params, nu, &metric, &prims, trial, rates, derivatives, column_valid),
          ghl_success, "pair occupancy Jacobian", mode);
    for(int col = 0; col < ncols; ++col) {
      M1_TEST_REQUIRE(
            column_valid[col] == (col != 0 || mode >= 2),
            "incorrect pair occupancy derivative mask", mode);
    }
  }
  const struct {
    int empty_species;
    bool transported, inelastic, singular_gamma;
  } numerical_cases[] = { { .empty_species = -1, .transported = true },
                          { .empty_species = 0 },
                          { .empty_species = 1 },
                          { .empty_species = 2, .inelastic = true },
                          { .empty_species = 2, .singular_gamma = true } };
  for(size_t i = 0; i < sizeof numerical_cases / sizeof numerical_cases[0]; ++i) {
    ghl_m1_neutrino_parameters trial_nu[3];
    ghl_m1_neutrino_state trial[3];
    memcpy(trial_nu, nu, sizeof trial_nu);
    memcpy(trial, state, sizeof trial);
    const int empty = numerical_cases[i].empty_species;
    if(empty >= 0) {
      trial_nu[empty].N_floor = trial[empty].N = 0.0;
    }
    trial_nu[2].transported_spectrum = numerical_cases[i].transported;
    rates[2].opacities_are_energy_squared = numerical_cases[i].transported;
    rates[2].inelastic_scattering = numerical_cases[i].inelastic;
    if(rates[2].inelastic_scattering) {
      rates[2].spectral.available = true;
      rates[2].spectral.temperature_MeV = 1.0;
      rates[2].omit_inelastic_outside_radiation_domain = true;
    }
    if(numerical_cases[i].singular_gamma) {
      // At rest Gamma_N = 1. The zero number state admits the RHS even
      // when the current normalization is exactly at its floor.
      trial_nu[2].Gamma_N_floor = 1.0;
    }
    ghl_m1_neutrino_collision_rhs rhs[3];
    ghl_m1_neutrino_collision_prepared prepared;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs_prepared(
                params, trial_nu, &metric, &prims, trial, rates, rhs, &prepared),
          ghl_success, "admit collision trial requiring numerical derivatives", case_id);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared(
                params, trial_nu, &metric, &prims, trial, rates, &prepared, derivatives,
                column_valid),
          ghl_success, "request numerical collision columns", case_id);
    for(int col = 0; col < ncols; ++col) {
      M1_TEST_REQUIRE(
            column_valid[col] == (empty == 0 || empty == 1),
            "derivative availability at empty or spectrum-dependent states",
            case_id + col);
    }
  }
}

/*
 * At fixed matter rates an admissible RHS can have an unrepresentable
 * derivative. The mask identifies columns for the caller's fallback.
 */
static void test_unrepresentable_pair_slopes(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities prims = { .u0 = 1.0 };
  for(int scenario = 0; scenario < 5; ++scenario) {
    ghl_m1_neutrino_parameters nu[3];
    ghl_m1_neutrino_state state[3];
    ghl_m1_neutrino_rates rates[3];
    for(int s = 0; s < 3; ++s) {
      make_neutrino_parameters(&nu[s]);
      nu[s].N_floor = 0.0;
      state[s] = (ghl_m1_neutrino_state){ .N = scenario == 1 ? 1.e-200 : 1.0,
                                          .E = 1.0,
                                          .F = { 0.1, 0.2, 0.3 } };
      const double n_eq = scenario < 2 ? 1.e-200 : 1.0;
      double number = 0.0, energy = 0.0;
      if(s < 2) {
        if(scenario == 0) {
          number = 1.0;
        }
        if(scenario == 1) {
          energy = 1.0;
        }
        if(scenario == 2) {
          number = 0.5 * DBL_MAX;
        }
        if(scenario == 3) {
          energy = 0.5 * DBL_MAX;
        }
      }
      make_rates(s, 0.0, 0.0, 0.0, n_eq, 1.0, 0., 0., &rates[s]);
      // Isolate overflow of the derivative with respect to partner number.
      rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_plasmon] = number;
      rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = energy;
      rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] = number + number;
      rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] = energy + energy;
    }
    if(scenario == 4) {
      state[1].E = -1.0;
    }
    ghl_m1_neutrino_collision_rhs derivatives[ghl_m1_neutrino_radiation_unknown_count]
                                             [3];
    bool valid[ghl_m1_neutrino_radiation_unknown_count];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian(
                params, nu, &metric, &prims, state, rates, derivatives, valid),
          ghl_success, "unrepresentable pair slope", 3380 + scenario);
    M1_TEST_REQUIRE(
          !valid[0] && !valid[5], "invalid electron number column marked valid",
          3380 + scenario);
    if(scenario <= 2) {
      M1_TEST_REQUIRE(
            valid[10], "independent heavy number column discarded", 3380 + scenario);
    }
    if(scenario == 4) {
      for(int i = 0; i < ghl_m1_neutrino_radiation_unknown_count; ++i) {
        M1_TEST_REQUIRE(!valid[i], "invalid closure published a derivative", 3380 + i);
      }
    }
  }
}

static void test_log_pair_fallback(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const int ann = ghl_m1_neutrino_pair_process_pair;
  ghl_m1_neutrino_parameters nu[3] = { 0 };
  ghl_m1_neutrino_state state[3];
  ghl_m1_neutrino_rates rates[3];
  for(int s = 0; s < 3; ++s) {
    state[s] = (ghl_m1_neutrino_state){ .N = 2., .E = 1. };
    make_rates(s, 0, 0, 0, 1, 1, 0, 0, &rates[s]);
  }
  // A logarithmic source can be finite even when the blocked emissivity
  // underflows or the occupation ratio exceeds the binary64 range.
  for(int i = 0; i < 5; ++i) {
    for(int s = 0; s < 2; ++s) {
      rates[s].log_annihilation = (ghl_m1_neutrino_log_annihilation){
        .active = true, .use_trial_vacancy = true, .log_odds = { i == 0 ? 40. : 0., 0. }
      };
      rates[s].eta_E_pair[ann] = i == 1 || i == 4 ? 0. : .25;
      rates[s].eta_N_pair[ann] = i == 2 || i == 4 ? 0. : .25;
      rates[s].n_eq = rates[s].J_eq = i == 3 ? 0x1p-1023 : i == 4 ? 0. : 1.;
      const double blocking
            = log1p(exp(rates[s].log_annihilation.log_odds[0])) + log(2.);
      rates[s].log_annihilation.log_energy
            = rates[s].eta_E_pair[ann] ? log(.25) + blocking : -800.;
      rates[s].log_annihilation.log_number
            = rates[s].eta_N_pair[ann] ? log(.25) + blocking : -800.;
    }
    ghl_m1_neutrino_collision_rhs rhs[3];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs(
                params, nu, &metric, &rest, state, rates, rhs),
          ghl_success, "finite logarithmic pair source", i);
    // Both densities are above equilibrium, so there is no dilution gain.
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE(
            rhs[s].N_rad_rhs == rates[s].eta_N_pair[ann]
                  && rhs[s].E_rad_rhs == rates[s].eta_E_pair[ann],
            "unexpected pair emission at full occupation", i);
    }
    ghl_m1_neutrino_collision_rhs columns[ghl_m1_neutrino_radiation_unknown_count][3];
    bool valid[ghl_m1_neutrino_radiation_unknown_count];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian(
                params, nu, &metric, &rest, state, rates, columns, valid),
          ghl_success, "logarithmic pair Jacobian", i);
    for(int col = 0; col < ghl_m1_neutrino_radiation_unknown_count; ++col) {
      M1_TEST_REQUIRE(
            !valid[col], "logarithmic pair requires numerical derivatives", col);
    }
    if(i == 0) {
      ghl_m1_neutrino_collision_rhs saved[3];
      rhs[0].N_rad_rhs = 7.;
      memcpy(saved, rhs, sizeof rhs);
      nu[1].pair_max_occupation = 1.1;
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_compute_neutrino_collision_rhs(
                  params, nu, &metric, &rest, state, rates, rhs),
            ghl_error_m1_invalid_state, "invalid log vacancy bound", i);
      M1_TEST_REQUIRE(!memcmp(saved, rhs, sizeof rhs), "partial pair emission", i);
      nu[1].pair_max_occupation = 0.;
    }
  }
}

static void test_annihilation_derivative_range(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const struct {
    double number[2], partner_energy, eta_N, eta_E;
  } cases[] = { /* With fixed vacancies, emission is constant even at extreme
                 * ratios of incident number to energy. */
                { { 0x1p-600, 0x1p-600 }, 1.0, 0.125, 0.0 },
                { { 1.0, 2.0 }, 0.5, 0.0, DBL_MIN },
                { { 1.0, 1.0 }, 0.5, DBL_MIN, 0.0 },
                { { 1.0, 4.0 }, 1.0, 0.0, 0.5 * DBL_MAX }
  };
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    ghl_m1_neutrino_parameters nu[3];
    ghl_m1_neutrino_state state[3];
    ghl_m1_neutrino_rates rates[3];
    for(int s = 0; s < 3; ++s) {
      make_neutrino_parameters(&nu[s]);
      nu[s].N_floor = 0.0;
      state[s] = (ghl_m1_neutrino_state){ .N = s < 2 ? cases[i].number[s] : 1.0,
                                          .E = s == 1 ? cases[i].partner_energy : 1.0 };
      make_rates(s, 0, 0, 0, 1.0, 1.0, 0, 0, &rates[s]);
      if(s < 2) {
        rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_pair] = cases[i].eta_N;
        rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = cases[i].eta_E;
      }
    }
    ghl_m1_neutrino_collision_rhs rhs[3];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs(
                params, nu, &metric, &rest, state, rates, rhs),
          ghl_success, "admit range-limited pair derivative trial", (int)i);
    ghl_m1_neutrino_collision_rhs columns[ghl_m1_neutrino_radiation_unknown_count][3];
    bool valid[ghl_m1_neutrino_radiation_unknown_count];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_radiation_jacobian(
                params, nu, &metric, &rest, state, rates, columns, valid),
          ghl_success, "request numerical pair derivatives", (int)i);
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE_CLOSE(
            rhs[s].N_rad_rhs, cases[i].eta_N, 0., 0., "forward number", (int)i);
      M1_TEST_REQUIRE_CLOSE(
            rhs[s].E_rad_rhs, cases[i].eta_E, 0., 0., "forward energy", (int)i);
      M1_TEST_REQUIRE(valid[5 * s], "unavailable forward number column", (int)i);
      M1_TEST_REQUIRE_CLOSE(
            columns[5 * s][s].N_rad_rhs, 0., 0., 0., "constant number emissivity",
            (int)i);
      M1_TEST_REQUIRE_CLOSE(
            columns[5 * s][s].E_rad_rhs, 0., 0., 0., "constant energy emissivity",
            (int)i);
    }
  }
}

static void test_unseeded_spectral_sources(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  nu_params.N_floor = 0.0;
  const ghl_m1_neutrino_state state = { .E = 1.0 };
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  rates.spectral.available = true;
  rates.spectral.temperature_MeV = 3.0;
  rates.spectral.mu_e_MeV = 6.0;
  rates.spectral.sign = 1;
  ghl_m1_sources sources;
  double number_source;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, &state, &rates, &sources,
              &number_source),
        ghl_success, "unseeded grey interaction sources", 3390);
  M1_TEST_REQUIRE(
        sources.S_E == 0.0 && number_source == 0.0, "zero grey rates produced a source",
        3390);

  // Both spectral models require a number current when J is positive.
  const ghl_m1_sources sentinel = { .S_E = 8.0, .S = { 1.0, 2.0, 3.0 } };
  for(int transported = 0; transported < 2; ++transported) {
    nu_params.transported_spectrum = transported != 0;
    rates.opacities_are_energy_squared = transported != 0;
    rates.inelastic_scattering = transported == 0;
    ghl_m1_neutrino_state candidate = { 0 };
    ghl_m1_neutrino_exchange exchange = { .dE_rad = 1.0 };
    int selected = -1;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
                m1_params, &nu_params, &metric, &prims, &rates, 0.1, 1.0, &state,
                &selected, &candidate, &exchange, NULL),
          ghl_success, "spectral model defers the thin update", transported);
    M1_TEST_REQUIRE(
          selected == 0 && candidate.E == state.E && candidate.N == state.N
                && exchange.dE_rad == 0.0,
          "spectral trial published an explicit thin update", transported);
    ghl_m1_neutrino_rates packet[3] = { rates };
    for(int s = 1; s < 3; ++s) {
      make_rates(s, 0, 0, 0, 1, 1, 0, 0, &packet[s]);
    }
    const ghl_m1_neutrino_parameters nu[3] = { nu_params, nu_params, nu_params };
    const ghl_m1_neutrino_state states[3] = { state, state, state };
    ghl_m1_neutrino_collision_rhs rhs[3] = { { .E_rad_rhs = 8.0 } }, saved[3];
    memcpy(saved, rhs, sizeof rhs);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs(
                m1_params, nu, &metric, &prims, states, packet, rhs),
          ghl_error_m1_invalid_state, "unseeded spectral collision", transported);
    M1_TEST_REQUIRE(
          !memcmp(saved, rhs, sizeof rhs), "partial spectral collision", transported);
    sources = sentinel;
    number_source = 4.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &nu_params, &metric, &prims, &state, &rates, &sources,
                &number_source),
          ghl_error_m1_invalid_state, "unseeded spectral interaction sources",
          3391 + transported);
    M1_TEST_REQUIRE(
          sources.S_E == sentinel.S_E && sources.S[0] == sentinel.S[0]
                && sources.S[1] == sentinel.S[1] && sources.S[2] == sentinel.S[2]
                && number_source == 4.0,
          "unseeded spectral state changed the sources", 3391 + transported);
  }
}

static void test_inelastic_source_range(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const ghl_m1_neutrino_parameters nu = { 0 };
  ghl_m1_neutrino_rates rates
        = { .species = ghl_m1_neutrino_nux,
            .inelastic_scattering = true,
            .inelastic_number_scale = 1.0,
            .inelastic_energy_scale = 1.0,
            .spectral = { .available = true, .temperature_MeV = 0x1p200 } };
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
        rates.spectral.temperature_MeV, 0.0, 4.0, &rates.n_eq, &rates.J_eq));
  rates.mean_energy = rates.J_eq / rates.n_eq;
  ghl_m1_neutrino_state state = { .E = rates.J_eq, .N = rates.n_eq };
  ghl_m1_sources sources;
  double number;
  ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
        params, &nu, &metric, &rest, &state, &rates, &sources, &number));
  M1_TEST_REQUIRE(
        sources.S_E == 0.0 && number == 0.0,
        "heavy-flavor scattering changed equilibrium", 0);
  // At this temperature the finite inelastic drag exceeds one ulp of
  // DBL_MAX. Adding elastic scattering overflows the total opacity.
  rates.kappa_tr = rates.kappa_s = DBL_MAX;
  const ghl_m1_sources saved = { .S_E = 2.0, .S = { 3.0, 4.0, 5.0 } };
  sources = saved;
  number = 6.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              params, &nu, &metric, &rest, &state, &rates, &sources, &number),
        ghl_error_m1_invalid_state, "inelastic transport opacity overflow", 0);
  M1_TEST_REQUIRE(
        memcmp(&sources, &saved, sizeof saved) == 0 && number == 6.0,
        "opacity overflow published partial interaction sources", 0);

  // With no seed particles, heavy scattering may be omitted. Absorption
  // still gives Q = DBL_MAX * (1 - 4), outside the finite energy range.
  make_rates(ghl_m1_neutrino_nux, 0.0, DBL_MAX, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  rates.inelastic_scattering = rates.omit_inelastic_outside_radiation_domain = true;
  rates.spectral.available = true;
  rates.spectral.temperature_MeV = 1.0;
  state = (ghl_m1_neutrino_state){ .E = 4.0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              params, &nu, &metric, &rest, &state, &rates, &sources, &number),
        ghl_error_m1_invalid_state, "inelastic energy source overflow", 1);
  M1_TEST_REQUIRE(
        memcmp(&sources, &saved, sizeof saved) == 0 && number == 6.0,
        "energy overflow published partial interaction sources", 1);
}

/*
 * Check the pair forward factor in the number source and
 * the extinction in the effective rates. Use the
 * public collision RHS so outputs stay unchanged on every rejection.
 */
static void test_pair_forward_factor_guards(const ghl_m1_parameters *params) {
  const int case_index = 4730;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  const ghl_m1_neutrino_state state[3]
        = { { .N = 1.2, .E = 2.4 }, { .N = 1.2, .E = 2.4 }, { .N = 0.8, .E = 1.6 } };
  ghl_m1_neutrino_parameters nu[3];
  ghl_m1_neutrino_rates rates[3];
  make_collision_rates(nu, rates);
  ghl_m1_neutrino_collision_rhs rhs[3];
  const ghl_m1_neutrino_collision_rhs saved[3]
        = { { .N_rad_rhs = 1.0 }, { .N_rad_rhs = 2.0 }, { .N_rad_rhs = 3.0 } };

  // Invalid pair occupancy bounds are rejected before any source exchange.
  nu[0].pair_max_occupation = -0.1;
  memcpy(rhs, saved, sizeof rhs);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              params, nu, &metric, &prims, state, rates, rhs),
        ghl_error_m1_invalid_state, "negative pair occupation", case_index);
  M1_TEST_REQUIRE(
        memcmp(rhs, saved, sizeof rhs) == 0,
        "negative pair occupation published partial sources", case_index);
  nu[0].pair_max_occupation = 1.1;
  memcpy(rhs, saved, sizeof rhs);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              params, nu, &metric, &prims, state, rates, rhs),
        ghl_error_m1_invalid_state, "pair occupation above unity", case_index + 1);
  M1_TEST_REQUIRE(
        memcmp(rhs, saved, sizeof rhs) == 0,
        "out-of-range pair occupation published partial sources", case_index + 1);
  nu[0].pair_max_occupation = 0.0;

  // A zero pair equilibrium energy on the species carrying no pair rates is
  // admitted by the rate validator; the partner's active pair channel still
  // forces the forward solve, which rejects the zero equilibrium energy.
  {
    ghl_m1_neutrino_rates zero_J_eq[3];
    for(int s = 0; s < 3; ++s) {
      make_rates(s, 0.2, 0.3, 0.1, 1.2, 2.0, 0.0, 0.0, &zero_J_eq[s]);
    }
    make_rates(ghl_m1_neutrino_nue, 0.2, 0.3, 0.1, 0.0, 2.0, 0.0, 0.0, &zero_J_eq[0]);
    zero_J_eq[1].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 0.2;
    memcpy(rhs, saved, sizeof rhs);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_collision_rhs(
                params, nu, &metric, &prims, state, zero_J_eq, rhs),
          ghl_error_m1_invalid_state, "zero pair equilibrium energy", case_index + 2);
    M1_TEST_REQUIRE(
          memcmp(rhs, saved, sizeof rhs) == 0,
          "zero pair equilibrium energy published partial sources", case_index + 2);
  }

  // Energy-asymmetric vacuum with no unblocking still admits forward work.
  for(int s = 0; s < 3; ++s) {
    rates[s].annihilation_vacuum
          = (ghl_nrpyleakage_pair_vacuum){ .unblocking = { 0.0, 0.0 },
                                           .energy_asymmetry = 0.1 };
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              params, nu, &metric, &prims, state, rates, rhs),
        ghl_success, "energy-asymmetric pair vacuum", case_index + 3);
  for(int s = 0; s < 3; ++s) {
    M1_TEST_REQUIRE(
          isfinite(rhs[s].N_rad_rhs) && isfinite(rhs[s].E_rad_rhs)
                && isfinite(rhs[s].F_rad_rhs[0]) && isfinite(rhs[s].F_rad_rhs[1])
                && isfinite(rhs[s].F_rad_rhs[2]),
          "energy-asymmetric pair vacuum produced a nonfinite source", case_index + 3);
  }
  for(int s = 0; s < 3; ++s) {
    rates[s].annihilation_vacuum = (ghl_nrpyleakage_pair_vacuum){ 0 };
  }

  // The energy emissivity is representable, but dividing it by the
  // equilibrium energy overflows the reciprocal plasmon opacity.
  for(int s = 0; s < 3; ++s) {
    make_rates(s, 0.0, 0.0, 0.0, 1.0, s == 0 ? DBL_MIN : 2.0, 0.0, 0.0, &rates[s]);
  }
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = DBL_MAX;
  memcpy(rhs, saved, sizeof rhs);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              params, nu, &metric, &prims, state, rates, rhs),
        ghl_error_m1_invalid_state, "overflowing reciprocal plasmon opacity",
        case_index + 4);
  M1_TEST_REQUIRE(
        memcmp(rhs, saved, sizeof rhs) == 0,
        "overflowing reciprocal plasmon opacity published partial sources",
        case_index + 4);
}

/*
 * An unrepresentable number-current Lorentz factor invalidates every
 * derivative column on the prepared Jacobian path.
 */
static void test_nonfinite_prepared_lorentz_factor(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const ghl_m1_neutrino_parameters nu[3] = { { 0 } };
  const ghl_m1_neutrino_state state[3]
        = { { .N = 1.0, .E = 1.0 }, { .N = 1.0, .E = 1.0 }, { .N = 1.0, .E = 1.0 } };
  ghl_m1_neutrino_rates rates[3];
  ghl_m1_neutrino_collision_prepared prepared = { 0 };
  prepared.geometry.valid = true;
  prepared.geometry.moments_valid = true;
  prepared.geometry.W = prepared.geometry.W2 = 1.0;
  for(int s = 0; s < 3; ++s) {
    make_rates(s, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates[s]);
    prepared.species[s].comoving.J = 1.0;
    prepared.species[s].Gamma_N = prepared.species[s].n_com = 1.0;
  }
  prepared.species[0].comoving.J = DBL_MIN;
  prepared.species[0].comoving.Hn = -DBL_MAX;
  ghl_m1_neutrino_collision_rhs jac[ghl_m1_neutrino_radiation_unknown_count][3];
  bool column_valid[ghl_m1_neutrino_radiation_unknown_count];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared(
              params, nu, &metric, &rest, state, rates, &prepared, jac, column_valid),
        ghl_success, "infinite number-current Lorentz factor", 4812);
  for(int col = 0; col < ghl_m1_neutrino_radiation_unknown_count; ++col) {
    M1_TEST_REQUIRE(
          !column_valid[col], "infinite Lorentz factor kept a derivative column", 4812);
  }
}

static void test_pair_blocking_and_dilute_range(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  ghl_m1_neutrino_parameters nu[3] = { 0 };
  ghl_m1_neutrino_state state[3];
  ghl_m1_neutrino_rates rates[3];
  ghl_m1_neutrino_collision_rhs rhs[3],
        derivatives[ghl_m1_neutrino_radiation_unknown_count][3];
  bool valid[ghl_m1_neutrino_radiation_unknown_count];
  for(int s = 0; s < 3; ++s) {
    state[s] = (ghl_m1_neutrino_state){ .E = 2., .N = .5 };
    make_rates(s, 0., 0., 0., 1.125, 1., 0., 0., &rates[s]);
  }
  // Both opacities and the collision operator require the same inverse prescription on
  // both legs.
  const double partner[3] = { .5, .5, 0. };
  double opacity_check[3] = { -1., -1., -1. };
  rates[0].spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                       .temperature_MeV = 1.,
                                                       .sign = 1 };
  rates[1].spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                       .temperature_MeV = 1.,
                                                       .sign = -1 };
  for(int i = 0; i < 3; ++i) {
    rates[0].inverse_annihilation = i == 0;
    rates[0].block_brems = i == 1;
    rates[0].dilute_lte = rates[1].dilute_lte = i == 2;
    rates[0].scaled_inverse = i == 2;
    ghl_abort_if_error(ghl_m1_validate_neutrino_rates(rates, NULL));
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_transport_opacities(rates, partner, opacity_check),
          ghl_error_m1_invalid_state, "mismatched inverse transport policy", i);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_transport_opacities_from_states(
                params, nu, &metric, &rest, state, rates, opacity_check),
          ghl_error_m1_invalid_state, "mismatched spectral inverse policy", i);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_validate_collision_rates(rates),
          ghl_error_m1_microphysics_failure, "mismatched inverse collision policy", i);
    M1_TEST_REQUIRE(
          opacity_check[0] == -1. && opacity_check[1] == -1. && opacity_check[2] == -1.,
          "mismatched policy published opacities", i);
  }
  rates[0].dilute_lte = rates[1].dilute_lte = false;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(rates, NULL), ghl_error_m1_microphysics_failure,
        "scaled inverse without an inverse channel", 4813);
  rates[0].scaled_inverse = false;
  // At rest, d = (n_eq - N)/n_eq. The free gain 1 + 4/1.125
  // exceeds the lower bound 4, so its slope is -odds/n_eq.
  state[0].N = nextafter(1.125, 0.);
  nu[0].pair_max_occupation = 1. - DBL_EPSILON;
  for(int s = 0; s < 2; ++s) {
    rates[s].eta_N_pair[0] = 1.;
    rates[s].annihilation_vacuum.unblocking[0] = 0x1p54;
  }
  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_rhs(
        params, nu, &metric, &rest, state, rates, rhs));
  M1_TEST_REQUIRE_CLOSE(rhs[0].N_rad_rhs, 1. + 4. / 1.125, 0., 0., "free vacancy", 4813);
  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_radiation_jacobian(
        params, nu, &metric, &rest, state, rates, derivatives, valid));
  M1_TEST_REQUIRE(valid[0], "smooth vacancy derivative", 4813);
  M1_TEST_REQUIRE_CLOSE(
        derivatives[0][1].N_rad_rhs, -0x1p54 / 1.125, 0., 0.,
        "free vacancy number derivative", 4813);

  // A positive extinction below binary64 range must leave outputs intact.
  for(int s = 0; s < 2; ++s) {
    rates[s].eta_N_pair[0] = 0.;
    rates[s].annihilation_vacuum.unblocking[0] = 0.;
    rates[s].dilute_lte = true;
    rates[s].spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                         .temperature_MeV = 1.,
                                                         .sign = s == 0 ? 1 : -1 };
  }
  rates[0].inverse_energy = nextafter(0., 1.);
  double extinction = -1.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(rates, .5, 1., &extinction),
        ghl_error_m1_invalid_state, "dilute extinction underflow", 4814);
  M1_TEST_REQUIRE(extinction == -1., "dilute extinction publication", 4814);
  const double partners[3] = { state[1].N, state[0].N, 0. };
  double opacity[3] = { -1., -1., -1. };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_transport_opacities(rates, partners, opacity),
        ghl_error_m1_invalid_state, "dilute transport underflow", 4814);
  M1_TEST_REQUIRE(opacity[0] == -1., "dilute transport publication", 4814);
  rhs[0].E_rad_rhs = -1.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_collision_rhs(
              params, nu, &metric, &rest, state, rates, rhs),
        ghl_error_m1_invalid_state, "dilute collision underflow", 4814);
  M1_TEST_REQUIRE(rhs[0].E_rad_rhs == -1., "dilute collision publication", 4814);
  ghl_abort_if_error(ghl_m1_neutrino_pair_energy_extinction(rates, 0., 1., &extinction));
  M1_TEST_REQUIRE(extinction == 0., "true vacuum extinction", 4814);

  rates[0].inverse_energy = DBL_MIN;
  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_rhs(
        params, nu, &metric, &rest, state, rates, rhs));
  M1_TEST_REQUIRE(
        rhs[0].E_rad_rhs == -DBL_MIN, "subnormal pair opacity times energy", 4814);
  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_radiation_jacobian(
        params, nu, &metric, &rest, state, rates, derivatives, valid));
  for(int col = 0; col < ghl_m1_neutrino_radiation_unknown_count; ++col) {
    M1_TEST_REQUIRE(
          !valid[col], "subnormal pair opacity requires a numerical Jacobian", col);
  }
  // At rest, choosing dt times the subnormal opacity equal to 1/4
  // damps E by exactly the backward-Euler factor 4/5.
  ghl_m1_neutrino_rates effective;
  ghl_m1_pair_emission emission;
  ghl_abort_if_error(
        ghl_m1_pair_make_effective_rates(rates, .5, 1., 1., &effective, &emission));
  const double initial[4] = { 1., 0., 0., 0. };
  double endpoint[4];
  bool fallback;
  ghl_m1_newton_diagnostics diagnostics;
  ghl_abort_if_error(ghl_m1_neutrino_attempt_EF_newton_step_with_predictor(
        params, &metric, &rest, &effective, .5 / DBL_MIN, initial, NULL, &emission,
        endpoint, &diagnostics, &fallback));
  M1_TEST_REQUIRE_CLOSE(
        endpoint[0], .8, 1.e-9, 0., "backward Euler with subnormal extinction", 4814);
  // The pair opacity 2^-1084 is below binary64 range, but kappa*J and kappa*H are
  // normal.
  rates[0].scaled_inverse = rates[1].scaled_inverse = true;
  rates[0].inverse_energy = 0x1p-60;
  state[1].N = 1.0;
  state[0].E = 0x1p80;
  state[0].F[0] = 0x1p79;
  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_rhs(
        params, nu, &metric, &rest, state, rates, rhs));
  M1_TEST_REQUIRE(
        rhs[0].E_rad_rhs == -0x1p-1004 && rhs[0].F_rad_rhs[0] == -0x1p-1005,
        "scaled pair extinction times radiation moments", 4815);

  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_radiation_jacobian(
        params, nu, &metric, &rest, state, rates, derivatives, valid));
  for(int col = 0; col < ghl_m1_neutrino_radiation_unknown_count; ++col) {
    M1_TEST_REQUIRE(!valid[col], "scaled inverse requires a numerical Jacobian", col);
  }

  // The transported mean energy is 2^-200, so the scattering opacity is 2^-1200.
  nu[2].transported_spectrum = true;
  rates[2].kappa_s_energy_squared = rates[2].kappa_s = rates[2].kappa_tr = 0x1p-800;
  state[2]
        = (ghl_m1_neutrino_state){ .E = 0x1p400, .N = 0x1p600, .F = { 0x1p399, 0, 0 } };
  ghl_m1_sources source;
  double number_source;
  ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
        params, &nu[2], &metric, &rest, &state[2], &rates[2], &source, &number_source));
  M1_TEST_REQUIRE(
        source.S[0] == -0x1p-801 && source.S_E == 0.0 && number_source == 0.0,
        "transported elastic scattering in the rest frame", 4816);

  // The same transported spectrum gives a subnormal absorption coefficient.
  // Its products with E and N are both normal.
  make_rates(2, 0x1p-800, 0x1p-800, 0., 0., 1., 0., 0., &rates[2]);
  rates[2].opacities_are_energy_squared = true;
  ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
        params, &nu[2], &metric, &rest, &state[2], &rates[2], &source, &number_source));
  M1_TEST_REQUIRE(
        source.S_E == -0x1p-800 && source.S[0] == -0x1p-801
              && number_source == -0x1p-600,
        "transported absorption times large moments", 4816);

  // A subnormal inverse coefficient times a large partner density gives a normal
  // opacity.
  for(int s = 0; s < 2; ++s) {
    rates[s].dilute_lte = false;
    rates[s].scaled_inverse = false;
    rates[s].inverse_annihilation = true;
  }
  rates[0].inverse_energy = 0x1p-1074;
  const double large_partner[3] = { 0x1p1000, 1., 0. };
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_transport_opacities(rates, large_partner, opacity));
  M1_TEST_REQUIRE(opacity[0] == 0x1p-74, "inverse annihilation transport opacity", 4817);
  rates[0].inverse_energy = 0x1p23;
  rates[0].kappa_tr = DBL_MAX;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_transport_opacities(rates, large_partner, opacity),
        ghl_error_m1_microphysics_failure, "total transport opacity overflow", 4817);
  M1_TEST_REQUIRE(opacity[0] == 0x1p-74, "transport opacity changed on overflow", 4817);
}

static void test_projected_source_overflow(void) {
  const double velocity[3] = { 0 };
  ghl_m1_neutrino_rates rates = { .kappa_tr = DBL_MAX };
  ghl_m1_sources result = { .S_E = -1. };
  for(int i = 0; i < 3; ++i) {
    ghl_m1_comoving moments = { 0 };
    moments.HD[i] = 2.;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_project_EF_sources(
                &moments, velocity, 1., &rates, 0., NULL, &result),
          ghl_error_m1_invalid_state, "unrepresentable momentum source", i);
    M1_TEST_REQUIRE(result.S_E == -1., "partial momentum source", i);
  }
  const ghl_m1_comoving moments = { .Hn = 2. };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_project_EF_sources(
              &moments, velocity, 1., &rates, 0., NULL, &result),
        ghl_error_m1_invalid_state, "unrepresentable energy source", 0);
  rates.kappa_tr = INFINITY;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_project_EF_sources(
              &moments, velocity, 1., &rates, 0., NULL, &result),
        ghl_error_m1_invalid_state, "nonfinite transport opacity", 0);
  M1_TEST_REQUIRE(result.S_E == -1., "partial energy source", 0);
}

int main(void) {
  test_projected_source_overflow();
  ghl_m1_parameters params;
  const ghl_error_codes_t error = ghl_m1_initialize_with_newton_tolerances(
        1.0e-10, 1.0e-10, 1.0e-6, 1.0e-8, 1.0e-10, 40, 1.0e-10, 1.0e-12, &params);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "initialize collision test", 0);
  // Exercise the original root solver, matter probe and fallback columns.
  ghl_m1_parameters legacy = params;
  legacy.comoving_minerbo = false;
  test_trial_state_collision_rhs(&legacy);
  test_pair_range_and_rest_sources(&params);
  test_collision_rejections(&legacy);
  test_pair_energy_extinction_helper();
  test_collision_radiation_jacobian(&legacy);
  test_prepared_source_floors(&params);
  test_collision_jacobian_guards(&legacy);
  test_brems_equilibrium_blocking(&params);
  test_unrepresentable_pair_slopes(&params);
  test_unseeded_spectral_sources(&params);
  test_inelastic_source_range(&params);
  test_log_pair_fallback(&params);
  test_annihilation_derivative_range(&params);
  test_pair_forward_factor_guards(&params);
  test_nonfinite_prepared_lorentz_factor(&params);
  test_pair_blocking_and_dilute_range(&params);
  return 0;
}
