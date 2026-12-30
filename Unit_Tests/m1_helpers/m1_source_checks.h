#ifndef M1_SOURCE_CHECKS_H_
#define M1_SOURCE_CHECKS_H_

#include "m1_neutrino_helpers.h"
enum { SOURCE_RANDOM_CASES = 96, PAIR_RANDOM_CASES = 24 };

void check_source_arithmetic(void);
void check_source_limits(const ghl_m1_parameters *m1_params);
void check_pair_limits(const ghl_m1_parameters *m1_params);
void check_source_api(const ghl_m1_parameters *m1_params, m1_test_rng rng);
void check_pair_conservation(const ghl_m1_parameters *m1_params, m1_test_rng *rng);
void check_implicit_solver(const ghl_m1_parameters *m1_params, m1_test_rng *rng);
void check_pair_solver(const ghl_m1_parameters *m1_params, m1_test_rng *rng);
#if defined(__linux__)
void check_source_faults(const ghl_m1_parameters *m1_params);
#endif
void make_pair_oracle_rates(
      ghl_m1_neutrino_rates rates[2],
      const double n_eq[2],
      const double mean_energy[2],
      const double eta_N_pair[3],
      const double eta_E_pair[2][3]);
void test_direct_neutrino_validation_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng);
void require_zero_exchange(
      const ghl_m1_neutrino_exchange *restrict exchange,
      const char *restrict operation,
      const int case_index);
void require_state_finite_and_admissible(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_state *restrict state,
      const int case_index);
void require_exchange_contract(
      const ghl_m1_neutrino_state *restrict state_transport,
      const ghl_m1_neutrino_state *restrict state_out,
      const ghl_m1_neutrino_exchange *restrict exchange,
      const ghl_metric_quantities *restrict metric,
      const double n_b_cons,
      const int case_index);
ghl_m1_neutrino_source_options branched_options(void);

#endif
