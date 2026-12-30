#ifndef M1_NEUTRINO_HELPERS_H_
#define M1_NEUTRINO_HELPERS_H_

#include "../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
#include "../m1_test_utils.h"

static inline void m1_test_densitize(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_state *restrict state,
      double U[4]) {
  U[0] = state->E * metric->sqrt_detgamma;
  for(int direction = 0; direction < 3; ++direction) {
    U[direction + 1] = state->F[direction] * metric->sqrt_detgamma;
  }
}

static inline ghl_error_codes_t m1_test_implicit_base(
      const ghl_metric_quantities *metric,
      const ghl_m1_neutrino_parameters *nu_params,
      const ghl_m1_neutrino_state *state,
      double base[4]) {
  if(metric == NULL || state == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(metric->sqrt_detgamma) || metric->sqrt_detgamma <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }
  if(nu_params == NULL) {
    return ghl_error_m1_null_pointer;
  }
  m1_test_densitize(metric, state, base);
  return ghl_success;
}

static inline ghl_error_codes_t m1_test_implicit_residual(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in,
      const double dt,
      const double U[4],
      double residual[4]) {
  double U_base[4];
  const ghl_error_codes_t error
        = m1_test_implicit_base(metric, nu_params, state_in, U_base);
  if(error != ghl_success) {
    return error;
  }
  return ghl_m1_neutrino_compute_implicit_residual_with_base(
        m1_params, metric, prims_frozen, rates, dt, U_base, U, residual);
}

static inline ghl_error_codes_t m1_test_implicit_jacobian(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in,
      const double dt,
      const double U[4],
      const double residual_0[4],
      double jacobian[4][4]) {
  double U_base[4];
  const ghl_error_codes_t error
        = m1_test_implicit_base(metric, nu_params, state_in, U_base);
  if(error != ghl_success) {
    return error;
  }
  return ghl_m1_neutrino_compute_implicit_jacobian_with_base(
        m1_params, metric, prims_frozen, rates, dt, U_base, U, residual_0, jacobian);
}

static inline bool m1_test_implicit_jacobian_analytic(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U[4],
      double jacobian[4][4]) {
  return ghl_m1_neutrino_compute_implicit_jacobian_analytic_with_closure(
        context, dt, U, NULL, jacobian);
}

static inline ghl_error_codes_t m1_test_neutrino_build_current_from_moments(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_comoving *restrict comoving,
      const double V_con[3],
      const double W,
      ghl_m1_neutrino_current *restrict current) {
  return ghl_m1_neutrino_build_current_with_pressure(
        NULL, metric, nu_params, state, comoving, NULL, V_con, W, current);
}

static inline void make_metric(
      m1_test_rng *restrict rng,
      const double lapse,
      ghl_metric_quantities *restrict metric) {
  // Powers of two keep the diagonal inverse and unit determinant exact while
  // still varying the spatial geometry and all direction components.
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

static inline void make_primitives(ghl_primitive_quantities *restrict prims) {
  *prims = (ghl_primitive_quantities){ 0 };
  prims->rho = 1.0;
  prims->press = 0.1;
  prims->eps = 0.1;
  prims->Y_e = 0.5;
  prims->temperature = 1.0;
  prims->entropy = 1.0;
}

static inline void make_state(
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

static inline void
make_neutrino_parameters(ghl_m1_neutrino_parameters *restrict nu_params) {
  *nu_params = (ghl_m1_neutrino_parameters){ .N_floor = 1.0e-12,
                                             .J_floor = 1.0e-14,
                                             .Gamma_N_floor = 1.0e-12 };
}

static inline void make_rates(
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
  if(species == ghl_m1_neutrino_nue || species == ghl_m1_neutrino_anue) {
    rates->lepton_weight = species == ghl_m1_neutrino_nue ? 1.0 : -1.0;
    rates->kappa_a_N_cc = kappa_a_N;
    rates->eta_N_cc = rates->eta_N;
  }
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    rates->eta_N_pair[process] = pair_number;
    rates->eta_E_pair[process] = pair_energy;
  }
}

#endif // M1_NEUTRINO_HELPERS_H_
