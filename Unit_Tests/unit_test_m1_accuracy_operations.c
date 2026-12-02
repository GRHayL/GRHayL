#include "ghl_m1.h"
#include "ghl_m1_stress_energy.h"
#include "ghl_m1_transport.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(c)                                      \
  do {                                                \
    if(!(c)) {                                        \
      fprintf(stderr, "line %d: %s\n", __LINE__, #c); \
      ++failures;                                     \
    }                                                 \
  } while(0)

static void opacity_failure_transaction(void) {
  ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_m1_neutrino_rates r = { .species = ghl_m1_neutrino_nux,
                              .kappa_s_energy_squared = 1,
                              .n_eq = 1,
                              .J_eq = 1,
                              .mean_energy = 1,
                              .kappa_s = 1,
                              .kappa_tr = 1 };
  ghl_m1_neutrino_opacities out = { .kappa_s = 17 }, before = out;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(NULL, &r, 1, 1, &out)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, NULL, 1, 1, &out)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, NAN, 1, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &before, sizeof(out)) == 0);
}

static void state_transport_opacity(void) {
  ghl_m1_parameters p;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &p));
  ghl_metric_quantities g;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &g);
  ghl_primitive_quantities v = { .u0 = 1 };
  ghl_m1_neutrino_parameters nu[3] = { { 0 } };
  ghl_m1_neutrino_state states[3]
        = { { .E = 2, .N = 1 }, { .E = 2, .N = 2 }, { .E = 2, .N = 1 } };
  ghl_m1_neutrino_rates rates[3] = { { 0 } };
  const double weights[3] = { 1, -1, 0 };
  for(int s = 0; s < 3; ++s) {
    rates[s].species = (ghl_m1_neutrino_species_t)s;
    rates[s].lepton_weight = weights[s];
    rates[s].n_eq = 1;
    rates[s].J_eq = 2;
    rates[s].mean_energy = 2;
    rates[s].kappa_s = rates[s].kappa_tr = s + 1;
  }
  rates[0].eta_E_pair[0] = .5;
  rates[1].eta_E_pair[0] = 1;
  double out[3] = { -1, -2, -3 };
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        &p, nu, &g, &v, states, rates, out));
  /* Forward annihilation emission contributes zero energy opacity. */
  CHECK(out[0] == 1. && out[1] == 2. && out[2] == 3.);
  /* Inverse plasmon extinction still scales with the partner density.
   * The two density ratios are 2 and 1 for nue and anue, respectively. */
  const int plasmon = ghl_m1_neutrino_pair_process_plasmon;
  rates[0].eta_E_pair[plasmon] = .5;
  rates[1].eta_E_pair[plasmon] = 1.;
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        &p, nu, &g, &v, states, rates, out));
  CHECK(out[0] == 1.5 && out[1] == 2.5 && out[2] == 3.);
  const double before[3] = { out[0], out[1], out[2] };
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              NULL, nu, &g, &v, states, rates, out)
        == ghl_error_m1_null_pointer);
  rates[2].species = ghl_m1_neutrino_nue;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &p, nu, &g, &v, states, rates, out)
        == ghl_error_m1_microphysics_failure);
  rates[2].species = ghl_m1_neutrino_nux;
  states[1].E = NAN;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &p, nu, &g, &v, states, rates, out)
        != ghl_success);
  CHECK(memcmp(out, before, sizeof out) == 0);
  states[1].E = 2;
  rates[1].kappa_s_energy_squared = rates[1].kappa_s;
  nu[1].transported_spectrum = true;
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        &p, nu, &g, &v, states, rates, out));
  CHECK(out[0] == 1.5 && out[1] == 1. && out[2] == 3.);
  /* Both species must use the same inverse plasmon selection. */
  rates[1].pair_inverse = ghl_pair_inverse_disable_plasmon;
  ghl_m1_neutrino_collision_rhs collision[3] = { { .E_rad_rhs = -1. } };
  const ghl_m1_neutrino_collision_rhs saved_collision[3] = { { .E_rad_rhs = -1. } };
  CHECK(ghl_m1_compute_neutrino_collision_rhs(&p, nu, &g, &v, states, rates, collision)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(collision, saved_collision, sizeof collision) == 0);
  rates[1].pair_inverse = ghl_pair_inverse_default;
  const double invalid_peak[] = { NAN, 1.5 };
  for(size_t i = 0; i < sizeof invalid_peak / sizeof invalid_peak[0]; ++i) {
    nu[1].pair_max_occupation = invalid_peak[i];
    CHECK(ghl_m1_compute_neutrino_collision_rhs(&p, nu, &g, &v, states, rates, collision)
          == ghl_error_m1_invalid_state);
    CHECK(memcmp(collision, saved_collision, sizeof collision) == 0);
  }

  ghl_m1_neutrino_opacities op = { .kappa_s = 19 }, sentinel = op;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(NULL, &rates[1], 2, 1, &op)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu[1], &rates[1], NAN, 1, &op)
        == ghl_error_m1_invalid_state);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu[1], &rates[1], 2, 0, &op)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&op, &sentinel, sizeof op) == 0);
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu[1], &rates[1], 0, 0, &op));
  CHECK(op.kappa_s == rates[1].kappa_s);
}

static void species_stress_energy(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &params));
  ghl_metric_quantities metric;
  ghl_initialize_metric(2.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  ghl_primitive_quantities prims = { .u0 = .5 };
  ghl_m1_neutrino_state state[3] = { { .E = 3., .N = NAN }, { .E = 6. }, { .N = 7. } };
  ghl_stress_energy tensor;

  ghl_abort_if_error(ghl_m1_compute_neutrino_species_stress_energy(
        &params, &metric, &prims, state, &tensor));
  /* At rest with zero flux, P^ij = E delta^ij/3 and R^00 = E/alpha^2. */
  for(int mu = 0; mu < 4; ++mu) {
    for(int nu = 0; nu < 4; ++nu) {
      const double expected = mu != nu ? 0. : mu == 0 ? .75 : 1.;
      CHECK(tensor.T4[mu][nu] == expected);
    }
  }
  ghl_abort_if_error(ghl_m1_compute_neutrino_species_tmunu_lowered(
        &params, &metric, &prims, state, &tensor));
  /* The zero E/F species contributes nothing, and R_00 = alpha^2 sum(E). */
  for(int mu = 0; mu < 4; ++mu) {
    for(int nu = mu; nu < 4; ++nu) {
      const double expected = mu != nu ? 0. : mu == 0 ? 36. : 3.;
      CHECK(tensor.T4[mu][nu] == expected);
    }
  }

  const ghl_stress_energy before = tensor;
  CHECK(ghl_m1_compute_neutrino_species_stress_energy(
              NULL, &metric, &prims, state, &tensor)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              &params, &metric, &prims, NULL, &tensor)
        == ghl_error_m1_null_pointer);
  prims.temperature = NAN;
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              &params, &metric, &prims, state, &tensor)
        == ghl_error_m1_invalid_state);
  prims.temperature = 0.;
  prims.BU[2] = INFINITY;
  CHECK(ghl_m1_compute_neutrino_species_stress_energy(
              &params, &metric, &prims, state, &tensor)
        == ghl_error_m1_invalid_state);
  prims.BU[2] = 0.;
  state[2].F[2] = NAN;
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              &params, &metric, &prims, state, &tensor)
        == ghl_error_m1_invalid_state);
  state[0].E = INFINITY;
  CHECK(ghl_m1_compute_neutrino_species_stress_energy(
              &params, &metric, &prims, state, &tensor)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&tensor, &before, sizeof tensor) == 0);
}

static void pair_number_boundaries(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(ghl_m1_initialize(
        1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &params));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu[2] = { 0 };
  const int plasmon = ghl_m1_neutrino_pair_process_plasmon;
  ghl_m1_neutrino_rates rates[2] = { 0 };
  for(int s = 0; s < 2; ++s) {
    rates[s].species = (ghl_m1_neutrino_species_t)s;
    rates[s].lepton_weight = s == 0 ? 1. : -1.;
    rates[s].n_eq = rates[s].J_eq = rates[s].mean_energy = 1.;
    rates[s].pair_inverse = ghl_pair_inverse_off;
    rates[s].eta_N_pair[plasmon] = .75 * DBL_MAX;
  }
  for(int saturated = 0; saturated < 2; ++saturated) {
    ghl_m1_neutrino_state initial[2] = { { .E = 1., .N = 1. }, { .E = 1., .N = 1. } };
    initial[saturated].N = .75 * DBL_MAX;
    ghl_m1_neutrino_state out[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics solve[2] = { 0 };
    ghl_m1_neutrino_diagnostics diagnostics[2] = { 0 };
    CHECK(ghl_m1_solve_neutrino_pair_source_update(
                &params, nu, &metric, &rest, rates, initial, initial, 1., 1., out,
                exchange, solve, diagnostics) == ghl_error_m1_implicit_terminal_fallback);
    for(int s = 0; s < 2; ++s) {
      CHECK(out[s].E == initial[s].E && out[s].N == initial[s].N);
      CHECK(exchange[s].dN_rad_total == 0. && exchange[s].dE_rad == 0.);
      CHECK(solve[s].terminal_no_update && diagnostics[s].source_terminal_fallbacks == 1);
    }
  }

  for(int s = 0; s < 2; ++s) {
    rates[s].pair_inverse = ghl_pair_inverse_energy_weighted;
    rates[s].eta_N_pair[plasmon] = 0.;
    rates[s].inverse_annihilation
          = (ghl_pair_inverse_material){ .unblocked_number = 1., .temperature = 1. };
    rates[s].annihilation_number_blocking_scale = 1.;
  }
  /* The occupied leg is hotter than LTE, so the inverse coefficient is
   * positive. A vanishing partner population still gives zero pair loss. */
  for(int empty = 0; empty < 2; ++empty) {
    ghl_m1_neutrino_state initial[2] = { { .E = 2., .N = .5 }, { .E = 2., .N = .5 } };
    initial[empty].N = 0.;
    ghl_m1_neutrino_state out[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics solve[2] = { 0 };
    ghl_m1_neutrino_diagnostics diagnostics[2] = { 0 };
    ghl_abort_if_error(ghl_m1_solve_neutrino_pair_source_update(
          &params, nu, &metric, &rest, rates, initial, initial, .25, 1., out,
          exchange, solve, diagnostics));
    for(int s = 0; s < 2; ++s) {
      CHECK(out[s].N == initial[s].N && out[s].E == initial[s].E);
      CHECK(exchange[s].dN_rad_total == 0. && exchange[s].dE_rad == 0.);
    }
  }
}

int main(void) {
  opacity_failure_transaction();
  state_transport_opacity();
  species_stress_energy();
  pair_number_boundaries();
  if(failures) {
    return 1;
  }
  puts("M1 independent operation accuracy and transactional checks passed");
  return 0;
}
