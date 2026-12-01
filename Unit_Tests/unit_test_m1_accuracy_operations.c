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
  CHECK(ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &p)
        == ghl_success);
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
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &p, nu, &g, &v, states, rates, out)
        == ghl_success);
  /* The relative comoving mean energies are 1 and 1/2. Their product
   * halves the inverse annihilation extinction to 1/4 for each species. */
  CHECK(out[0] == 1.25 && out[1] == 2.25 && out[2] == 3);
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
  nu[1].transported_spectrum = true; /* r^2 requires only the stored grey packet */
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &p, nu, &g, &v, states, rates, out)
        == ghl_success);
  CHECK(out[0] == 1.25 && out[1] == 0.75 && out[2] == 3.0);
  ghl_m1_neutrino_opacities op = { .kappa_s = 19 }, sentinel = op;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(NULL, &rates[1], 2, 1, &op)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu[1], &rates[1], NAN, 1, &op)
        == ghl_error_m1_invalid_state);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu[1], &rates[1], 2, 0, &op)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&op, &sentinel, sizeof op) == 0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu[1], &rates[1], 0, 0, &op)
        == ghl_success);
  CHECK(op.kappa_s == rates[1].kappa_s);
}

static void species_stress_energy(void) {
  ghl_m1_parameters params;
  CHECK(ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &params)
        == ghl_success);
  ghl_metric_quantities metric;
  ghl_initialize_metric(2.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  ghl_primitive_quantities prims = { .u0 = .5 };
  ghl_m1_neutrino_state state[3] = { { .E = 3., .N = NAN }, { .E = 6. }, { .N = 7. } };
  ghl_stress_energy tensor;

  CHECK(ghl_m1_compute_neutrino_species_stress_energy(
              &params, &metric, &prims, state, &tensor)
        == ghl_success);
  /* At rest with zero flux, P^ij = E delta^ij/3 and R^00 = E/alpha^2. */
  for(int mu = 0; mu < 4; ++mu) {
    for(int nu = 0; nu < 4; ++nu) {
      const double expected = mu != nu ? 0. : mu == 0 ? .75 : 1.;
      CHECK(tensor.T4[mu][nu] == expected);
    }
  }
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              &params, &metric, &prims, state, &tensor)
        == ghl_success);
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

int main(void) {
  opacity_failure_transaction();
  state_transport_opacity();
  species_stress_energy();
  if(failures) {
    return 1;
  }
  puts("M1 independent operation accuracy and transactional checks passed");
  return 0;
}
