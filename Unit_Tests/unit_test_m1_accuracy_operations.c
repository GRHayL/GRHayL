#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_kernel.h"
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

static void spectral_failure_transaction(void) {
  ghl_m1_neutrino_spectral_data d = { 0 };
  long double out[2] = { 17, 19 };
  CHECK(ghl_m1_neutrino_spectral_qp_log_averages(NULL, 1, out)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_neutrino_spectral_qp_log_averages(&d, 1, NULL)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_neutrino_spectral_qp_log_averages(&d, 1, out)
        == ghl_error_m1_microphysics_failure);
  d.use_quasiparticle_response = true;
  d.temperature_MeV = 1;
  d.sign = 1;
  /* A finite packet without the required medium must not fabricate an opacity. */
  CHECK(ghl_m1_neutrino_spectral_qp_log_averages(&d, 1, out) != ghl_success);
  CHECK(out[0] == 17 && out[1] == 19);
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
  /* At rest n_com=N. Pair opacity is eta_pair/J_eq * N_partner/n_eq_partner;
   * the two electron species therefore add exactly 1/2 to their scattering. */
  CHECK(out[0] == 1.5 && out[1] == 2.5 && out[2] == 3);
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
  states[1].E = 2;
  nu[1].transported_spectrum = true; /* active scattering with no supplied spectrum */
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &p, nu, &g, &v, states, rates, out)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(out, before, sizeof out) == 0);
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

int main(void) {
  spectral_failure_transaction();
  state_transport_opacity();
  if(failures) {
    return 1;
  }
  puts("M1 independent operation accuracy and transactional checks passed");
  return 0;
}
