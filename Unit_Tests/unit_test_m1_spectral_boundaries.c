/* Public transported-opacity range and transactional boundaries. */
#include "ghl_m1.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
static int failures;
#define CHECK(x)                                      \
  do {                                                \
    if(!(x)) {                                        \
      fprintf(stderr, "line %d: %s\n", __LINE__, #x); \
      ++failures;                                     \
    }                                                 \
  } while(0)
int main(void) {
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_m1_neutrino_rates r = { .species = ghl_m1_neutrino_nux,
                              .opacities_are_energy_squared = true,
                              .n_eq = 1,
                              .J_eq = 3,
                              .mean_energy = 3,
                              .kappa_s = .4,
                              .kappa_tr = .4 };
  ghl_m1_neutrino_opacities out = { .kappa_a_N = -7 };
  const ghl_m1_neutrino_opacities sentinel = out;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, DBL_MAX, DBL_MIN, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);
  /* A tiny final opacity may round to zero; no physical floor is imposed. */
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, DBL_MIN, DBL_MAX, &out));
  CHECK(out.kappa_s == 0.0 && out.kappa_tr == 0.0);
  /* Stored grey coefficients suffice; no spectral weights are required. */
  ghl_abort_if_error(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 6, 1, &out));
  CHECK(fabs(out.kappa_s / 1.6 - 1.0) < 2.e-12);
  r.kappa_s = r.kappa_tr = DBL_MAX / 4;
  out = sentinel;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 12, 1, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 0, 1, &out)
        == ghl_error_m1_invalid_state);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 1, 0, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, NULL, 1., 1., &out)
        == ghl_error_m1_null_pointer);
  const double invalid_moments[][2]
        = { { -1., 1. }, { 1., -1. }, { NAN, 1. }, { 1., INFINITY } };
  for(size_t i = 0; i < sizeof invalid_moments / sizeof invalid_moments[0]; ++i) {
    CHECK(ghl_m1_compute_neutrino_spectral_opacities(
                &nu, &r, invalid_moments[i][0], invalid_moments[i][1], &out)
          == ghl_error_m1_invalid_state);
  }
  r.n_eq = r.J_eq = r.mean_energy = 1.;
  r.eta_E = r.kappa_a_E = r.kappa_s = DBL_MAX * .1875;
  r.kappa_tr = r.kappa_a_E + r.kappa_s;
  /* Each scaled constituent fits, while their sum exceeds DBL_MAX. */
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2., 1., &out)
        == ghl_error_m1_invalid_state);
  r.eta_E = r.kappa_a_E = r.kappa_tr = DBL_MAX / 2.;
  r.kappa_s = 0.;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2., 1., &out)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(&out, &sentinel, sizeof out));
  return failures ? 1 : 0;
}
