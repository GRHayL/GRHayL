/* Transported grey r^2 closure regression. */
#include "ghl_m1.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.h"
#include "ghl_nrpyleakage_nc_recoil.h"
#include "neutrino_fixture_io.h"
#include <ghl_build_config.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
static int failures;
#define CHECK(condition)                                           \
  do {                                                             \
    if(!(condition)) {                                             \
      fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #condition); \
      ++failures;                                                  \
    }                                                              \
  } while(0)
static ghl_m1_neutrino_rates cold_rates(double mu_e) {
  ghl_m1_neutrino_rates r = { 0 };
  r.species = ghl_m1_neutrino_nue;
  r.lepton_weight = 1.0;
  r.n_eq = r.J_eq = r.mean_energy = 1.0;
  r.spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                .temperature_MeV = 0.1,
                                                .mu_e_MeV = mu_e,
                                                .reaction_shift_MeV = 20.0,
                                                .eta = 500.0,
                                                .target_absorption = 1.0,
                                                .sign = 1,
                                                .use_decay = true };
  return r;
}

static int close_to(double actual, long double expected) {
  return expected > 0.0L && isfinite(actual)
         && fabsl((long double)actual / expected - 1.0L) < 2.e-12L;
}

static ghl_m1_neutrino_rates grey_rates(double ka_n, double ka_e, double k_s) {
  ghl_m1_neutrino_rates r = cold_rates(0.0);
  /* The provider validator enforces the stimulated-emission Kirchhoff
   * products; keep every emissivity consistent with the altered opacities
   * (n_eq == J_eq == mean_energy == 1 here, so the products are exact). */
  r.kappa_a_N = r.kappa_a_N_cc = r.eta_N = r.eta_N_cc = ka_n;
  r.kappa_a_E = r.eta_E = ka_e;
  r.kappa_s = k_s;
  r.kappa_tr = r.kappa_a_E + r.kappa_s;
  return r;
}

static void check_mean_energy_scaling(void) {
  ghl_m1_neutrino_rates r = grey_rates(1.25e-2, 2.5e-2, 1.0e-3);
  ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_m1_neutrino_opacities out = { .kappa_a_N = -7.0 };
  const ghl_m1_neutrino_opacities sentinel = out;

  /* ratio = (J/n)/mean_energy = 2 gives one common r^2 = 4 multiplier on every
   * constituent; kappa_tr is the sum of the scaled energy channels. */
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out)
        == ghl_success);
  CHECK(out.mean_energy_ratio == 2.0);
  CHECK(close_to(out.kappa_a_N, 4.0L * 1.25e-2L));
  CHECK(close_to(out.kappa_a_E, 4.0L * 2.5e-2L));
  CHECK(close_to(out.kappa_s, 4.0L * 1.0e-3L));
  CHECK(close_to(out.kappa_tr, 4.0L * (2.5e-2L + 1.0e-3L)));
  CHECK(close_to(out.absorption_number_factor, 4.0L));
  CHECK(close_to(out.absorption_energy_factor, 4.0L));
  CHECK(close_to(out.scattering_factor, 4.0L));

  /* A zero constituent stays zero with unit factor; the active channels
   * retain their own baselines for multiplication. */
  r.kappa_s = 0.0;
  r.kappa_tr = r.kappa_a_E;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out)
        == ghl_success);
  CHECK(out.kappa_s == 0.0 && out.scattering_factor == 1.0);
  CHECK(close_to(out.kappa_a_N, 4.0L * 1.25e-2L));
  CHECK(close_to(out.kappa_a_E, 4.0L * 2.5e-2L));

  /* The empty spectrum and the exact LTE anchor publish the supplied packet
   * unchanged, avoiding a quotient's rounding error on huge coefficients. */
  r = grey_rates(1.e300, 2.e300, 3.e300);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 0.0, 0.0, &out)
        == ghl_success);
  CHECK(out.kappa_a_N == r.kappa_a_N && out.kappa_a_E == r.kappa_a_E
        && out.kappa_s == r.kappa_s && out.kappa_tr == r.kappa_tr
        && out.mean_energy_ratio == 1.0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, r.J_eq, r.n_eq, &out)
        == ghl_success);
  CHECK(out.kappa_a_N == r.kappa_a_N && out.kappa_a_E == r.kappa_a_E
        && out.kappa_s == r.kappa_s && out.kappa_tr == r.kappa_tr
        && out.mean_energy_ratio == 1.0);

  /* An undefined spectrum mixes zero number with finite energy, or conversely;
   * both reject transactionally. */
  out = sentinel;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 1.0, 0.0, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 0.0, 1.0, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);

  /* A scaled constituent that cannot be represented rejects transactionally;
   * nothing partially scaled is published. */
  r = grey_rates(DBL_MAX / 2.0, 1.0, 1.0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 4.0, 1.0, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);

  /* Individually representable energy opacities can overflow when summed. */
  r = grey_rates(0.0, DBL_MAX / 5.0, DBL_MAX / 5.0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);

  r = grey_rates(1.0, 1.0, 1.0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(NULL, &r, 1.0, 1.0, &out)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 1.0, 1.0, NULL)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, NAN, 1.0, &out)
        == ghl_error_m1_invalid_state);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, DBL_MAX, 0.5, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);

  /* Same energy as LTE with different number still requires scaling. */
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, r.J_eq, 2.0, &out)
        == ghl_success);
  CHECK(out.kappa_s == 0.25 && out.mean_energy_ratio == 0.5);

  /* DBL_MAX itself is an admissible ratio with all coefficients inactive. */
  r = grey_rates(0.0, 0.0, 0.0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, DBL_MAX, 1.0, &out)
        == ghl_success);
  CHECK(out.mean_energy_ratio == DBL_MAX && out.kappa_tr == 0.0);

  /* A finite normal ratio can produce a subnormal opacity. */
  r = grey_rates(0.0, 0.0, DBL_MIN);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 0.5, 1.0, &out)
        == ghl_success);
  CHECK(out.kappa_s == DBL_MIN / 4.0 && out.scattering_factor == 0.25);
  /* A subnormal comoving mean still gives the exact, normal LTE ratio. */
  r = grey_rates(0., 0., 1.);
  r.J_eq = r.mean_energy = DBL_MIN;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, DBL_MIN, 2., &out)
        == ghl_success);
  CHECK(out.mean_energy_ratio == .5 && out.kappa_tr == .25);
  out = sentinel;

#if LDBL_MAX_EXP > DBL_MAX_EXP
  /* A finite wide ratio can still produce an unrepresentable opacity. */
  r = grey_rates(0.0, 0.0, 1.0);
  r.mean_energy = r.J_eq = 4.0;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, DBL_MAX, 0.5, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);
#endif

  /* The multiplier can overflow or underflow while its product with the
   * baseline remains representable. Only the diagnostic factor saturates. */
  r = grey_rates(0.0, 1.e-200, 0.0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 1.e200, 1.0, &out)
        == ghl_success);
  CHECK(close_to(out.kappa_a_E, 1.e200L) && out.absorption_energy_factor == DBL_MAX);
  r = grey_rates(0.0, 1.e200, 0.0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 1.e-200, 1.0, &out)
        == ghl_success);
  CHECK(close_to(out.kappa_a_E, 1.e-200L) && out.absorption_energy_factor == 0.0);
  out = sentinel;

  /* A packet without its LTE mean energy cannot form a finite positive ratio
   * and rejects without touching the output. */
  r = grey_rates(1.0, 1.0, 1.0);
  r.mean_energy = 0.0;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out)
        != ghl_success);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);

  /* Disabling transported scaling returns the stored packet exactly. */
  r = grey_rates(1.0, 1.0, 1.0);
  nu.transported_spectrum = false;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 10.0, 1.0, &out)
        == ghl_success);
  CHECK(out.kappa_a_N == r.kappa_a_N && out.kappa_a_E == r.kappa_a_E
        && out.kappa_s == r.kappa_s && out.kappa_tr == r.kappa_tr
        && out.mean_energy_ratio == 1.0 && out.scattering_factor == 1.0);
}

static ghl_m1_neutrino_rates nc_rates(int species) {
  ghl_m1_neutrino_rates r
        = { .species = species,
            .lepton_weight = species == 0 ? 1 : (species == 1 ? -1 : 0),
            .n_eq = 1,
            .J_eq = 1,
            .mean_energy = 1,
            .kappa_s = 1,
            .kappa_tr = 1,
            .spectral = { .available = true,
                          .temperature_MeV = 10,
                          .eta = species == 2 ? 0 : 2,
                          .sign = species == 0 ? 1 : (species == 1 ? -1 : 0) } };
  return r;
}

static void check_nc_material_mode(void) {
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  const double ratios[] = { .5, 1., 2. };
  for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    ghl_m1_neutrino_rates rates = nc_rates(s);
#if NRPyLeakage_enable_nc_recoil_form_factors
    double material[3][2][2];
    rates.spectral.temperature_MeV = 50.;
    CHECK(NRPyLeakage_compute_nc_recoil_factors(
                rates.spectral.temperature_MeV, rates.spectral.eta, rates.spectral.eta,
                material)
          == ghl_success);
    /* The r=2 case scales the material result even though r*T=100 MeV
     * would exceed the material recoil table's domain. */
    rates.kappa_s = rates.kappa_tr = material[s][1][1];
#endif
    for(size_t j = 0; j < sizeof ratios / sizeof ratios[0]; ++j) {
      const double ratio = ratios[j];
      ghl_m1_neutrino_opacities result;
      CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, ratio, 1., &result)
            == ghl_success);
      CHECK(close_to(result.kappa_s, rates.kappa_s * ratio * ratio));
      CHECK(close_to(result.scattering_factor, ratio * ratio));
    }
  }
}

static void check_nc_implicit_step(void) {
  ghl_m1_parameters p;
  CHECK(ghl_m1_initialize(1e-5, 1e-15, 1, 1e-6, 1e-10, 100, 1e-10, &p) == ghl_success);
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  const ghl_primitive_quantities prim = { .u0 = 1 };
  ghl_m1_neutrino_rates rates = nc_rates(0);
  const ghl_m1_neutrino_state initial = { .E = 2, .N = 1, .F = { .2, 0, 0 } };
  ghl_m1_neutrino_state final;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics diag;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  ghl_m1_neutrino_opacities opacity;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, 2, 1, &opacity)
        == ghl_success);
  const int status = ghl_m1_solve_neutrino_spectral_update(
        &p, &nu, &metric, &prim, &rates, .1, 1, &initial, &final, &exchange, &diag, &nd);
  CHECK(status == ghl_success);
  if(status == ghl_success) {
    CHECK(fabs(final.E - initial.E) < 1e-9 && fabs(final.N - initial.N) < 1e-9);
    CHECK(fabs(final.F[0] - initial.F[0] / (1 + .1 * opacity.kappa_tr)) < 1e-9);
    CHECK(final.F[0] > 0 && final.F[0] < initial.F[0]);
    CHECK(fabs(exchange.dE_rad) < 1e-9 && fabs(exchange.dN_rad_total) < 1e-9);
  }
}

static void check_r2_reference(const char *path) {
  FILE *const file = fopen(path, "rb");
  if(file == NULL) {
    ghl_error("Cannot open transported opacity fixture %s\n", path);
  }
  enum { cases = 9 };
  if(!neutrino_fixture_read_header(file, "GHLTR201", cases)) {
    ghl_error("Invalid transported opacity fixture %s\n", path);
  }
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  for(int row = 0; row < cases; ++row) {
    uint64_t species = ghl_m1_neutrino_species_count;
    double J, n, mean, kn, ke, ks, expected[5];
    double *fields[]
          = { &J,           &n,           &mean,        &kn,          &ke,         &ks,
              &expected[0], &expected[1], &expected[2], &expected[3], &expected[4] };
    if(!neutrino_fixture_read_u64(file, &species)
       || species >= ghl_m1_neutrino_species_count) {
      ghl_error("Invalid species in %s at row %d\n", path, row);
    }
    for(size_t i = 0; i < sizeof fields / sizeof fields[0]; ++i) {
      if(!neutrino_fixture_read_double(file, fields[i]) || !isfinite(*fields[i])) {
        ghl_error("Invalid field in %s at row %d\n", path, row);
      }
    }
    ghl_m1_neutrino_rates rates = nc_rates(species);
    rates.J_eq = rates.mean_energy = mean;
    rates.kappa_a_N = kn;
    rates.kappa_a_E = ke;
    rates.kappa_s = ks;
    rates.kappa_tr = ke + ks;
    rates.eta_N = kn;
    rates.eta_E = ke * rates.J_eq;
    ghl_m1_neutrino_opacities result = { 0 };
    CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, J, n, &result)
          == ghl_success);
    CHECK(close_to(result.mean_energy_ratio, expected[0]));
    CHECK(close_to(result.kappa_a_N, expected[1]));
    CHECK(close_to(result.kappa_a_E, expected[2]));
    CHECK(close_to(result.kappa_s, expected[3]));
    CHECK(close_to(result.kappa_tr, expected[4]));
  }
  CHECK(fgetc(file) == EOF && !ferror(file));
  fclose(file);
}

int main(int argc, char **argv) {
  if(argc > 2) {
    fprintf(stderr, "Usage: %s [reference.bin]\n", argv[0]);
    return 2;
  }
  check_mean_energy_scaling();
  check_nc_material_mode();
  check_nc_implicit_step();
  if(argc == 2) {
    check_r2_reference(argv[1]);
  }
  if(failures) {
    return 1;
  }
  puts("Transported r^2 opacity checks passed");
  return 0;
}
