/* Transported grey r^2 closure regression. */
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.h"
#include "ghl_m1.h"
#include "ghl_nrpyleakage_nc_recoil.h"
#include "m1_test_utils.h"
#include "neutrino_fixture_io.h"
#include <float.h>
#include <ghl_build_config.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
static int failures;
#define CHECK(condition) M1_TEST_RECORD_CHECK(failures, condition)
static bool close_to(const double actual, const long double expected) {
  return expected > 0.0L && isfinite(actual)
         && fabsl((long double)actual / expected - 1.0L) < 2.e-12L;
}

static void
check_close_to(const char *quantity, const double actual, const long double expected) {
  if(!close_to(actual, expected)) {
    ghl_warn("%s mismatch: expected %.17Le, got %.17e\n", quantity, expected, actual);
    ++failures;
  }
}

#define CHECK_CLOSE_TO(actual, expected) check_close_to(#actual, actual, expected)

static ghl_m1_neutrino_rates grey_rates(double ka_n, double ka_e, double k_s) {
  ghl_m1_neutrino_rates r = { .species = ghl_m1_neutrino_nue,
                              .lepton_weight = 1.0,
                              .n_eq = 1.0,
                              .J_eq = 1.0,
                              .mean_energy = 1.0,
                              .opacities_are_energy_squared = true };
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
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out));
  CHECK(out.mean_energy_ratio == 2.0);
  CHECK_CLOSE_TO(out.kappa_a_N, 4.0L * 1.25e-2L);
  CHECK_CLOSE_TO(out.kappa_a_E, 4.0L * 2.5e-2L);
  CHECK_CLOSE_TO(out.kappa_s, 4.0L * 1.0e-3L);
  CHECK_CLOSE_TO(out.kappa_tr, 4.0L * (2.5e-2L + 1.0e-3L));
  CHECK_CLOSE_TO(out.absorption_number_factor, 4.0L);
  CHECK_CLOSE_TO(out.absorption_energy_factor, 4.0L);
  CHECK_CLOSE_TO(out.scattering_factor, 4.0L);

  /* A zero constituent stays zero with unit factor; the active channels
   * retain their own baselines for multiplication. */
  r.kappa_s = 0.0;
  r.kappa_tr = r.kappa_a_E;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out));
  CHECK(out.kappa_s == 0.0 && out.scattering_factor == 1.0);
  CHECK_CLOSE_TO(out.kappa_a_N, 4.0L * 1.25e-2L);
  CHECK_CLOSE_TO(out.kappa_a_E, 4.0L * 2.5e-2L);

  /* The empty spectrum and the exact LTE anchor publish the supplied packet
   * unchanged, avoiding a quotient's rounding error on huge coefficients. */
  r = grey_rates(1.e300, 2.e300, 3.e300);
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 0.0, 0.0, &out));
  CHECK(out.kappa_a_N == r.kappa_a_N && out.kappa_a_E == r.kappa_a_E
        && out.kappa_s == r.kappa_s && out.kappa_tr == r.kappa_tr
        && out.mean_energy_ratio == 1.0);
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, r.J_eq, r.n_eq, &out));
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
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, r.J_eq, 2.0, &out));
  CHECK(out.kappa_s == 0.25 && out.mean_energy_ratio == 0.5);

  /* DBL_MAX itself is an admissible ratio with all coefficients inactive. */
  r = grey_rates(0.0, 0.0, 0.0);
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, DBL_MAX, 1.0, &out));
  CHECK(out.mean_energy_ratio == DBL_MAX && out.kappa_tr == 0.0);

  /* A normal comoving mean can produce a subnormal ratio. */
  r.J_eq = r.mean_energy = 2.0;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, DBL_MIN, 1.0, &out));
  CHECK(out.mean_energy_ratio == DBL_MIN / 2.0 && out.kappa_tr == 0.0);

  /* Dividing the smallest positive moment by DBL_MAX rounds to zero in
   * double. A wider type can retain a positive ratio until publication. */
  out = sentinel;
#if LDBL_MIN_EXP == DBL_MIN_EXP && LDBL_MANT_DIG == DBL_MANT_DIG
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(
              &nu, &r, nextafter(0.0, 1.0), DBL_MAX, &out)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(&out, &sentinel, sizeof out));
#elif LDBL_MIN_EXP <= DBL_MIN_EXP - DBL_MANT_DIG - DBL_MAX_EXP - 2
  ghl_abort_if_error(ghl_m1_compute_neutrino_spectral_opacities(
        &nu, &r, nextafter(0.0, 1.0), DBL_MAX, &out));
  CHECK(out.mean_energy_ratio == 0.0 && out.kappa_tr == 0.0);
#endif

  /* A finite normal ratio can produce a subnormal opacity. */
  r = grey_rates(0.0, 0.0, DBL_MIN);
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 0.5, 1.0, &out));
  CHECK(out.kappa_s == DBL_MIN / 4.0 && out.scattering_factor == 0.25);
  /* A subnormal comoving mean still gives the exact, normal LTE ratio. */
  r = grey_rates(0., 0., 1.);
  r.J_eq = r.mean_energy = DBL_MIN;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, DBL_MIN, 2., &out));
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
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 1.e200, 1.0, &out));
  CHECK(close_to(out.kappa_a_E, 1.e200L) && out.absorption_energy_factor == DBL_MAX);
  r = grey_rates(0.0, 1.e200, 0.0);
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 1.e-200, 1.0, &out));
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
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 10.0, 1.0, &out));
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
    /* The material recoil factor is anchored at 50 MeV. */
    rates.kappa_s = rates.kappa_tr = material[s][1][1];
#else
    rates.kappa_s_energy_squared = rates.kappa_s;
#endif
    for(size_t j = 0; j < sizeof ratios / sizeof ratios[0]; ++j) {
      const double ratio = ratios[j];
      ghl_m1_neutrino_opacities result;
      ghl_abort_if_error(
            ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, ratio, 1., &result));
      const double factor
            = NRPyLeakage_enable_nc_recoil_form_factors ? 1.0 : ratio * ratio;
      CHECK_CLOSE_TO(result.kappa_s, rates.kappa_s * factor);
      CHECK_CLOSE_TO(result.scattering_factor, factor);
    }
  }
}

static void check_mixed_opacity(void) {
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_m1_neutrino_rates rates = nc_rates(0);
  ghl_m1_neutrino_opacities opacity;
  /* A caller supplying only a material total has specified no E^2 term. */
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, 2., 1., &opacity));
  CHECK(opacity.kappa_s == rates.kappa_s && opacity.scattering_factor == 1.);

  /* Either constituent can round away in the LTE sum and dominate after dilation. */
  rates.kappa_s_energy_squared = 1.e-200;
  rates.kappa_s_fixed = 1.;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, 1.e100, 1., &opacity));
  CHECK(close_to(opacity.kappa_s, 2.) && close_to(opacity.scattering_factor, 2.));
  rates.kappa_s_energy_squared = 1.;
  rates.kappa_s_fixed = 1.e-150;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, 1.e-100, 1., &opacity));
  CHECK_CLOSE_TO(opacity.kappa_s, 1.e-150L);

  const ghl_m1_neutrino_opacities before = opacity;
  const double bad_fixed[] = { 1., -1., NAN, INFINITY };
  for(size_t i = 0; i < sizeof bad_fixed / sizeof bad_fixed[0]; ++i) {
    rates.kappa_s_fixed = bad_fixed[i];
    CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, 2., 1., &opacity)
          == ghl_error_m1_microphysics_failure);
    CHECK(memcmp(&before, &opacity, sizeof opacity) == 0);
  }
  rates.kappa_s_fixed = 0.;
  rates.opacities_are_energy_squared = true;
  CHECK(ghl_m1_validate_neutrino_rates(&rates, NULL)
        == ghl_error_m1_microphysics_failure);
}

static void check_nc_implicit_step(void) {
  ghl_m1_parameters p;
  ghl_abort_if_error(ghl_m1_initialize(1e-5, 1e-15, 1, 1e-6, 1e-10, 100, 1e-10, &p));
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
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, 2, 1, &opacity));
  ghl_abort_if_error(ghl_m1_solve_neutrino_spectral_update(
        &p, &nu, &metric, &prim, &rates, .1, 1, &initial, &final, &exchange, &diag,
        &nd));
  CHECK(fabs(final.E - initial.E) < 1e-9 && fabs(final.N - initial.N) < 1e-9);
  CHECK(fabs(final.F[0] - initial.F[0] / (1 + .1 * opacity.kappa_tr)) < 1e-9);
  CHECK(final.F[0] > 0 && final.F[0] < initial.F[0]);
  CHECK(fabs(exchange.dE_rad) < 1e-9 && fabs(exchange.dN_rad_total) < 1e-9);
}

static void check_transport_pair_selection(void) {
  ghl_m1_parameters p;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-5, 1.e-15, 1., 1.e-6, 1.e-10, 100, 1.e-10, &p));
  const ghl_m1_neutrino_parameters nu[3] = { 0 };
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_state states[3]
        = { { .E = 1., .N = 1. }, { .E = 1., .N = 1. }, { .E = 1., .N = 1. } };
  ghl_m1_neutrino_rates rates[3] = { nc_rates(0), nc_rates(1), nc_rates(2) };
  double opacity[3];
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        &p, nu, &metric, &rest, states, rates, opacity));
  CHECK(opacity[0] == 1. && opacity[1] == 1. && opacity[2] == 1.);

  /* A mismatched pair selection makes the joint opacity undefined, even
   * when each frozen rate packet is individually valid. */
  rates[1].pair_inverse = ghl_pair_inverse_disable_plasmon;
  const double sentinel[3] = { -1., -2., -3. };
  memcpy(opacity, sentinel, sizeof opacity);
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &p, nu, &metric, &rest, states, rates, opacity)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(opacity, sentinel, sizeof opacity) == 0);
  /* Inelastic scattering needs both moments for a nonvacuum spectrum. */
  rates[1].pair_inverse = ghl_pair_inverse_default;
  rates[1].inelastic_scattering = true;
  ghl_m1_neutrino_state depleted[3];
  memcpy(depleted, states, sizeof depleted);
  depleted[1].N = 0.;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &p, nu, &metric, &rest, depleted, rates, opacity)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(opacity, sentinel, sizeof opacity) == 0);
}

static void check_r2_reference(const char *path) {
  FILE *const file = fopen(path, "rb");
  if(file == NULL) {
    ghl_error("Cannot open transported opacity fixture %s\n", path);
  }
  enum { cases = 9 };
  const unsigned int endpoints = neutrino_fixture_endpoints(file, "GHLTR201", cases);
  if(!endpoints) {
    ghl_error("Invalid transported opacity fixture %s\n", path);
  }
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  double baseline_J = 0.;
  for(unsigned int row = 0; row < cases * endpoints; ++row) {
    uint64_t species = ghl_m1_neutrino_species_count;
    double J, n, mean, kn, ke, ks, expected[5];
    double *fields[]
          = { &J,           &n,           &mean,        &kn,          &ke,         &ks,
              &expected[0], &expected[1], &expected[2], &expected[3], &expected[4] };
    if(!neutrino_fixture_read_u64(file, &species)
       || species >= ghl_m1_neutrino_species_count) {
      ghl_error("Invalid species in %s at row %u\n", path, row);
    }
    for(size_t i = 0; i < sizeof fields / sizeof fields[0]; ++i) {
      if(!neutrino_fixture_read_double(file, fields[i]) || !isfinite(*fields[i])) {
        ghl_error("Invalid field in %s at row %u\n", path, row);
      }
    }
    if(row % endpoints == 0) {
      baseline_J = J;
    }
    else {
      CHECK(J != baseline_J);
    }
    ghl_m1_neutrino_rates rates = nc_rates(species);
    rates.opacities_are_energy_squared = true; /* Analytic E^2 opacity fixture. */
    rates.J_eq = rates.mean_energy = mean;
    rates.kappa_a_N = kn;
    rates.kappa_a_E = ke;
    rates.kappa_s = ks;
    rates.kappa_tr = ke + ks;
    rates.eta_N = kn;
    rates.eta_E = ke * rates.J_eq;
    ghl_m1_neutrino_opacities result = { 0 };
    ghl_abort_if_error(
          ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, J, n, &result));
    CHECK_CLOSE_TO(result.mean_energy_ratio, expected[0]);
    CHECK_CLOSE_TO(result.kappa_a_N, expected[1]);
    CHECK_CLOSE_TO(result.kappa_a_E, expected[2]);
    CHECK_CLOSE_TO(result.kappa_s, expected[3]);
    CHECK_CLOSE_TO(result.kappa_tr, expected[4]);
  }
  CHECK(fgetc(file) == EOF && !ferror(file));
  fclose(file);
}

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

  /* A fixed opacity still requires a physical transported spectrum. */
  const double invalid[][2]
        = { { 1, 0 }, { 0, 1 }, { -1, 1 }, { 1, -1 }, { NAN, 1 }, { 1, INFINITY } };
  for(int fixed = 0; fixed <= 1; ++fixed) {
    r.kappa_s_fixed = fixed;
    r.kappa_s_energy_squared = 1 - fixed;
    for(size_t i = 0; i < sizeof invalid / sizeof *invalid; ++i) {
      CHECK(ghl_m1_compute_neutrino_spectral_opacities(
                  &nu, &r, invalid[i][0], invalid[i][1], &out)
            == ghl_error_m1_invalid_state);
      CHECK(memcmp(&out, &before, sizeof out) == 0);
    }
  }
}

static void check_opacity_boundaries(void) {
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
}

int main(int argc, char **argv) {
  if(argc > 2) {
    fprintf(stderr, "Usage: %s [reference.bin]\n", argv[0]);
    return 2;
  }
  opacity_failure_transaction();
  check_opacity_boundaries();
  check_mean_energy_scaling();
  check_nc_material_mode();
  check_mixed_opacity();
  check_nc_implicit_step();
  check_transport_pair_selection();
  if(argc == 2) {
    check_r2_reference(argv[1]);
  }
  if(failures) {
    return 1;
  }
  puts("Transported r^2 opacity checks passed");
  return 0;
}
