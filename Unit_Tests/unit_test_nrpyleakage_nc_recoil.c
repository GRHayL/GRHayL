#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil_private.h"
#include "ghl_build_config.h"
#include "ghl_unit_tests.h"
#include "neutrino_fixture_io.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static void expect_recoil_status(
      const double T,
      const double eta_nue,
      const double eta_anue,
      double factors[3][2][2],
      const ghl_error_codes_t expected) {
  const ghl_error_codes_t status
        = NRPyLeakage_compute_nc_recoil_factors(T, eta_nue, eta_anue, factors);
  if(status != expected) {
    ghl_error(
          "NC recoil status at T=%.17g, eta_nue=%.17g, eta_anue=%.17g: expected %d, got "
          "%d\n",
          T, eta_nue, eta_anue, (int)expected, (int)status);
  }
}

static void expect_blocking(
      const double T,
      const double eta_nue,
      const double eta_anue,
      double f[3][2][2],
      const double before[3][2][2]) {
  expect_recoil_status(T, eta_nue, eta_anue, f, ghl_error_nrpyleakage_blocking);
  if(f != NULL && memcmp(before, f, sizeof(double[3][2][2])) != 0) {
    ghl_error(
          "Rejected NC recoil input changed factors at T=%.17g, eta_nue=%.17g, "
          "eta_anue=%.17g\n",
          T, eta_nue, eta_anue);
  }
}

#if NRPyLeakage_enable_nc_recoil_form_factors
static void check_reference(const char *path) {
  /*
   * Independent invariant A/B/C cross section with Sachs form factors,
   * angular integration, and FD quadrature split at the Fermi edge.
   */
  enum { cases = 5 };
  const double tolerance = 3.836e-5;
  FILE *fixture = fopen_with_check(path, "rb");
  const unsigned int endpoints = neutrino_fixture_endpoints(fixture, "GHLNCR01", cases);
  if(!endpoints) {
    ghl_error("Invalid NC recoil fixture header in %s\n", path);
  }

  double max_relerr = 0.0;
  double baseline_T = 0.;
  for(unsigned int row = 1; row <= cases * endpoints; ++row) {
    double T = NAN, nue = NAN, anue = NAN;
    if(!neutrino_fixture_read_double(fixture, &T)
       || !neutrino_fixture_read_double(fixture, &nue)
       || !neutrino_fixture_read_double(fixture, &anue)) {
      ghl_error("Incomplete NC recoil fixture %s row %u\n", path, row);
    }
    if((row - 1) % endpoints == 0) {
      baseline_T = T;
    }
    else if(T == baseline_T) {
      ghl_error("Repeated recoil temperature in %s at row %u\n", path, row);
    }
    double f[3][2][2];
    expect_recoil_status(T, nue, anue, f, ghl_success);
    for(int s = 0; s < 3; ++s) {
      for(int m = 0; m < 2; ++m) {
        for(int t = 0; t < 2; ++t) {
          double expected;
          if(!neutrino_fixture_read_double(fixture, &expected)) {
            ghl_error(
                  "NC recoil fixture %s row %u: missing factor [%d][%d][%d]\n", path,
                  row, s, m, t);
          }
          if(!(isfinite(expected) && expected > 0.0)) {
            ghl_error(
                  "NC recoil fixture %s row %u: factor [%d][%d][%d] must be finite and "
                  "positive, got %.17g\n",
                  path, row, s, m, t, expected);
          }
          const double actual = f[s][m][t];
          const double error = fabs(actual / expected - 1.0);
          if(!(isfinite(actual) && error <= tolerance)) {
            ghl_error(
                  "NC recoil fixture %s row %u, T=%.17g, eta_nue=%.17g, "
                  "eta_anue=%.17g: factor [%d][%d][%d] expected %.17g, got %.17g "
                  "(relative error %.9g, limit %.9g)\n",
                  path, row, T, nue, anue, s, m, t, expected, actual, error, tolerance);
          }
          max_relerr = fmax(max_relerr, error);
        }
      }
    }
  }
  if(fgetc(fixture) != EOF || ferror(fixture)) {
    ghl_error("Unexpected data after the NC recoil cases in %s\n", path);
  }
  fclose(fixture);
  ghl_info(
        "Momentum-dependent NC recoil maximum witness error: %.6g%%\n",
        100 * max_relerr);
}
#endif

int main(int argc, char **argv) {
#if NRPyLeakage_enable_nc_recoil_form_factors
  if(argc > 2) {
    fprintf(stderr, "Usage: %s [FIXTURE.bin]\n", argv[0]);
    return 2;
  }
#else
  if(argc != 1) {
    fprintf(stderr, "%s: fixture replay requires NC recoil form factors\n", argv[0]);
    return 2;
  }
#endif
  double f[3][2][2], before[3][2][2];
  for(int s = 0; s < 3; s++) {
    for(int m = 0; m < 2; m++) {
      for(int t = 0; t < 2; t++) {
        f[s][m][t] = 123.;
      }
    }
  }
  memcpy(before, f, sizeof f);

#if NRPyLeakage_enable_nc_recoil_form_factors
  double f_repeat[3][2][2];
  /*
   * The StellarCollapse log-temperature coordinate and the decimal knot
   * denote the same material state. A neighboring colder value is invalid.
   */
  const double eos_knot = exp(-2.0 * log(10.0));
  const double eta = 47.31711077087367;
  if(nrpyl_nc_recoil_factors_extended(.01, -eta, eta, f) != ghl_success
     || nrpyl_nc_recoil_factors_extended(eos_knot, -eta, eta, f_repeat) != ghl_success
     || memcmp(f, f_repeat, sizeof f) != 0
     || nrpyl_nc_recoil_factors_extended(nextafter(eos_knot, 0.), -eta, eta, f_repeat)
              != ghl_error_nrpyleakage_blocking
     || memcmp(f, f_repeat, sizeof f) != 0) {
    ghl_error("Invalid material recoil at the StellarCollapse cold knot\n");
  }
  /*
   * Both calls use the cold table at the shared temperature knot. Moving
   * one flavor across the extended stencil must only affect that flavor.
   */
  if(nrpyl_nc_recoil_factors_extended(.1, 5., 43., f) != ghl_success
     || nrpyl_nc_recoil_factors_extended(.1, 5., 41., f_repeat) != ghl_success
     || !memcmp(f[1], f_repeat[1], sizeof f[1]) || memcmp(f[0], f_repeat[0], sizeof f[0])
     || memcmp(f[2], f_repeat[2], sizeof f[2])) {
    ghl_error("Extended recoil stencil changed the interior partner at T=0.1 MeV\n");
  }
  /* Interior valid state: finite, positive, sign-ordered factors. */
  expect_recoil_status(10., 0., 0., f, ghl_success);
  for(int m = 0; m < 2; m++) {
    for(int t = 0; t < 2; t++) {
      if(!(isfinite(f[0][m][t]) && f[1][m][t] > 0.0)) {
        ghl_error(
              "Invalid NC recoil factors for moment %d, target %d: nue=%.17g, "
              "anue=%.17g\n",
              m, t, f[0][m][t], f[1][m][t]);
      }
      if(!(f[0][m][t] > f[1][m][t])) {
        ghl_error(
              "NC recoil nue factor must exceed anue for moment %d, target %d: %.17g vs "
              "%.17g\n",
              m, t, f[0][m][t], f[1][m][t]);
      }
      /* Heavy eta=0 group is the arithmetic neutrino/antineutrino mean. */
      const double expected = 0.5 * (f[0][m][t] + f[1][m][t]);
      const double tolerance = 1e-14;
      if(!(fabs(f[2][m][t] - expected) < tolerance)) {
        ghl_error(
              "Heavy NC recoil factor for moment %d, target %d: expected %.17g, got "
              "%.17g, tolerance %.17g\n",
              m, t, expected, f[2][m][t], tolerance);
      }
    }
  }
  if(f[0][0][0] == f[0][1][0] || f[0][0][1] == f[0][1][1]) {
    ghl_error(
          "NC recoil number and energy factors must differ (proton: %.17g, %.17g; "
          "neutron: %.17g, %.17g)\n",
          f[0][0][0], f[0][1][0], f[0][0][1], f[0][1][1]);
  }
  if(f[0][0][0] == f[0][0][1] || f[0][1][0] == f[0][1][1]) {
    ghl_error(
          "NC recoil proton and neutron factors must differ (number: %.17g, %.17g; "
          "energy: %.17g, %.17g)\n",
          f[0][0][0], f[0][0][1], f[0][1][0], f[0][1][1]);
  }

  /* Accepted endpoints and opposite corners. */
  expect_recoil_status(.1, -40., 40., f, ghl_success);
  expect_recoil_status(50., 40., -40., f, ghl_success);
  expect_recoil_status(50., -40., 40., f, ghl_success);
  expect_recoil_status(.1, 40., -40., f, ghl_success);

  if(argc == 2) {
    check_reference(argv[1]);
  }
  /* Bounded direct interpolation: repeated identical calls are required to
     be bit-identical (no adaptive quadrature state at runtime). */
  expect_recoil_status(
        36.04236612423494, 36.851742264769186, 36.851742264769186, f_repeat,
        ghl_success);
  expect_recoil_status(
        36.04236612423494, 36.851742264769186, 36.851742264769186, f, ghl_success);
  if(memcmp(f, f_repeat, sizeof f) != 0) {
    ghl_error(
          "Recomputing NC recoil factors for the same state changed their bit "
          "patterns\n");
  }

  memcpy(f, before, sizeof f);
  /* Out-of-domain just outside bounds and at +-10^3, NaN/Inf, all
     transactional with unchanged output. */
  const double bad[11][3]
        = { { .099, 0, 0 }, { 50.01, 0, 0 },    { 1, -40.01, 0 },  { 1, 0, 40.01 },
            { 1e3, 0, 0 },  { -1e3, 0, 0 },     { 1, -1e3, 1e3 },  { 1, 1e3, -1e3 },
            { NAN, 0, 0 },  { 1, INFINITY, 0 }, { 1, 103., -103. } };
  for(int k = 0; k < 11; k++) {
    expect_blocking(bad[k][0], bad[k][1], bad[k][2], f, before);
  }
#else
  /* Disabled build: always blocking, output untouched. */
  expect_blocking(10., 0., 0., f, before);
  expect_blocking(50., 40., -40., f, before);
  expect_blocking(1e3, 1e3, 1e3, f, before);
  expect_blocking(NAN, 0., 0., f, before);
#endif

  expect_blocking(1., 0., 0., NULL, before);
  puts("NC recoil API: bounds, endpoints, signs, heavy symmetry, separate "
       "N/E and targets, transactional errors passed.");
  return 0;
}
