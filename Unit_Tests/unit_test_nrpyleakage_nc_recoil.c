#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil_private.h"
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
      double before[3][2][2]) {
  expect_recoil_status(T, eta_nue, eta_anue, f, ghl_error_nrpyleakage_blocking);
  if(f != NULL && memcmp(before, f, sizeof(double[3][2][2])) != 0) {
    ghl_error(
          "Rejected NC recoil input changed factors at T=%.17g, eta_nue=%.17g, "
          "eta_anue=%.17g\n",
          T, eta_nue, eta_anue);
  }
}

#if NRPyLeakage_enable_nc_recoil_form_factors
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil_cold_table.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil_form_factors_table.h"

/*
 * Integrate the invariant A, B, C cross section with Sachs form factors
 * independently of the tabulated angular kernel. Use eight-point Gauss-
 * Legendre quadrature in cos(theta) and on intervals of width two in E/T.
 * sign = 0 averages the neutrino and antineutrino cross sections.
 */
static void
recoil_reference(double T, double eta, int sign, int target, double factors[2]) {
  const double nodes[] = { -.9602898564975363, -.7966664774136267, -.5255324099163290,
                           -.1834346424956498, .1834346424956498,  .5255324099163290,
                           .7966664774136267,  .9602898564975363 };
  const double weights[]
        = { .1012285362903763, .2223810344533745, .3137066458778873, .3626837833783620,
            .3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763 };
  const double vp = target == 0 ? .04 : -.5;
  const double vn = target == 0 ? -.5 : .04;
  const double ga = target == 0 ? .625 : -.625;
  const double static_integral = (4. / 3.) * (vp * vp + 5. * ga * ga);
  double numerator[2] = { 0 }, denominator[2] = { 0 };
  for(double center = 1.; center < fmax(eta, 0.) + 64.; center += 2.) {
    for(int i = 0; i < 8; ++i) {
      const double x = center + nodes[i];
      const double e = T * x / 939.;
      double integral = 0.;
      for(int j = 0; j < 8; ++j) {
        const double z = 1. - nodes[j];
        const double r = 1. / (1. + e * z);
        const double tau = .5 * e * e * r * z;
        const double dipole = 1. / pow(1. + 4.97 * tau, 2);
        const double ge = (vp + vn * 1.913 * tau / (1. + 5.6 * tau)) * dipole;
        const double gm = (vp * 2.793 - vn * 1.913) * dipole;
        const double fa = ga / pow(1. + 3.53 * tau, 2);
        const double A = 4. * tau * ((1. + tau) * fa * fa - ge * ge + tau * gm * gm);
        const double B = 4. * tau * fa * gm;
        const double C = .25 * (fa * fa + (ge * ge + tau * gm * gm) / (1. + tau));
        const double su = 4. * (e - tau);
        integral
              += weights[j] * z * r * r * (A + su * (sign * B + su * C)) / (2. * e * e);
      }
      // Cancel exp(eta) in both integrals for a dilute species.
      double weight
            = weights[i] * pow(x, 4)
              * (eta < 0. ? exp(-x) / (1. + exp(eta - x)) : 1. / (1. + exp(x - eta)));
      for(int m = 0; m < 2; ++m) {
        numerator[m] += weight * integral;
        denominator[m] += weight * static_integral;
        weight *= x;
      }
    }
  }
  for(int m = 0; m < 2; ++m) {
    factors[m] = numerator[m] / denominator[m];
  }
}

static void check_prepared_recoil(void) {
  // Sample both sides of changes in the temperature and degeneracy grids.
  const double points[][2] = { { exp(-2. * log(10.)), 41. },
                               { .05, 41.9 },
                               { .05, 42.1 },
                               { .05, 47.3 },
                               { .05, 47.4 },
                               { .05, 80. },
                               { .01, 2400. },
                               { .099, 60. },
                               { .101, 60. },
                               { .15, 39.9 },
                               { .15, 40.1 },
                               { .15, 50. },
                               { .15, 76.3 },
                               { .15, 76.4 },
                               { .15, 85. },
                               { .15, 94.6 },
                               { .15, 94.7 },
                               { .15, 100. },
                               { .208, 90. },
                               { .210, 90. },
                               { .22, 90. },
                               { .226, 90. },
                               { .227, 90. },
                               { .13, 115.9 },
                               { .13, 116.1 },
                               { .13, 130. },
                               { .333, 50. },
                               { .334, 50. },
                               { .4, 50. },
                               { .226, 115. },
                               { .227, 110. },
                               { .334, 74. },
                               { .25, 105. },
                               { .333, 76. },
                               { .099, 250. },
                               { .1, 250. },
                               { .1, 262.5 },
                               { .100001, 250. },
                               { .100001, 246.6 },
                               { .616, 40.01 } };
  double factors[3][2][2];
  // At the shared 0.1 MeV knot, in-range degeneracies use the same interpolation stencil
  // as the public warm table.
  double warm[3][2][2];
  ghl_abort_if_error(NRPyLeakage_compute_nc_recoil_factors(.1, 5., -5., warm));
  ghl_abort_if_error(nrpyl_nc_recoil_prepared(.1, 5., factors));
  if(memcmp(warm, factors, sizeof warm) != 0) {
    ghl_error("Prepared recoil differs at the shared warm-table knot\n");
  }
  double invalid[3][2][2];
  memcpy(invalid, warm, sizeof invalid);
  invalid[0][0][0] = 0.;
  if(nrpyl_nc_publish_factors(invalid, factors) != ghl_error_nrpyleakage_blocking) {
    ghl_error("Accepted zero recoil factor\n");
  }
  invalid[0][0][0] = INFINITY;
  if(nrpyl_nc_publish_factors(invalid, factors) != ghl_error_nrpyleakage_blocking) {
    ghl_error("Accepted infinite recoil factor\n");
  }
  for(size_t i = 0; i < sizeof points / sizeof *points; ++i) {
    const double T = points[i][0];
    // Heavy-lepton degeneracy is zero for both directions.
    double expected[3][2][2];
    for(int t = 0; t < 2; ++t) {
      recoil_reference(T, 0., 0, t, expected[2][t]);
    }
    for(int direction = -1; direction <= 1; direction += 2) {
      const double eta = direction * points[i][1];
      ghl_abort_if_error(nrpyl_nc_recoil_prepared(T, eta, factors));
      for(int s = 0; s < 3; ++s) {
        const int sign = s == 0 ? 1 : s == 1 ? -1 : 0;
        for(int t = 0; t < 2; ++t) {
          if(sign != 0) {
            recoil_reference(T, sign * eta, sign, t, expected[s][t]);
          }
          for(int m = 0; m < 2; ++m) {
            const double actual = factors[s][m][t];
            if(!(fabs(actual / expected[s][t][m] - 1.) <= 3.836e-5)) {
              ghl_error(
                    "Prepared recoil at T=%g eta=%g, factor [%d][%d][%d] "
                    "expected %.17g, got %.17g\n",
                    T, eta, s, m, t, expected[s][t][m], actual);
            }
          }
        }
      }
    }
  }
  const double outside[][2]
        = { { .25, 105.01 }, { .1, 262.51 }, { .15, 200. }, { .15, 250. }, { 1., 50. } };
  for(size_t i = 0; i < sizeof outside / sizeof *outside; ++i) {
    if(nrpyl_nc_recoil_prepared(outside[i][0], outside[i][1], factors)
       != ghl_error_nrpyleakage_blocking) {
      ghl_error(
            "Accepted prepared recoil at T=%g eta=%g\n", outside[i][0], outside[i][1]);
    }
  }
  if(nrpyl_nc_recoil_factors_extended(.15, 41., 0., factors)
           != ghl_error_nrpyleakage_blocking
     || nrpyl_nc_recoil_factors_extended(.15, 0., -41., factors)
              != ghl_error_nrpyleakage_blocking) {
    ghl_error("Prepared recoil changed the ordinary leakage domain\n");
  }
}

static void check_stencil_bounds(
      const size_t n_T,
      const size_t n_eta,
      const float table[n_T][n_eta][2][2][2]) {
  /*
   * One-sided cubic weights have negative mass x(1-x)(3-x)/2 for
   * x in [0,1], with maximum 0.315566. Centered weights reach 1/8.
   * Use 0.376 to allow roundoff at the grid endpoints. The product
   * stencil has negative mass at most ((1 + 2 * 0.376)^2 - 1)/2.
   */
  const double side_mass = 1.0 + 2.0 * 0.376;
  const double negative_mass = (side_mass * side_mass - 1.0) / 2.0;
  for(size_t i = 0; i + 3 < n_T; ++i) {
    for(size_t j = 0; j + 3 < n_eta; ++j) {
      for(int target = 0; target < 2; ++target) {
        for(int sign = 0; sign < 2; ++sign) {
          for(int moment = 0; moment < 2; ++moment) {
            double lo = INFINITY, hi = -INFINITY;
            for(size_t u = i; u < i + 4; ++u) {
              for(size_t v = j; v < j + 4; ++v) {
                const double value = table[u][v][target][sign][moment];
                if(!isfinite(value) || value <= 0.0 || value > 2.0) {
                  ghl_error("Invalid recoil table factor at [%zu][%zu]\n", u, v);
                }
                lo = fmin(lo, value);
                hi = fmax(hi, value);
              }
            }
            if(lo - negative_mass * (hi - lo) <= 1e-12) {
              ghl_error("Recoil stencil can lose positivity at [%zu][%zu]\n", i, j);
            }
          }
        }
      }
    }
  }
}

/**
 * Check all species, moments and targets against independent angular and
 * Fermi-Dirac quadrature. Cold pairs can vary degeneracy at fixed temperature.
 */
static void check_reference(
      const char *path,
      const unsigned int cases,
      const bool cold) {
  const double tolerance = 3.836e-5;
  FILE *files[2];
  open_neutrino_pair(path, cases, files);

  double max_relerr = 0.0;
  double baseline_T = 0., baseline_nue = 0., baseline_anue = 0.;
  for(unsigned int row = 1; row <= cases * 2; ++row) {
    FILE *fixture = files[(row - 1) % 2];
    double T = NAN, nue = NAN, anue = NAN;
    if(!neutrino_fixture_read_double(fixture, &T)
       || !neutrino_fixture_read_double(fixture, &nue)
       || !neutrino_fixture_read_double(fixture, &anue)) {
      ghl_error("Incomplete NC recoil reference %s row %u\n", path, row);
    }
    if((row - 1) % 2 == 0) {
      baseline_T = T;
      baseline_nue = nue;
      baseline_anue = anue;
    }
    else if(
          T == baseline_T && (!cold || (nue == baseline_nue && anue == baseline_anue))) {
      ghl_error("Repeated recoil input in %s at row %u\n", path, row);
    }
    double f[3][2][2];
    if(cold) {
      ghl_abort_if_error(nrpyl_nc_recoil_factors_extended(T, nue, anue, f));
    }
    else {
      expect_recoil_status(T, nue, anue, f, ghl_success);
    }
    for(int s = 0; s < 3; ++s) {
      for(int m = 0; m < 2; ++m) {
        for(int t = 0; t < 2; ++t) {
          double expected;
          if(!neutrino_fixture_read_double(fixture, &expected)) {
            ghl_error(
                  "NC recoil reference %s row %u: missing factor [%d][%d][%d]\n", path,
                  row, s, m, t);
          }
          if(!(isfinite(expected) && expected > 0.0)) {
            ghl_error(
                  "NC recoil reference %s row %u: factor [%d][%d][%d] must be "
                  "finite and positive, got %.17g\n",
                  path, row, s, m, t, expected);
          }
          const double actual = f[s][m][t];
          const double error = fabs(actual / expected - 1.0);
          if(!(isfinite(actual) && error <= tolerance)) {
            ghl_error(
                  "NC recoil reference %s row %u, T=%.17g, eta_nue=%.17g, "
                  "eta_anue=%.17g: factor [%d][%d][%d] expected %.17g, got %.17g "
                  "(relative error %.9g, limit %.9g)\n",
                  path, row, T, nue, anue, s, m, t, expected, actual, error, tolerance);
          }
          max_relerr = fmax(max_relerr, error);
        }
      }
    }
  }
  close_neutrino_fixture(files[0], path);
  close_neutrino_fixture(files[1], path);
  ghl_info(
        "NC recoil maximum relative error against the reference: %.6g%% (%s)\n",
        100 * max_relerr, path);
}
#endif

int main(int argc, char **argv) {
#if NRPyLeakage_enable_nc_recoil_form_factors
  check_prepared_recoil();
  if(argc > 4) {
    fprintf(stderr, "Usage: %s [REFERENCE_unperturbed.bin [COLD_unperturbed.bin [WARM_unperturbed.bin]]]\n", argv[0]);
    return 2;
  }
#else
  if(argc != 1) {
    fprintf(stderr, "%s: reference replay requires NC recoil form factors\n", argv[0]);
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
  check_stencil_bounds(
        NRPYL_NC_RECOIL_T_COUNT, NRPYL_NC_RECOIL_ETA_COUNT - NRPYL_NC_RECOIL_ETA_SKIP,
        nrpyl_nc_factor);
  check_stencil_bounds(
        NRPYL_NC_RECOIL_COLD_T_COUNT,
        NRPYL_NC_RECOIL_COLD_ETA_COUNT - NRPYL_NC_RECOIL_COLD_ETA_SKIP,
        nrpyl_nc_factor_cold);
  double f_repeat[3][2][2];
  // The StellarCollapse log-temperature coordinate and the decimal knot denote the same
  // material state. A neighboring colder value is invalid.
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
  // Both calls use the cold table at the shared temperature knot. Moving one flavor
  // across the extended stencil must only affect that flavor.
  if(nrpyl_nc_recoil_factors_extended(.1, 5., 43., f) != ghl_success
     || nrpyl_nc_recoil_factors_extended(.1, 5., 41., f_repeat) != ghl_success
     || !memcmp(f[1], f_repeat[1], sizeof f[1]) || memcmp(f[0], f_repeat[0], sizeof f[0])
     || memcmp(f[2], f_repeat[2], sizeof f[2])) {
    ghl_error("Extended recoil stencil changed the interior partner at T=0.1 MeV\n");
  }
  // Interior valid state: finite, positive, sign-ordered factors.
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
      // Heavy eta=0 group is the arithmetic neutrino/antineutrino mean.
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

  // Accepted endpoints and opposite corners.
  expect_recoil_status(.1, -40., 40., f, ghl_success);
  expect_recoil_status(50., 40., -40., f, ghl_success);
  expect_recoil_status(50., -40., 40., f, ghl_success);
  expect_recoil_status(.1, 40., -40., f, ghl_success);

  if(argc >= 2) {
    check_reference(argv[1], 5, false);
    if(argc >= 3) {
      check_reference(argv[2], 6, true);
    }
    if(argc == 4) {
      check_reference(argv[3], 1429, false);
    }
  }
  // Repeated interpolation at the same state must give identical bits.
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
  // Out-of-range temperatures, invalid degeneracies and NaNs must leave f unchanged.
  const double bad[11][3]
        = { { .099, 0, 0 }, { 50.01, 0, 0 },    { 1, -40.01, 0 },  { 1, 0, 40.01 },
            { 1e3, 0, 0 },  { -1e3, 0, 0 },     { 1, -1e3, 1e3 },  { 1, 1e3, -1e3 },
            { NAN, 0, 0 },  { 1, INFINITY, 0 }, { 1, 103., -103. } };
  for(int k = 0; k < 11; k++) {
    expect_blocking(bad[k][0], bad[k][1], bad[k][2], f, before);
  }
#else
  // A disabled build returns the blocking error and leaves the output unchanged.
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
