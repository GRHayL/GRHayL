#include "ghl_m1.h"
#include "ghl_radiation.h"
#include "neutrino_fixture_io.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_decay.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "ghl_neutrino_rate_provider.h"

#include <math.h>
#include <stdlib.h>

typedef struct {
  FILE *file;
  const char *path;
  uint64_t row;
} replay;

static uint64_t read_integer(const replay *r) {
  uint64_t value = 0;
  if(!neutrino_fixture_read_u64(r->file, &value)) {
    ghl_error(
          "Incomplete fixture %s at row %llu\n", r->path, (unsigned long long)r->row);
  }
  return value;
}

static double read_double(const replay *r) {
  double value;
  if(!neutrino_fixture_read_double(r->file, &value) || !isfinite(value)) {
    ghl_error(
          "Invalid fixture value in %s at row %llu\n", r->path,
          (unsigned long long)r->row);
  }
  return value;
}

static double relative_error(double actual, double expected) {
  if(expected == 0.0) {
    return actual == 0.0 ? 0.0 : INFINITY;
  }
  return fabs(actual / expected - 1.0);
}

static double
compare(const replay *r, double actual, double expected, double tolerance) {
  const double error = relative_error(actual, expected);
  if(!(error <= tolerance)) {
    ghl_error(
          "%s row %llu: got %.17g, expected %.17g, relative error %.8g (limit %.8g)\n",
          r->path, (unsigned long long)r->row, actual, expected, error, tolerance);
  }
  return error;
}

static void require_success(const replay *r, ghl_error_codes_t status) {
  if(status != ghl_success) {
    ghl_error(
          "%s row %llu: interaction returned %d\n", r->path, (unsigned long long)r->row,
          (int)status);
  }
}

static double heavy_nucleus(const replay *r) {
  const double rho = read_double(r);
  const double Xh = read_double(r);
  const double Abar = read_double(r);
  const double Zbar = read_double(r);
  const ghl_nrpyleakage_medium medium = { .use_coherent_scattering = true,
                                          .has_X_h = true,
                                          .has_Abar = true,
                                          .has_Zbar = true,
                                          .X_h = Xh,
                                          .Abar = Abar,
                                          .Zbar = Zbar };
  const double energy = read_double(r);
  const double reference = read_double(r);
  double opacity;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &opacity));
  /* Compare two evaluations of the same point-target formula. */
  const double u = DBL_EPSILON / 2;
  return compare(r, opacity * energy * energy, reference, 32 * u / (1 - 32 * u));
}

static double nuclear_exact_fd_error, nuclear_native_error;

static double heavy_nucleus_grey(const replay *r) {
  const bool energy = read_integer(r) != 0;
  const double rho = read_double(r);
  const double T = read_double(r);
  const double Xh = read_double(r);
  const double Abar = read_double(r);
  const double Zbar = read_double(r);
  const double eta = read_double(r);
  const double analytical = read_double(r);
  const double native = read_double(r);
  const double matched = read_double(r);
  const double legacy = read_double(r);
  const ghl_nrpyleakage_medium medium = { .use_coherent_scattering = true,
                                          .has_X_h = true,
                                          .has_Abar = true,
                                          .has_Zbar = true,
                                          .X_h = Xh,
                                          .Abar = Abar,
                                          .Zbar = Zbar };
  double coefficient;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &coefficient));
  const double actual = nrpyl_coherent_opacity(coefficient * T * T, eta, 0., 1., energy);
  if(analytical == 0.) {
    compare(r, native, 0., 0.);
    compare(r, matched, 0., 0.);
    return compare(r, actual, 0., 0.);
  }
  /* COHERENT_SCATTERING.md records a 2.05e-6 maximum relative error
   * for the FD-ratio interpolation on its expanded holdout. */
  nuclear_exact_fd_error
        = fmax(nuclear_exact_fd_error, compare(r, actual, analytical, 2.05e-6));
  nuclear_native_error = fmax(nuclear_native_error, relative_error(actual, native));
  /* The archived comparison converted WeakRates to the GRHayL angular and
   * weak-charge convention with its then-current FD fit. Replay that
   * roundoff check with the old fit, and report the current exact-FD error. */
  const double u = DBL_EPSILON / 2;
  return compare(r, legacy, matched, 32 * u / (1 - 32 * u));
}

static double alpha_native_error;

static double alpha_scattering(const replay *r) {
  const double rho = read_double(r);
  const double Xa = read_double(r);
  const double energy = read_double(r);
  const double matched = read_double(r);
  const double native = read_double(r);
  const ghl_nrpyleakage_medium medium
        = { .use_alpha_scattering = true, .has_X_a = true, .X_a = Xa };
  double coefficient;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &coefficient));
  const double actual = coefficient * energy * energy;
  alpha_native_error = fmax(alpha_native_error, relative_error(actual, native));
  const double u = DBL_EPSILON / 2;
  return compare(r, actual, matched, 32 * u / (1 - 32 * u));
}

static double decay(const replay *r) {
  const double T = read_double(r);
  const double q = read_double(r);
  const double electron_degeneracy = read_double(r);
  const double eta = read_double(r);
  const uint64_t mode = read_integer(r);
  if(mode > nrpyl_cc_decay_inverse_absorption) {
    ghl_error("Invalid decay fixture mode\n");
  }
  double actual[2];
  require_success(
        r, nrpyl_cc_decay_moments(
                 T, T * electron_degeneracy, eta, q > 0 ? -1 : 1, q,
                 (nrpyl_cc_decay_mode)mode, &actual[0], &actual[1]));
  double maximum = 0.0;
  for(int i = 0; i < 2; ++i) {
    const double analytical = read_double(r);
    const double nurates = read_double(r);
    /* The original independent quadrature and NuRates campaign uses 1e-6. */
    maximum = fmax(maximum, compare(r, actual[i], analytical, 1.e-6));
    maximum = fmax(maximum, compare(r, actual[i], nurates, 1.e-6));
  }
  return maximum;
}

static double microscopic_pair_error[2][2];
#ifndef GHL_DISABLE_HDF5
static double stimulated_exact_fd_error;

/* Cold matter with two hot, dilute incident spectra. Assemble the material
 * rates through the production M1 backend, including forward blocking. */
static double hot_pair_m1_source(
      const replay *r,
      const ghl_nrpyleakage_pair_radiation *radiation,
      double *vacuum_number) {
  ghl_m1_neutrino_rates rates[3];
  double mismatch[3];
  bool valid[3];
  require_success(
        r, ghl_m1_neutrino_rate_backend_assemble(
                 ghl_neutrino_rate_channel_pair, 4., 1.e-5, 2., .5, 0., 0., 0., 0., .5,
                 .5, rates, mismatch, valid));
  ghl_m1_parameters m1;
  require_success(
        r, ghl_m1_initialize_with_newton_tolerances(
                 1.e-10, 1.e-60, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, 1.e-12, &m1));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities prims = { .rho = 1.e-5 };
  const double L = NRPyLeakage_units_geom_to_cgs_L, volume = L * L * L;
  const double energy_unit
        = NRPyLeakage_units_geom_to_cgs_M * NRPyLeakage_c_light * NRPyLeakage_c_light;
  ghl_m1_neutrino_state state[3] = { { 0 }, { 0 }, { .N = 1., .E = 1. } };
  ghl_m1_neutrino_parameters params[3] = { { 0 } };
  for(int s = 0; s < 2; ++s) {
    params[s].pair_max_occupation = radiation->max_occupation[s];
    state[s].N = radiation->n[s] * volume;
    state[s].E = radiation->J[s] * (volume * NRPyLeakage_MeV_to_erg / energy_unit);
  }
  ghl_m1_neutrino_collision_rhs rhs[3];
  require_success(
        r, ghl_m1_compute_neutrino_collision_rhs(
                 &m1, params, &metric, &prims, state, rates, rhs));
  if(rhs[0].N_rad_rhs != rhs[1].N_rad_rhs) {
    ghl_error("Unequal pair number sources\n");
  }
  const double number_unit = volume * NRPyLeakage_units_geom_to_cgs_T;
  if(vacuum_number != NULL) {
    const double *odds = rates[0].annihilation_vacuum.unblocking;
    *vacuum_number = rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_pair]
                     * (1. + odds[0]) * (1. + odds[1]) / number_unit;
  }
  return rhs[0].N_rad_rhs / number_unit;
}

/* The thin and mixed spectra have identical number and energy densities. */
static double pair_occupation(const replay *r) {
  const double n = read_double(r);
  const double J = read_double(r);
  const double peak = read_double(r);
  const double gain = read_double(r);
  const double loss = read_double(r);
  const double reference = gain - loss;
  ghl_nrpyleakage_pair_radiation rad = { .n = { n, n }, .J = { J, J } };
  double vacuum_number;
  const double baseline = hot_pair_m1_source(r, &rad, &vacuum_number);
  rad.max_occupation[0] = rad.max_occupation[1] = peak;
  const double bounded = hot_pair_m1_source(r, &rad, NULL);
  if(!(reference < 0.0 && baseline < 0.0 && bounded < 0.0)) {
    ghl_error("Unexpected sign for the pair-occupation reference or M1 rate\n");
  }
  const double error = relative_error(bounded, reference);
  if(r->row == 1) {
    /* At mu_e=0 the thermal moment is exactly 7*pi^4/120. Both forward
     * vacancies saturate at 1-peak and the inverse loss saturates its bound.
     * Evaluate the latter directly in spectral moments and physical units. */
    const double C = 4. * M_PI / NRPyLeakage_hc3, M2 = n / C, M3 = J / C;
    const double M0_upper = cbrt(3. * M2 * peak * peak);
    const double F3 = 7. * pow(M_PI, 4) / 120.;
    const double B = 6. * pow(2., 4) * F3 * M2 * M0_upper / (M3 * M3);
    const double free_loss = NRPyLeakage_beta * NRPyLeakage_C1pC2_nue_anue / 9. * J * J;
    const double inverse = vacuum_number * (1. - peak) * (1. - peak) - bounded;
    const double u = DBL_EPSILON / 2.;
    compare(r, inverse, free_loss * (1. - B), 32 * u / (1. - 32 * u));
    if(!(error < relative_error(baseline, reference))) {
      ghl_error("Known thin-spectrum peak did not improve the net pair rate\n");
    }
  }
  else if(bounded != baseline) {
    ghl_error("Loose mixed-spectrum bound changed the grey rate\n");
  }
  printf(
        "Pair occupation row %llu: independent %.9g, grey %.9g, bounded %.9g cm^-3 "
        "s^-1\n",
        (unsigned long long)r->row, reference, baseline, bounded);
  return error;
}

static double stimulated_cc(const replay *r) {
  const uint64_t s = read_integer(r);
  if(s > ghl_m1_neutrino_anue) {
    ghl_error("Invalid charged-current fixture species\n");
  }
  const double T = read_double(r);
  const double mu_over_T = read_double(r);
  const double eta = s == ghl_m1_neutrino_nue ? mu_over_T : -mu_over_T;
  double fd[4], fd_at_zero[4], fit[4], fit_at_zero[4];
  for(int k = 0; k < 4; ++k) {
    fd[k] = read_double(r);
  }
  for(int k = 0; k < 4; ++k) {
    fd_at_zero[k] = read_double(r);
  }
  for(int k = 0; k < 4; ++k) {
    require_success(r, NRPyLeakage_Fermi_Dirac_integrals(k + 2, eta, &fit[k]));
    require_success(r, NRPyLeakage_Fermi_Dirac_integrals(k + 2, 0., &fit_at_zero[k]));
  }
  double analytical[2], nurates[2];
  for(int k = 0; k < 2; ++k) {
    analytical[k] = read_double(r);
  }
  for(int k = 0; k < 2; ++k) {
    nurates[k] = read_double(r);
  }

  ghl_m1_neutrino_rates production[3], baseline[3];
  double mismatch[3];
  bool mismatch_valid[3];
  const double rho = 1.e12 / NRPyLeakage_units_geom_to_cgs_D;
  require_success(
        r, ghl_m1_neutrino_rate_backend_assemble(
                 ghl_neutrino_rate_channel_charged_current, 4., rho, T, .5, 0.,
                 mu_over_T * T, 0., 0., .5, .5, production, mismatch, mismatch_valid));
  require_success(
        r, ghl_m1_neutrino_rate_backend_assemble(
                 ghl_neutrino_rate_channel_charged_current, 4., rho, T, .5, 0., 0., 0.,
                 0., .5, .5, baseline, mismatch, mismatch_valid));
  const double actual[] = { production[s].kappa_a_N / baseline[s].kappa_a_N,
                            production[s].kappa_a_E / baseline[s].kappa_a_E };
  double maximum = 0.;
  for(int k = 0; k < 2; ++k) {
    const double correction = (fit[k + 2] / fd[k + 2]) / (fit[k] / fd[k])
                              / ((fit_at_zero[k + 2] / fd_at_zero[k + 2])
                                 / (fit_at_zero[k] / fd_at_zero[k]));
    stimulated_exact_fd_error
          = fmax(stimulated_exact_fd_error, relative_error(actual[k], analytical[k]));
    /* Propagated allowance for the independently integrated FD and NuRates
     * ratios. Each of the integrals used a 2e-12 relative tolerance. */
    maximum = fmax(maximum, compare(r, actual[k], analytical[k] * correction, 1.e-11));
    maximum = fmax(maximum, compare(r, actual[k], nurates[k] * correction, 1.e-11));
  }
  return maximum;
}
#endif

static double pairs(const replay *r) {
  ghl_nrpyleakage_pair_radiation radiation = { 0 };
  ghl_nrpyleakage_pair_coefficients coeff = { 0 };
  for(int s = 0; s < 2; ++s) {
    radiation.n[s] = read_double(r);
  }
  for(int s = 0; s < 2; ++s) {
    radiation.J[s] = read_double(r);
  }
  for(int s = 0; s < 2; ++s) {
    coeff.n_eq[s] = read_double(r);
  }
  for(int s = 0; s < 2; ++s) {
    coeff.J_eq[s] = read_double(r);
  }
  coeff.eta_N[0] = read_double(r);
  for(int s = 0; s < 2; ++s) {
    coeff.eta_E[s][0] = read_double(r);
  }
  double expected[2][3];
  for(int mode = 0; mode < 2; ++mode) {
    for(int j = 0; j < 3; ++j) {
      expected[mode][j] = read_double(r);
    }
  }
  double microscopic[3];
  for(int j = 0; j < 3; ++j) {
    microscopic[j] = read_double(r);
  }
  const double microscopic_net = read_double(r);
  const uint64_t sign_witness = read_integer(r);
  const ghl_neutrino_opacities base = { 0 };
  double maximum = 0.0;
  ghl_nrpyleakage_pair_sources source;
  ghl_neutrino_opacities transport;
  require_success(
        r, NRPyLeakage_compute_pair_sources(
                 &coeff, &radiation, &base, &source, &transport));
  const double inverse[]
        = { coeff.eta_N[0] - source.number_source, source.extinction[0] * radiation.J[0],
            source.extinction[1] * radiation.J[1] };
  for(int j = 0; j < 3; ++j) {
    maximum = fmax(maximum, compare(r, inverse[j], expected[1][j], 1.e-11));
    if(microscopic[j] > 0.) {
      const int moment = j == 0 ? 0 : 1;
      microscopic_pair_error[0][moment] = fmax(
            microscopic_pair_error[0][moment],
            relative_error(expected[0][j], microscopic[j]));
      microscopic_pair_error[1][moment] = fmax(
            microscopic_pair_error[1][moment],
            relative_error(inverse[j], microscopic[j]));
    }
  }
  if(sign_witness) {
    const double retired_net = coeff.eta_N[0] - expected[0][0];
    if(!(retired_net > 0.0 && source.number_source < 0.0 && microscopic_net < 0.0)) {
      ghl_error("Unexpected hot dilute pair-number exchange sign\n");
    }
#ifndef GHL_DISABLE_HDF5
    const double full_source = hot_pair_m1_source(r, &radiation, NULL);
    printf(
          "Hot dilute M1 provider net pair number %.9g vs NuRates %.9g cm^-3 s^-1\n",
          full_source, microscopic_net);
    if(!(fabs(full_source - microscopic_net)
         < fabs(source.number_source - microscopic_net))) {
      ghl_error(
            "Hot dilute M1 net rate did not improve on fixed-coefficient energy "
            "weighting\n");
    }
#endif
    printf(
          "Hot dilute pair-number sources: archived number-only %.9g, default with "
          "fixed "
          "coefficients %.9g, NuRates %.9g cm^-3 s^-1\n",
          retired_net, source.number_source, microscopic_net);
  }
  return maximum;
}

static void
run(const char *directory,
    const char *name,
    const char *magic,
    uint64_t count,
    double (*test)(const replay *)) {
  const size_t length = strlen(directory) + strlen(name) + 2;
  char *path = malloc(length);
  if(path == NULL) {
    ghl_error("Could not allocate archived fixture path\n");
  }
  snprintf(path, length, "%s/%s", directory, name);
  replay r = { .file = fopen(path, "rb"), .path = path };
  if(!r.file || !neutrino_fixture_read_header(r.file, magic, count)) {
    ghl_error("Could not read archived fixture header in %s\n", path);
  }
  double maximum = 0.;
  for(r.row = 1; r.row <= count; ++r.row) {
    const double error = test(&r);
    maximum = fmax(maximum, error);
  }
  if(fgetc(r.file) != EOF || ferror(r.file)) {
    ghl_error("Unexpected data after the archived fixture records in %s\n", path);
  }
  fclose(r.file);
  free(path);
  printf(
        "%s: %llu rows, maximum relative error %.9g\n", name, (unsigned long long)count,
        maximum);
}

int main(int argc, char **argv) {
  if(argc != 2) {
    fprintf(stderr, "Usage: %s TESTDATA_RADIATION_DIR\n", argv[0]);
    return 2;
  }
  run(argv[1], "heavy_nucleus_angular_reference.bin", "GHLHNA01", 315, heavy_nucleus);
  run(argv[1], "heavy_nucleus_weakrates_reference.bin", "GHLHNW01", 1512,
      heavy_nucleus_grey);
  printf(
        "Heavy-nucleus grey opacity, max relative error %.9g exact FD, %.9g native "
        "WeakRates\n",
        nuclear_exact_fd_error, nuclear_native_error);
  run(argv[1], "alpha_scattering_nulib_reference.bin", "GHLANL01", 90, alpha_scattering);
  printf(
        "Alpha scattering vs native NuLib, maximum relative error %.9g\n",
        alpha_native_error);
  run(argv[1], "nucleon_decay_moment_reference.bin", "GHLNDM01", 900, decay);
#ifndef GHL_DISABLE_HDF5
  run(argv[1], "electron_pair_occupation_reference.bin", "GHLPEO01", 2, pair_occupation);
  run(argv[1], "stimulated_cc_reference.bin", "GHLSCC01", 6, stimulated_cc);
  printf(
        "Stimulated CC maximum exact-FD relative error %.9g\n",
        stimulated_exact_fd_error);
#endif
  run(argv[1], "electron_pair_annihilation_reference.bin", "GHLEPA01", 22, pairs);
  printf(
        "Pair inverse loss vs microscopic NuRates, max relative errors (number, "
        "energy): "
        "archived number-only (%.9g, %.9g), default (%.9g, %.9g)\n",
        microscopic_pair_error[0][0], microscopic_pair_error[0][1],
        microscopic_pair_error[1][0], microscopic_pair_error[1][1]);
  return 0;
}
