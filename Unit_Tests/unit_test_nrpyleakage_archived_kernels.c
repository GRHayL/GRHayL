#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h"
#include "ghl_unit_tests.h"
#include "neutrino_fixture_io.h"

#include <math.h>
#include <stdlib.h>

typedef struct {
  FILE *file;
  const char *path;
  uint64_t row;
  unsigned int endpoints;
  double varied_input;
} replay;

static uint64_t read_integer(const replay *r) {
  uint64_t value = 0;
  if(!neutrino_fixture_read_u64(r->file, &value)) {
    ghl_error(
          "Incomplete reference file %s at row %llu\n", r->path,
          (unsigned long long)r->row);
  }
  return value;
}

static double read_double(const replay *r) {
  double value;
  if(!neutrino_fixture_read_double(r->file, &value) || !isfinite(value)) {
    ghl_error(
          "Invalid reference value in %s at row %llu\n", r->path,
          (unsigned long long)r->row);
  }
  return value;
}

static double read_varied_input(replay *r) {
  r->varied_input = read_double(r);
  return r->varied_input;
}

/* Require exact agreement when the independent reference vanishes. */
static double reference_relative_error(double actual, double expected) {
  if(expected == 0.0) {
    return actual == 0.0 ? 0.0 : INFINITY;
  }
  return fabs(actual / expected - 1.0);
}

static double
compare(const replay *r, double actual, double expected, double tolerance) {
  const double error = reference_relative_error(actual, expected);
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

static double heavy_nucleus(replay *r) {
  const double rho = read_varied_input(r);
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
  double opacity = NAN;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &opacity));
  /* Compare two evaluations of the same point-target formula. */
  const double u = DBL_EPSILON / 2;
  return compare(r, opacity * energy * energy, reference, 32 * u / (1 - 32 * u));
}

static double nuclear_exact_fd_error, nuclear_native_error;
static double nuclear_matched_error, nuclear_exact_fd_vs_matched_error;

static double heavy_nucleus_grey(replay *r) {
  const bool energy = read_integer(r) != 0;
  const double rho = read_varied_input(r);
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
  double coefficient = NAN;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &coefficient));
  const double actual = nrpyl_coherent_opacity(coefficient * T * T, eta, 0., 1., energy);
  if(analytical == 0.) {
    compare(r, native, 0., 0.);
    compare(r, matched, 0., 0.);
    return compare(r, actual, 0., 0.);
  }
  /*
   * The relative tolerance allows for the sampled FD-ratio interpolation
   * error documented in the Neutrinos reference-data wiki page.
   */
  nuclear_exact_fd_error
        = fmax(nuclear_exact_fd_error, compare(r, actual, analytical, 2.05e-6));
  nuclear_native_error
        = fmax(nuclear_native_error, reference_relative_error(actual, native));
  nuclear_matched_error
        = fmax(nuclear_matched_error, reference_relative_error(actual, matched));
  nuclear_exact_fd_vs_matched_error = fmax(
        nuclear_exact_fd_vs_matched_error,
        reference_relative_error(analytical, matched));
  /*
   * The archived comparison converted WeakRates to the GRHayL angular and
   * weak-charge convention with its then-current FD fit. The roundoff check
   * compares the two archived columns that share that fit.
   */
  const double u = DBL_EPSILON / 2;
  return compare(r, legacy, matched, 32 * u / (1 - 32 * u));
}

static double alpha_native_error;

static double alpha_scattering(replay *r) {
  const double rho = read_varied_input(r);
  const double Xa = read_double(r);
  const double energy = read_double(r);
  const double matched = read_double(r);
  const double native = read_double(r);
  const ghl_nrpyleakage_medium medium
        = { .use_alpha_scattering = true, .has_X_a = true, .X_a = Xa };
  double coefficient = NAN;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &coefficient));
  const double actual = coefficient * energy * energy;
  alpha_native_error
        = fmax(alpha_native_error, reference_relative_error(actual, native));
  const double u = DBL_EPSILON / 2;
  return compare(r, actual, matched, 32 * u / (1 - 32 * u));
}

#ifndef GHL_DISABLE_HDF5
static double pair_muhat, pair_mue;

static ghl_error_codes_t pair_chemistry(
      const ghl_eos_parameters *restrict eos,
      double rho,
      double ye,
      double T,
      double *restrict muhat,
      double *restrict mue,
      double *restrict mup,
      double *restrict mun,
      double *restrict xn,
      double *restrict xp) {
  (void)eos;
  (void)rho;
  (void)T;
  *muhat = pair_muhat;
  *mue = pair_mue;
  *mup = 0.;
  *mun = pair_muhat;
  *xn = 1. - ye;
  *xp = ye;
  return ghl_success;
}

static void read_number_and_energy(const replay *r, double moments[2]) {
  moments[0] = read_double(r);
  moments[1] = read_double(r);
}

static double degenerate_pair_annihilation(replay *r) {
  const double rho = read_double(r) / NRPyLeakage_units_geom_to_cgs_D;
  const double ye = read_double(r);
  const double T = read_double(r);
  pair_muhat = read_double(r);
  pair_mue = read_double(r);
  const double n = read_varied_input(r);
  const double J = read_double(r);
  const double peak = read_double(r);
  (void)read_double(r); /* Microscopic reference spectral width. */
  const double free_number = read_double(r);
  double inverse[2], forward_upper[2], nurates[2];
  read_number_and_energy(r, inverse);
  read_number_and_energy(r, forward_upper);
  read_number_and_energy(r, nurates);
  for(int m = 0; m < 2; ++m) {
    /* Forward emission contributes less than 0.1% of inverse loss here. */
    if(!(inverse[0] <= free_number && inverse[m] > 0. && forward_upper[m] >= 0.
         && forward_upper[m] < .001 * inverse[m] && nurates[m] < 0.)) {
      ghl_error(
            "Invalid pair number or energy reference in %s at row %llu\n", r->path,
            (unsigned long long)r->row);
    }
  }

  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated,
                                   .table_type = ghl_eos_table_stellarcollapse,
                                   .table_rho_min = 1.e-12,
                                   .table_rho_max = 1.,
                                   .table_T_min = 1.e-3,
                                   .table_T_max = 100.,
                                   .table_Y_e_max = 1. };
  const ghl_neutrino_optical_depths tau
        = { .nue = { 40., 40. }, .anue = { 40., 40. }, .nux = { 40., 40. } };
  const ghl_nrpyleakage_config config = { .pair_nue_anue = true };
  ghl_nrpyleakage_pair_coefficients coefficients;
  ghl_neutrino_opacities opacities, transport;
  double R, Q;
  require_success(
        r,
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, rho, ye, T, &tau, &opacities, &R, &Q, &coefficients));
  ghl_nrpyleakage_pair_radiation radiation = { .n = { n, n }, .J = { J, J } };
  double maximum = 0.;
  for(int supplied = 0; supplied <= 1; ++supplied) {
    if(supplied) {
      radiation.max_occupation[0] = radiation.max_occupation[1] = peak;
    }
    ghl_nrpyleakage_pair_sources source;
    require_success(
          r, NRPyLeakage_compute_pair_sources(
                   &coefficients, &radiation, &opacities, &source, &transport));
    double gain = coefficients.eta_N[0];
    for(int s = 0; s < 2; ++s) {
      const double odds = coefficients.annihilation_vacuum.unblocking[s];
      const double vacancy = 1. + odds * (1. - fmin(1., n / coefficients.n_eq[s]));
      gain *= supplied ? fmax(vacancy, (1. - peak) * (1. + odds)) : vacancy;
    }
    maximum = fmax(maximum, compare(r, source.number_source, gain, 32 * DBL_EPSILON));
    if(r->row == 2) {
      for(int s = 0; s < 2; ++s) {
        compare(r, source.energy_source[s], coefficients.eta_E[s][0], 0.);
      }
    }
    if(source.extinction[0] != 0. || source.extinction[1] != 0.
       || source.energy_source[0] < 0. || source.energy_source[1] < 0.) {
      ghl_error(
            "Invalid forward-only pair source in %s at row %llu\n", r->path,
            (unsigned long long)r->row);
    }
  }
  return maximum;
}

#endif

static double pairs(replay *r) {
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
  coeff.eta_N[0] = read_varied_input(r);
  for(int s = 0; s < 2; ++s) {
    coeff.eta_E[s][0] = read_double(r);
  }
  double expected[2][3];
  for(int mode = 0; mode < 2; ++mode) {
    for(int j = 0; j < 3; ++j) {
      expected[mode][j] = read_double(r);
    }
  }
  /* Archived inverse number and energy rates. */
  for(int j = 0; j < 3; ++j) {
    (void)read_double(r);
  }
  const double microscopic_net = read_double(r);
  const uint64_t sign_witness = read_integer(r);
  const double witness_T = r->endpoints == 2 ? read_double(r) : (sign_witness ? 2. : 0.);
  if(sign_witness > 1 || (sign_witness ? witness_T <= 0. : witness_T != 0.)) {
    ghl_error("Invalid pair material witness in %s\n", r->path);
  }
  const ghl_neutrino_opacities base = { 0 };
  double maximum = 0.0;
  ghl_nrpyleakage_pair_sources source;
  ghl_neutrino_opacities transport;
  require_success(
        r, NRPyLeakage_compute_pair_sources(
                 &coeff, &radiation, &base, &source, &transport));
  maximum = compare(r, source.number_source, coeff.eta_N[0], 0.);
  for(int s = 0; s < 2; ++s) {
    compare(r, source.extinction[s], 0., 0.);
    compare(r, source.energy_source[s], coeff.eta_E[s][0], 0.);
  }
  if(sign_witness) {
    if(!(coeff.eta_N[0] - expected[0][0] > 0. && source.number_source > 0.
         && microscopic_net < 0.)) {
      ghl_error("Invalid hot dilute pair emission or microscopic net loss\n");
    }
  }
  return maximum;
}

static void
run(const char *directory,
    const char *name,
    const char *magic,
    uint64_t count,
    uint64_t count_v3,
    double (*test)(replay *)) {
  const size_t length = strlen(directory) + strlen(name) + 2;
  char *path = malloc(length);
  if(path == NULL) {
    ghl_error("Could not allocate the archived reference file path\n");
  }
  snprintf(path, length, "%s/%s", directory, name);
  replay r = { .file = fopen_with_check(path, "rb"), .path = path };
  r.endpoints = neutrino_fixture_layout(r.file, magic, count, count_v3, &count);
  if(r.endpoints == 0) {
    ghl_error("Could not read the archived reference header in %s\n", path);
  }
  double maximum = 0.;
  for(r.row = 1; r.row <= count; ++r.row) {
    maximum = fmax(maximum, test(&r));
    const double baseline_input = r.varied_input;
    if(r.endpoints == 2) {
      maximum = fmax(maximum, test(&r));
      if(r.varied_input == baseline_input) {
        ghl_error(
              "Repeated input in %s at pair %llu\n", path, (unsigned long long)r.row);
      }
    }
  }
  if(fgetc(r.file) != EOF || ferror(r.file)) {
    ghl_error("Unexpected data after the archived reference records in %s\n", path);
  }
  fclose(r.file);
  free(path);
  printf(
        "%s: %llu cases, %u endpoint(s) per case, maximum relative error %.9g\n", name,
        (unsigned long long)count, r.endpoints, maximum);
}

int main(int argc, char **argv) {
  if(argc != 2) {
    fprintf(stderr, "Usage: %s FIXTURE_DIR\n", argv[0]);
    return 2;
  }
  run(argv[1], "heavy_nucleus_angular_reference.bin", "GHLHNA01", 315, 0, heavy_nucleus);
  run(argv[1], "heavy_nucleus_weakrates_reference.bin", "GHLHNW01", 1512, 1200,
      heavy_nucleus_grey);
  printf(
        "Heavy-nucleus grey opacity, current maximum relative differences: "
        "%.9g vs exact FD, %.9g vs native WeakRates, %.9g vs matched WeakRates\n",
        nuclear_exact_fd_error, nuclear_native_error, nuclear_matched_error);
  printf(
        "Heavy-nucleus grey opacity, exact FD vs matched WeakRates maximum "
        "relative difference: %.9g\n",
        nuclear_exact_fd_vs_matched_error);
  run(argv[1], "alpha_scattering_nulib_reference.bin", "GHLANL01", 90, 45,
      alpha_scattering);
  printf(
        "Alpha scattering vs native NuLib, maximum relative error %.9g\n",
        alpha_native_error);
  run(argv[1], "electron_pair_annihilation_reference.bin", "GHLEPA01", 22, 0, pairs);
#ifndef GHL_DISABLE_HDF5
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = pair_chemistry;
  run(argv[1], "pair_annihilation_energy_reference.bin", "GHLPEA01", 2, 0,
      degenerate_pair_annihilation);
#endif
  return 0;
}
