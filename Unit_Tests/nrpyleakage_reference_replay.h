#ifndef NRPYLEAKAGE_REFERENCE_REPLAY_H_
#define NRPYLEAKAGE_REFERENCE_REPLAY_H_

/* Common archive layout, input validation and comparison helpers. */
#include "ghl_nrpyleakage.h"
#include "ghl_unit_tests.h"
#include "neutrino_fixture_io.h"

#include <math.h>
#include <stdlib.h>

typedef struct {
  FILE *file;
  char *path;
  uint64_t row;
  double varied_input;
} replay;

static double read_double(const replay *r) {
  double value;
  if(!neutrino_fixture_read_double(r->file, &value) || !isfinite(value)) {
    ghl_error(
          "Invalid reference value in %s at row %llu\n", r->path,
          (unsigned long long)r->row);
  }
  return value;
}

static uint64_t read_integer(const replay *r) {
  const double value = read_double(r);
  if(value < 0. || value >= 0x1p64 || value != trunc(value)) {
    ghl_error("Invalid integer in %s at row %llu\n", r->path, (unsigned long long)r->row);
  }
  return (uint64_t)value;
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

static replay open_replay(const char *directory, const char *name, int count) {
  const size_t length = strlen(directory) + strlen(name) + 2;
  char *path = malloc(length);
  if(path == NULL) {
    ghl_error("Could not allocate the archived reference file path\n");
  }
  snprintf(path, length, "%s/%s", directory, name);
  return (replay){ .file = open_neutrino_fixture(path, count), .path = path };
}

static void close_replay(replay *r) {
  close_neutrino_fixture(r->file, r->path);
  free(r->path);
}

static void run(const char *directory,
                const char *name,
                const char *perturbed,
                int count,
                double (*test)(replay *)) {
  replay baseline = open_replay(directory, name, count);
  replay changed = { 0 };
  if(perturbed) {
    changed = open_replay(directory, perturbed, count);
  }
  double maximum = 0.;
  for(int row = 1; row <= count; ++row) {
    baseline.row = row;
    maximum = fmax(maximum, test(&baseline));
    if(perturbed) {
      changed.row = row;
      maximum = fmax(maximum, test(&changed));
      if(changed.varied_input == baseline.varied_input) {
        ghl_error("Repeated input in %s at pair %d\n", name, row);
      }
    }
  }
  close_replay(&baseline);
  if(perturbed) {
    close_replay(&changed);
  }
  printf("%s: %d cases, %d endpoint(s) per case, maximum relative error %.9g\n",
         name, count, perturbed ? 2 : 1, maximum);
}

typedef struct {
  ghl_nrpyleakage_pair_radiation radiation;
  ghl_nrpyleakage_pair_coefficients coefficients;
  double grey_number[2], microscopic_number, microscopic_net;
  bool sign_witness;
} pair_record;

static double read_number_loss(const replay *r) {
  const double number = read_double(r);
  (void)read_double(r);
  (void)read_double(r);
  return number;
}

static pair_record read_pair_record(replay *r) {
  pair_record row = { 0 };
  for(int s = 0; s < 2; ++s) {
    row.radiation.n[s] = read_double(r);
  }
  for(int s = 0; s < 2; ++s) {
    row.radiation.J[s] = read_double(r);
  }
  for(int s = 0; s < 2; ++s) {
    row.coefficients.n_eq[s] = read_double(r);
  }
  for(int s = 0; s < 2; ++s) {
    row.coefficients.J_eq[s] = read_double(r);
  }
  row.coefficients.eta_N[0] = read_varied_input(r);
  for(int s = 0; s < 2; ++s) {
    row.coefficients.eta_E[s][0] = read_double(r);
  }
  // Each archived loss has a number and two energies. Validate all three.
  for(int mode = 0; mode < 2; ++mode) {
    row.grey_number[mode] = read_number_loss(r);
  }
  row.microscopic_number = read_number_loss(r);
  row.microscopic_net = read_double(r);
  const uint64_t sign_witness = read_integer(r);
  const double witness_T = read_double(r);
  if(sign_witness > 1 || (sign_witness ? witness_T <= 0. : witness_T != 0.)) {
    ghl_error(
          "Invalid pair reference in %s at row %llu, sign flag %llu, T = %.17g MeV\n",
          r->path, (unsigned long long)r->row, (unsigned long long)sign_witness,
          witness_T);
  }
  row.sign_witness = sign_witness;
  return row;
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

typedef struct {
  ghl_nrpyleakage_pair_coefficients coefficients;
  ghl_neutrino_opacities opacities;
  ghl_nrpyleakage_pair_radiation radiation;
  double peak;
} degenerate_pair_record;

static degenerate_pair_record read_degenerate_pair(replay *r) {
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
    // Forward emission contributes less than 0.1% of inverse loss here.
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
  ghl_neutrino_opacities opacities;
  double R, Q;
  require_success(
        r,
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, rho, ye, T, &tau, &opacities, &R, &Q, &coefficients));
  ghl_nrpyleakage_pair_radiation radiation = { .n = { n, n }, .J = { J, J } };
  return (degenerate_pair_record){ .coefficients = coefficients,
                                   .opacities = opacities,
                                   .radiation = radiation,
                                   .peak = peak };
}

#endif
#endif
