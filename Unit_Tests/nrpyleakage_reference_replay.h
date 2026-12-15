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

static replay open_replay(const char *directory, const char *name) {
  const size_t length = strlen(directory) + strlen(name) + 2;
  char *path = malloc(length);
  if(path == NULL) {
    ghl_error("Could not allocate the archived reference file path\n");
  }
  snprintf(path, length, "%s/%s", directory, name);
  return (replay){ .file = fopen_with_check(path, "rb"), .path = path };
}

static void close_replay(replay *r) {
  if(fgetc(r->file) != EOF || ferror(r->file)) {
    ghl_error("Unexpected data after the archived reference records in %s\n", r->path);
  }
  fclose(r->file);
  free(r->path);
}

static void
run(const char *directory,
    const char *name,
    const char *magic,
    uint64_t count,
    uint64_t count_v3,
    double (*test)(replay *)) {
  replay r = open_replay(directory, name);
  r.endpoints = neutrino_fixture_layout(r.file, magic, count, count_v3, &count);
  /* The original LS220 capture format counts pairs even in version 1. */
  if(r.endpoints == 1 && strcmp(magic, "GHLCCT01") == 0) {
    r.endpoints = 2;
  }
  if(r.endpoints == 0) {
    ghl_error("Could not read the archived reference header in %s\n", r.path);
  }
  double maximum = 0.;
  for(r.row = 1; r.row <= count; ++r.row) {
    maximum = fmax(maximum, test(&r));
    const double baseline_input = r.varied_input;
    if(r.endpoints == 2) {
      maximum = fmax(maximum, test(&r));
      if(r.varied_input == baseline_input) {
        ghl_error(
              "Repeated input in %s at pair %llu\n", r.path, (unsigned long long)r.row);
      }
    }
  }
  close_replay(&r);
  printf(
        "%s: %llu cases, %u endpoint(s) per case, maximum relative error %.9g\n", name,
        (unsigned long long)count, r.endpoints, maximum);
}

typedef struct {
  ghl_nrpyleakage_pair_radiation radiation;
  ghl_nrpyleakage_pair_coefficients coefficients;
  double expected[2][3], microscopic[3], microscopic_net, temperature;
  bool sign_witness;
} pair_record;

static pair_record read_pair_record(replay *r) {
  pair_record row = { 0 };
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
  for(int mode = 0; mode < 2; ++mode) {
    for(int j = 0; j < 3; ++j) {
      row.expected[mode][j] = read_double(r);
    }
  }
  for(int j = 0; j < 3; ++j) {
    row.microscopic[j] = read_double(r);
  }
  const double microscopic_net = read_double(r);
  const uint64_t sign_witness = read_integer(r);
  const double witness_T = r->endpoints == 2 ? read_double(r) : (sign_witness ? 2. : 0.);
  if(sign_witness > 1 || (sign_witness ? witness_T <= 0. : witness_T != 0.)) {
    ghl_error(
          "Invalid pair reference in %s at row %llu, sign flag %llu, T = %.17g MeV\n",
          r->path, (unsigned long long)r->row, (unsigned long long)sign_witness,
          witness_T);
  }
  row.radiation = radiation;
  row.coefficients = coeff;
  row.microscopic_net = microscopic_net;
  row.temperature = witness_T;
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
  ghl_eos_parameters eos;
  ghl_primitive_quantities prims;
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
  ghl_neutrino_opacities opacities;
  double R, Q;
  require_success(
        r,
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, rho, ye, T, &tau, &opacities, &R, &Q, &coefficients));
  ghl_nrpyleakage_pair_radiation radiation = { .n = { n, n }, .J = { J, J } };
  return (degenerate_pair_record){
    .eos = eos,
    .prims = { .rho = rho, .u0 = 1., .Y_e = ye, .temperature = T },
    .coefficients = coefficients,
    .opacities = opacities,
    .radiation = radiation,
    .peak = peak
  };
}

#endif
#endif
