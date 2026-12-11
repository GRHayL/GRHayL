#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_decay.h"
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

static double decay_scalar_error;

static double nucleon_decay_moments(replay *r) {
  const double T = read_double(r);
  const double q = read_varied_input(r);
  const double mu_e = T * read_double(r);
  const double eta = read_double(r);
  const uint64_t mode = read_integer(r);
  if(mode > nrpyl_cc_decay_inverse_absorption || q == 0.0 || r->endpoints != 2) {
    ghl_error("Invalid nucleon decay moment fixture in %s\n", r->path);
  }
  const int sign = q < 0.0 ? 1 : -1;
  const double analytic_n = read_double(r);
  const double nurates_n = read_double(r);
  const double analytic_e = read_double(r);
  const double nurates_e = read_double(r);
  const double analytic[2] = { analytic_n, analytic_e };
  const double nurates[2] = { nurates_n, nurates_e };
  double scalar[2], emission[2], inverse[2], material[2];
  require_success(r, nrpyl_cc_decay_moments(T, mu_e, eta, sign, q, mode, scalar, scalar + 1));
  require_success(r, nrpyl_cc_decay_joint_moments(
        T, mu_e, eta, sign, q, emission, inverse,
        mode == nrpyl_cc_decay_material_emission ? material : NULL));
  const double *computed = mode == nrpyl_cc_decay_material_emission ? material
                           : mode == nrpyl_cc_decay_blocked_emission ? emission : inverse;
  double maximum = 0.;
  for(int k = 0; k < 2; ++k) {
    decay_scalar_error = fmax(decay_scalar_error, compare(r, scalar[k], analytic[k], 5.e-12));
    decay_scalar_error = fmax(decay_scalar_error, compare(r, scalar[k], nurates[k], 5.e-12));
    maximum = fmax(maximum, compare(r, computed[k], analytic[k], 6.e-6));
    maximum = fmax(maximum, compare(r, computed[k], nurates[k], 6.e-6));
  }
  return maximum;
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

#ifndef GHL_DISABLE_HDF5
static ghl_error_codes_t decay_chemistry(
      const ghl_eos_parameters *restrict eos,
      double rho, double ye, double T,
      double *restrict muhat, double *restrict mue, double *restrict mup,
      double *restrict mun, double *restrict xn, double *restrict xp) {
  pair_chemistry(eos, rho, ye, T, muhat, mue, mup, mun, xn, xp);
  *xn = *xp = 0.25;
  return ghl_success;
}

static void decay_leakage_endpoint(replay *r, double state[6], double expected[5], double actual[5]) {
  for(int i = 0; i < 6; ++i) {
    state[i] = read_double(r);
  }
  for(int i = 0; i < 5; ++i) {
    expected[i] = read_double(r);
  }
  const double sign = state[0], gap = state[1], mu_e = state[2], depth = state[3];
  const double T = state[4], rho = state[5];
  if((sign != 1.0 && sign != -1.0) || gap <= 0.0 || depth < 0.0 || T <= 0.0 || rho <= 0.0) {
    ghl_error("Invalid nucleon decay leakage state in %s\n", r->path);
  }
  pair_muhat = -sign * gap;
  pair_mue = sign * mu_e;
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_nrpyleakage_config config = { .nucleon_decay = true };
  const ghl_nrpyleakage_medium medium = {
    .use_decay = true, .disable_nucleon_blocking = true, .disable_reaction_shift = true,
  };
  const ghl_neutrino_optical_depths tau = { .nue = {depth, depth}, .anue = {depth, depth} };
  ghl_neutrino_opacities opacity, combined;
  ghl_neutrino_luminosities lum;
  double R, Q;
  require_success(r, NRPyLeakage_compute_neutrino_opacities_with_config(
        &config, &medium, &eos, rho, 0.5, T, &tau, &opacity));
  require_success(r, NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
        &config, &medium, &eos, rho, 0.5, T, &tau, &combined, &R, &Q));
  require_success(r, NRPyLeakage_compute_neutrino_luminosities_with_config(
        &config, &medium, &eos, 1., 1., 0., 0., 1., 0., 1., rho, 0.5, T, 1., &tau, &lum));
  const double *active = sign > 0. ? opacity.nue : opacity.anue;
  const double *active_combined = sign > 0. ? combined.nue : combined.anue;
  const double *inactive = sign > 0. ? opacity.anue : opacity.nue;
  const double *inactive_combined = sign > 0. ? combined.anue : combined.nue;
  for(int k = 0; k < 2; ++k) {
    compare(r, active[k], active_combined[k], 0.);
    compare(r, inactive[k], 0., 0.);
    compare(r, inactive_combined[k], 0., 0.);
    compare(r, opacity.nux[k], 0., 0.);
    compare(r, combined.nux[k], 0., 0.);
  }
  compare(r, sign > 0. ? lum.anue : lum.nue, 0., 0.);
  compare(r, lum.nux, 0., 0.);
  actual[0] = active[0];
  actual[1] = active[1];
  actual[2] = R;
  actual[3] = Q;
  actual[4] = sign > 0. ? lum.nue : lum.anue;
}

/* Match the inherited luminosity replay for normal rates. */
static const double decay_leakage_tolerance = 1024.0 * DBL_EPSILON;

static void run_decay_leakage(const char *directory) {
  replay refs[2] = {
    open_replay(directory, "nucleon_decay_leakage_unperturbed.bin"),
    open_replay(directory, "nucleon_decay_leakage_perturbed.bin"),
  };
  const uint64_t count = 18;
  for(int j = 0; j < 2; ++j) {
    if(neutrino_fixture_endpoints(refs[j].file, "GHLNDL01", count) != 1) {
      ghl_error("Invalid nucleon decay leakage header in %s\n", refs[j].path);
    }
  }
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = decay_chemistry;
  const double binary64_step = nextafter(0., 1.);
  double max_normal = 0., max_subnormal_steps = 0.;
  for(uint64_t row = 1; row <= count; ++row) {
    double states[2][6], expected[2][5], actual[2][5];
    for(int j = 0; j < 2; ++j) {
      refs[j].row = row;
      decay_leakage_endpoint(&refs[j], states[j], expected[j], actual[j]);
      for(int k = 0; k < 5; ++k) {
        const double target = expected[j][k];
        const double observed = actual[j][k];
        if(target == 0.0) {
          compare(&refs[j], observed, 0., 0.);
        }
        else if(fabs(target) < DBL_MIN) {
          const double steps = fabs(observed - target) / binary64_step;
          if(observed == 0. || !(steps <= 2.0)) {
            ghl_error("%s row %llu column %d: got %.17g, expected %.17g\n",
                      refs[j].path, (unsigned long long)row, k, observed, target);
          }
          max_subnormal_steps = fmax(max_subnormal_steps, steps);
        }
        else {
          max_normal = fmax(max_normal, compare(&refs[j], observed, target, decay_leakage_tolerance));
        }
      }
    }
    for(int k = 0; k < 5; ++k) {
      if(states[0][k] != states[1][k]) {
        ghl_error("Unexpected change to nucleon decay input at row %llu column %d\n",
                  (unsigned long long)row, k);
      }
    }
    const double density_ratio = states[1][5] / states[0][5];
    const double density_change = fabs(density_ratio - 1.0);
    if(density_change == 0.0 || density_change > 1.e-14 + DBL_EPSILON) {
      ghl_error("Invalid nucleon decay density perturbation at row %llu\n",
                (unsigned long long)row);
    }
    for(int k = 0; k < 5; ++k) {
      if(ghl_pert_test_fail_with_tolerance(
            expected[0][k], actual[0][k], expected[1][k], decay_leakage_tolerance,
            3. * binary64_step)) {
        ghl_error("Nucleon decay perturbation check failed at row %llu column %d "
                  "(trusted %.17g, computed %.17g, perturbed %.17g)\n",
                  (unsigned long long)row, k, expected[0][k], actual[0][k], expected[1][k]);
      }
    }
  }
  close_replay(&refs[0]);
  close_replay(&refs[1]);
  printf("Nucleon decay leakage: %llu pairs, maximum normal relative error %.9g, "
         "maximum subnormal steps %.0f\n", (unsigned long long)count,
         max_normal, max_subnormal_steps);
}
#endif

static void
run(const char *directory,
    const char *name,
    const char *magic,
    uint64_t count,
    uint64_t count_v3,
    double (*test)(replay *)) {
  replay r = open_replay(directory, name);
  r.endpoints = neutrino_fixture_layout(r.file, magic, count, count_v3, &count);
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

int main(int argc, char **argv) {
  const bool decay = argc == 3 && strcmp(argv[2], "--nucleon-decay") == 0;
  if(argc != 2 && !decay) {
    fprintf(stderr, "Usage: %s FIXTURE_DIR [--nucleon-decay]\n", argv[0]);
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
  if(decay) {
    run(argv[1], "nucleon_decay_moment_reference.bin", "GHLNDM01", 900, 0,
        nucleon_decay_moments);
    printf("Nucleon decay scalar moments: maximum relative error %.9g\n", decay_scalar_error);
#ifndef GHL_DISABLE_HDF5
    run_decay_leakage(argv[1]);
#endif
  }
  return 0;
}
