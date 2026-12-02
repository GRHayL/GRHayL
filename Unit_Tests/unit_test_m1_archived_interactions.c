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
  unsigned int endpoints;
  double varied_input;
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

static double read_varied_input(replay *r) {
  r->varied_input = read_double(r);
  return r->varied_input;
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
  double opacity;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &opacity));
  /* Compare two evaluations of the same point-target formula. */
  const double u = DBL_EPSILON / 2;
  return compare(r, opacity * energy * energy, reference, 32 * u / (1 - 32 * u));
}

static double nuclear_exact_fd_error, nuclear_native_error;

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

static double alpha_scattering(replay *r) {
  const double rho = read_varied_input(r);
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

static double decay(replay *r) {
  const double T = read_double(r);
  const double q = read_varied_input(r);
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

static double retired_number_error;
#ifndef GHL_DISABLE_HDF5
static double stimulated_exact_fd_error;

/* Return the number source per flavor and, when requested, the two energy
 * sources for isotropic incident radiation in cgs and MeV units. */
static double m1_pair_source(
      const replay *r,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_rates rates[3],
      const ghl_nrpyleakage_pair_radiation *radiation,
      double *vacuum_number,
      double energy[2]) {
  ghl_m1_parameters m1;
  require_success(
        r, ghl_m1_initialize_with_newton_tolerances(
                 1.e-10, 1.e-60, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, 1.e-12, &m1));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const double L = NRPyLeakage_units_geom_to_cgs_L, volume = L * L * L;
  const double energy_unit
        = NRPyLeakage_units_geom_to_cgs_M * NRPyLeakage_c_light * NRPyLeakage_c_light;
  ghl_m1_neutrino_state state[3] = { { 0 }, { 0 }, { .N = 1., .E = 1. } };
  ghl_m1_neutrino_parameters params[3] = { { 0 } };
  for(int s = 0; s < 2; ++s) {
    params[s].pair_max_occupation = radiation->max_occupation[s];
    params[s].pair_spectral_width = radiation->spectral_width[s];
    state[s].N = radiation->n[s] * volume;
    state[s].E = radiation->J[s] * (volume * NRPyLeakage_MeV_to_erg / energy_unit);
  }
  ghl_m1_neutrino_collision_rhs rhs[3];
  require_success(
        r, ghl_m1_compute_neutrino_collision_rhs(
                 &m1, params, &metric, prims, state, rates, rhs));
  if(rhs[0].N_rad_rhs != rhs[1].N_rad_rhs) {
    ghl_error("Unequal pair number sources\n");
  }
  const double number_unit = volume * NRPyLeakage_units_geom_to_cgs_T;
  if(energy != NULL) {
    const double to_cgs = energy_unit / (number_unit * NRPyLeakage_MeV_to_erg);
    for(int s = 0; s < 2; ++s) {
      energy[s] = rhs[s].E_rad_rhs * to_cgs;
    }
  }
  if(vacuum_number != NULL) {
    const double *odds = rates[0].annihilation_vacuum.unblocking;
    *vacuum_number = rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_pair]
                     * (1. + odds[0]) * (1. + odds[1]) / number_unit;
  }
  return rhs[0].N_rad_rhs / number_unit;
}

static double hot_pair_m1_source(
      const replay *r,
      double temperature,
      const ghl_nrpyleakage_pair_radiation *radiation,
      double *vacuum_number) {
  ghl_m1_neutrino_rates rates[3];
  double mismatch[3];
  bool valid[3];
  require_success(
        r, ghl_m1_neutrino_rate_backend_assemble(
                 ghl_neutrino_rate_channel_pair, 4., 1.e-5, temperature, .5, 0., 0., 0., 0., .5,
                 .5, rates, mismatch, valid));
  const ghl_primitive_quantities prims = { .rho = 1.e-5 };
  return m1_pair_source(r, &prims, rates, radiation, vacuum_number, NULL);
}

/* Only the chemical potentials enter this pair-only material calculation.
 * Use the LS220 values in the record for both public entry points. */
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
  const double width = read_double(r);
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
  const ghl_primitive_quantities prims
        = { .rho = rho, .u0 = 1., .Y_e = ye, .temperature = T };
  /* The default M1 provider uses the beta-equilibrium chemical potential.
   * At tau = 40 the leakage interpolation reaches that value in binary64. */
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
  ghl_neutrino_rate_provider_context provider;
  require_success(r, ghl_neutrino_rate_provider_initialize_nrpyleakage(&provider));
  provider.channel_mask = ghl_neutrino_rate_channel_pair;
  ghl_m1_neutrino_rates rates[3];
  require_success(
        r, ghl_neutrino_rate_provider_compute_cell(
                 &provider, NULL, NULL, &eos, &prims, rates));

  ghl_nrpyleakage_pair_radiation radiation = { .n = { n, n }, .J = { J, J } };
  double maximum = 0.;
  for(int supplied = 0; supplied <= 1; ++supplied) {
    if(supplied) {
      radiation.spectral_width[0] = radiation.spectral_width[1] = width;
      radiation.max_occupation[0] = radiation.max_occupation[1] = peak;
    }
    ghl_nrpyleakage_pair_sources source;
    require_success(
          r, NRPyLeakage_compute_energy_weighted_pair_sources(
                   &coefficients, &radiation, &opacities, &source, &transport));
    double m1_energy[2];
    const double m1_number
          = m1_pair_source(r, &prims, rates, &radiation, NULL, m1_energy);
    double gain = coefficients.eta_N[0];
    for(int s = 0; s < 2; ++s) {
      const double odds = coefficients.annihilation_vacuum.unblocking[s];
      const double vacancy = 1. + odds * (1. - fmin(1., n / coefficients.n_eq[s]));
      gain *= supplied ? fmax(vacancy, (1. - peak) * (1. + odds)) : vacancy;
    }
    maximum = fmax(maximum, compare(r, source.number_source, gain, 32 * DBL_EPSILON));
    if(r->row == 2) {
      /* At this temperature the cgs leakage fallback differs from the
       * geometric M1 coefficient. Apply the same vacancy law in M1 units. */
      const double L = NRPyLeakage_units_geom_to_cgs_L;
      const double volume = L * L * L;
      const double *odds = rates[0].annihilation_vacuum.unblocking;
      double m1_gain = rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_pair];
      for(int s = 0; s < 2; ++s) {
        const double vacancy = 1. + odds[s] * (1. - fmin(1., n * volume / rates[s].n_eq));
        m1_gain *= supplied ? fmax(vacancy, (1. - peak) * (1. + odds[s])) : vacancy;
      }
      compare(r, m1_number, m1_gain / (volume * NRPyLeakage_units_geom_to_cgs_T), 32 * DBL_EPSILON);
    } else {
      compare(r, m1_number, gain, 1.e-11);
    }
    for(int s = 0; s < 2; ++s) {
      if(r->row == 2) {
        /* In the cold shell the M1 forward energy coefficient underflows.
         * Legacy leakage uses its cgs fallback for the emitted energy. */
        compare(r, m1_energy[s], 0.0, 0.0);
        compare(r, source.energy_source[s], coefficients.eta_E[s][0], 0.0);
      }
      else {
        compare(r, m1_energy[s], source.energy_source[s], 1.e-11);
      }
    }
    if(source.extinction[0] != 0. || source.extinction[1] != 0.
       || source.energy_source[0] < 0. || source.energy_source[1] < 0.) {
      ghl_error("Invalid forward-only pair source in %s at row %llu\n", r->path,
                (unsigned long long)r->row);
    }
  }
  return maximum;
}

/* The thin and mixed spectra have identical number and energy densities. */
static double pair_occupation(replay *r) {
  const double n = read_varied_input(r);
  const double J = read_double(r);
  const double peak = read_double(r);
  const double gain = read_double(r);
  const double loss = read_double(r);
  const double reference = gain - loss;
  ghl_nrpyleakage_pair_radiation rad = { .n = { n, n }, .J = { J, J } };
  double vacuum_number;
  const double baseline = hot_pair_m1_source(r, 2., &rad, &vacuum_number);
  rad.max_occupation[0] = rad.max_occupation[1] = peak;
  const double bounded = hot_pair_m1_source(r, 2., &rad, NULL);
  if(!(reference < 0.0 && gain > 0. && gain <= vacuum_number
       && baseline > 0. && bounded >= baseline && bounded <= vacuum_number)) {
    ghl_error("Invalid archived microscopic loss or forward pair gain\n");
  }
  if(r->row == 1) {
    /* The supplied peak sets both vacancies for the dilute spectrum. */
    return compare(r, bounded, vacuum_number * (1. - peak) * (1. - peak), 32 * DBL_EPSILON);
  }
  return compare(r, bounded, baseline, 0.);

}

static double stimulated_cc(replay *r) {
  const uint64_t s = read_integer(r);
  if(s > ghl_m1_neutrino_anue) {
    ghl_error("Invalid charged-current fixture species\n");
  }
  const double T = read_double(r);
  const double mu_over_T = read_varied_input(r);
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
  double microscopic[3];
  for(int j = 0; j < 3; ++j) {
    microscopic[j] = read_double(r);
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
  /* The two archived grey loss prescriptions quantify the model discrepancy. */
  const double archived_loss = coeff.eta_N[0] * (radiation.J[0] / coeff.J_eq[0])
                               * (radiation.J[1] / coeff.J_eq[1]);
  compare(r, expected[1][0], archived_loss, 1.e-11);
  if(microscopic[0] > 0.) {
    retired_number_error = fmax(retired_number_error, relative_error(expected[1][0], microscopic[0]));
  }
  if(sign_witness) {
    if(!(coeff.eta_N[0] - expected[0][0] > 0. && source.number_source > 0. && microscopic_net < 0.)) {
      ghl_error("Invalid hot dilute pair emission or microscopic net loss\n");
    }
#ifndef GHL_DISABLE_HDF5
    double vacuum;
    const double gain = hot_pair_m1_source(r, witness_T, &radiation, &vacuum);
    if(!(gain > 0. && gain <= vacuum)) {
      ghl_error("Hot dilute M1 pair emission outside the vacuum bound\n");
    }
#endif
  }
  return maximum;
}

static void
run(const char *directory,
    const char *name,
    const char *magic,
    uint64_t count,
    double (*test)(replay *)) {
  const size_t length = strlen(directory) + strlen(name) + 2;
  char *path = malloc(length);
  if(path == NULL) {
    ghl_error("Could not allocate archived fixture path\n");
  }
  snprintf(path, length, "%s/%s", directory, name);
  replay r = { .file = fopen(path, "rb"), .path = path };
  r.endpoints = r.file ? neutrino_fixture_endpoints(r.file, magic, count) : 0;
  if(r.endpoints == 0) {
    ghl_error("Could not read archived fixture header in %s\n", path);
  }
  double maximum = 0.;
  for(r.row = 1; r.row <= count; ++r.row) {
    maximum = fmax(maximum, test(&r));
    const double baseline_input = r.varied_input;
    if(r.endpoints == 2) {
      maximum = fmax(maximum, test(&r));
      if(r.varied_input == baseline_input) {
        ghl_error("Repeated input in %s at pair %llu\n", path, (unsigned long long)r.row);
      }
    }
  }
  if(fgetc(r.file) != EOF || ferror(r.file)) {
    ghl_error("Unexpected data after the archived fixture records in %s\n", path);
  }
  fclose(r.file);
  free(path);
  printf(
        "%s: %llu cases, %u endpoint(s) per case, maximum relative error %.9g\n",
        name, (unsigned long long)count, r.endpoints, maximum);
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
  printf("Archived inverse number approximation vs NuRates, maximum relative error %.9g\n",
         retired_number_error);
#ifndef GHL_DISABLE_HDF5
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = pair_chemistry;
  run(argv[1], "pair_annihilation_energy_reference.bin", "GHLPEA01", 2,
      degenerate_pair_annihilation);
#endif
  return 0;
}
