#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "ghl_m1.h"
#include "ghl_neutrino_rate_provider.h"
#include "ghl_radiation.h"

#ifndef GHL_DISABLE_HDF5
#include "nrpyleakage_reference_replay.h"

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
                 ghl_neutrino_rate_channel_pair, 4., 1.e-5, temperature, .5, 0., 0., 0.,
                 0., .5, .5, rates, mismatch, valid));
  const ghl_primitive_quantities prims = { .rho = 1.e-5 };
  return m1_pair_source(r, &prims, rates, radiation, vacuum_number, NULL);
}

static double degenerate_pair_annihilation(replay *r) {
  const degenerate_pair_record row = read_degenerate_pair(r);
  const double n = row.radiation.n[0], peak = row.peak;
  ghl_neutrino_opacities transport;
  ghl_neutrino_rate_provider_context provider;
  require_success(r, ghl_neutrino_rate_provider_initialize_nrpyleakage(&provider));
  provider.channel_mask = ghl_neutrino_rate_channel_pair;
  ghl_m1_neutrino_rates rates[3];
  require_success(
        r, ghl_neutrino_rate_provider_compute_cell(
                 &provider, NULL, NULL, &row.eos, &row.prims, rates));

  ghl_nrpyleakage_pair_radiation radiation = row.radiation;
  double maximum = 0.;
  for(int supplied = 0; supplied <= 1; ++supplied) {
    if(supplied) {
      radiation.max_occupation[0] = radiation.max_occupation[1] = peak;
    }
    ghl_nrpyleakage_pair_sources source;
    require_success(
          r, NRPyLeakage_compute_pair_sources(
                   &row.coefficients, &radiation, &row.opacities, &source, &transport));
    double m1_energy[2];
    const double m1_number
          = m1_pair_source(r, &row.prims, rates, &radiation, NULL, m1_energy);
    if(r->row == 2) {
      /* At this temperature the cgs leakage fallback differs from the
       * geometric M1 coefficient. Apply the same vacancy law in M1 units. */
      const double L = NRPyLeakage_units_geom_to_cgs_L;
      const double volume = L * L * L;
      const double *odds = rates[0].annihilation_vacuum.unblocking;
      double m1_gain = rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_pair];
      for(int s = 0; s < 2; ++s) {
        const double vacancy
              = 1. + odds[s] * (1. - fmin(1., n * volume / rates[s].n_eq));
        m1_gain *= supplied ? fmax(vacancy, (1. - peak) * (1. + odds[s])) : vacancy;
      }
      maximum = fmax(
            maximum,
            compare(
                  r, m1_number, m1_gain / (volume * NRPyLeakage_units_geom_to_cgs_T),
                  32 * DBL_EPSILON));
    }
    else {
      maximum = fmax(maximum, compare(r, m1_number, source.number_source, 1.e-11));
    }
    for(int s = 0; s < 2; ++s) {
      if(r->row == 2) {
        /* In the cold shell the M1 forward energy coefficient underflows.
         * Legacy leakage uses its cgs fallback for the emitted energy. */
        compare(r, m1_energy[s], 0.0, 0.0);
      }
      else {
        compare(r, m1_energy[s], source.energy_source[s], 1.e-11);
      }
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
  if(!(reference < 0.0 && gain > 0. && gain <= vacuum_number && baseline > 0.
       && bounded >= baseline && bounded <= vacuum_number)) {
    ghl_error("Invalid archived microscopic loss or forward pair gain\n");
  }
  if(r->row == 1) {
    /* The supplied peak sets both vacancies for the dilute spectrum. */
    return compare(
          r, bounded, vacuum_number * (1. - peak) * (1. - peak), 32 * DBL_EPSILON);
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
    stimulated_exact_fd_error = fmax(
          stimulated_exact_fd_error, reference_relative_error(actual[k], analytical[k]));
    /* Propagated allowance for the independently integrated FD and NuRates
     * ratios. Each of the integrals used a 2e-12 relative tolerance. */
    maximum = fmax(maximum, compare(r, actual[k], analytical[k] * correction, 1.e-11));
    maximum = fmax(maximum, compare(r, actual[k], nurates[k] * correction, 1.e-11));
  }
  return maximum;
}

static double pairs(replay *r) {
  const pair_record row = read_pair_record(r);
  if(row.sign_witness) {
    double vacuum;
    const double gain = hot_pair_m1_source(r, row.temperature, &row.radiation, &vacuum);
    if(!(gain > 0. && gain <= vacuum && row.microscopic_net < 0.)) {
      ghl_error(
            "Hot dilute M1 pair emission outside the vacuum bound or invalid net "
            "loss\n");
    }
  }
  return 0.;
}

static double transported_alpha_nulib(replay *r) {
  const double T = read_double(r);
  const double ratio = read_double(r);
  const double saved_baseline = read_double(r);
  const double reference_ratio = read_double(r);
  if(T <= 0. || ratio <= 0. || saved_baseline <= 0. || reference_ratio <= 0.) {
    ghl_error(
          "Invalid transported alpha comparison in %s at row %llu\n", r->path,
          (unsigned long long)r->row);
  }
  const ghl_nrpyleakage_medium medium = {
    .use_alpha_scattering = true, .has_X_a = true, .X_a = .1, .disable_nc_recoil = true
  };
  const double rho = 1.e12 / NRPyLeakage_units_geom_to_cgs_D;
  ghl_m1_neutrino_rates rates[3];
  double mismatch[3];
  bool valid[3];
  require_success(
        r, ghl_m1_neutrino_rate_backend_assemble_with_medium(
                 &medium, false, ghl_neutrino_rate_channel_coherent_targets, 4., rho, T,
                 .2, 0., 0., 0., 0., .6, .2, rates, mismatch, valid));
  compare(r, rates[0].kappa_s, saved_baseline, 2.e-12);
  const ghl_m1_neutrino_parameters parameters = { .transported_spectrum = true };
  ghl_m1_neutrino_opacities result;
  require_success(
        r, ghl_m1_compute_neutrino_spectral_opacities(
                 &parameters, &rates[0], ratio * rates[0].J_eq, rates[0].n_eq, &result));
  return compare(r, result.kappa_s / rates[0].kappa_s, reference_ratio, 2.e-12);
}

static double thermal_max[2];

static double thermal_pair_matched(replay *r) {
  const uint64_t process = read_integer(r);
  const uint64_t moment = read_integer(r);
  const double T = read_double(r);
  const double degeneracy = read_double(r);
  const double ratio = read_double(r);
  const double saved_grhayl = read_double(r);
  const double weakrates = read_double(r);
  const double saved_difference = read_double(r);
  if(process > 1 || moment > 1 || T <= 0. || ratio <= 0. || saved_grhayl <= 0.
     || weakrates <= 0. || saved_difference < 0.) {
    ghl_error(
          "Invalid thermal-pair comparison in %s at row %llu\n", r->path,
          (unsigned long long)r->row);
  }
  /* The panel holds rho, Ye, and the neutrino LTE degeneracies fixed. */
  const double rho = 1.e12 / NRPyLeakage_units_geom_to_cgs_D;
  const double ye = .1;
  const double mu = T * degeneracy;
  const int mask = process == 0 ? ghl_neutrino_rate_channel_electron_plasmon
                                : ghl_neutrino_rate_channel_electron_bremsstrahlung;
  ghl_m1_neutrino_rates rates[3];
  double mismatch[3];
  bool valid[3];
  require_success(
        r, ghl_m1_neutrino_rate_backend_assemble(
                 mask, 4., rho, T, ye, mu, mu, 0., mu, 1. - ye, ye, rates, mismatch,
                 valid));
  ghl_m1_parameters m1;
  require_success(
        r, ghl_m1_initialize_with_newton_tolerances(
                 1.e-10, 1.e-100, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, 1.e-12, &m1));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities fluid
        = { .rho = rho, .Y_e = ye, .temperature = T, .u0 = 1. };
  const ghl_m1_neutrino_parameters parameters[3] = { 0 };
  ghl_m1_neutrino_state state[3] = { 0 };
  for(int s = 0; s < 3; ++s) {
    state[s].N = ratio * rates[s].n_eq;
    state[s].E = ratio * rates[s].J_eq;
  }
  rates[0].pair_inverse = rates[1].pair_inverse = ghl_pair_inverse_default;
  ghl_m1_neutrino_collision_rhs on[3], off[3];
  double transport_on[3], transport_off[3];
  require_success(
        r, ghl_m1_compute_neutrino_collision_rhs(
                 &m1, parameters, &metric, &fluid, state, rates, on));
  require_success(
        r, ghl_m1_compute_neutrino_transport_opacities_from_states(
                 &m1, parameters, &metric, &fluid, state, rates, transport_on));
  rates[0].pair_inverse = rates[1].pair_inverse = ghl_pair_inverse_off;
  require_success(
        r, ghl_m1_compute_neutrino_collision_rhs(
                 &m1, parameters, &metric, &fluid, state, rates, off));
  require_success(
        r, ghl_m1_compute_neutrino_transport_opacities_from_states(
                 &m1, parameters, &metric, &fluid, state, rates, transport_off));
  const double L = NRPyLeakage_units_geom_to_cgs_L;
  const double actual = moment == 0
                              ? (off[0].N_rad_rhs - on[0].N_rad_rhs) / (L * state[0].N)
                              : (off[0].E_rad_rhs - on[0].E_rad_rhs) / (L * state[0].E);
  if(moment == 1) {
    compare(r, (transport_on[0] - transport_off[0]) / L, actual, 2.e-12);
  }
  /* Isolate the inverse loss from the forward emissivity at fixed number. */
  const int slot = process == 0 ? ghl_m1_neutrino_pair_process_plasmon
                                : ghl_m1_neutrino_pair_process_bremsstrahlung;
  const double emissivity
        = moment == 0 ? rates[0].eta_N_pair[slot] : rates[0].eta_E_pair[slot];
  const double equilibrium = moment == 0 ? rates[0].n_eq : rates[0].J_eq;
  compare(r, actual, ratio * emissivity / (L * equilibrium), 2.e-12);
  compare(r, actual, saved_grhayl, 2.e-12);
  const double error = compare(r, actual, weakrates, process == 0 ? 1.e-6 : 1.e-2);
  thermal_max[process] = fmax(thermal_max[process], error);
  return error;
}

static double neps_max[2][3][3];
static unsigned neps_count[2][3];

static double neps_nulib(replay *r) {
  const uint64_t extended = read_integer(r);
  const uint64_t species = read_integer(r);
  const double T = read_double(r), eta_e = read_double(r);
  const double n = read_double(r), J = read_double(r);
  const double lambda = read_double(r), drag = read_double(r);
  const double target = read_double(r), Q = read_double(r);
  if(extended > 1 || species > 2 || T <= 0. || n <= 0. || J <= 0. || lambda <= 0.
     || drag <= 0. || target <= 0.) {
    ghl_error(
          "Invalid NuLib scattering state in %s at row %llu\n", r->path,
          (unsigned long long)r->row);
  }
  ghl_m1_neutrino_rates rates = { 0 };
  rates.species = species;
  rates.lepton_weight = rates.spectral.sign = species == 0 ? 1 : species == 1 ? -1 : 0;
  rates.inelastic_scattering = rates.spectral.available = true;
  rates.spectral.temperature_MeV = T;
  rates.spectral.mu_e_MeV = T * eta_e;
  rates.n_eq = n;
  rates.J_eq = target;
  rates.mean_energy = target / n;
  ghl_m1_neutrino_inelastic_coefficients c;
  require_success(r, ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, n, &c));
  /* Native electron quadrature has its own measured regression bounds.
   * Normalize Q by the gross scale so equilibrium is well conditioned. */
  const double errors[]
        = { compare(r, c.energy_relaxation, lambda, extended ? .005 : .0035),
            compare(r, c.momentum_relaxation, drag, extended ? .005 : .0053),
            fabs(c.energy_source - Q) / (lambda * target) };
  compare(r, c.J_eq_number, target, 1.e-11);
  if(!(errors[2] <= (extended ? .005 : .001))) {
    ghl_error(
          "NuLib normalized energy source error %.9g in %s at row %llu\n", errors[2],
          r->path, (unsigned long long)r->row);
  }
  ++neps_count[extended][species];
  for(int i = 0; i < 3; ++i) {
    double *maximum = &neps_max[extended][species][i];
    *maximum = fmax(*maximum, errors[i]);
  }
  return fmax(errors[0], fmax(errors[1], errors[2]));
}

int main(int argc, char **argv) {
  const bool comparisons = argc == 3 && !strcmp(argv[2], "--comparisons");
  if(argc != 2 && !comparisons) {
    fprintf(stderr, "Usage: %s FIXTURE_DIR [--comparisons]\n", argv[0]);
    return 2;
  }
  if(comparisons) {
    run(argv[1], "transported_alpha_nulib_comparison.bin", "GHLTNL01", 15, 0,
        transported_alpha_nulib);
    run(argv[1], "thermal_pair_weakrates_comparison.bin", "GHLTPW01", 120, 0,
        thermal_pair_matched);
    printf(
          "WeakRates maximum relative errors for plasmon %.9g and bremsstrahlung %.9g\n",
          thermal_max[0], thermal_max[1]);
    run(argv[1], "neps_nulib_reference.bin", "GHLNES01", 120, 0, neps_nulib);
    for(int q = 0; q < 2; ++q) {
      for(int s = 0; s < 3; ++s) {
        const double *errors = neps_max[q][s];
        if(neps_count[q][s] != 20) {
          ghl_error("Incomplete NuLib scattering panel\n");
        }
        printf(
              "NuLib %s species %d max relative lambda %.9g drag %.9g normalized Q "
              "%.9g\n",
              q ? "extended" : "native", s, errors[0], errors[1], errors[2]);
      }
    }
  }
  run(argv[1], "electron_pair_occupation_reference.bin", "GHLPEO01", 2, 0,
      pair_occupation);
  run(argv[1], "stimulated_cc_reference.bin", "GHLSCC01", 6, 0, stimulated_cc);
  printf(
        "Stimulated CC maximum exact-FD relative error %.9g\n",
        stimulated_exact_fd_error);
  run(argv[1], "electron_pair_annihilation_reference.bin", "GHLEPA01", 22, 0, pairs);
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = pair_chemistry;
  run(argv[1], "pair_annihilation_energy_reference.bin", "GHLPEA01", 2, 0,
      degenerate_pair_annihilation);
  return 0;
}
#else
/* All M1 provider comparisons require tabulated EOS support. */
int main(void) { return 0; }
#endif
