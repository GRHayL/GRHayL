#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_decay.h"
#include "nrpyleakage_reference_replay.h"
#ifndef GHL_DISABLE_HDF5
#include "nrpyleakage_channel_comparisons.h"
#endif

static ghl_nrpyleakage_medium read_heavy_nucleus_medium(replay *r) {
  ghl_nrpyleakage_medium medium = {
    .use_coherent_scattering = true, .has_X_h = true, .has_Abar = true, .has_Zbar = true
  };
  medium.X_h = read_double(r);
  medium.Abar = read_double(r);
  medium.Zbar = read_double(r);
  return medium;
}

static double heavy_nucleus(replay *r) {
  const double rho = read_varied_input(r);
  const ghl_nrpyleakage_medium medium = read_heavy_nucleus_medium(r);
  const double energy = read_double(r);
  const double reference = read_double(r);
  double opacity = NAN;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &opacity));
  // Compare two evaluations of the same point-target formula.
  const double u = DBL_EPSILON / 2;
  return compare(r, opacity * energy * energy, reference, 32 * u / (1 - 32 * u));
}

static double nuclear_exact_fd_error, nuclear_native_error;
static double nuclear_matched_error, nuclear_exact_fd_vs_matched_error;

static double heavy_nucleus_grey(replay *r) {
  const bool energy = read_integer(r) != 0;
  const double rho = read_varied_input(r);
  const double T = read_double(r);
  const ghl_nrpyleakage_medium medium = read_heavy_nucleus_medium(r);
  const double eta = read_double(r);
  const double analytical = read_double(r);
  const double native = read_double(r);
  const double matched = read_double(r);
  const double legacy = read_double(r);
  double coefficient = NAN;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &coefficient));
  const double actual = nrpyl_coherent_opacity(coefficient * T * T, eta, energy);
  if(analytical == 0.) {
    compare(r, native, 0., 0.);
    compare(r, matched, 0., 0.);
    return compare(r, actual, 0., 0.);
  }
  // The relative tolerance allows for the sampled FD-ratio interpolation error
  // documented in the Neutrinos reference-data wiki page.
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
static double degenerate_pair_annihilation(replay *r) {
  const degenerate_pair_record row = read_degenerate_pair(r);
  const ghl_nrpyleakage_pair_coefficients coefficients = row.coefficients;
  const ghl_neutrino_opacities opacities = row.opacities;
  ghl_neutrino_opacities transport;
  ghl_nrpyleakage_pair_radiation radiation = row.radiation;
  const double n = radiation.n[0], peak = row.peak;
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
       || !isfinite(source.energy_source[0]) || source.energy_source[0] < 0.
       || !isfinite(source.energy_source[1]) || source.energy_source[1] < 0.) {
      ghl_error(
            "Invalid forward-only pair source in %s at row %llu\n", r->path,
            (unsigned long long)r->row);
    }
  }
  return maximum;
}

static double heavy_nucleus_matched(replay *r) {
  const uint64_t pair = read_integer(r);
  const uint64_t endpoint = read_integer(r);
  const uint64_t moment = read_integer(r);
  if(pair != (r->row + 1) / 2 || endpoint != (r->row - 1) % 2 || moment > 1) {
    ghl_error(
          "Invalid matched heavy-nucleus record in %s at row %llu\n", r->path,
          (unsigned long long)r->row);
  }
  const double rho = read_double(r);
  const double T = read_double(r);
  const ghl_nrpyleakage_medium medium = read_heavy_nucleus_medium(r);
  const double eta = read_double(r);
  const double saved_grhayl = read_double(r);
  const double weakrates = read_double(r);
  const double quadrature = read_double(r);
  double coefficient = NAN;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &coefficient));
  const double opacity = nrpyl_coherent_opacity(coefficient * T * T, eta, moment == 1);
  compare(r, opacity, saved_grhayl, 2.05e-6);
  compare(r, opacity, quadrature, 2.05e-6);
  return compare(r, opacity, weakrates, 2.05e-6);
}

static double alpha_scattering_grey(replay *r) {
  const double rho = read_double(r);
  const double Xa = read_double(r);
  const double T = read_double(r);
  const double eta = read_double(r);
  const double number = read_double(r);
  r->varied_input = r->row == 1 ? rho : eta;
  const double energy = read_double(r);
  const ghl_nrpyleakage_medium medium
        = { .use_alpha_scattering = true, .has_X_a = true, .X_a = Xa };
  double coefficient = NAN;
  require_success(
        r, nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &coefficient));
  const double scale = coefficient * T * T;
  const double number_error
        = compare(r, nrpyl_coherent_opacity(scale, eta, false), number, 2.05e-6);
  const double energy_error
        = compare(r, nrpyl_coherent_opacity(scale, eta, true), energy, 2.05e-6);
  return fmax(number_error, energy_error);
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
  // The panel holds rho, Ye, and the neutrino LTE degeneracies fixed.
  const double rho = 1.e12 / NRPyLeakage_units_geom_to_cgs_D;
  const double ye = .1;
  pair_mue = pair_muhat = T * degeneracy;
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated,
                                   .table_rho_max = 1.,
                                   .table_T_max = 100.,
                                   .table_Y_e_max = 1. };
  const ghl_nrpyleakage_config config
        = { .plasmon_nue_anue = process == 0, .brems_nue_anue = process == 1 };
  const ghl_neutrino_optical_depths tau = { 0 };
  ghl_nrpyleakage_pair_coefficients packet;
  ghl_neutrino_opacities base, transport;
  double R, Q;
  require_success(
        r,
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, rho, ye, T, &tau, &base, &R, &Q, &packet));
  const ghl_nrpyleakage_pair_radiation radiation
        = { .n = { ratio * packet.n_eq[0], ratio * packet.n_eq[1] },
            .J = { ratio * packet.J_eq[0], ratio * packet.J_eq[1] } };
  ghl_nrpyleakage_pair_sources on, off;
  require_success(
        r,
        NRPyLeakage_compute_pair_sources(&packet, &radiation, &base, &on, &transport));
  packet.pair_inverse = ghl_pair_inverse_off;
  require_success(
        r,
        NRPyLeakage_compute_pair_sources(&packet, &radiation, &base, &off, &transport));
  const double actual
        = (moment == 0 ? (off.number_source - on.number_source) / radiation.n[0]
                       : on.extinction[0])
          / NRPyLeakage_c_light;
  compare(r, actual, saved_grhayl, 2.e-12);
  const double error = compare(r, actual, weakrates, process == 0 ? 1.e-6 : 1.e-2);
  thermal_max[process] = fmax(thermal_max[process], error);
  return error;
}

/* Use the stored LS220 composition, so this test needs no external EOS table. */
static double reference_xn, reference_xp;
static ghl_error_codes_t reference_chemistry(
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
  pair_chemistry(eos, rho, ye, T, muhat, mue, mup, mun, xn, xp);
  *xn = reference_xn;
  *xp = reference_xp;
  return ghl_success;
}

static const ghl_eos_parameters reference_eos = { .eos_type = ghl_eos_tabulated,
                                                  .table_rho_max = 1.,
                                                  .table_T_max = 100.,
                                                  .table_Y_e_max = 1. };

static double capture_ratio_max;

static double shifted_capture(replay *r) {
  // Independent NuRates shifted/unshifted ratios for the pinned LS220 endpoints, ordered
  // by species (nue, anue) and moment (number, energy).
  static const struct {
    uint64_t ye_index, T_index, rho_index;
    double ratio[2][2];
  } reference[] = { { 6,
                      80,
                      179,
                      { { 2.0630911268691983, 1.945534685330726 },
                        { 0.6988764308444416, 0.7491403988230013 } } },
                    { 6,
                      81,
                      179,
                      { { 1.9738470308021765, 1.8672683477481276 },
                        { 0.7146200102427637, 0.7626802958068968 } } },
                    { 20,
                      71,
                      125,
                      { { 1.362386587885186, 1.291360807516636 },
                        { 0.7242975060377962, 0.7709432761102402 } } },
                    { 20,
                      72,
                      125,
                      { { 1.3278995277214947, 1.263166583324374 },
                        { 0.7421385640008022, 0.7861716450123278 } } } };
  const uint64_t iy = read_integer(r);
  const uint64_t it = read_integer(r);
  const uint64_t ir = read_integer(r);
  const double (*ratio)[2] = NULL;
  for(size_t i = 0; i < sizeof(reference) / sizeof(reference[0]); ++i) {
    if(iy == reference[i].ye_index && it == reference[i].T_index
       && ir == reference[i].rho_index) {
      ratio = reference[i].ratio;
      break;
    }
  }
  if(!ratio) {
    ghl_error("Missing NuRates reference for LS220 state in %s\n", r->path);
  }
  const double rho = read_double(r) / NRPyLeakage_units_geom_to_cgs_D;
  const double T = read_varied_input(r), ye = read_double(r);
  reference_xn = read_double(r);
  reference_xp = read_double(r);
  pair_mue = read_double(r);
  pair_muhat = read_double(r);
  read_double(r); /* tabulated kinetic shift */
  read_double(r); /* elastic blocking factors */
  read_double(r);
  double shifted[2][2];
  const ghl_nrpyleakage_config config = { .beta_nue = true, .beta_anue = true };
  const ghl_neutrino_optical_depths tau = { 0 };
  double maximum = 0.;
  for(int off = 0; off < 2; ++off) {
    const ghl_nrpyleakage_medium medium = { .disable_reaction_shift = off };
    ghl_neutrino_opacities opacity;
    require_success(
          r, NRPyLeakage_compute_neutrino_opacities_with_config(
                   &config, &medium, &reference_eos, rho, ye, T, &tau, &opacity));
    for(int s = 0; s < 2; ++s) {
      const double *kappa = s ? opacity.anue : opacity.nue;
      for(int m = 0; m < 2; ++m) {
        const double value = kappa[m] / NRPyLeakage_units_geom_to_cgs_L;
        maximum = fmax(maximum, compare(r, value, read_double(r), 1.e-2));
        if(off) {
          const double error = compare(r, shifted[s][m] / kappa[m], ratio[s][m], 1.e-2);
          capture_ratio_max = fmax(capture_ratio_max, error);
        }
        else {
          shifted[s][m] = kappa[m];
        }
      }
    }
  }
  return maximum;
}

static double pair_forward_max, pair_inverse_max, pair_extinction_max;
static double grey_pair(replay *r) {
  const uint64_t process = read_integer(r), inverse = read_integer(r);
  if(process > 2 || inverse > 1 || (!process && inverse)) {
    ghl_error("Invalid pair selection\n");
  }
  const double rho = read_double(r) / NRPyLeakage_units_geom_to_cgs_D;
  const double T = read_double(r);
  reference_xn = read_double(r);
  reference_xp = read_double(r);
  pair_mue = read_double(r);
  pair_muhat = read_double(r);
  const double te = read_double(r), ta = read_double(r);
  const ghl_neutrino_optical_depths tau = { .nue = { te, te }, .anue = { ta, ta } };
  double u[2], w[2], peak[2];
  for(int s = 0; s < 2; ++s) {
    u[s] = read_double(r);
  }
  for(int s = 0; s < 2; ++s) {
    w[s] = read_double(r);
  }
  for(int s = 0; s < 2; ++s) {
    peak[s] = read_double(r);
  }
  // Each pair varies occupation, the inverse selector, T or mu_e.
  switch(r->row) {
    case 2:
      r->varied_input = peak[0];
      break;
    case 3:
      r->varied_input = T;
      break;
    case 5:
    case 7:
      r->varied_input = inverse;
      break;
    case 9:
      r->varied_input = pair_mue;
      break;
    default:
      r->varied_input = u[0];
  }
  const ghl_nrpyleakage_config cfg = { .pair_nue_anue = process == 0,
                                       .plasmon_nue_anue = process == 1,
                                       .brems_nue_anue = process == 2 };
  const ghl_nrpyleakage_medium medium
        = { .pair_inverse = inverse ? ghl_pair_inverse_default : ghl_pair_inverse_off };
  ghl_nrpyleakage_pair_coefficients packet;
  ghl_neutrino_opacities base, transport;
  double R, Q;
  require_success(
        r,
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &cfg, &medium, &reference_eos, rho, .1, T, &tau, &base, &R, &Q, &packet));
  const double targets[]
        = { packet.n_eq[0], packet.n_eq[1], packet.J_eq[0], packet.J_eq[1] };
  double maximum = 0.;
  for(int i = 0; i < 4; ++i) {
    maximum = fmax(maximum, compare(r, targets[i], read_double(r), 2.3e-3));
  }
  const ghl_nrpyleakage_pair_radiation rad
        = { .n = { u[0] * packet.n_eq[0], u[1] * packet.n_eq[1] },
            .J = { w[0] * packet.J_eq[0], w[1] * packet.J_eq[1] },
            .max_occupation = { peak[0], peak[1] } };
  ghl_nrpyleakage_pair_sources net;
  require_success(
        r, NRPyLeakage_compute_pair_sources(&packet, &rad, &base, &net, &transport));
  const double N = process ? packet.eta_N[process] : net.number_source;
  const double E = process ? packet.eta_E[0][process] : net.energy_source[0];
  const double A = process ? packet.eta_E[1][process] : net.energy_source[1];
  const double values[] = { N,
                            E,
                            A,
                            E + A,
                            N - net.number_source,
                            E - net.energy_source[0],
                            A - net.energy_source[1],
                            net.number_source,
                            net.energy_source[0],
                            net.energy_source[1],
                            net.energy_source[0] + net.energy_source[1],
                            net.extinction[0],
                            net.extinction[1] };
  for(int i = 0; i < 13; ++i) {
    const double expected = read_double(r);
    const double tol = i >= 11 ? 1.4e-3 : process ? 4096. * DBL_EPSILON : 4.2e-4;
    // Separately rounded subnormal totals may differ by one quantum.
    if(expected != 0. && fabs(expected) < DBL_MIN
       && (fabs(expected) > 2. * nextafter(0., 1.) || i == 3 || i == 10)
       && fabs(values[i] - expected) <= nextafter(0., 1.)) {
      continue;
    }
    const double error = compare(r, values[i], expected, tol);
    double *group = i >= 11   ? &pair_extinction_max
                    : process ? &pair_inverse_max
                              : &pair_forward_max;
    *group = fmax(*group, error);
    maximum = fmax(maximum, error);
  }
  return maximum;
}
#endif

static double retired_number_error;

static double pairs(replay *r) {
  const pair_record row = read_pair_record(r);
  const ghl_nrpyleakage_pair_radiation radiation = row.radiation;
  const ghl_nrpyleakage_pair_coefficients coeff = row.coefficients;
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
  // The two archived grey loss prescriptions quantify the model discrepancy.
  const double archived_loss = coeff.eta_N[0] * (radiation.J[0] / coeff.J_eq[0])
                               * (radiation.J[1] / coeff.J_eq[1]);
  compare(r, row.grey_number[1], archived_loss, 1.e-11);
  if(row.microscopic_number > 0.) {
    retired_number_error = fmax(
          retired_number_error,
          reference_relative_error(row.grey_number[1], row.microscopic_number));
  }
  if(row.sign_witness) {
    if(!(coeff.eta_N[0] - row.grey_number[0] > 0. && source.number_source > 0.
         && row.microscopic_net < 0.)) {
      ghl_error("Invalid hot dilute pair emission or microscopic net loss\n");
    }
  }
  return maximum;
}

static double compare_decay_moments(
      const replay *r,
      const double logs[2][3],
      int mode,
      const double *linear,
      double *scalar_max) {
  double maximum = 0.;
  for(int k = 0; k < 2; ++k) {
    const double scalar = exp(logs[k][mode]);
    for(int ref = 0; ref < 2; ++ref) {
      const double expected = read_double(r); // Analytic, then NuRates.
      double error = compare(r, scalar, expected, 5.e-12);
      *scalar_max = fmax(*scalar_max, error);
      if(linear != NULL) {
        error = compare(r, linear[k], expected, 5.e-12);
      }
      maximum = fmax(maximum, error);
    }
  }
  return maximum;
}

static void nucleon_decay_moments(const char *directory) {
  const int cases = 900;
  const char *name = "nucleon_decay_moment_unperturbed.bin";
  replay refs[2] = {
    open_replay(directory, name, cases),
    open_replay(directory, "nucleon_decay_moment_perturbed.bin", cases),
  };
  double maximum = 0., scalar_max = 0.;
  // Each group stores the same baseline and perturbed states for all three modes.
  for(int group = 0; group < cases / 3; ++group) {
    double inputs[2][4], logs[2][2][3], emission[2][2], inverse[2][2];
    for(int mode = 0; mode < 3; ++mode) {
      for(int j = 0; j < 2; ++j) {
        replay *r = &refs[j];
        r->row = 3 * group + mode + 1;
        double state[4];
        for(int i = 0; i < 4; ++i) {
          state[i] = read_double(r);
        }
        const double T = state[0], q = state[1];
        if(read_integer(r) != (uint64_t)mode || q == 0.
           || (j == 1 && q == inputs[0][1])) {
          ghl_error(
                "Invalid decay mode or gap in %s at row %llu\n", r->path,
                (unsigned long long)r->row);
        }
        if(mode == nrpyl_cc_decay_material_emission) {
          memcpy(inputs[j], state, sizeof state);
          const double mu_e = T * state[2], eta = state[3];
          const int sign = q < 0. ? 1 : -1;
          double scratch[2][3];
          require_success(
                r,
                nrpyl_cc_decay_integrate(T, mu_e, eta, sign, q, NULL, NULL, logs[j]));
          require_success(
                r, nrpyl_cc_decay_integrate(
                          T, mu_e, eta, sign, q, emission[j], inverse[j], scratch));
        }
        else if(memcmp(inputs[j], state, sizeof state) != 0) {
          ghl_error(
                "Mismatched decay inputs in %s at row %llu\n", r->path,
                (unsigned long long)r->row);
        }
        const double *linear = mode == nrpyl_cc_decay_material_emission  ? NULL
                               : mode == nrpyl_cc_decay_blocked_emission ? emission[j]
                                                                         : inverse[j];
        maximum = fmax(
              maximum, compare_decay_moments(r, logs[j], mode, linear, &scalar_max));
      }
    }
  }
  close_replay(&refs[0]);
  close_replay(&refs[1]);
  printf(
        "%s: %d cases, 2 endpoint(s) per case, maximum relative error %.9g\n", name,
        cases, maximum);
  printf("Nucleon decay scalar moments: maximum relative error %.9g\n", scalar_max);
}

#ifndef GHL_DISABLE_HDF5
static ghl_error_codes_t decay_chemistry(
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
  pair_chemistry(eos, rho, ye, T, muhat, mue, mup, mun, xn, xp);
  *xn = *xp = 0.25;
  return ghl_success;
}

static void decay_leakage_endpoint(
      replay *r,
      double state[6],
      double expected[5],
      double actual[5]) {
  for(int i = 0; i < 6; ++i) {
    state[i] = read_double(r);
  }
  for(int i = 0; i < 5; ++i) {
    expected[i] = read_double(r);
  }
  const double sign = state[0], gap = state[1], mu_e = state[2], depth = state[3];
  const double T = state[4], rho = state[5];
  if((sign != 1.0 && sign != -1.0) || gap <= 0.0 || depth < 0.0 || T <= 0.0
     || rho <= 0.0) {
    ghl_error("Invalid nucleon decay leakage state in %s\n", r->path);
  }
  pair_muhat = -sign * gap;
  pair_mue = sign * mu_e;
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_nrpyleakage_config config = { .nucleon_decay = true };
  const ghl_nrpyleakage_medium medium = {
    .use_decay = true,
    .disable_nucleon_blocking = true,
    .disable_reaction_shift = true,
  };
  const ghl_neutrino_optical_depths tau
        = { .nue = { depth, depth }, .anue = { depth, depth } };
  ghl_neutrino_opacities opacity, combined;
  ghl_neutrino_luminosities lum;
  double R, Q;
  require_success(
        r, NRPyLeakage_compute_neutrino_opacities_with_config(
                 &config, &medium, &eos, rho, 0.5, T, &tau, &opacity));
  require_success(
        r, NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
                 &config, &medium, &eos, rho, 0.5, T, &tau, &combined, &R, &Q));
  require_success(
        r, NRPyLeakage_compute_neutrino_luminosities_with_config(
                 &config, &medium, &eos, 1., 1., 0., 0., 1., 0., 1., rho, 0.5, T, 1.,
                 &tau, &lum));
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
  const int count = 18;
  replay refs[2] = {
    open_replay(directory, "nucleon_decay_leakage_unperturbed.bin", count),
    open_replay(directory, "nucleon_decay_leakage_perturbed.bin", count),
  };
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = decay_chemistry;
  const double binary64_step = nextafter(0., 1.);
  double max_normal = 0., max_subnormal_steps = 0.;
  for(int row = 1; row <= count; ++row) {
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
            ghl_error(
                  "%s row %llu column %d: got %.17g, expected %.17g\n", refs[j].path,
                  (unsigned long long)row, k, observed, target);
          }
          max_subnormal_steps = fmax(max_subnormal_steps, steps);
        }
        else {
          max_normal = fmax(
                max_normal,
                compare(&refs[j], observed, target, decay_leakage_tolerance));
        }
      }
    }
    for(int k = 0; k < 5; ++k) {
      if(states[0][k] != states[1][k]) {
        ghl_error(
              "Unexpected change to nucleon decay input at row %llu column %d\n",
              (unsigned long long)row, k);
      }
    }
    const double density_ratio = states[1][5] / states[0][5];
    const double density_change = fabs(density_ratio - 1.0);
    if(density_change == 0.0 || density_change > 1.e-14 + DBL_EPSILON) {
      ghl_error(
            "Invalid nucleon decay density perturbation at row %llu\n",
            (unsigned long long)row);
    }
    for(int k = 0; k < 5; ++k) {
      if(ghl_pert_test_fail_with_tolerance(
               expected[0][k], actual[0][k], expected[1][k], decay_leakage_tolerance,
               3. * binary64_step)) {
        ghl_error(
              "Nucleon decay perturbation check failed at row %llu column %d "
              "(trusted %.17g, computed %.17g, perturbed %.17g)\n",
              (unsigned long long)row, k, expected[0][k], actual[0][k], expected[1][k]);
      }
    }
  }
  close_replay(&refs[0]);
  close_replay(&refs[1]);
  printf(
        "Nucleon decay leakage: %llu pairs, maximum normal relative error %.9g, "
        "maximum subnormal steps %.0f\n",
        (unsigned long long)count, max_normal, max_subnormal_steps);
}
#endif

int main(int argc, char **argv) {
  const bool has_directory = argc >= 2 && strcmp(argv[1], "--nucleon-decay") != 0
                             && strcmp(argv[1], "--channels") != 0
                             && strcmp(argv[1], "--comparisons") != 0;
  const char *option = has_directory && argc == 3 ? argv[2] : NULL;
  const bool decay = option && strcmp(option, "--nucleon-decay") == 0;
#ifndef GHL_DISABLE_HDF5
  if(option && strcmp(option, "--channels") == 0) {
    run(argv[1], "coherent_fd_midpoints_output.bin", NULL, 2048, coherent_midpoint);
    run(argv[1], "stimulated_cc_unperturbed.bin", "stimulated_cc_perturbed.bin", 6,
        matched_capture);
    run(argv[1], "material_ls220_output.bin", NULL, 168, ls220_opacities);
    run(argv[1], "thermal_channels_output.bin", NULL, 144, thermal_channels);
    run(argv[1], "two_energy_output.bin", NULL, 15, two_energy);
    return 0;
  }
  if(option && strcmp(option, "--comparisons") == 0) {
    run(argv[1], "alpha_scattering_grey_unperturbed.bin",
        "alpha_scattering_grey_perturbed.bin", 3, alpha_scattering_grey);
    run(argv[1], "heavy_nucleus_weakrates_matched_output.bin", NULL, 2400,
        heavy_nucleus_matched);
    ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = pair_chemistry;
    run(argv[1], "thermal_pair_weakrates_output.bin", NULL, 120, thermal_pair_matched);
    printf(
          "WeakRates maximum relative errors for plasmon %.9g and bremsstrahlung %.9g\n",
          thermal_max[0], thermal_max[1]);
    ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = reference_chemistry;
    run(argv[1], "material_capture_unperturbed.bin", "material_capture_perturbed.bin", 2,
        shifted_capture);
    printf(
          "NuRates capture shift ratios maximum relative error %.9g\n",
          capture_ratio_max);
    run(argv[1], "electron_pair_grey_unperturbed.bin",
        "electron_pair_grey_perturbed.bin", 12, grey_pair);
    printf(
          "Grey pair maximum relative errors for forward %.9g reciprocal %.9g "
          "extinction %.9g\n",
          pair_forward_max, pair_inverse_max, pair_extinction_max);
    return 0;
  }
#endif
  if(!has_directory || (argc != 2 && !decay)) {
#ifdef GHL_DISABLE_HDF5
    fprintf(stderr, "Usage: %s REFERENCE_DIR [--nucleon-decay]\n", argv[0]);
#else
    fprintf(
          stderr, "Usage: %s REFERENCE_DIR [--nucleon-decay|--comparisons|--channels]\n",
          argv[0]);
#endif
    return 2;
  }
  run(argv[1], "heavy_nucleus_angular_unperturbed.bin",
      "heavy_nucleus_angular_perturbed.bin", 315, heavy_nucleus);
  run(argv[1], "heavy_nucleus_weakrates_unperturbed.bin",
      "heavy_nucleus_weakrates_perturbed.bin", 1200, heavy_nucleus_grey);
  printf(
        "Heavy-nucleus grey opacity, current maximum relative differences: "
        "%.9g vs exact FD, %.9g vs native WeakRates, %.9g vs matched WeakRates\n",
        nuclear_exact_fd_error, nuclear_native_error, nuclear_matched_error);
  printf(
        "Heavy-nucleus grey opacity, exact FD vs matched WeakRates maximum "
        "relative difference: %.9g\n",
        nuclear_exact_fd_vs_matched_error);
  run(argv[1], "alpha_scattering_nulib_unperturbed.bin",
      "alpha_scattering_nulib_perturbed.bin", 45, alpha_scattering);
  printf(
        "Alpha scattering vs native NuLib, maximum relative error %.9g\n",
        alpha_native_error);
  run(argv[1], "electron_pair_annihilation_unperturbed.bin",
      "electron_pair_annihilation_perturbed.bin", 22, pairs);
  printf(
        "Archived inverse number approximation vs NuRates, maximum relative error "
        "%.9g\n",
        retired_number_error);
#ifndef GHL_DISABLE_HDF5
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = pair_chemistry;
  run(argv[1], "pair_annihilation_energy_unperturbed.bin",
      "pair_annihilation_energy_perturbed.bin", 2, degenerate_pair_annihilation);
#endif
  if(decay) {
    nucleon_decay_moments(argv[1]);
#ifndef GHL_DISABLE_HDF5
    run_decay_leakage(argv[1]);
#endif
  }
  return 0;
}
