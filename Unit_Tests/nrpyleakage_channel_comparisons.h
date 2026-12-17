#ifndef NRPYLEAKAGE_CHANNEL_COMPARISONS_H_
#define NRPYLEAKAGE_CHANNEL_COMPARISONS_H_

#include "ghl_nrpyleakage_material.h"
#include "nrpyleakage_reference_replay.h"

/**
 * @file nrpyleakage_channel_comparisons.h
 * @brief Check prepared material rates and grey opacities without an EOS table.
 */

/** Check both FD moment ratios between adjacent interpolation knots. */
static double coherent_midpoint(replay *r) {
  const double eta = read_double(r);
  const double number = read_double(r);
  const double energy = read_double(r);
  return fmax(
        compare(r, nrpyl_coherent_moment_ratio(eta, false), number, 2.055e-6),
        compare(r, nrpyl_coherent_moment_ratio(eta, true), energy, 1.56e-6));
}

/**
 * Compare the computed value with the stored grey result and return its
 * relative difference from the independent calculation or rate identity.
 */
static double channel_value(const replay *r, const double value) {
  const double archived = read_double(r);
  const double reference = read_double(r);
  compare(r, value, archived, 1.e-10);
  if(reference == 0. || !robust_isfinite(value / reference)) {
    ghl_error(
          "Invalid reference ratio in %s at row %llu\n", r->path,
          (unsigned long long)r->row);
  }
  return reference_relative_error(value, reference);
}

/** Return the signed degeneracy and the two slope ratios at fixed density. */
static double capture_ratios(replay *r, double ratios[2]) {
  const uint64_t species = read_integer(r);
  if(species > 1) {
    ghl_error("Invalid capture species in %s\n", r->path);
  }
  const double T = read_double(r);
  const double eta = read_varied_input(r);
  const ghl_nrpyleakage_config config = { .beta_nue = true, .beta_anue = true };
  ghl_nrpyleakage_moment_pair_v1 opacity[2];
  for(int i = 0; i < 2; ++i) {
    const double z = i == 0 ? eta : 0.;
    const ghl_nrpyleakage_composition state = { 0., z * T, .5, .5 };
    ghl_nrpyleakage_material_rates_v1 rates;
    require_success(
          r, NRPyLeakage_compute_prepared_relaxation_rates_v1(
                   &config, NULL, &state, 1.e12 / NRPyLeakage_units_geom_to_cgs_D, .5, T,
                   &rates, NULL));
    opacity[i] = rates.capture[species].kappa_relaxation;
  }
  ratios[0] = opacity[0].number / opacity[1].number;
  ratios[1] = opacity[0].energy / opacity[1].energy;
  return species ? -eta : eta;
}

/** Apply the production FD fit correction to the independent NuRates ratios. */
static double matched_capture(replay *r) {
  double ratios[2], exact[2][4], fit[2][4];
  const double eta = capture_ratios(r, ratios);
  for(int i = 0; i < 2; ++i) {
    const double z = i == 0 ? eta : 0.;
    for(int k = 0; k < 4; ++k) {
      exact[i][k] = read_double(r);
      require_success(r, NRPyLeakage_Fermi_Dirac_integrals(k + 2, z, &fit[i][k]));
    }
  }
  for(int k = 0; k < 2; ++k) {
    compare(r, ratios[k], read_double(r), 4.19e-4);
  }
  double maximum = 0.;
  for(int k = 0; k < 2; ++k) {
    double correction[2];
    for(int i = 0; i < 2; ++i) {
      correction[i] = (fit[i][k + 2] / exact[i][k + 2]) / (fit[i][k] / exact[i][k]);
    }
    const double reference = read_double(r);
    compare(r, ratios[k], reference, 4.19e-4);
    const double matched = reference * (correction[0] / correction[1]);
    maximum = fmax(maximum, compare(r, ratios[k], matched, 1.e-11));
  }
  return maximum;
}

/** Use the archived LS220 composition directly, with recoil disabled. */
static double ls220_opacities(replay *r) {
  const double rho = read_double(r) / NRPyLeakage_units_geom_to_cgs_D;
  const double T = read_double(r);
  const double Ye = read_double(r);
  ghl_nrpyleakage_composition state;
  state.muhat = read_double(r);
  state.mu_e = read_double(r);
  state.X_n = read_double(r);
  state.X_p = read_double(r);
  const ghl_nrpyleakage_config config = { .beta_nue = true,
                                          .beta_anue = true,
                                          .scatter_neutrons = true,
                                          .scatter_protons = true };
  ghl_nrpyleakage_material_rates_v1 rates;
  require_success(
        r, NRPyLeakage_compute_prepared_relaxation_rates_v1(
                 &config, NULL, &state, rho, Ye, T, &rates, NULL));
  double maximum = 0.;
  for(int s = 0; s < 2; ++s) {
    maximum = fmax(maximum, channel_value(r, rates.capture[s].kappa_relaxation.number));
    maximum = fmax(maximum, channel_value(r, rates.capture[s].kappa_relaxation.energy));
  }
  for(int i = 0; i < 3; ++i) {
    for(int s = 0; s < 3; ++s) {
      maximum = fmax(maximum, channel_value(r, rates.species[s].scatter_free.energy));
    }
  }
  return maximum;
}

/** At half LTE the net heavy source is half the four-species emissivity. */
static double heavy_channel(replay *r, const ghl_nrpyleakage_material_rates_v1 *rates) {
  const ghl_nrpyleakage_moment_pair_v1 emission = rates->heavy_thermal_emission;
  const ghl_nrpyleakage_moment_pair_v1 eq = rates->species[2].equilibrium;
  const double kn = emission.number / (eq.number * NRPyLeakage_c_light);
  const double ke = emission.energy / (eq.energy * NRPyLeakage_c_light);
  double maximum = 0.;
  for(int i = 0; i < 2; ++i) {
    maximum = fmax(maximum, channel_value(r, 4 * emission.number));
    maximum = fmax(maximum, channel_value(r, 4 * emission.energy));
    maximum = fmax(maximum, channel_value(r, kn));
    maximum = fmax(maximum, channel_value(r, ke));
  }
  for(int i = 0; i < 2; ++i) {
    maximum = fmax(maximum, channel_value(r, 2 * emission.number));
    maximum = fmax(maximum, channel_value(r, 2 * emission.energy));
    maximum = fmax(maximum, channel_value(r, ke));
  }
  return maximum;
}

/** Apply the same fraction of equilibrium to both members and both moments. */
static double electron_channel(
      replay *r,
      const int process,
      const ghl_nrpyleakage_pair_coefficients *pair) {
  const ghl_neutrino_opacities base = { 0 };
  ghl_neutrino_opacities transport;
  double maximum = 0.;
  for(int i = 0; i < 3; ++i) {
    const double fraction = (process == 0 && i == 2) ? 1. : .25 + .5 * i;
    ghl_nrpyleakage_pair_radiation rad = { 0 };
    for(int s = 0; s < 2; ++s) {
      rad.n[s] = fraction * pair->n_eq[s];
      rad.J[s] = fraction * pair->J_eq[s];
    }
    ghl_nrpyleakage_pair_sources net;
    require_success(
          r, NRPyLeakage_compute_pair_sources(pair, &rad, &base, &net, &transport));
    if(process == 0) {
      for(int s = 0; s < 2; ++s) {
        maximum = fmax(maximum, channel_value(r, net.number_source));
      }
      for(int s = 0; s < 2; ++s) {
        maximum = fmax(maximum, channel_value(r, net.energy_source[s]));
      }
      if(i == 2) {
        maximum = fmax(maximum, channel_value(r, net.number_source));
        for(int s = 0; s < 2; ++s) {
          maximum = fmax(maximum, channel_value(r, net.energy_source[s]));
        }
      }
    }
    else {
      const double number = pair->eta_N[process];
      const double energy = pair->eta_E[0][process];
      maximum = fmax(maximum, channel_value(r, number));
      maximum = fmax(maximum, channel_value(r, energy));
      maximum = fmax(maximum, channel_value(r, net.number_source));
      maximum = fmax(maximum, channel_value(r, net.energy_source[0]));
      maximum = fmax(maximum, channel_value(r, number - net.number_source));
      maximum = fmax(maximum, channel_value(r, energy - net.energy_source[0]));
    }
  }
  return maximum;
}

/** Isolate each scattering and pair process at zero neutrino degeneracy. */
static double thermal_channels(replay *r) {
  const double rho = read_double(r) / NRPyLeakage_units_geom_to_cgs_D;
  const double T = read_double(r);
  const double Ye = read_double(r);
  const double mu = T * read_double(r);
  const ghl_nrpyleakage_composition state = { mu, mu, 1. - Ye, Ye };
  const ghl_nrpyleakage_config channels[]
        = { { .scatter_neutrons = true, .scatter_protons = true },
            { .pair_nux_anux = true },
            { .plasmon_nux_anux = true },
            { .brems_nux_anux = true },
            { .pair_nue_anue = true },
            { .plasmon_nue_anue = true },
            { .brems_nue_anue = true } };
  double maximum = 0.;
  for(int i = 0; i < 7; ++i) {
    const ghl_nrpyleakage_medium medium = { .disable_nucleon_blocking = i == 0 };
    ghl_nrpyleakage_material_rates_v1 rates;
    ghl_nrpyleakage_pair_coefficients pair;
    require_success(
          r, NRPyLeakage_compute_prepared_material_rates_v1(
                   &channels[i], &medium, &state, rho, Ye, T, &rates, &pair));
    if(i == 0) {
      for(int j = 0; j < 6; ++j) {
        for(int s = 0; s < 3; ++s) {
          maximum
                = fmax(maximum, channel_value(r, rates.species[s].scatter_free.energy));
        }
      }
    }
    else if(i <= 3) {
      maximum = fmax(maximum, heavy_channel(r, &rates));
    }
    else {
      maximum = fmax(maximum, electron_channel(r, i - 4, &pair));
    }
  }
  return maximum;
}

/** Compare forward pair gain and inverse bremsstrahlung with two-energy integrals. */
static double two_energy(replay *r) {
  const double T = read_double(r);
  const double mu = T * read_double(r);
  const double rho = 1.e12 / NRPyLeakage_units_geom_to_cgs_D;
  const ghl_nrpyleakage_composition state = { mu, mu, .9, .1 };
  const ghl_neutrino_opacities base = { 0 };
  double maximum = 0.;
  for(int i = 0; i < 2; ++i) {
    const ghl_nrpyleakage_config config
          = { .pair_nue_anue = i == 0, .brems_nue_anue = i == 1 };
    ghl_nrpyleakage_material_rates_v1 rates;
    ghl_nrpyleakage_pair_coefficients pair;
    require_success(
          r, NRPyLeakage_compute_prepared_material_rates_v1(
                   &config, NULL, &state, rho, .1, T, &rates, &pair));
    for(int j = 0; j < 2; ++j) {
      const double fraction = .5 * (i + j);
      ghl_nrpyleakage_pair_radiation rad = { 0 };
      for(int s = 0; s < 2; ++s) {
        rad.n[s] = fraction * pair.n_eq[s];
        rad.J[s] = fraction * pair.J_eq[s];
      }
      ghl_nrpyleakage_pair_sources on, off;
      ghl_neutrino_opacities transport;
      pair.pair_inverse = ghl_pair_inverse_default;
      require_success(
            r, NRPyLeakage_compute_pair_sources(&pair, &rad, &base, &on, &transport));
      if(i == 0) {
        maximum = fmax(maximum, channel_value(r, on.number_source));
        for(int s = 0; s < 2; ++s) {
          maximum = fmax(maximum, channel_value(r, on.energy_source[s]));
        }
      }
      else {
        pair.pair_inverse = ghl_pair_inverse_off;
        require_success(
              r, NRPyLeakage_compute_pair_sources(&pair, &rad, &base, &off, &transport));
        const double kn = (off.number_source - on.number_source)
                          / (rad.n[0] * NRPyLeakage_c_light);
        maximum = fmax(maximum, channel_value(r, kn));
        maximum
              = fmax(maximum, channel_value(r, on.extinction[0] / NRPyLeakage_c_light));
      }
    }
  }
  return maximum;
}
#endif
