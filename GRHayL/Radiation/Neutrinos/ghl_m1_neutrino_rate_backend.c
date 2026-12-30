#include "ghl_m1_neutrino_rate_backend.h"
#include "ghl_m1_neutrino_inelastic.h"
#include "ghl_neutrino_rate_provider_private.h"

#ifdef GHL_DISABLE_HDF5

#define BACKEND_STUB_UNUSED(value) ((void)(value))

ghl_error_codes_t ghl_m1_neutrino_rate_backend_initialize(void) {
  return ghl_error_used_disabled_hdf5;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_temperature_from_eps(
      const ghl_eos_parameters *restrict eos,
      double rho,
      double Ye,
      double eps,
      double *restrict T) {
  BACKEND_STUB_UNUSED(eos);
  BACKEND_STUB_UNUSED(rho);
  BACKEND_STUB_UNUSED(Ye);
  BACKEND_STUB_UNUSED(eps);
  BACKEND_STUB_UNUSED(T);
  return ghl_error_used_disabled_hdf5;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_thermo_from_T(
      const ghl_eos_parameters *restrict eos,
      double rho,
      double Ye,
      double T,
      double *restrict muhat,
      double *restrict mu_e,
      double *restrict mu_p,
      double *restrict mu_n,
      double *restrict X_n,
      double *restrict X_p) {
  BACKEND_STUB_UNUSED(eos);
  BACKEND_STUB_UNUSED(rho);
  BACKEND_STUB_UNUSED(Ye);
  BACKEND_STUB_UNUSED(T);
  BACKEND_STUB_UNUSED(muhat);
  BACKEND_STUB_UNUSED(mu_e);
  BACKEND_STUB_UNUSED(mu_p);
  BACKEND_STUB_UNUSED(mu_n);
  BACKEND_STUB_UNUSED(X_n);
  BACKEND_STUB_UNUSED(X_p);
  return ghl_error_used_disabled_hdf5;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_assemble_with_medium(
      const ghl_nrpyleakage_medium *medium,
      bool ordinary,
      int channel_mask,
      double nu_x_multiplicity,
      double rho,
      double T,
      double Ye,
      double muhat,
      double mu_e,
      double mu_p,
      double mu_n,
      double X_n,
      double X_p,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double mismatch[ghl_m1_neutrino_species_count],
      bool mismatch_valid[ghl_m1_neutrino_species_count]) {
  BACKEND_STUB_UNUSED(medium);
  BACKEND_STUB_UNUSED(ordinary);
  BACKEND_STUB_UNUSED(channel_mask);
  BACKEND_STUB_UNUSED(nu_x_multiplicity);
  BACKEND_STUB_UNUSED(rho);
  BACKEND_STUB_UNUSED(T);
  BACKEND_STUB_UNUSED(Ye);
  BACKEND_STUB_UNUSED(muhat);
  BACKEND_STUB_UNUSED(mu_e);
  BACKEND_STUB_UNUSED(mu_p);
  BACKEND_STUB_UNUSED(mu_n);
  BACKEND_STUB_UNUSED(X_n);
  BACKEND_STUB_UNUSED(X_p);
  BACKEND_STUB_UNUSED(rates);
  BACKEND_STUB_UNUSED(mismatch);
  BACKEND_STUB_UNUSED(mismatch_valid);
  return ghl_error_used_disabled_hdf5;
}

#undef BACKEND_STUB_UNUSED

#else

#include "ghl_m1_neutrino_implicit.h"
#include "ghl_nrpyeos_tabulated.h"
#include "ghl_nrpyleakage.h"
#include "ghl_nrpyleakage_legacy_rates.h"
#include "ghl_nrpyleakage_material.h"
#include "ghl_pair_forward_blocking.h"
#include <float.h>
#include <math.h>
#include <string.h>

static double log_sum(double x, double y) {
  if(x == -INFINITY) {
    return y;
  }
  if(y == -INFINITY) {
    return x;
  }
  return fmax(x, y) + log1p(exp(-fabs(x - y)));
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_initialize(void) { return ghl_success; }

ghl_error_codes_t ghl_m1_neutrino_rate_backend_temperature_from_eps(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Ye,
      const double eps,
      double *restrict T) {
  double candidate = *T;
  const ghl_error_codes_t error
        = ghl_tabulated_compute_T_from_eps(eos, rho, Ye, eps, &candidate);
  if(error != ghl_success) {
    return error;
  }
  if(!isfinite(candidate) || candidate <= 0.0) {
    return ghl_error_m1_microphysics_failure;
  }
  *T = candidate;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_thermo_from_T(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Ye,
      const double T,
      double *restrict muhat,
      double *restrict mu_e,
      double *restrict mu_p,
      double *restrict mu_n,
      double *restrict X_n,
      double *restrict X_p) {
  double candidate_muhat = 0.0, candidate_mu_e = 0.0, candidate_mu_p = 0.0;
  double candidate_mu_n = 0.0, candidate_X_n = 0.0, candidate_X_p = 0.0;
  ghl_error_codes_t error = ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T(
        eos, rho, Ye, T, &candidate_muhat, &candidate_mu_e, &candidate_mu_p,
        &candidate_mu_n, &candidate_X_n, &candidate_X_p);
  if(error != ghl_success) {
    return error;
  }
  if(!isfinite(candidate_mu_e) || !isfinite(candidate_mu_p) || !isfinite(candidate_mu_n)
     || !isfinite(candidate_muhat)) {
    return ghl_error_m1_microphysics_failure;
  }
  double normalized_X_n = candidate_X_n, normalized_X_p = candidate_X_p;
  error = NRPyLeakage_normalize_free_fractions(
        candidate_X_n, candidate_X_p, &normalized_X_n, &normalized_X_p);
  if(error != ghl_success) {
    return ghl_error_m1_microphysics_failure;
  }
  *muhat = candidate_muhat;
  *mu_e = candidate_mu_e;
  *mu_p = candidate_mu_p;
  *mu_n = candidate_mu_n;
  *X_n = normalized_X_n;
  *X_p = normalized_X_p;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_assemble_with_medium(
      const ghl_nrpyleakage_medium *medium,
      bool ordinary,
      const int channel_mask,
      const double nu_x_multiplicity,
      const double rho,
      const double T,
      const double Ye,
      const double muhat,
      const double mu_e,
      const double mu_p,
      const double mu_n,
      const double X_n,
      const double X_p,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double beta_kirchhoff_relative_mismatch[ghl_m1_neutrino_species_count],
      bool beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_species_count]) {

  if(!isfinite(mu_p) || !isfinite(mu_n) || nu_x_multiplicity != 4.0) {
    return ghl_error_m1_microphysics_failure;
  }
  const int mask = channel_mask;
  const ghl_nrpyleakage_config config = {
    .beta_nue = mask & m1_beta_nue,
    .beta_anue = mask & m1_beta_anue,
    .nucleon_decay = mask & m1_decay,
    .scatter_neutrons = mask & m1_neutrons,
    .scatter_protons = mask & m1_protons,
    .coherent_scattering = mask & m1_nuclei,
    .alpha_scattering = mask & m1_nuclei,
    .nc_recoil
    = NRPyLeakage_enable_nc_recoil_form_factors && medium && !medium->disable_nc_recoil,
    .pair_nue_anue = mask & m1_electron_pair,
    .pair_nux_anux = mask & m1_heavy_pair,
    .plasmon_nue_anue = mask & m1_electron_plasmon,
    .plasmon_nux_anux = mask & m1_heavy_plasmon,
    .brems_nue_anue = mask & m1_electron_brems,
    .brems_nux_anux = mask & m1_heavy_brems,
  };
  const ghl_nrpyleakage_composition composition = { muhat, mu_e, X_n, X_p };
  ghl_nrpyleakage_material_rates_v1 material;
  ghl_nrpyleakage_pair_coefficients pair = { 0 };
  const bool pairs
        = config.pair_nue_anue || config.plasmon_nue_anue || config.brems_nue_anue;
  const double eta[] = { (mu_e - muhat) / T, (muhat - mu_e) / T, 0.0 };
  const double L0 = NRPyLeakage_units_geom_to_cgs_L;
  const double t0 = NRPyLeakage_units_geom_to_cgs_T;
  const double E0
        = NRPyLeakage_units_geom_to_cgs_M * NRPyLeakage_c_light * NRPyLeakage_c_light;
  const double volume = L0 * L0 * L0;
  const double number_emissivity_conversion = volume * t0;
  const double energy_density_conversion = NRPyLeakage_MeV_to_erg * volume / E0;
  const double energy_emissivity_conversion = NRPyLeakage_MeV_to_erg * volume * t0 / E0;
  // In the Boltzmann tail F3 = 6 exp(eta) to binary64 precision.
  // Request the logarithms before either unit system loses the energy
  // target to underflow.
  const double minority = -fabs(eta[0]);
  const bool dilute = minority < -40.0
                      && minority + log(24.0 * M_PI / NRPyLeakage_hc3) + 4.0 * log(T)
                                     + log(energy_density_conversion)
                               < log(DBL_MIN);
  const bool block_brems
        = config.brems_nue_anue && medium && medium->m1_brems_blocking
          && nrpyl_pair_inverse_enabled(
                medium->pair_inverse, ghl_m1_neutrino_pair_process_bremsstrahlung);
  const bool inverse_ann
        = config.pair_nue_anue && medium && medium->m1_inverse_annihilation;
  ghl_nrpyleakage_log_lte logs;
  ghl_error_codes_t err;
  if(dilute || block_brems || inverse_ann) {
    err = NRPyLeakage_compute_prepared_material_rates_log_lte(
          &config, medium, &composition, rho, Ye, T, &material, pairs ? &pair : NULL,
          &logs);
  }
  else if(
        !ordinary && !beta_kirchhoff_relative_mismatch
        && !beta_kirchhoff_mismatch_valid) {
    err = NRPyLeakage_compute_prepared_relaxation_rates_v1(
          &config, medium, &composition, rho, Ye, T, &material, pairs ? &pair : NULL);
  }
  else {
    err = NRPyLeakage_compute_prepared_material_rates_v1(
          &config, medium, &composition, rho, Ye, T, &material, pairs ? &pair : NULL);
  }
  if(err != ghl_success) {
    return err == ghl_error_nrpyleakage_blocking
                       || err == ghl_error_nrpyleakage_nonfinite_output
                       || !isfinite(mu_e) || !isfinite(muhat)
                 ? ghl_error_m1_microphysics_failure
                 : err;
  }
  // The two electron flavors share the LTE pair-event gain. Both
  // energy gains coincide at LTE, before the trial asymmetry correction.
  const int ann = ghl_m1_neutrino_pair_process_pair;
  const int pl = ghl_m1_neutrino_pair_process_plasmon;
  const int br = ghl_m1_neutrino_pair_process_bremsstrahlung;
  const bool precompute = dilute || block_brems || inverse_ann;
  const unsigned int inverse = medium ? medium->pair_inverse : 0;
  double ln = -INFINITY, le = -INFINITY;
  if(precompute) {
    if(nrpyl_pair_inverse_enabled(inverse, pl)) {
      ln = logs.plasmon.number;
      le = logs.plasmon.energy;
    }
    if(inverse_ann && pair.has_log_annihilation) {
      const double vacancy = ghl_pair_log_vacancy(pair.log_annihilation_odds[0], 0, 0)
                             + ghl_pair_log_vacancy(pair.log_annihilation_odds[1], 0, 0);
      ln = log_sum(ln, pair.log_annihilation_number + vacancy);
      le = log_sum(le, pair.log_annihilation_energy + vacancy);
    }
    else if(inverse_ann && pair.eta_N[ann] > 0.0) {
      ln = log_sum(ln, log(pair.eta_N[ann]));
      le = log_sum(le, log(pair.eta_E[0][ann]));
    }
    if(nrpyl_pair_inverse_enabled(inverse, br) && pair.eta_N[br] > 0.0) {
      const double a = NRPyLeakage_Brems_C2 / NRPyLeakage_Brems_C1;
      const double vacancy = block_brems ? ghl_pair_log_vacancy(eta[0] - a, 0, 0)
                                                 + ghl_pair_log_vacancy(eta[1] - a, 0, 0)
                                         : 0.0;
      ln = log_sum(ln, log(pair.eta_N[br]) + vacancy);
      le = log_sum(le, log(pair.eta_E[0][br]) + vacancy);
    }
  }
  for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    const ghl_nrpyleakage_species_rates_v1 *rr = &material.species[s];
    ghl_m1_neutrino_rates *const out = &rates[s];
    const double multiplicity = s == ghl_m1_neutrino_nux ? nu_x_multiplicity : 1.0;
    if(beta_kirchhoff_relative_mismatch) {
      beta_kirchhoff_relative_mismatch[s] = 0.0;
    }
    if(beta_kirchhoff_mismatch_valid) {
      beta_kirchhoff_mismatch_valid[s] = s < 2 && material.capture_selected[s];
    }
    *out = (ghl_m1_neutrino_rates){ 0 };
    out->species = (ghl_m1_neutrino_species_t)s;
    out->lepton_weight = ghl_m1_species_lepton_weight(out->species);
    const double raw_n_eq = multiplicity * rr->equilibrium.number * volume;
    const double raw_J_eq
          = multiplicity * rr->equilibrium.energy * energy_density_conversion;
    out->dilute_lte = dilute && s != ghl_m1_neutrino_nux;
    const bool tail = out->dilute_lte && eta[s] < 0.0;
    // Prepared material rates require positive moments outside the log
    // tail. Multiplicity and volume only increase the number moment, but
    // converting energy to geometric units can still underflow.
    if(!tail && raw_J_eq <= 0.0) {
      return ghl_error_m1_microphysics_failure;
    }
    out->n_eq = tail ? exp(logs.equilibrium[s].number + log(volume)) : raw_n_eq;
    out->mean_energy
          = tail ? 3.0 * T * (energy_density_conversion / volume) : raw_J_eq / raw_n_eq;
    out->J_eq = tail ? out->n_eq * out->mean_energy : raw_J_eq;

    if(s != ghl_m1_neutrino_nux) {
      const ghl_nrpyleakage_cc_rates_v1 *cc = &material.capture[s];
      if(beta_kirchhoff_relative_mismatch) {
        const double beta = cc->eta_blocked.number * number_emissivity_conversion;
        const double kirchhoff = cc->kappa_absorption.number * L0 * out->n_eq;
        beta_kirchhoff_relative_mismatch[s]
              = fabs(beta - kirchhoff)
                / fmax(fmax(fabs(beta), fabs(kirchhoff)), DBL_MIN);
      }
      const ghl_nrpyleakage_moment_pair_v1 opacity
            = ordinary || !material.capture_relaxation_eligible ? cc->kappa_absorption
                                                                : cc->kappa_relaxation;
      out->kappa_a_N_cc = out->kappa_a_N = opacity.number * L0;
      out->kappa_a_E = opacity.energy * L0;
      out->pair_inverse = medium ? medium->pair_inverse : 0;
      out->annihilation_vacuum = pair.annihilation_vacuum;
      if(pair.has_log_annihilation) {
        out->log_annihilation = (ghl_m1_neutrino_log_annihilation){
          .active = true,
          .use_trial_vacancy = !medium || !medium->disable_pair_vacancy,
          .log_number = pair.log_annihilation_number + log(number_emissivity_conversion),
          .log_energy = pair.log_annihilation_energy + log(energy_emissivity_conversion),
          .log_odds = { pair.log_annihilation_odds[0], pair.log_annihilation_odds[1] }
        };
      }
      for(int c = 0; c < ghl_nrpyleakage_pair_process_count; ++c) {
        out->eta_N_pair[c] = pair.eta_N[c] * number_emissivity_conversion;
        out->eta_E_pair[c] = pair.eta_E[s][c] * energy_emissivity_conversion;
      }
      out->block_brems = block_brems;
      out->inverse_annihilation = inverse_ann;
      // Conversion can underflow a blocked energy that is still
      // representable after unblocking. Keep its logarithm in that case.
      if(!pair.has_log_annihilation && pair.eta_E[s][ann] > 0.0
         && !isnormal(out->eta_E_pair[ann])) {
        const double *odds = pair.annihilation_vacuum.unblocking;
        const double gain = log1p(odds[0]) + log1p(odds[1]);
        out->log_annihilation = (ghl_m1_neutrino_log_annihilation){
          .active = true,
          .use_trial_vacancy = odds[0] > 0 || odds[1] > 0,
          .log_number = log(pair.eta_N[ann]) + log(number_emissivity_conversion) + gain,
          .log_energy
          = log(pair.eta_E[s][ann]) + log(energy_emissivity_conversion) + gain,
          .log_odds = { odds[0] > 0 ? log(odds[0]) : -DBL_MAX,
                        odds[1] > 0 ? log(odds[1]) : -DBL_MAX }
        };
      }
      if(precompute) {
        out->dilute_pair_inverse = inverse;
        if(dilute) {
          out->eta_N_pair[pl]
                = exp(logs.plasmon.number + log(number_emissivity_conversion));
          out->eta_E_pair[pl]
                = exp(logs.plasmon.energy + log(energy_emissivity_conversion));
        }
        const double log_time_volume = log(t0 / volume);
        const double cn = ln - logs.equilibrium[0].number - logs.equilibrium[1].number
                          + log_time_volume;
        const double ce = le - logs.equilibrium[s].energy
                          - logs.equilibrium[1 - s].number + log_time_volume;
        out->scaled_inverse = isfinite(cn) && cn < log(DBL_MIN);
        const double shift = out->scaled_inverse ? DBL_MAX_EXP * log(2.0) : 0;
        out->inverse_number = exp(cn + shift);
        out->inverse_energy = exp(ce + shift);
      }
    }
    else {
      // Thermal emissivities and equilibrium moments are per heavy species.
      out->kappa_a_N
            = material.heavy_thermal_emission.number * t0 / rr->equilibrium.number;
      out->kappa_a_E
            = material.heavy_thermal_emission.energy * t0 / rr->equilibrium.energy;
    }
    out->kappa_s_energy_squared = rr->scatter_e2.energy * L0;
    out->kappa_s_fixed = rr->scatter_fixed.energy * L0;
    out->kappa_s = out->kappa_s_energy_squared + out->kappa_s_fixed;
    out->kappa_tr = out->kappa_a_E + out->kappa_s;
    out->eta_N = out->kappa_a_N * out->n_eq;
    out->eta_E = out->kappa_a_E * out->J_eq;
    out->eta_N_cc = out->kappa_a_N_cc * out->n_eq;
    out->spectral = (ghl_m1_neutrino_spectral_data){
      .available = true,
      .temperature_MeV = T,
      .mu_e_MeV = mu_e,
      .eta = eta[s],
      .sign = (int)out->lepton_weight,
      .use_decay
      = s != ghl_m1_neutrino_nux && medium && medium->use_decay && config.nucleon_decay,
    };
    const int inelastic_channel[] = {
      [ghl_m1_neutrino_nue] = ghl_neutrino_rate_channel_nue_inelastic_scattering,
      [ghl_m1_neutrino_anue] = ghl_neutrino_rate_channel_anue_inelastic_scattering,
      [ghl_m1_neutrino_nux] = ghl_neutrino_rate_channel_inelastic_scattering,
    };
    out->inelastic_scattering = (mask & inelastic_channel[s]) != 0;
    if(out->inelastic_scattering) {
      // Calibrate the FD scattering coordinates to the provider's LTE moments.
      double fd_number, fd_energy;
      if(ghl_m1_neutrino_inelastic_equilibrium_moments(
               T, eta[s], multiplicity, &fd_number, &fd_energy)
         != ghl_success) {
        return ghl_error_m1_microphysics_failure;
      }
      out->inelastic_number_scale = out->n_eq / fd_number;
      out->inelastic_energy_scale = out->J_eq / fd_energy;
    }
  }
  return ghl_success;
}

#endif /* GHL_DISABLE_HDF5 */

ghl_error_codes_t ghl_m1_neutrino_rate_backend_assemble(
      int channel_mask,
      double nu_x_multiplicity,
      double rho,
      double T,
      double Ye,
      double muhat,
      double mu_e,
      double mu_p,
      double mu_n,
      double X_n,
      double X_p,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double beta_kirchhoff_relative_mismatch[ghl_m1_neutrino_species_count],
      bool beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_species_count]) {
  return ghl_m1_neutrino_rate_backend_assemble_with_medium(
        NULL, false, channel_mask, nu_x_multiplicity, rho, T, Ye, muhat, mu_e, mu_p,
        mu_n, X_n, X_p, rates, beta_kirchhoff_relative_mismatch,
        beta_kirchhoff_mismatch_valid);
}
