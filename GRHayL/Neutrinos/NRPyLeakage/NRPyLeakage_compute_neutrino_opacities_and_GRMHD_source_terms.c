#include "NRPyLeakage_interactions.h"
#include "NRPyLeakage_material_rates_private.h"
#include "NRPyLeakage_pair_range.h"
#include "NRPyLeakage_rate_helpers.h"
#include "ghl_nrpyleakage_material.h"
#include "ghl_radiation.h"

/* Keep the generated name for the function that replaces nonfinite cgs values with the floor. */
#define EnsureFinite(x) nrpyl_finite_cgs_or_floor(x)

/*
 * Recover the explicit electron-flavor plasmon moments when intermediate
 * powers or blocking factors exceed the floating-point range.
 */
static ghl_nrpyleakage_moment_pair_v1 nrpyl_plasmon_logs(
      const double T,
      const double eta_e,
      const double eta_nue,
      const double eta_anue,
      double weak_strength) {
  const double g = NRPyLeakage_gamma_0 * hypot(M_PI / sqrt(3.), eta_e);
  // Keep the logarithms finite even when exp(-g) underflows. Only the callers that
  // request linear emissivities exponentiate these rates.
  const double x = 1. + .5 * g * (g / (g + 1.));
  const double log_T = log(T);
  const double log_number
        = log(weak_strength * M_PI * M_PI * M_PI * NRPyLeakage_beta
              / (3. * NRPyLeakage_alpha_fs * NRPyLeakage_hc3 * NRPyLeakage_hc3))
          + 8. * log_T + 6. * log(g) + log1p(g) - g - nrpyl_softplus(eta_nue - x)
          - nrpyl_softplus(eta_anue - x);
  return (ghl_nrpyleakage_moment_pair_v1){ log_number, log_number + log_T + log(x) };
}

/* Recover both moments before rounding either of them. */
static bool nrpyl_bremsstrahlung_from_log(
      double T,
      double rho_cgs,
      double X_n,
      double X_p,
      double *number,
      double *energy) {
  const double scale = fmax(X_n, X_p);
  if(scale == 0.0) {
    *number = *energy = 0.0;
    return true;
  }
  const double log_number
        = log(NRPyLeakage_Brems_C1 * NRPyLeakage_Brems_zeta) + 4.5 * log(T)
          + 2.0 * (log(rho_cgs) + log(scale))
          + log(nrpyl_bremsstrahlung_composition(X_n / scale, X_p / scale));
  const double log_mean = log(NRPyLeakage_Brems_C2 / NRPyLeakage_Brems_C1) + log(T);
  return nrpyl_material_from_log(log_number, number)
         && nrpyl_material_from_log(log_number + log_mean, energy);
}

static ghl_error_codes_t nrpyl_prepare_thermal(
      const ghl_nrpyleakage_config *config,
      const nrpyl_material_state *state,
      double T,
      double eta_e,
      const double eta[3],
      bool leakage,
      bool packet,
      nrpyl_thermal_rates *r) {
  const bool electron = leakage || packet;
  const ghl_error_codes_t error
        = nrpyl_prepare_pair_rates(config, electron, T, state->mu_e, eta_e, eta, r);
  if(error != ghl_success) {
    return error;
  }
  const bool electron_brems
        = electron && (config->brems_nui_anui || config->brems_nue_anue);
  const bool heavy_brems = config->brems_nui_anui || config->brems_nux_anux;
  if(electron_brems || heavy_brems) {
    const double T45 = pow(T, 4.5);
    const double composition = nrpyl_bremsstrahlung_composition(state->X_n, state->X_p);
    const double number
          = nrpyl_bremsstrahlung_number_from_factors(T45, state->rho_cgs, composition);
    nrpyl_beta_moments brems;
    brems.number = leakage ? EnsureFinite(number) : number;
    const double energy = nrpyl_bremsstrahlung_energy_rate(T, brems.number);
    brems.energy = leakage ? EnsureFinite(energy) : energy;
    if(!leakage || packet) {
      const double linear[] = { number, energy, T45, composition };
      r->brems_lost_range
            = !nrpyl_material_all_normal(linear, sizeof linear / sizeof *linear);
    }
    if(!leakage && r->brems_lost_range
       && !nrpyl_bremsstrahlung_from_log(
             T, state->rho_cgs, state->X_n, state->X_p, &brems.number, &brems.energy)) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
    if(electron_brems) {
      r->electron_brems = brems;
    }
    if(heavy_brems) {
      r->heavy_brems = brems;
    }
  }
  return ghl_success;
}

static ghl_error_codes_t nrpyl_pair_packet(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      const nrpyl_material_state *state,
      double T,
      double eta_e,
      const double eta[3],
      const nrpyl_fermi_integrals fermi[3],
      const nrpyl_thermal_rates *r,
      const ghl_nrpyleakage_material_rates_v1 *resolved,
      bool log_lte,
      ghl_nrpyleakage_pair_coefficients *coefficients) {
  ghl_nrpyleakage_pair_coefficients packet
        = { .eta_N
            = { EnsureFinite(r->annihilation.number),
                EnsureFinite(r->electron_plasmon.number), r->electron_brems.number },
            .pair_inverse = medium ? medium->pair_inverse : ghl_pair_inverse_default };

  for(int s = 0; s < 2; ++s) {
    if(resolved != NULL) {
      packet.n_eq[s] = resolved->species[s].equilibrium.number;
      packet.J_eq[s] = resolved->species[s].equilibrium.energy;
    }
    else if(
          !nrpyl_material_equilibrium(
                T, eta[s], fermi[s].F2, nrpyl_equilibrium_number_scale(T), 2,
                &packet.n_eq[s])
          || !nrpyl_material_equilibrium(
                T, eta[s], fermi[s].F3, nrpyl_equilibrium_energy_scale(T), 3,
                &packet.J_eq[s])) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
  }
  if(!ghl_pair_inverse_valid(packet.pair_inverse)) {
    return ghl_error_nrpyleakage_pair_invalid;
  }
  double energy[ghl_nrpyleakage_pair_process_count]
        = { EnsureFinite(r->annihilation.energy),
            EnsureFinite(r->electron_plasmon.energy), r->electron_brems.energy };
  if(resolved == NULL && (config->brems_nui_anui || config->brems_nue_anue)
     && r->brems_lost_range
     && !nrpyl_bremsstrahlung_from_log(
           T, state->rho_cgs, state->X_n, state->X_p,
           &packet.eta_N[ghl_nrpyleakage_pair_bremsstrahlung],
           &energy[ghl_nrpyleakage_pair_bremsstrahlung])) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  if(config->plasmon_nue_anue
     && !(nrpyl_isnormal(r->electron_plasmon.number)
          && nrpyl_isnormal(r->electron_plasmon.energy)
          && r->plasmon.gamma <= -log(DBL_MIN))) {
    const int channel = ghl_nrpyleakage_pair_plasmon;
    if(nrpyl_isnormal(r->plasmon.number_prefactor * NRPyLeakage_alpha_fs)
       && nrpyl_isnormal(r->T8) && r->plasmon.gamma <= -log(DBL_MIN)) {
      // Reuse the ordinary numerator and spectral mean when only the blocking
      // denominator lost range.
      const double log_half
            = -.5
              * (nrpyl_softplus(eta[0] + r->plasmon.blocking_exponent)
                 + nrpyl_softplus(eta[1] + r->plasmon.blocking_exponent));
      const double vacancy_half = exp(log_half);
      const double first = (NRPyLeakage_C_V * NRPyLeakage_C_V)
                           * r->plasmon.number_prefactor * vacancy_half;
      const double weighted = first * r->plasmon.mean_energy;
      if(nrpyl_isnormal(vacancy_half) && nrpyl_isnormal(first)
         && nrpyl_isnormal(weighted)) {
        packet.eta_N[channel] = first * vacancy_half;
        energy[channel] = weighted * vacancy_half;
      }
      else {
        const double log_N = log(r->plasmon.number_prefactor)
                             + log(NRPyLeakage_C_V * NRPyLeakage_C_V) + 2. * log_half;
        packet.eta_N[channel] = nrpyl_pair_exp(log_N);
        energy[channel] = nrpyl_pair_exp(log_N + log(r->plasmon.mean_energy));
      }
    }
    else {
      const ghl_nrpyleakage_moment_pair_v1 log_rate = nrpyl_plasmon_logs(
            T, eta_e, eta[0], eta[1], NRPyLeakage_C_V * NRPyLeakage_C_V);
      packet.eta_N[channel] = nrpyl_pair_exp(log_rate.number);
      energy[channel] = nrpyl_pair_exp(log_rate.energy);
    }
  }
  if(config->plasmon_nue_anue
     && (!robust_isfinite(packet.eta_N[ghl_nrpyleakage_pair_plasmon])
         || !robust_isfinite(energy[ghl_nrpyleakage_pair_plasmon]))) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  const bool log_annihilation
        = config->pair_nue_anue
          && !(nrpyl_isnormal(r->pair.prefactor) && nrpyl_isnormal(r->pair.phase_space)
               && nrpyl_isnormal(r->T8) && nrpyl_isnormal((32 * r->T9))
               && nrpyl_isnormal(r->annihilation.number)
               && nrpyl_isnormal(r->annihilation.energy)
               && r->blocking.denominator <= DBL_MAX / 2.);
  if(log_annihilation) {
    const ghl_error_codes_t error = nrpyl_pair_extract_log_annihilation_weighted(
          T, eta_e, eta, r->F3, r->F4, NRPyLeakage_C1pC2_nue_anue, medium, &packet,
          &energy[0]);
    if(error != ghl_success) {
      return error;
    }
  }
  bool active = packet.has_log_annihilation;
  for(int c = 0; c < ghl_nrpyleakage_pair_process_count; ++c) {
    if(packet.eta_N[c] < 0.0 || energy[c] < 0.0) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
    active |= packet.eta_N[c] > 0.0 || energy[c] > 0.0;
    packet.eta_E[0][c] = packet.eta_E[1][c] = energy[c];
  }
  for(int species = 0; species < 2; ++species) {
    // Equilibrium recovery already checked finiteness and sign.
    if(active && !log_lte
       && (packet.n_eq[species] == 0. || packet.J_eq[species] == 0.)) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
  }
  if(config->pair_nue_anue && !log_annihilation) {
    const double asymmetry
          = medium && medium->disable_pair_energy_asymmetry
                  ? 0.0
                  : NRPyLeakage_pair_vacuum_energy_asymmetry(
                          r->F4[0] * (1. / r->F3[0]), r->F4[1] * (1. / r->F3[1]));
    if(robust_isfinite(asymmetry)) {
      packet.annihilation_vacuum = (ghl_nrpyleakage_pair_vacuum){
        .unblocking
        = { medium && medium->disable_pair_vacancy ? 0.0 : r->blocking.odds[0],
            medium && medium->disable_pair_vacancy ? 0.0 : r->blocking.odds[1] },
        .energy_asymmetry = asymmetry
      };
    }
  }
  *coefficients = packet;
  return ghl_success;
}

static ghl_error_codes_t nrpyl_heavy_thermal_emission(
      const ghl_nrpyleakage_config *config,
      double T,
      double eta_e,
      const nrpyl_thermal_rates *r,
      ghl_nrpyleakage_moment_pair_v1 *emission) {
  const double heavy_weak_strength = (NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1);
  double heavy_pair_number = 0.0, heavy_pair_energy = 0.0;
  if(config->pair_nux_anux) {
    heavy_pair_number = nrpyl_blocked_heavy_rate(
          NRPyLeakage_C1pC2_nux_anux * r->pair.number_rate, r->pair.blocking_exponent);
    heavy_pair_energy = r->pair.mean_energy * heavy_pair_number;
    const double linear[] = { heavy_pair_number,
                              heavy_pair_energy,
                              r->pair.prefactor,
                              r->pair.electron_phase_space,
                              r->pair.phase_space,
                              r->pair.number_rate,
                              r->T8,
                              r->T9,
                              r->F3[0],
                              r->F3[1] };
    if(!nrpyl_material_all_normal(linear, sizeof linear / sizeof *linear)) {
      ghl_nrpyleakage_pair_coefficients auxiliary = { 0 };
      const ghl_error_codes_t error = nrpyl_pair_extract_log_annihilation_weighted(
            T, eta_e, (double[2]){ 0.0, 0.0 }, r->F3, r->F4, NRPyLeakage_C1pC2_nux_anux,
            NULL, &auxiliary, &heavy_pair_energy);
      if(error != ghl_success) {
        return error;
      }
      heavy_pair_number = auxiliary.eta_N[0];
    }
  }
  double heavy_plasmon_number = 0.0, heavy_plasmon_energy = 0.0;
  if(config->plasmon_nux_anux) {
    heavy_plasmon_number = nrpyl_blocked_heavy_rate(
          r->plasmon.number_prefactor * heavy_weak_strength,
          r->plasmon.blocking_exponent);
    heavy_plasmon_energy = r->plasmon.mean_energy * heavy_plasmon_number;
    const double linear[] = { heavy_plasmon_number, heavy_plasmon_energy, r->T8 };
    if(!nrpyl_material_all_normal(linear, sizeof linear / sizeof *linear)
       || r->plasmon.gamma > -log(DBL_MIN)) {
      const ghl_nrpyleakage_moment_pair_v1 log_rate
            = nrpyl_plasmon_logs(T, eta_e, 0.0, 0.0, heavy_weak_strength);
      heavy_plasmon_number = nrpyl_pair_exp(log_rate.number);
      heavy_plasmon_energy = nrpyl_pair_exp(log_rate.energy);
    }
  }
  *emission = (ghl_nrpyleakage_moment_pair_v1){
    r->heavy_brems.number + heavy_pair_number + heavy_plasmon_number,
    r->heavy_brems.energy + heavy_pair_energy + heavy_plasmon_energy
  };
  if(!robust_isfinite(emission->number) || !robust_isfinite(emission->energy)
     || emission->number < 0.0 || emission->energy < 0.0) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  return ghl_success;
}

/*
 * (c) Leo Werneck
 * Compute GRMHD source terms following Ruffert et al. (1996)
 * https://adsabs.harvard.edu/pdf/1996A%26A...311..532R
 */
static ghl_error_codes_t nrpyl_leakage_sources(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source,
      ghl_nrpyleakage_pair_coefficients *restrict coefficients) {
#ifdef GHL_DISABLE_HDF5
  return ghl_error_used_disabled_hdf5;
#endif

  const ghl_nrpyleakage_config defaults = NRPyLeakage_default_config();
  if(config == NULL) {
    config = &defaults;
  }
  ghl_nrpyleakage_medium selected_medium;
  medium = nrpyl_select_medium(config, medium, &selected_medium);
  const bool decay = medium != NULL && medium->use_decay;
  const bool enable_nue_cc = config->beta_nue || decay;
  const bool enable_anue_cc = config->beta_anue || decay;

  nrpyl_material_state material;

  ghl_error_codes_t error
        = nrpyl_prepare_material(medium, eos, rho, Y_e, T, false, false, &material);
  if(error != ghl_success) {
    return error;
  }
  const double muhat = material.muhat, mu_e = material.mu_e;
  const double X_n = material.X_n, X_p = material.X_p;
  const double rho_cgs = material.rho_cgs;
  const double B_n = material.B_n, B_p = material.B_p;
  const double Y_np = material.Y_np, Y_pn = material.Y_pn;

  double coherent_prefactor_cgs;
  error = nrpyl_coherent_scattering_coefficient(
        medium, rho_cgs, X_n, X_p, &coherent_prefactor_cgs);
  if(error != ghl_success) {
    return error;
  }
  const double tmp_0 = 1.0 / T;
  const double tmp_1 = mu_e * tmp_0;
  const double tmp_4 = exp(-tau->nue[0]);
  const double tmp_6
        = NRPyLeakage_eta_nue_0 * tmp_4 + (1 - tmp_4) * (-muhat * tmp_0 + tmp_1);
  const double tmp_10 = nrpyl_beta_emission_scale(T, rho_cgs);
  const double tmp_13 = exp(-tau->anue[0]);
  const double tmp_15
        = NRPyLeakage_eta_anue_0 * tmp_13 + (1 - tmp_13) * (muhat * tmp_0 - tmp_1);
  const double eta[3] = { tmp_6, tmp_15, 0. };
  nrpyl_thermal_rates thermal = { 0 };
  error = nrpyl_prepare_thermal(
        config, &material, T, tmp_1, eta, true, coefficients != NULL, &thermal);
  if(error != ghl_success) {
    return error;
  }
  nrpyl_beta_moments beta_nue_emission = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_emission = { 0.0, 0.0 };
  nrpyl_decay_tail decay_tail[2] = { 0 };
  nrpyl_beta_moments beta_nue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_absorption = { 0.0, 0.0 };
  double wm_sc[3][2][2];
  error = nrpyl_select_nc_recoil(
        config, medium, B_n, B_p, T, tmp_6, tmp_15, false, wm_sc);
  if(error != ghl_success) {
    return error;
  }

  nrpyl_fermi_integrals fermi[3];
  for(int s = 0; s < 3; ++s) {
    nrpyl_fermi_moments(eta[s], &fermi[s]);
  }
  if(nrpyl_evaluate_beta_targets(medium, X_n, X_p)) {
    error = nrpyl_selected_beta_source_moments(
          config, medium, T, &material, tmp_6, tmp_15, &fermi[0], &fermi[1],
          &beta_nue_emission, &beta_anue_emission, &beta_nue_absorption,
          &beta_anue_absorption, decay_tail);
    if(error != ghl_success) {
      return error;
    }
  }
  const double tmp_11 = (beta_nue_emission.number != 0.0
                               ? EnsureFinite(Y_pn * tmp_10 * beta_nue_emission.number)
                               : 0.0)
                        + decay_tail[0].emission.number;

  const double tmp_38 = thermal.electron_brems.number
                        + EnsureFinite(thermal.annihilation.number)
                        + EnsureFinite(thermal.electron_plasmon.number);
  const double tmp_41 = nrpyl_free_neutron_strength(B_n);
  const double tmp_42 = nrpyl_nucleon_opacity_scale(T, rho_cgs);
  const double tmp_43 = fermi[0].F2;
  double coherent_opacity[3][2] = { { 0 } };

  if(coherent_prefactor_cgs > 0.0) {
    error = nrpyl_coherent_opacity_moments(
          coherent_prefactor_cgs * T * T, eta, coherent_opacity);
    if(error != ghl_success) {
      return error;
    }
  }
  const double tmp_44 = fermi[0].F4;
  const double tmp_45 = nrpyl_moment_ratio(tmp_6, tmp_44, tmp_43, 12.);
  const double tmp_48 = nrpyl_free_proton_strength(B_p);
  const double tmp_49 = tmp_42 * tmp_48;
  const double tmp_51 = fermi[0].F5;
  double tmp_53
        = NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_45 * tmp_49, 0, 0, 0)))
          + NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_41 * tmp_42 * tmp_45, 0, 0, 1)))
          + (enable_nue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                   tmp_42, Y_np, beta_nue_absorption.number))
                           : 0.0)
          + decay_tail[0].opacity.number;
  const double tmp_55 = nrpyl_equilibrium_number_scale(T);
  const double tmp_58 = (beta_anue_emission.number != 0.0
                               ? EnsureFinite(Y_np * tmp_10 * beta_anue_emission.number)
                               : 0.0)
                        + decay_tail[1].emission.number;
  const double tmp_60 = fermi[1].F2;
  const double tmp_61 = fermi[1].F4;
  const double tmp_62 = tmp_42 * nrpyl_moment_ratio(tmp_15, tmp_61, tmp_60, 12.);
  const double tmp_63 = fermi[1].F5;
  double tmp_65 = NRPYL_ENABLED(
                        config, scatter_neutrons,
                        EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_41 * tmp_62, 1, 0, 1)))
                  + NRPYL_ENABLED(
                        config, scatter_protons,
                        EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_48 * tmp_62, 1, 0, 0)))
                  + (enable_anue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                            tmp_42, Y_pn, beta_anue_absorption.number))
                                    : 0.0)
                  + decay_tail[1].opacity.number;
  const double tmp_70 = fermi[2].F3;
  const double tmp_71 = fermi[2].F5 / tmp_70;
  double tmp_73 = NRPYL_ENABLED(
                        config, scatter_protons,
                        EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_49 * tmp_71, 2, 1, 0)))
                  + NRPYL_ENABLED(
                        config, scatter_neutrons,
                        EnsureFinite(NRPYL_WM_SCATTER(
                              wm_sc, tmp_41 * tmp_42 * tmp_71, 2, 1, 1)));
  const double tmp_74 = nrpyl_equilibrium_energy_scale(T);

  const double tmp_75 = thermal.electron_brems.energy
                        + EnsureFinite(thermal.annihilation.energy)
                        + EnsureFinite(thermal.electron_plasmon.energy);
  const double tmp_76
        = tmp_75
          + (beta_nue_emission.energy != 0.0
                   ? EnsureFinite(T * Y_pn * tmp_10 * beta_nue_emission.energy)
                   : 0.0)
          + decay_tail[0].emission.energy;
  const double tmp_78 = fermi[0].F3;
  const double tmp_79 = nrpyl_moment_ratio(tmp_6, tmp_51, tmp_78, 20.);
  double tmp_81
        = NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_49 * tmp_79, 0, 1, 0)))
          + NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_41 * tmp_42 * tmp_79, 0, 1, 1)))
          + (enable_nue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                   tmp_42, Y_np, beta_nue_absorption.energy))
                           : 0.0)
          + decay_tail[0].opacity.energy;
  const double tmp_82
        = tmp_75
          + (beta_anue_emission.energy != 0.0
                   ? EnsureFinite(T * Y_np * tmp_10 * beta_anue_emission.energy)
                   : 0.0)
          + decay_tail[1].emission.energy;
  const double tmp_83 = fermi[1].F3;
  const double tmp_84 = nrpyl_moment_ratio(tmp_15, tmp_63, tmp_83, 20.);
  double tmp_86
        = NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_49 * tmp_84, 1, 1, 0)))
          + NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_41 * tmp_42 * tmp_84, 1, 1, 1)))
          + (enable_anue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                    tmp_42, Y_pn, beta_anue_absorption.energy))
                            : 0.0)
          + decay_tail[1].opacity.energy;
  const double tmp_87 = fermi[2].F4 / fermi[2].F2;
  const double Q_free_nux = nrpyl_heavy_leakage_energy(config, &thermal);
  const double R_free_nue = tmp_11 + tmp_38;
  if(coherent_prefactor_cgs > 0.0) {
    tmp_53 += coherent_opacity[0][0];
    tmp_81 += coherent_opacity[0][1];
    tmp_65 += coherent_opacity[1][0];
    tmp_86 += coherent_opacity[1][1];
    tmp_73 += coherent_opacity[2][1];
  }
  const double R_free_anue = tmp_38 + tmp_58;
  const double R_eff_nue = nrpyl_effective_emission_with_decay(
        R_free_nue, tau->nue[0], tmp_53, tmp_43 * tmp_55, &decay_tail[0], 0);
  const double R_eff_anue = nrpyl_effective_emission_with_decay(
        R_free_anue, tau->anue[0], tmp_65, tmp_55 * tmp_60, &decay_tail[1], 0);
  const double Q_eff_nue = nrpyl_effective_emission_with_decay(
        tmp_76, tau->nue[1], tmp_81, tmp_74 * tmp_78, &decay_tail[0], 1);
  const double Q_eff_anue = nrpyl_effective_emission_with_decay(
        tmp_82, tau->anue[1], tmp_86, tmp_74 * tmp_83, &decay_tail[1], 1);
  const double Q_eff_nux = nrpyl_effective_emission_rate(
        Q_free_nux, tau->nux[1], tmp_73, tmp_70 * tmp_74);
  *R_source
        = NRPyLeakage_amu * NRPyLeakage_units_cgs_to_geom_R * (-R_eff_nue + R_eff_anue);
  *Q_source = nrpyl_matter_energy_source(Q_eff_nue, Q_eff_anue, Q_eff_nux);
  kappa->nue[0] = NRPyLeakage_units_geom_to_cgs_L * tmp_53
                  + decay_tail[0].geom_correction.number;
  kappa->nue[1] = NRPyLeakage_units_geom_to_cgs_L * tmp_81
                  + decay_tail[0].geom_correction.energy;
  kappa->anue[0] = NRPyLeakage_units_geom_to_cgs_L * tmp_65
                   + decay_tail[1].geom_correction.number;
  kappa->anue[1] = NRPyLeakage_units_geom_to_cgs_L * tmp_86
                   + decay_tail[1].geom_correction.energy;
  kappa->nux[0]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_49 * tmp_87, 2, 0, 0)))
             + NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(
                         NRPYL_WM_SCATTER(wm_sc, tmp_41 * tmp_42 * tmp_87, 2, 0, 1))));
  kappa->nux[1] = NRPyLeakage_units_geom_to_cgs_L * tmp_73;
  if(coherent_prefactor_cgs > 0.0) {
    kappa->nux[0] += NRPyLeakage_units_geom_to_cgs_L * coherent_opacity[2][0];
  }
  const bool replaced_sources = nrpyl_sanitize_sources(R_source, Q_source);
  const bool replaced_opacities = nrpyl_sanitize_opacities(kappa);
  if(replaced_sources || replaced_opacities) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }

  if(coefficients != NULL) {
    return nrpyl_pair_packet(
          config, medium, &material, T, tmp_1, eta, fermi, &thermal, NULL, false,
          coefficients);
  }
  return ghl_success;
}

/*
 * Material scattering needs the separate nuclear contributions as well as
 * the total. Keep its logarithm when the total may round to zero.
 */
typedef struct {
  double opacity[3][2], logs[3][2];
  bool recovered;
} nrpyl_nuclear_opacity;

static ghl_error_codes_t nrpyl_material_nuclei(
      const ghl_nrpyleakage_medium *medium,
      const nrpyl_material_state *state,
      double T,
      const double eta[3],
      nrpyl_nuclear_opacity *nuclei,
      ghl_nrpyleakage_material_rates_v1 *rates) {
  const bool heavy = medium && medium->use_coherent_scattering;
  const bool alpha = medium && medium->use_alpha_scattering;
  if(!heavy && !alpha) {
    return ghl_success;
  }
  const double rho_cgs = state->rho_cgs;
  nrpyl_coherent_components components = { 0 };
  double coefficient = 0.;
  ghl_error_codes_t error = nrpyl_coherent_scattering_coefficients(
        medium, rho_cgs, state->X_n, state->X_p, &coefficient, &components);
  // Only a range failure after composition validation can be retried.
  double log_scale = 0., linear[2] = { 0 };
  if(components.lost_range
     || (coefficient > 0. && !nrpyl_isnormal(coefficient * T * T))) {
    // Keep a normal partner on the same arithmetic path as a call with that target
    // alone, even when the other target needs scaling.
    for(int i = 0; i < 2; ++i) {
      const double c = components.coefficient[i];
      if(nrpyl_isnormal(c)) {
        linear[i] = c * T * T;
      }
    }
    // Scale trace abundances before multiplication by rho T^2. Bound the reference
    // density for large Abar since the coefficient grows as rho Abar.
    const double reference_rho
          = heavy && medium->X_h > 0.
                  ? fmin(ldexp(1., 128), DBL_MAX / fmax(1., medium->Abar))
                  : ldexp(1., 128);
    error = nrpyl_coherent_scattering_coefficients(
          medium, reference_rho, state->X_n, state->X_p, &coefficient, &components);
    log_scale = log(rho_cgs) - log(reference_rho) + 2. * log(T);
    nuclei->recovered = coefficient > 0.;
  }
  if(error != ghl_success || coefficient == 0.) {
    return error;
  }
  if(!nuclei->recovered) {
    error = nrpyl_coherent_opacity_moments(coefficient * T * T, eta, nuclei->opacity);
    if(error != ghl_success) {
      return error;
    }
  }
  const double log_total = nuclei->recovered ? log(coefficient) + log_scale : 0.;
  for(int s = 0; s < 3; ++s) {
    double *opacity = nuclei->opacity[s];
    double ratio[2], log_ratio[2];
    if(nuclei->recovered) {
      for(int m = 0; m < 2; ++m) {
        ratio[m] = nrpyl_coherent_moment_ratio(eta[s], m != 0);
        log_ratio[m] = log(ratio[m]);
        nuclei->logs[s][m] = log_total + log_ratio[m];
        if(!nrpyl_material_from_log(nuclei->logs[s][m], &opacity[m])) {
          return ghl_error_nrpyleakage_nonfinite_output;
        }
      }
    }
    bool linear_partner = false;
    ghl_nrpyleakage_moment_pair_v1 *targets[]
          = { &rates->species[s].scatter_heavy_nucleus,
              &rates->species[s].scatter_alpha };
    for(int i = 0; i < 2; ++i) {
      const double component = components.coefficient[i];
      if(component == 0.) {
        continue;
      }
      if(nuclei->recovered && nrpyl_isnormal(linear[i])) {
        targets[i]->number = linear[i] * ratio[0];
        targets[i]->energy = linear[i] * ratio[1];
        linear_partner = true;
      }
      else if(nuclei->recovered && component != coefficient) {
        const double log_component = log(component) + log_scale;
        // Each nonnegative contribution is bounded by the total already checked for
        // overflow above.
        targets[i]->number = nrpyl_pair_exp(log_component + log_ratio[0]);
        targets[i]->energy = nrpyl_pair_exp(log_component + log_ratio[1]);
      }
      else {
        const double fraction = component / coefficient;
        targets[i]->number = fraction * opacity[0];
        targets[i]->energy = fraction * opacity[1];
      }
    }
    if(linear_partner) {
      opacity[0] = targets[0]->number + targets[1]->number;
      opacity[1] = targets[0]->energy + targets[1]->energy;
    }
  }
  return ghl_success;
}

static ghl_error_codes_t nrpyl_material_rates(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      ghl_nrpyleakage_material_rates_v1 *restrict resolved,
      const ghl_nrpyleakage_composition *restrict prepared,
      ghl_nrpyleakage_log_lte *restrict logs,
      bool relaxation_only) {

#ifdef GHL_DISABLE_HDF5
  return ghl_error_used_disabled_hdf5;
#endif

  const ghl_nrpyleakage_config defaults = NRPyLeakage_default_config();
  if(config == NULL) {
    config = &defaults;
  }
  ghl_nrpyleakage_medium selected_medium;
  medium = nrpyl_select_medium(config, medium, &selected_medium);
  const bool decay = medium != NULL && medium->use_decay;
  const bool enable_nue_cc = config->beta_nue || decay;
  const bool enable_anue_cc = config->beta_anue || decay;

  nrpyl_material_state material;
  const bool capture_logs = enable_nue_cc || enable_anue_cc;
  const bool scattering_logs = config->scatter_neutrons || config->scatter_protons;
  ghl_error_codes_t error;
  if(prepared) {
    material.muhat = prepared->muhat;
    material.mu_e = prepared->mu_e;
    material.X_n = prepared->X_n;
    material.X_p = prepared->X_p;
    error = nrpyl_finish_material(
          medium, rho, T, capture_logs, scattering_logs, &material);
  }
  else {
    error = nrpyl_prepare_material(
          medium, eos, rho, Y_e, T, capture_logs, scattering_logs, &material);
  }
  if(error != ghl_success) {
    return error;
  }

  const double muhat = material.muhat, mu_e = material.mu_e;
  const double X_n = material.X_n, X_p = material.X_p;
  const double rho_cgs = material.rho_cgs;
  const double B_n = material.B_n, B_p = material.B_p;

  const double eta_e = mu_e / T;
  const double eta_lte = (mu_e - muhat) / T;
  if(!robust_isfinite(eta_lte) || !robust_isfinite(eta_e)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  const double eta[3] = { eta_lte, -eta_lte, 0. };
  nrpyl_nuclear_opacity nuclei = { 0 };
  error = nrpyl_material_nuclei(medium, &material, T, eta, &nuclei, resolved);
  if(error != ghl_success) {
    return error;
  }
  nrpyl_thermal_rates thermal = { 0 };
  error = nrpyl_prepare_thermal(
        config, &material, T, eta_e, eta, false, coefficients != NULL, &thermal);
  if(error != ghl_success) {
    return error;
  }
  double wm_sc[3][2][2];
  error = nrpyl_select_nc_recoil(
        config, medium, X_n, X_p, T, eta[0], eta[1], true, wm_sc);
  if(error != ghl_success) {
    return error;
  }
  nrpyl_fermi_integrals fermi[3];
  for(int s = 0; s < 3; ++s) {
    nrpyl_fermi_moments(eta[s], &fermi[s]);
  }
  const double beta_scale = nrpyl_beta_emission_scale(T, rho_cgs);
  const double neutron = nrpyl_free_neutron_strength(B_n);
  const double proton = nrpyl_free_proton_strength(B_p);
  const double opacity_scale = nrpyl_nucleon_opacity_scale(T, rho_cgs);
  const double proton_scale = opacity_scale * proton;
  const double number_scale = nrpyl_equilibrium_number_scale(T);
  const double energy_scale = nrpyl_equilibrium_energy_scale(T);
  if(logs && config->plasmon_nue_anue) {
    logs->plasmon = nrpyl_plasmon_logs(
          T, eta_e, eta[0], eta[1], NRPyLeakage_C_V * NRPyLeakage_C_V);
  }
  const bool recoil = config->nc_recoil && !(medium && medium->disable_nc_recoil);
  const bool scatter_neutrons = config->scatter_neutrons && X_n > 0.0;
  const bool scatter_protons = config->scatter_protons && X_p > 0.0;
  resolved->capture_relaxation_eligible
        = medium == NULL
          || (!medium->disable_nucleon_blocking
              && (!medium->disable_reaction_shift
                  || (decay && !config->beta_nue && !config->beta_anue)));
  resolved->capture_selected[0] = enable_nue_cc;
  resolved->capture_selected[1] = enable_anue_cc;
  resolved->scatter_recoil_applied = recoil && (scatter_neutrons || scatter_protons);
  const double cc_opacity = opacity_scale * nrpyl_cc_strength();
  for(int s = 0; s < 3; ++s) {
    ghl_nrpyleakage_species_rates_v1 *out = &resolved->species[s];
    if(!nrpyl_material_equilibrium(
             T, eta[s], fermi[s].F2, number_scale, 2, &out->equilibrium.number)
       || !nrpyl_material_equilibrium(
             T, eta[s], fermi[s].F3, energy_scale, 3, &out->equilibrium.energy)
       || ((!logs || s == 2 || eta[s] >= -40.0)
           && (out->equilibrium.number <= 0.0 || out->equilibrium.energy <= 0.0))) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
    if(logs && s < 2) {
      // The equilibrium checks above already validate each Fermi moment. For a vanishing
      // dilute population the finite eta supplies log(F).
      logs->equilibrium[s] = (ghl_nrpyleakage_moment_pair_v1){
        nrpyl_material_log_equilibrium(T, eta[s], fermi[s].F2, 2),
        nrpyl_material_log_equilibrium(T, eta[s], fermi[s].F3, 3)
      };
    }
    double elastic[2], scalable[2];
    for(int m = 0; m < 2; ++m) {
      const double denom = m ? fermi[s].F3 : fermi[s].F2;
      const double moment = nrpyl_moment_ratio(
            eta[s], m ? fermi[s].F5 : fermi[s].F4, denom, m ? 20. : 12.);
      const double n
            = scatter_neutrons
                    ? NRPYL_WM_SCATTER(wm_sc, neutron * opacity_scale * moment, s, m, 1)
                    : 0.0;
      const double p = scatter_protons
                             ? NRPYL_WM_SCATTER(wm_sc, proton_scale * moment, s, m, 0)
                             : 0.0;
      elastic[m] = n + p;
      double log_elastic = -INFINITY;
      const double linear[] = {
        elastic[m],
        opacity_scale,
        scatter_neutrons ? neutron : 1.0,
        scatter_neutrons ? neutron * opacity_scale : 1.0,
        scatter_protons ? proton : 1.0,
        scatter_protons ? proton_scale : 1.0,
      };
      if(!nrpyl_material_all_normal(linear, sizeof linear / sizeof *linear)
         && (scatter_neutrons || scatter_protons)) {
        // Restore the target and spectral weights before rounding. The bare scale, or
        // either weighted product, can lose range first.
        const double log_n
              = scatter_neutrons
                      ? (nrpyl_isnormal(B_n) ? log(B_n) : material.log_scattering[0])
                              + log(NRPYL_WM_SCATTER(
                                    wm_sc, nrpyl_free_neutron_strength(1.0), s, m, 1))
                      : -INFINITY;
        const double log_p
              = scatter_protons
                      ? (nrpyl_isnormal(B_p) ? log(B_p) : material.log_scattering[1])
                              + log(NRPYL_WM_SCATTER(
                                    wm_sc, nrpyl_free_proton_strength(1.0), s, m, 0))
                      : -INFINITY;
        const double log_scale = log(NRPyLeakage_N_A * NRPyLeakage_sigma_0
                                     / (NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2))
                                 + log(rho_cgs) + 2.0 * log(T);
        log_elastic = log_scale + log(moment) + nrpyl_log_add(log_n, log_p);
        if(!nrpyl_material_from_log(log_elastic, &elastic[m])) {
          return ghl_error_nrpyleakage_nonfinite_output;
        }
      }
      // A nonfinite sum with an active target has already used the log path.
      if(elastic[m] < 0.0) {
        return ghl_error_nrpyleakage_nonfinite_output;
      }
      scalable[m] = nuclei.opacity[s][m];
      if(!recoil) {
        scalable[m] += elastic[m];
        // The two contributions can both round to zero while their sum is representable.
        // Round only after combining in that regime.
        if(!nrpyl_isnormal(scalable[m]) && nuclei.recovered
           && !nrpyl_is_negative_infinity(log_elastic)
           && !nrpyl_material_from_log(
                 nrpyl_log_add(nuclei.logs[s][m], log_elastic), &scalable[m])) {
          return ghl_error_nrpyleakage_nonfinite_output;
        }
      }
    }
    out->scatter_free = (ghl_nrpyleakage_moment_pair_v1){ elastic[0], elastic[1] };
    out->scatter_e2 = (ghl_nrpyleakage_moment_pair_v1){ scalable[0], scalable[1] };
    if(recoil) {
      out->scatter_fixed = (ghl_nrpyleakage_moment_pair_v1){ elastic[0], elastic[1] };
    }
    if(!robust_isfinite(out->scatter_e2.number + out->scatter_fixed.number)
       || !robust_isfinite(out->scatter_e2.energy + out->scatter_fixed.energy)) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
    if(s < 2) {
      if(relaxation_only && resolved->capture_relaxation_eligible && !decay
         && resolved->capture_selected[s]
         && nrpyl_evaluate_beta_targets(medium, X_n, X_p)
         && nrpyl_material_capture_slopes(
               &material, T, eta[s], s, beta_scale, cc_opacity, resolved)) {
        continue;
      }
      error = nrpyl_material_fill_cc(
            config, medium, &material, T, eta[s], &fermi[s], s, beta_scale, cc_opacity,
            resolved);
      if(error != ghl_success) {
        return error;
      }
    }
  }

  error = nrpyl_heavy_thermal_emission(
        config, T, eta_e, &thermal, &resolved->heavy_thermal_emission);
  if(error != ghl_success) {
    return error;
  }
  if(coefficients != NULL) {
    return nrpyl_pair_packet(
          config, medium, &material, T, eta_e, eta, fermi, &thermal, resolved,
          logs != NULL, coefficients);
  }
  return ghl_success;
}

/*
 * Before returning ghl_error_nrpyleakage_nonfinite_output, replace each
 * nonfinite R or Q source with zero and each nonfinite opacity with
 * 1.e-15 cm^-1 converted to geometrized units.
 */
ghl_error_codes_t
NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source) {
  return nrpyl_leakage_sources(
        config, medium, eos, rho, Y_e, T, tau, kappa, R_source, Q_source, NULL);
}

/*
 * Write the opacities, sources and pair coefficients only if all calculations succeed.
 * The caller can reuse the coefficients for the same fluid state, optical
 * depths, and interaction selection.
 */
ghl_error_codes_t
NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source,
      ghl_nrpyleakage_pair_coefficients *restrict coefficients) {
  if(eos == NULL || tau == NULL || kappa == NULL || R_source == NULL || Q_source == NULL
     || coefficients == NULL) {
    return ghl_error_nrpyleakage_pair_invalid;
  }
#ifndef GHL_DISABLE_HDF5
  const double depths[] = { tau->nue[0],  tau->nue[1], tau->anue[0],
                            tau->anue[1], tau->nux[0], tau->nux[1] };
  for(size_t i = 0; i < sizeof depths / sizeof *depths; ++i) {
    if(!robust_isfinite(depths[i]) || depths[i] < 0.0) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
  }
#endif
  ghl_neutrino_opacities candidate_opacities;
  ghl_nrpyleakage_pair_coefficients candidate_coefficients;
  double candidate_R, candidate_Q;
  const ghl_error_codes_t error = nrpyl_leakage_sources(
        config, medium, eos, rho, Y_e, T, tau, &candidate_opacities, &candidate_R,
        &candidate_Q, &candidate_coefficients);
  if(error != ghl_success) {
    return error;
  }
  *kappa = candidate_opacities;
  *R_source = candidate_R;
  *Q_source = candidate_Q;
  *coefficients = candidate_coefficients;
  return ghl_success;
}

/* Use the default leakage channels without medium corrections. */
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source) {
  return NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
        NULL, NULL, eos, rho, Y_e, T, tau, kappa, R_source, Q_source);
}

static ghl_error_codes_t material_rates(
      const ghl_nrpyleakage_composition *restrict prepared,
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      double rho,
      double Ye,
      double T,
      ghl_nrpyleakage_material_rates_v1 *restrict rates,
      ghl_nrpyleakage_pair_coefficients *restrict pair,
      ghl_nrpyleakage_log_lte *restrict logs,
      bool relaxation_only) {
  if((!eos && !prepared) || rates == NULL || !robust_isfinite(rho) || rho <= 0.0
     || !robust_isfinite(Ye) || Ye < 0.0 || Ye > 1.0 || !robust_isfinite(T)
     || T <= 0.0) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  ghl_nrpyleakage_log_lte candidate_logs = { .plasmon = { -INFINITY, -INFINITY } };
  ghl_nrpyleakage_material_rates_v1 candidate = { 0 };
  ghl_nrpyleakage_pair_coefficients candidate_pair = { 0 };
  const ghl_error_codes_t error = nrpyl_material_rates(
        config, medium, eos, rho, Ye, T, pair ? &candidate_pair : NULL, &candidate,
        prepared, logs ? &candidate_logs : NULL, relaxation_only);
  if(error != ghl_success) {
    return error;
  }
  if(logs) {
    *logs = candidate_logs;
  }
  *rates = candidate;
  if(pair != NULL) {
    *pair = candidate_pair;
  }
  return ghl_success;
}

ghl_error_codes_t NRPyLeakage_compute_material_rates_v1(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      double rho,
      double Ye,
      double T,
      ghl_nrpyleakage_material_rates_v1 *restrict rates,
      ghl_nrpyleakage_pair_coefficients *restrict pair) {
  return material_rates(NULL, config, medium, eos, rho, Ye, T, rates, pair, NULL, false);
}

static bool valid_composition(const ghl_nrpyleakage_composition *composition) {
  return composition && robust_isfinite(composition->muhat)
         && robust_isfinite(composition->mu_e) && robust_isfinite(composition->X_n)
         && robust_isfinite(composition->X_p);
}

ghl_error_codes_t NRPyLeakage_compute_prepared_material_rates_v1(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_nrpyleakage_composition *restrict composition,
      double rho,
      double Ye,
      double T,
      ghl_nrpyleakage_material_rates_v1 *restrict rates,
      ghl_nrpyleakage_pair_coefficients *restrict pair) {
  if(!valid_composition(composition)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  return material_rates(
        composition, config, medium, NULL, rho, Ye, T, rates, pair, NULL, false);
}

ghl_error_codes_t NRPyLeakage_compute_prepared_relaxation_rates_v1(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_nrpyleakage_composition *restrict composition,
      double rho,
      double Ye,
      double T,
      ghl_nrpyleakage_material_rates_v1 *restrict rates,
      ghl_nrpyleakage_pair_coefficients *restrict pair) {
  if(!valid_composition(composition)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  return material_rates(
        composition, config, medium, NULL, rho, Ye, T, rates, pair, NULL, true);
}

ghl_error_codes_t NRPyLeakage_compute_prepared_material_rates_log_lte(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_nrpyleakage_composition *restrict composition,
      double rho,
      double Ye,
      double T,
      ghl_nrpyleakage_material_rates_v1 *restrict rates,
      ghl_nrpyleakage_pair_coefficients *restrict pair,
      ghl_nrpyleakage_log_lte *restrict logs) {
  if(!logs || !valid_composition(composition)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  return material_rates(
        composition, config, medium, NULL, rho, Ye, T, rates, pair, logs, false);
}
