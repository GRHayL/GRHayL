#include "ghl_nrpyleakage_material.h"
#include "ghl_radiation.h"

#ifndef GHL_DISABLE_HDF5
#include "NRPyLeakage_interactions.h"
#include "NRPyLeakage_material_rates_private.h"
#include "NRPyLeakage_pair_range.h"
#include "NRPyLeakage_rate_helpers.h"

/* Keep the generated name for the function that replaces nonfinite cgs values with the
 * floor. */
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
  /*
   * At this g, exponential suppression makes the plasmon rate round to zero
   * even at the largest finite binary64 temperature.
   */
  if(g >= 16. * DBL_MAX_EXP) {
    return (ghl_nrpyleakage_moment_pair_v1){ -INFINITY, -INFINITY };
  }
  const double x = 1. + .5 * g * (g / (g + 1.));
  const double log_T = log(T);
  const double log_number
        = log(weak_strength * M_PI * M_PI * M_PI * NRPyLeakage_beta
              / (3. * NRPyLeakage_alpha_fs * NRPyLeakage_hc3 * NRPyLeakage_hc3))
          + 8. * log_T + 6. * log(g) + log1p(g) - g - nrpyl_pair_softplus(eta_nue - x)
          - nrpyl_pair_softplus(eta_anue - x);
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

#endif

/*
 * (c) Leo Werneck
 * Compute GRMHD source terms following Ruffert et al. (1996)
 * https://adsabs.harvard.edu/pdf/1996A%26A...311..532R
 */
static ghl_error_codes_t nrpyl_compute_sources_and_coefficients(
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
      ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      ghl_nrpyleakage_material_rates_v1 *restrict resolved,
      const ghl_nrpyleakage_composition *restrict prepared,
      ghl_nrpyleakage_log_lte *restrict logs,
      bool relaxation_only) {

#ifdef GHL_DISABLE_HDF5
  return ghl_error_used_disabled_hdf5;
#else
  const ghl_nrpyleakage_config defaults = NRPyLeakage_default_config();
  if(config == NULL) {
    config = &defaults;
  }
  ghl_nrpyleakage_medium selected_medium;
  medium = nrpyl_select_medium(config, medium, &selected_medium);
  const bool decay = medium != NULL && medium->use_decay;
  const bool enable_nue_cc = config->beta_nue || decay;
  const bool enable_anue_cc = config->beta_anue || decay;
  const bool charged_current = enable_nue_cc || enable_anue_cc;

  nrpyl_material_state material;
  const bool capture_logs = resolved && charged_current;
  const bool scattering_logs
        = resolved && (config->scatter_neutrons || config->scatter_protons);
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
  const double Y_np = material.Y_np, Y_pn = material.Y_pn;

  const bool has_heavy = medium != NULL && medium->use_coherent_scattering;
  const bool has_alpha = medium != NULL && medium->use_alpha_scattering;
  double coherent_components[2];
  double *const split_coherent
        = resolved != NULL && has_heavy && has_alpha ? coherent_components : NULL;
  double coherent_prefactor_cgs;
  error = nrpyl_coherent_scattering_coefficients(
        medium, rho_cgs, X_n, X_p, &coherent_prefactor_cgs, split_coherent);
  double coherent_unit_density = 0.0;
  if(resolved != NULL && (has_heavy || has_alpha)
     && (error == ghl_error_nrpyleakage_medium_invalid
         || (error == ghl_success
             && (!nrpyl_isnormal(coherent_prefactor_cgs)
                 || !nrpyl_isnormal(coherent_prefactor_cgs * T * T))))) {
    /*
     * Validate the same composition and recover the coefficient at unit
     * density before introducing the dimensional density and temperature.
     */
    error = nrpyl_coherent_scattering_coefficients(
          medium, 1.0, X_n, X_p, &coherent_unit_density, split_coherent);
    coherent_prefactor_cgs = 0.0;
  }
  if(error != ghl_success) {
    return error;
  }

  // Evaluate the adapted NRPy+ expressions.
  const double tmp_0 = (1.0 / (T));
  const double tmp_1 = resolved ? mu_e / T : mu_e * tmp_0;
  const double eta_lte = resolved ? (mu_e - muhat) / T : 0.0;
  if(resolved != NULL && (!robust_isfinite(eta_lte) || !robust_isfinite(tmp_1))) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  double tmp_2_fd, tmp_16_fd, tmp_18_fd, tmp_19_fd;
  NRPYLEAKAGE_FD_OR_RETURN(tmp_2_fd, 4, tmp_1);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_16_fd, 3, tmp_1);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_18_fd, 4, -tmp_1);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_19_fd, 3, -tmp_1);
  const double tmp_2 = tmp_2_fd;
  const double tmp_4 = resolved ? 0.0 : exp(-tau->nue[0]);
  const double tmp_6 = resolved ? eta_lte
                                : NRPyLeakage_eta_nue_0 * tmp_4
                                        + (1 - tmp_4) * (-muhat * tmp_0 + tmp_1);
  const double tmp_7 = ((NRPyLeakage_alpha) * (NRPyLeakage_alpha));
  const double tmp_8 = M_PI / NRPyLeakage_hc3;
  const double tmp_10 = 8 * NRPyLeakage_N_A * NRPyLeakage_beta
                        * ((T) * (T) * (T) * (T) * (T)) * rho_cgs * tmp_8
                        * ((3.0 / 8.0) * tmp_7 + 1.0 / 8.0);
  const bool electron_brems = config->brems_nui_anui || config->brems_nue_anue;
  const bool heavy_brems = config->brems_nui_anui || config->brems_nux_anux;
  double brems_number = 0.0, brems_energy = 0.0;
  bool brems_lost_range = false;
  if(electron_brems || heavy_brems) {
    const double number = nrpyl_bremsstrahlung_number_rate(T, rho_cgs, X_n, X_p);
    brems_number = resolved ? number : EnsureFinite(number);
    const double energy = nrpyl_bremsstrahlung_energy_rate(T, brems_number);
    brems_energy = resolved ? energy : EnsureFinite(energy);
    if(resolved || coefficients != NULL) {
      const double linear[] = { number, energy, pow(T, 4.5),
                                nrpyl_bremsstrahlung_composition(X_n, X_p) };
      brems_lost_range
            = !nrpyl_material_all_normal(linear, sizeof linear / sizeof *linear);
    }
    if(resolved && brems_lost_range
       && !nrpyl_bremsstrahlung_from_log(
             T, rho_cgs, X_n, X_p, &brems_number, &brems_energy)) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
  }
  const double electron_brems_number = electron_brems ? brems_number : 0.0;
  const double electron_brems_energy = electron_brems ? brems_energy : 0.0;
  const double tmp_13 = resolved ? 0.0 : exp(-tau->anue[0]);
  const double tmp_15 = resolved ? -eta_lte
                                 : NRPyLeakage_eta_anue_0 * tmp_13
                                         + (1 - tmp_13) * (muhat * tmp_0 - tmp_1);
  nrpyl_beta_moments beta_nue_emission = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_emission = { 0.0, 0.0 };
  nrpyl_decay_tail decay_tail[2] = { 0 };
  nrpyl_beta_moments beta_nue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_absorption = { 0.0, 0.0 };
  double wm_sc[3][2][2];
  error = nrpyl_select_nc_recoil(
        config, medium, resolved ? X_n : B_n, resolved ? X_p : B_p, T, tmp_6, tmp_15,
        prepared != NULL, wm_sc);
  if(error != ghl_success) {
    return error;
  }
  // At an exact single-species endpoint these moments take their analytic
  // zero-product limit. Skip the divergent reaction shift. The
  // absorption calculation uses the unshifted Fermi integrals below.
  // Pass the evaluated integrals to the absorption helper.
  nrpyl_fermi_integrals nue_fd;
  error = nrpyl_fermi_moments(tmp_6, &nue_fd);
  if(error != ghl_success) {
    return error;
  }
  nrpyl_fermi_integrals anue_fd;
  error = nrpyl_fermi_moments(tmp_15, &anue_fd);
  if(error != ghl_success) {
    return error;
  }
  if(resolved == NULL && nrpyl_evaluate_beta_targets(medium, X_n, X_p)) {
    error = nrpyl_selected_beta_source_moments(
          config, medium, T, &material, tmp_6, tmp_15, &nue_fd, &anue_fd,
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
  const double tmp_16 = tmp_16_fd;
  const double tmp_17 = (1.0 / (tmp_16));
  const double tmp_18 = tmp_18_fd;
  const double tmp_19 = tmp_19_fd;
  const double tmp_20 = (1.0 / (tmp_19));
  const double tmp_26 = pow(T, 8);
  const double T9 = pow(T, 9);
  const nrpyl_annihilation_factors pair
        = nrpyl_compute_annihilation_factors(tmp_16, tmp_2, tmp_19, tmp_18, tmp_26, T9);
  const double tmp_21 = pair.blocking_exponent;
  const double tmp_28 = pair.phase_space * tmp_26;
  const double pair_odds[2]
        = { NRPYL_ENABLED(config, pair_nue_anue, exp(tmp_21 + tmp_6)),
            NRPYL_ENABLED(config, pair_nue_anue, exp(tmp_15 + tmp_21)) };
  const double pair_blocking = (pair_odds[1] + 1.0) * (pair_odds[0] + 1.0);
  const double pair_number_raw = NRPYL_ENABLED(
        config, pair_nue_anue, NRPyLeakage_C1pC2_nue_anue * tmp_28 / pair_blocking);
  const double tmp_29 = EnsureFinite(pair_number_raw);
  const nrpyl_plasmon_factors plasmon = nrpyl_compute_plasmon_factors(T, mu_e, tmp_26);
  const double tmp_35 = plasmon.blocking_exponent;
  const double tmp_36 = plasmon.number_prefactor;
  const double plasmon_number_raw = NRPYL_ENABLED(
        config, plasmon_nue_anue,
        nrpyl_blocked_thermal_rate(
              NRPyLeakage_C_V * NRPyLeakage_C_V * tmp_36, tmp_35 + tmp_6,
              tmp_15 + tmp_35));
  const double tmp_37 = EnsureFinite(plasmon_number_raw);
  const double tmp_38 = electron_brems_number + tmp_29 + tmp_37;
  const double tmp_41 = nrpyl_free_neutron_strength(B_n);
  const double tmp_42 = nrpyl_nucleon_opacity_scale(T, rho_cgs);
  nrpyl_fermi_integrals heavy_fd;
  error = nrpyl_fermi_moments(0, &heavy_fd);
  if(error != ghl_success) {
    return error;
  }
  const double tmp_43 = nue_fd.F2;
  const double eta[3] = { tmp_6, tmp_15, 0.0 };
  const nrpyl_fermi_integrals fermi[3] = { nue_fd, anue_fd, heavy_fd };
  double coherent_opacity[3][2] = { { 0 } };
  double coherent_logs[3][2];
  double coherent_moments[3][2][2] = { 0 };
  if(coherent_prefactor_cgs > 0.0 || coherent_unit_density > 0.0) {
    if(coherent_unit_density > 0.0) {
      const double log_scale = log(coherent_unit_density) + log(rho_cgs) + 2.0 * log(T);
      for(int s = 0; s < 3; ++s) {
        const double number
              = nrpyl_coherent_moment_ratio(eta[s], fermi[s].F4, fermi[s].F2, false);
        const double energy
              = nrpyl_coherent_moment_ratio(eta[s], fermi[s].F5, fermi[s].F3, true);
        if(split_coherent != NULL) {
          for(int i = 0; i < 2; ++i) {
            const double log_component
                  = log(coherent_components[i]) + log(rho_cgs) + 2.0 * log(T);
            if(!nrpyl_material_from_log(
                     log_component + log(number), &coherent_moments[s][i][0])
               || !nrpyl_material_from_log(
                     log_component + log(energy), &coherent_moments[s][i][1])) {
              return ghl_error_nrpyleakage_nonfinite_output;
            }
          }
        }
        coherent_logs[s][0] = log_scale + log(number);
        coherent_logs[s][1] = log_scale + log(energy);
        if(!nrpyl_material_from_log(coherent_logs[s][0], &coherent_opacity[s][0])
           || !nrpyl_material_from_log(coherent_logs[s][1], &coherent_opacity[s][1])) {
          return ghl_error_nrpyleakage_nonfinite_output;
        }
      }
    }
    else {
      error = nrpyl_coherent_opacity_moments(
            coherent_prefactor_cgs * T * T, eta, fermi, coherent_opacity);
      if(error != ghl_success) {
        return error;
      }
      if(split_coherent != NULL) {
        for(int s = 0; s < 3; ++s) {
          for(int i = 0; i < 2; ++i) {
            const double fraction = coherent_components[i] / coherent_prefactor_cgs;
            coherent_moments[s][i][0] = fraction * coherent_opacity[s][0];
            coherent_moments[s][i][1] = fraction * coherent_opacity[s][1];
          }
        }
      }
    }
  }
  const double tmp_44 = nue_fd.F4;
  const double tmp_45 = tmp_44 / tmp_43;
  const double tmp_47 = ((NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1));
  const double tmp_48 = nrpyl_free_proton_strength(B_p);
  const double tmp_49 = tmp_42 * tmp_48;
  const double tmp_51 = nue_fd.F5;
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
  const double tmp_55 = 4 * ((T) * (T) * (T)) * tmp_8;
  const double tmp_58 = (beta_anue_emission.number != 0.0
                               ? EnsureFinite(Y_np * tmp_10 * beta_anue_emission.number)
                               : 0.0)
                        + decay_tail[1].emission.number;
  const double tmp_60 = anue_fd.F2;
  const double tmp_61 = anue_fd.F4;
  const double tmp_62 = tmp_42 * tmp_61 / tmp_60;
  const double tmp_63 = anue_fd.F5;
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
  const double tmp_68 = pair.mean_energy;
  const double tmp_69 = plasmon.mean_energy;
  const double tmp_70 = heavy_fd.F3;
  const double tmp_71 = heavy_fd.F5 / tmp_70;
  double tmp_73 = NRPYL_ENABLED(
                        config, scatter_protons,
                        EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_49 * tmp_71, 2, 1, 0)))
                  + NRPYL_ENABLED(
                        config, scatter_neutrons,
                        EnsureFinite(NRPYL_WM_SCATTER(
                              wm_sc, tmp_41 * tmp_42 * tmp_71, 2, 1, 1)));
  const double tmp_74 = 4 * ((T) * (T) * (T) * (T)) * tmp_8;
  const double pair_energy_raw = NRPYL_ENABLED(config, pair_nue_anue, tmp_29 * tmp_68);
  const double pair_energy_nue_anue = EnsureFinite(pair_energy_raw);
  const double plasmon_energy_raw
        = NRPYL_ENABLED(config, plasmon_nue_anue, tmp_37 * tmp_69);
  const double plasmon_energy_nue_anue = EnsureFinite(plasmon_energy_raw);
  const double tmp_75
        = electron_brems_energy + pair_energy_nue_anue + plasmon_energy_nue_anue;
  const double tmp_76
        = tmp_75
          + (beta_nue_emission.energy != 0.0
                   ? EnsureFinite(T * Y_pn * tmp_10 * beta_nue_emission.energy)
                   : 0.0)
          + decay_tail[0].emission.energy;
  const double tmp_78 = nue_fd.F3;
  const double tmp_79 = tmp_51 / tmp_78;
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
  const double tmp_83 = anue_fd.F3;
  const double tmp_84 = tmp_63 / tmp_83;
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
  const double tmp_87 = heavy_fd.F4 / heavy_fd.F2;
  if(resolved == NULL) {
    // Free energy emission rate of a single heavy-lepton species. It is both the
    // numerator and the free-emission timescale of the tau->nux[1] suppression.
    const double Q_free_nux
          = (heavy_brems ? brems_energy : 0.0)
            + NRPYL_ENABLED(
                  config, pair_nux_anux,
                  EnsureFinite(
                        tmp_68
                        * EnsureFinite(nrpyl_blocked_thermal_rate(
                              NRPyLeakage_C1pC2_nux_anux * tmp_28, tmp_21, tmp_21))))
            + NRPYL_ENABLED(
                  config, plasmon_nux_anux,
                  EnsureFinite(
                        tmp_69
                        * EnsureFinite(nrpyl_blocked_thermal_rate(
                              tmp_36 * tmp_47, tmp_35, tmp_35))));
    if(coherent_prefactor_cgs > 0.0) {
      tmp_53 += coherent_opacity[0][0];
      tmp_81 += coherent_opacity[0][1];
      tmp_65 += coherent_opacity[1][0];
      tmp_86 += coherent_opacity[1][1];
      tmp_73 += coherent_opacity[2][1];
    }
    // Unequal escape rates for a neutrino pair alone cannot change matter Ye.
    *R_source = 0.0;
    if(charged_current) {
      const double R_free_nue = tmp_11 + tmp_38;
      const double R_free_anue = tmp_38 + tmp_58;
      const double R_eff_nue = nrpyl_effective_emission_with_decay(
            R_free_nue, tau->nue[0], tmp_53, tmp_43 * tmp_55, &decay_tail[0], 0);
      const double R_eff_anue = nrpyl_effective_emission_with_decay(
            R_free_anue, tau->anue[0], tmp_65, tmp_55 * tmp_60, &decay_tail[1], 0);
      *R_source = NRPyLeakage_amu * NRPyLeakage_units_cgs_to_geom_R
                  * (-R_eff_nue + R_eff_anue);
    }
    const double Q_eff_nue = nrpyl_effective_emission_with_decay(
          tmp_76, tau->nue[1], tmp_81, tmp_74 * tmp_78, &decay_tail[0], 1);
    const double Q_eff_anue = nrpyl_effective_emission_with_decay(
          tmp_82, tau->anue[1], tmp_86, tmp_74 * tmp_83, &decay_tail[1], 1);
    const double Q_eff_nux = nrpyl_effective_emission_rate(
          Q_free_nux, tau->nux[1], tmp_73, tmp_70 * tmp_74);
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
  }

  if(logs && config->plasmon_nue_anue) {
    logs->plasmon = nrpyl_plasmon_logs(
          T, tmp_1, tmp_6, tmp_15, NRPyLeakage_C_V * NRPyLeakage_C_V);
  }
  if(resolved != NULL) {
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
    const double cc_opacity = tmp_42 * nrpyl_cc_strength();
    for(int s = 0; s < 3; ++s) {
      ghl_nrpyleakage_species_rates_v1 *out = &resolved->species[s];
      if(!nrpyl_material_equilibrium(
               T, eta[s], fermi[s].F2, tmp_55, 2, &out->equilibrium.number)
         || !nrpyl_material_equilibrium(
               T, eta[s], fermi[s].F3, tmp_74, 3, &out->equilibrium.energy)
         || ((!logs || s == 2 || eta[s] >= -40.0)
             && (out->equilibrium.number <= 0.0 || out->equilibrium.energy <= 0.0))) {
        return ghl_error_nrpyleakage_nonfinite_output;
      }
      if(logs && s < 2) {
        // The equilibrium checks above already validate each Fermi moment.
        // For a vanishing dilute population the finite eta supplies log(F).
        logs->equilibrium[s] = (ghl_nrpyleakage_moment_pair_v1){
          nrpyl_material_log_equilibrium(T, eta[s], fermi[s].F2, 2),
          nrpyl_material_log_equilibrium(T, eta[s], fermi[s].F3, 3)
        };
      }
      double elastic[2], scalable[2];
      for(int m = 0; m < 2; ++m) {
        const double denom = m ? fermi[s].F3 : fermi[s].F2;
        const double moment = eta[s] < -40.0 && !nrpyl_isnormal(denom)
                                    ? (m ? 20.0 : 12.0)
                                    : (m ? fermi[s].F5 : fermi[s].F4) / denom;
        const double n
              = scatter_neutrons
                      ? NRPYL_WM_SCATTER(wm_sc, tmp_41 * tmp_42 * moment, s, m, 1)
                      : 0.0;
        const double p = scatter_protons
                               ? NRPYL_WM_SCATTER(wm_sc, tmp_49 * moment, s, m, 0)
                               : 0.0;
        elastic[m] = n + p;
        double log_elastic = -INFINITY;
        const double linear[] = {
          elastic[m],
          tmp_42,
          scatter_neutrons ? tmp_41 : 1.0,
          scatter_neutrons ? tmp_41 * tmp_42 : 1.0,
          scatter_protons ? tmp_48 : 1.0,
          scatter_protons ? tmp_49 : 1.0,
        };
        if(!nrpyl_material_all_normal(linear, sizeof linear / sizeof *linear)
           && (scatter_neutrons || scatter_protons)) {
          /*
           * Restore the target and spectral weights before rounding. The
           * bare scale, or either weighted product, can lose range first.
           */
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
          log_elastic = log_scale + log(moment) + nrpyl_material_log_add(log_n, log_p);
          if(!nrpyl_material_from_log(log_elastic, &elastic[m])) {
            return ghl_error_nrpyleakage_nonfinite_output;
          }
        }
        // A nonfinite sum with an active target has already used the log path.
        if(elastic[m] < 0.0) {
          return ghl_error_nrpyleakage_nonfinite_output;
        }
        scalable[m] = coherent_opacity[s][m];
        if(!recoil) {
          scalable[m] += elastic[m];
          /*
           * The two contributions can both round to zero while their sum
           * is representable. Round only after combining in that regime.
           */
          if(!nrpyl_isnormal(scalable[m]) && coherent_unit_density > 0.0
             && !nrpyl_is_negative_infinity(log_elastic)
             && !nrpyl_material_from_log(
                   nrpyl_material_log_add(coherent_logs[s][m], log_elastic),
                   &scalable[m])) {
            return ghl_error_nrpyleakage_nonfinite_output;
          }
        }
      }
      const double *nuclei
            = split_coherent != NULL ? coherent_moments[s][0] : coherent_opacity[s];
      const double *alphas
            = split_coherent != NULL ? coherent_moments[s][1] : coherent_opacity[s];
      if(has_heavy) {
        out->scatter_heavy_nucleus
              = (ghl_nrpyleakage_moment_pair_v1){ nuclei[0], nuclei[1] };
      }
      if(has_alpha) {
        out->scatter_alpha = (ghl_nrpyleakage_moment_pair_v1){ alphas[0], alphas[1] };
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
                 &material, T, eta[s], s, tmp_10, cc_opacity, resolved)) {
          continue;
        }
        error = nrpyl_material_fill_cc(
              config, medium, &material, T, eta[s], &fermi[s], s, tmp_10, cc_opacity,
              resolved);
        if(error != ghl_success) {
          return error;
        }
      }
    }
    double heavy_pair_number = 0.0, heavy_pair_energy = 0.0;
    if(config->pair_nux_anux) {
      heavy_pair_number = nrpyl_blocked_thermal_rate(
            NRPyLeakage_C1pC2_nux_anux * tmp_28, tmp_21, tmp_21);
      heavy_pair_energy = tmp_68 * heavy_pair_number;
      const double linear[] = { heavy_pair_number,
                                heavy_pair_energy,
                                pair.prefactor,
                                pair.electron_phase_space,
                                pair.phase_space,
                                tmp_28,
                                tmp_26,
                                T9,
                                tmp_16,
                                tmp_19 };
      if(!nrpyl_material_all_normal(linear, sizeof linear / sizeof *linear)) {
        ghl_nrpyleakage_pair_coefficients auxiliary = { 0 };
        error = nrpyl_pair_extract_log_annihilation_weighted(
              T, tmp_1, (double[2]){ 0.0, 0.0 }, (double[2]){ tmp_16, tmp_19 },
              (double[2]){ tmp_2, tmp_18 }, NRPyLeakage_C1pC2_nux_anux, NULL, &auxiliary,
              &heavy_pair_energy);
        if(error != ghl_success) {
          return error;
        }
        heavy_pair_number = auxiliary.eta_N[0];
      }
    }
    double heavy_plasmon_number = 0.0, heavy_plasmon_energy = 0.0;
    if(config->plasmon_nux_anux) {
      heavy_plasmon_number = nrpyl_blocked_thermal_rate(tmp_36 * tmp_47, tmp_35, tmp_35);
      heavy_plasmon_energy = tmp_69 * heavy_plasmon_number;
      const double linear[] = { heavy_plasmon_number, heavy_plasmon_energy, tmp_26 };
      if(!nrpyl_material_all_normal(linear, sizeof linear / sizeof *linear)
         || plasmon.gamma > -log(DBL_MIN)) {
        const ghl_nrpyleakage_moment_pair_v1 log_rate
              = nrpyl_plasmon_logs(T, tmp_1, 0.0, 0.0, tmp_47);
        heavy_plasmon_number = nrpyl_pair_exp(log_rate.number);
        heavy_plasmon_energy = nrpyl_pair_exp(log_rate.energy);
      }
    }
    resolved->heavy_thermal_emission = (ghl_nrpyleakage_moment_pair_v1){
      (heavy_brems ? brems_number : 0.0) + heavy_pair_number + heavy_plasmon_number,
      (heavy_brems ? brems_energy : 0.0) + heavy_pair_energy + heavy_plasmon_energy
    };
    if(!robust_isfinite(resolved->heavy_thermal_emission.number)
       || !robust_isfinite(resolved->heavy_thermal_emission.energy)
       || resolved->heavy_thermal_emission.number < 0.0
       || resolved->heavy_thermal_emission.energy < 0.0) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
  }
  if(coefficients != NULL) {
    /*
     * Reuse the selected free-emission and phase-space intermediates. Keep
     * disabled-channel guards: zero times an invalid spectral mean must not
     * manufacture a positive numerical floor for an inactive process.
     */
    ghl_nrpyleakage_pair_coefficients packet
          = { .eta_N = { tmp_29, tmp_37, electron_brems_number },
              .n_eq = { tmp_43 * tmp_55, tmp_55 * tmp_60 },
              .J_eq = { tmp_74 * tmp_78, tmp_74 * tmp_83 },
              .pair_inverse = medium ? medium->pair_inverse : ghl_pair_inverse_default };

    if(resolved != NULL) {
      for(int s = 0; s < 2; ++s) {
        packet.n_eq[s] = resolved->species[s].equilibrium.number;
        packet.J_eq[s] = resolved->species[s].equilibrium.energy;
      }
    }
    if(!ghl_pair_inverse_valid(packet.pair_inverse)) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
    double energy[ghl_nrpyleakage_pair_process_count]
          = { pair_energy_nue_anue, plasmon_energy_nue_anue, electron_brems_energy };
    if(resolved == NULL && electron_brems && brems_lost_range
       && !nrpyl_bremsstrahlung_from_log(
             T, rho_cgs, X_n, X_p, &packet.eta_N[ghl_nrpyleakage_pair_bremsstrahlung],
             &energy[ghl_nrpyleakage_pair_bremsstrahlung])) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
    if(config->plasmon_nue_anue
       && !(nrpyl_isnormal(plasmon_number_raw) && nrpyl_isnormal(plasmon_energy_raw)
            && plasmon.gamma <= -log(DBL_MIN))) {
      const int channel = ghl_nrpyleakage_pair_plasmon;
      if(nrpyl_isnormal(tmp_36 * NRPyLeakage_alpha_fs) && nrpyl_isnormal(tmp_26)
         && plasmon.gamma <= -log(DBL_MIN)) {
        /*
         * Reuse the ordinary numerator and spectral mean when only
         * the blocking denominator lost range.
         */
        const double log_half = -.5
                                * (nrpyl_pair_softplus(tmp_6 + tmp_35)
                                   + nrpyl_pair_softplus(tmp_15 + tmp_35));
        const double vacancy_half = exp(log_half);
        const double first = (NRPyLeakage_C_V * NRPyLeakage_C_V) * tmp_36 * vacancy_half;
        const double weighted = first * tmp_69;
        if(nrpyl_isnormal(vacancy_half) && nrpyl_isnormal(first)
           && nrpyl_isnormal(weighted)) {
          packet.eta_N[channel] = first * vacancy_half;
          energy[channel] = weighted * vacancy_half;
        }
        else {
          const double log_N
                = log(tmp_36) + log(NRPyLeakage_C_V * NRPyLeakage_C_V) + 2. * log_half;
          packet.eta_N[channel] = nrpyl_pair_exp(log_N);
          energy[channel] = nrpyl_pair_exp(log_N + log(tmp_69));
        }
      }
      else {
        const ghl_nrpyleakage_moment_pair_v1 log_rate = nrpyl_plasmon_logs(
              T, tmp_1, tmp_6, tmp_15, NRPyLeakage_C_V * NRPyLeakage_C_V);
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
            && !(nrpyl_isnormal(pair.prefactor) && nrpyl_isnormal(pair.phase_space)
                 && nrpyl_isnormal(tmp_26) && nrpyl_isnormal((32 * T9))
                 && nrpyl_isnormal(pair_number_raw) && nrpyl_isnormal(pair_energy_raw)
                 && pair_blocking <= DBL_MAX / 2.);
    if(log_annihilation) {
      error = nrpyl_pair_extract_log_annihilation_weighted(
            T, tmp_1, (double[2]){ tmp_6, tmp_15 }, (double[2]){ tmp_16, tmp_19 },
            (double[2]){ tmp_2, tmp_18 }, NRPyLeakage_C1pC2_nue_anue, medium, &packet,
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
      if(!robust_isfinite(packet.n_eq[species]) || packet.n_eq[species] < 0.0
         || !robust_isfinite(packet.J_eq[species]) || packet.J_eq[species] < 0.0
         || (active && !logs
             && (packet.n_eq[species] == 0.0 || packet.J_eq[species] == 0.0))) {
        return ghl_error_nrpyleakage_pair_invalid;
      }
    }
    if(config->pair_nue_anue && !log_annihilation) {
      const double asymmetry = medium && medium->disable_pair_energy_asymmetry
                                     ? 0.0
                                     : NRPyLeakage_pair_vacuum_energy_asymmetry(
                                             tmp_2 * tmp_17, tmp_18 * tmp_20);
      if(robust_isfinite(asymmetry)) {
        packet.annihilation_vacuum = (ghl_nrpyleakage_pair_vacuum){
          .unblocking = { medium && medium->disable_pair_vacancy ? 0.0 : pair_odds[0],
                          medium && medium->disable_pair_vacancy ? 0.0 : pair_odds[1] },
          .energy_asymmetry = asymmetry
        };
      }
    }
    *coefficients = packet;
  }
  return ghl_success;
#endif
}

/* The configurable leakage call uses the legacy nonfinite-output fallback. */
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
  return nrpyl_compute_sources_and_coefficients(
        config, medium, eos, rho, Y_e, T, tau, kappa, R_source, Q_source, NULL, NULL,
        NULL, NULL, false);
}

/*
 * Write the leakage results and pair coefficients only if both calculations succeed.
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
  const ghl_error_codes_t error = nrpyl_compute_sources_and_coefficients(
        config, medium, eos, rho, Y_e, T, tau, &candidate_opacities, &candidate_R,
        &candidate_Q, &candidate_coefficients, NULL, NULL, NULL, false);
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
  const ghl_error_codes_t error = nrpyl_compute_sources_and_coefficients(
        config, medium, eos, rho, Ye, T, NULL, NULL, NULL, NULL,
        pair ? &candidate_pair : NULL, &candidate, prepared,
        logs ? &candidate_logs : NULL, relaxation_only);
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
