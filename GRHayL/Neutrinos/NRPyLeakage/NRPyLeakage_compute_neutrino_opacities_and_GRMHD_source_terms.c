#include "ghl_pair_number_blocking.h"
#include "ghl_radiation.h"

#include "NRPyLeakage_rate_helpers.h"

#include "NRPyLeakage_interactions.h"

/* Preserve the generated expression name while sharing its tested policy. */
#define EnsureFinite(x) nrpyl_finite_cgs_or_floor(x)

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

  const bool enable_nue_cc = config->beta_nue || (medium != NULL && medium->use_decay);
  const bool enable_anue_cc = config->beta_anue || (medium != NULL && medium->use_decay);

  nrpyl_material_state material;
  ghl_error_codes_t error = nrpyl_prepare_material(eos, rho, Y_e, T, &material);
  if(error != ghl_success) {
    return error;
  }

  const double muhat = material.muhat, mu_e = material.mu_e;
  const double X_n = material.X_n, X_p = material.X_p;
  const double rho_cgs = material.rho_cgs;
  const double B_n = material.B_n, B_p = material.B_p;
  const double Y_np = material.Y_np, Y_pn = material.Y_pn;
  const double eta_n_minus_eta_p = material.eta_n_minus_eta_p;
  const double reaction_shift
        = nrpyl_compute_reaction_shift(T, muhat, eta_n_minus_eta_p);

  double coherent_prefactor_cgs;
  error = nrpyl_coherent_scattering_coefficient(
        medium, rho_cgs, X_n, X_p, &coherent_prefactor_cgs);
  if(error != ghl_success) {
    return error;
  }

  // Evaluate the adapted NRPy+ expressions.
  const double tmp_0 = (1.0 / (T));
  const double tmp_1 = mu_e * tmp_0;
  double tmp_2_fd, tmp_16_fd, tmp_18_fd, tmp_19_fd;
  NRPYLEAKAGE_FD_OR_RETURN(tmp_2_fd, 4, tmp_1);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_16_fd, 3, tmp_1);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_18_fd, 4, -tmp_1);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_19_fd, 3, -tmp_1);
  const double tmp_2 = tmp_2_fd;
  const double tmp_4 = exp(-tau->nue[0]);
  const double tmp_6
        = NRPyLeakage_eta_nue_0 * tmp_4 + (1 - tmp_4) * (-muhat * tmp_0 + tmp_1);
  const double tmp_7 = ((NRPyLeakage_alpha) * (NRPyLeakage_alpha));
  const double tmp_8 = M_PI / NRPyLeakage_hc3;
  const double tmp_10 = 8 * NRPyLeakage_N_A * NRPyLeakage_beta
                        * ((T) * (T) * (T) * (T) * (T)) * rho_cgs * tmp_8
                        * ((3.0 / 8.0) * tmp_7 + 1.0 / 8.0);
  const double tmp_12 = NRPYL_ENABLED(
        config, brems_nui_anui,
        EnsureFinite(nrpyl_bremsstrahlung_number_rate(T, rho_cgs, X_n, X_p)));
  const double tmp_13 = exp(-tau->anue[0]);
  const double tmp_15
        = NRPyLeakage_eta_anue_0 * tmp_13 + (1 - tmp_13) * (muhat * tmp_0 - tmp_1);
  nrpyl_beta_moments beta_nue_emission = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_emission = { 0.0, 0.0 };
  nrpyl_beta_moments beta_nue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_absorption = { 0.0, 0.0 };
  double wm_sc[3][2][2];
  error = nrpyl_select_nc_recoil(config, medium, B_n, B_p, T, tmp_6, tmp_15, wm_sc);
  if(error != ghl_success) {
    return error;
  }
  // At an exact single-species endpoint these moments take their analytic
  // zero-product limit; do not form the divergent reaction shift. The
  // unshifted Fermi integrals below are also the ones absorption consumes;
  // evaluate them once and hand them through instead of recomputing.
  double tmp_43_fd, tmp_44_fd, tmp_51_fd, tmp_60_fd, tmp_61_fd, tmp_63_fd, tmp_78_fd,
        tmp_83_fd;
  NRPYLEAKAGE_FD_OR_RETURN(tmp_43_fd, 2, tmp_6);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_44_fd, 4, tmp_6);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_51_fd, 5, tmp_6);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_60_fd, 2, tmp_15);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_61_fd, 4, tmp_15);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_63_fd, 5, tmp_15);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_78_fd, 3, tmp_6);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_83_fd, 3, tmp_15);
  if((X_n > 0.0 && X_p > 0.0)) {
    const nrpyl_fermi_integrals nue_fermi
          = { .F2 = tmp_43_fd, .F3 = tmp_78_fd, .F4 = tmp_44_fd, .F5 = tmp_51_fd };
    const nrpyl_fermi_integrals anue_fermi
          = { .F2 = tmp_60_fd, .F3 = tmp_83_fd, .F4 = tmp_61_fd, .F5 = tmp_63_fd };
    error = nrpyl_selected_beta_source_moments(
          config, medium, T, mu_e, tmp_6, tmp_15, reaction_shift, &nue_fermi,
          &anue_fermi, &beta_nue_emission, &beta_anue_emission, &beta_nue_absorption,
          &beta_anue_absorption);
    if(error != ghl_success) {
      return error;
    }
  }
  const double tmp_11
        = (enable_nue_cc ? EnsureFinite(Y_pn * tmp_10 * beta_nue_emission.number) : 0.0);
  const double tmp_16 = tmp_16_fd;
  const double tmp_17 = (1.0 / (tmp_16));
  const double tmp_18 = tmp_18_fd;
  const double tmp_19 = tmp_19_fd;
  const double tmp_20 = (1.0 / (tmp_19));
  const double tmp_21 = -1.0 / 2.0 * tmp_17 * tmp_2 - 1.0 / 2.0 * tmp_18 * tmp_20;
  const double tmp_22 = ((M_PI) * (M_PI));
  const double tmp_24 = (1.0 / ((NRPyLeakage_hc3) * (NRPyLeakage_hc3)));
  const double tmp_25 = tmp_16 * tmp_22 * tmp_24;
  const double tmp_26 = pow(T, 8);
  const double tmp_28 = (16.0 / 9.0) * NRPyLeakage_beta * tmp_19 * tmp_25 * tmp_26;
  const double pair_odds[2]
        = { NRPYL_ENABLED(config, pair_nue_anue, exp(tmp_21 + tmp_6)),
            NRPYL_ENABLED(config, pair_nue_anue, exp(tmp_15 + tmp_21)) };
  const double tmp_29 = NRPYL_ENABLED(
        config, pair_nue_anue,
        EnsureFinite(
              NRPyLeakage_C1pC2_nue_anue * tmp_28
              / ((pair_odds[1] + 1.0) * (pair_odds[0] + 1.0))));
  const double tmp_31 = (1.0 / 3.0) * tmp_22 + ((mu_e) * (mu_e)) / ((T) * (T));
  const double tmp_32 = NRPyLeakage_gamma_0 * sqrt(tmp_31);
  const double tmp_34
        = ((NRPyLeakage_gamma_0) * (NRPyLeakage_gamma_0)) * tmp_31 / (tmp_32 + 1);
  const double tmp_35 = -1.0 / 2.0 * tmp_34 - 1;
  const double tmp_36 = (1.0 / 3.0) * ((M_PI) * (M_PI) * (M_PI)) * NRPyLeakage_beta
                        * pow(NRPyLeakage_gamma_0, 6) * tmp_24 * tmp_26
                        * ((tmp_31) * (tmp_31) * (tmp_31)) * (tmp_32 + 1) * exp(-tmp_32)
                        / NRPyLeakage_alpha_fs;
  const double tmp_37 = NRPYL_ENABLED(
        config, plasmon_nue_anue,
        EnsureFinite(
              ((NRPyLeakage_C_V) * (NRPyLeakage_C_V)) * tmp_36
              / ((exp(tmp_15 + tmp_35) + 1) * (exp(tmp_35 + tmp_6) + 1))));
  const double tmp_38 = tmp_12 + tmp_29 + tmp_37;
  const double tmp_41 = B_n * ((5.0 / 24.0) * tmp_7 + 1.0 / 24.0);
  const double tmp_42 = NRPyLeakage_N_A * NRPyLeakage_sigma_0 * ((T) * (T)) * rho_cgs
                        / ((NRPyLeakage_m_e_c2) * (NRPyLeakage_m_e_c2));
  double tmp_70_fd, tmp_71_fd, tmp_87_fd4, tmp_87_fd2;
  NRPYLEAKAGE_FD_OR_RETURN(tmp_70_fd, 3, 0);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_71_fd, 5, 0);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_87_fd4, 4, 0);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_87_fd2, 2, 0);
  const double tmp_43 = tmp_43_fd;
  double heavy[3][2] = { { 0 } };
  if(coherent_prefactor_cgs > 0.0) {
    const double eta[3] = { tmp_6, tmp_15, 0.0 };
    const nrpyl_fermi_integrals fermi[3] = {
      { .F2 = tmp_43_fd, .F3 = tmp_78_fd, .F4 = tmp_44_fd, .F5 = tmp_51_fd },
      { .F2 = tmp_60_fd, .F3 = tmp_83_fd, .F4 = tmp_61_fd, .F5 = tmp_63_fd },
      { .F2 = tmp_87_fd2, .F3 = tmp_70_fd, .F4 = tmp_87_fd4, .F5 = tmp_71_fd },
    };
    error = nrpyl_coherent_opacity_moments(
          coherent_prefactor_cgs * T * T, eta, fermi, heavy);
    if(error != ghl_success) {
      return error;
    }
  }
  const double tmp_44 = tmp_44_fd;
  const double tmp_45 = tmp_44 / tmp_43;
  const double tmp_47 = ((NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1));
  const double tmp_48 = B_p * ((1.0 / 6.0) * tmp_47 + (5.0 / 24.0) * tmp_7);
  const double tmp_49 = tmp_42 * tmp_48;
  const double tmp_50 = (3.0 / 4.0) * tmp_7 + 1.0 / 4.0;
  const double tmp_51 = tmp_51_fd;
  double tmp_53
        = NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_45 * tmp_49, 0, 0, 0)))
          + NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_45, 0, 0, 1)))
          + (enable_nue_cc
                   ? EnsureFinite(tmp_42 * Y_np * tmp_50 * beta_nue_absorption.number)
                   : 0.0);
  const double tmp_55 = 4 * ((T) * (T) * (T)) * tmp_8;
  const double tmp_58
        = (enable_anue_cc ? EnsureFinite(Y_np * tmp_10 * beta_anue_emission.number)
                          : 0.0);
  const double tmp_60 = tmp_60_fd;
  const double tmp_61 = tmp_61_fd;
  const double tmp_62 = tmp_42 * tmp_61 / tmp_60;
  const double tmp_63 = tmp_63_fd;
  double tmp_65
        = NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_62, 1, 0, 1)))
          + NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_48 * tmp_62, 1, 0, 0)))
          + (enable_anue_cc
                   ? EnsureFinite(tmp_42 * Y_pn * tmp_50 * beta_anue_absorption.number)
                   : 0.0);
  const double tmp_66 = NRPYL_ENABLED(
        config, brems_nui_anui,
        EnsureFinite(nrpyl_bremsstrahlung_energy_rate(T, tmp_12)));
  const double tmp_67 = 32 * pow(T, 9);
  const double tmp_68
        = (1.0 / 64.0) * ((NRPyLeakage_hc3) * (NRPyLeakage_hc3)) * tmp_17 * tmp_20
          * (tmp_18 * tmp_25 * tmp_67 + tmp_19 * tmp_2 * tmp_22 * tmp_24 * tmp_67)
          / (tmp_22 * tmp_26);
  const double tmp_69 = (1.0 / 2.0) * T * (tmp_34 + 2);
  const double tmp_70 = tmp_70_fd;
  const double tmp_71 = tmp_71_fd / tmp_70;
  double tmp_73
        = NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_71, 2, 1, 0)))
          + NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_71, 2, 1, 1)));
  const double tmp_74 = 4 * ((T) * (T) * (T) * (T)) * tmp_8;
  const double pair_energy_nue_anue
        = NRPYL_ENABLED(config, pair_nue_anue, EnsureFinite(tmp_29 * tmp_68));
  const double plasmon_energy_nue_anue
        = NRPYL_ENABLED(config, plasmon_nue_anue, EnsureFinite(tmp_37 * tmp_69));
  const double tmp_75 = tmp_66 + pair_energy_nue_anue + plasmon_energy_nue_anue;
  const double tmp_76
        = tmp_75
          + (enable_nue_cc ? EnsureFinite(T * Y_pn * tmp_10 * beta_nue_emission.energy)
                           : 0.0);
  const double tmp_78 = tmp_78_fd;
  const double tmp_79 = tmp_51 / tmp_78;
  double tmp_81
        = NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_79, 0, 1, 0)))
          + NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_79, 0, 1, 1)))
          + (enable_nue_cc
                   ? EnsureFinite(tmp_42 * Y_np * tmp_50 * beta_nue_absorption.energy)
                   : 0.0);
  const double tmp_82
        = tmp_75
          + (enable_anue_cc ? EnsureFinite(T * Y_np * tmp_10 * beta_anue_emission.energy)
                            : 0.0);
  const double tmp_83 = tmp_83_fd;
  const double tmp_84 = tmp_63 / tmp_83;
  double tmp_86
        = NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_84, 1, 1, 0)))
          + NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_84, 1, 1, 1)))
          + (enable_anue_cc
                   ? EnsureFinite(tmp_42 * Y_pn * tmp_50 * beta_anue_absorption.energy)
                   : 0.0);
  const double tmp_87 = tmp_87_fd4 / tmp_87_fd2;
  // Free energy emission rate of a single heavy-lepton species. It is both the
  // numerator and the free-emission timescale of the tau->nux[1] suppression.
  const double Q_free_nux
        = tmp_66
          + NRPYL_ENABLED(
                config, pair_nux_anux,
                EnsureFinite(
                      tmp_68
                      * EnsureFinite(
                            NRPyLeakage_C1pC2_nux_anux * tmp_28
                            / ((exp(tmp_21) + 1) * (exp(tmp_21) + 1)))))
          + NRPYL_ENABLED(
                config, plasmon_nux_anux,
                EnsureFinite(
                      tmp_69
                      * EnsureFinite(
                            tmp_36 * tmp_47 / ((exp(tmp_35) + 1) * (exp(tmp_35) + 1)))));
  const double R_free_nue = tmp_11 + tmp_38;
  if(coherent_prefactor_cgs > 0.0) {
    tmp_53 += heavy[0][0];
    tmp_81 += heavy[0][1];
    tmp_65 += heavy[1][0];
    tmp_86 += heavy[1][1];
    tmp_73 += heavy[2][1];
  }
  const double R_free_anue = tmp_38 + tmp_58;
  const double R_eff_nue = nrpyl_effective_emission_rate(
        R_free_nue, tau->nue[0], tmp_53, tmp_43 * tmp_55);
  const double R_eff_anue = nrpyl_effective_emission_rate(
        R_free_anue, tau->anue[0], tmp_65, tmp_55 * tmp_60);
  const double Q_eff_nue
        = nrpyl_effective_emission_rate(tmp_76, tau->nue[1], tmp_81, tmp_74 * tmp_78);
  const double Q_eff_anue
        = nrpyl_effective_emission_rate(tmp_82, tau->anue[1], tmp_86, tmp_74 * tmp_83);
  const double Q_eff_nux = nrpyl_effective_emission_rate(
        Q_free_nux, tau->nux[1], tmp_73, tmp_70 * tmp_74);
  *R_source
        = NRPyLeakage_amu * NRPyLeakage_units_cgs_to_geom_R * (-R_eff_nue + R_eff_anue);
  *Q_source = nrpyl_matter_energy_source(Q_eff_nue, Q_eff_anue, Q_eff_nux);
  kappa->nue[0] = NRPyLeakage_units_geom_to_cgs_L * tmp_53;
  kappa->nue[1] = NRPyLeakage_units_geom_to_cgs_L * tmp_81;
  kappa->anue[0] = NRPyLeakage_units_geom_to_cgs_L * tmp_65;
  kappa->anue[1] = NRPyLeakage_units_geom_to_cgs_L * tmp_86;
  kappa->nux[0]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_87, 2, 0, 0)))
             + NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_87, 2, 0, 1))));
  kappa->nux[1] = NRPyLeakage_units_geom_to_cgs_L * tmp_73;
  if(coherent_prefactor_cgs > 0.0) {
    kappa->nux[0] += NRPyLeakage_units_geom_to_cgs_L * heavy[2][0];
  }
  const bool replaced_sources = nrpyl_sanitize_sources(R_source, Q_source);
  const bool replaced_opacities = nrpyl_sanitize_opacities(kappa);
  if(replaced_sources || replaced_opacities) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  if(coefficients != NULL) {
    /* Reuse the selected free-emission and phase-space intermediates. Keep
     * disabled-channel guards: zero times an invalid spectral mean must not
     * manufacture a positive numerical floor for an inactive process. */
    ghl_nrpyleakage_pair_coefficients packet
          = { .eta_N = { tmp_29, tmp_37, tmp_12 },
              .n_eq = { tmp_43 * tmp_55, tmp_55 * tmp_60 },
              .J_eq = { tmp_74 * tmp_78, tmp_74 * tmp_83 } };
    const double energy[ghl_nrpyleakage_pair_process_count]
          = { pair_energy_nue_anue, plasmon_energy_nue_anue, tmp_66 };
    bool active = false;
    for(int c = 0; c < ghl_nrpyleakage_pair_process_count; ++c) {
      if(!robust_isfinite(packet.eta_N[c]) || packet.eta_N[c] < 0.0
         || !robust_isfinite(energy[c]) || energy[c] < 0.0) {
        return ghl_error_nrpyleakage_pair_invalid;
      }
      active |= packet.eta_N[c] > 0.0 || energy[c] > 0.0;
      packet.eta_E[0][c] = packet.eta_E[1][c] = energy[c];
    }
    for(int species = 0; species < 2; ++species) {
      if(!robust_isfinite(packet.n_eq[species]) || packet.n_eq[species] < 0.0
         || !robust_isfinite(packet.J_eq[species]) || packet.J_eq[species] < 0.0
         || (active && (packet.n_eq[species] == 0.0 || packet.J_eq[species] == 0.0))) {
        return ghl_error_nrpyleakage_pair_invalid;
      }
    }
    if(config->pair_nue_anue) {
      const double asymmetry
            = NRPyLeakage_pair_vacuum_energy_asymmetry(tmp_2 * tmp_17, tmp_18 * tmp_20);
      if(robust_isfinite(asymmetry)
         && robust_isfinite((1.0 + pair_odds[0]) * (1.0 + pair_odds[1]))) {
        packet.annihilation_vacuum = (ghl_nrpyleakage_pair_vacuum){
          .unblocking = { pair_odds[0], pair_odds[1] }, .energy_asymmetry = asymmetry
        };
      }
      packet.annihilation_equilibrium_width[0]
            = (tmp_43 / tmp_78) * (tmp_44_fd / tmp_78);
      packet.annihilation_equilibrium_width[1]
            = (tmp_60 / tmp_83) * (tmp_61_fd / tmp_83);
      const double unblocked_number
            = (NRPyLeakage_beta * NRPyLeakage_C1pC2_nue_anue / 9.0) * packet.J_eq[0]
              * packet.J_eq[1];
      packet.inverse_annihilation = ghl_pair_prepare_inverse_material(
            T, mu_e, unblocked_number, packet.eta_N[0]);
      if(packet.inverse_annihilation.unblocked_number == 0.0 && packet.eta_N[0] > 0.0) {
        packet.annihilation_number_unblocking_excess
              = ghl_pair_number_unblocking_excess(unblocked_number, packet.eta_N[0]);
      }
      if(packet.inverse_annihilation.unblocked_number > 0.0
         || packet.annihilation_number_unblocking_excess > 0.0) {
        packet.annihilation_number_blocking_scale
              = ghl_pair_number_blocking_scale_cgs(T, mu_e);
      }
      for(int s = 0; s < 2; ++s) {
        if(packet.inverse_annihilation.unblocked_number > 0.0
           || packet.eta_E[s][0] == 0.0) {
          continue;
        }
        const double reaction_mean = (packet.J_eq[s] / packet.n_eq[s])
                                     * packet.annihilation_equilibrium_width[s];
        const double ratio = unblocked_number * reaction_mean / packet.eta_E[s][0];
        if(robust_isfinite(ratio) && ratio > 0.0) {
          packet.annihilation_unblocked_energy_ratio[s] = ratio;
        }
      }
    }
    *coefficients = packet;
  }
  return ghl_success;
}

/* Historical configurable call keeps its original publication contract. */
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
        config, medium, eos, rho, Y_e, T, tau, kappa, R_source, Q_source, NULL);
}

/* The opt-in entry is transactional even when the legacy final sanitizer
 * reports a fallback. Caller-owned coefficient packets can be reused without
 * another EOS lookup until any material/selection/depth dependency changes. */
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
  ghl_neutrino_opacities candidate_opacities;
  ghl_nrpyleakage_pair_coefficients candidate_coefficients;
  double candidate_R, candidate_Q;
  const ghl_error_codes_t error = nrpyl_compute_sources_and_coefficients(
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

/* Historical entry point: explicitly disabled medium corrections. */
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source) {
  return NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_medium(
        NULL, eos, rho, Y_e, T, tau, kappa, R_source, Q_source);
}

/* Compatibility entry point: all implemented interactions selected. */
ghl_error_codes_t
NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_medium(
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source) {
  return NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
        NULL, medium, eos, rho, Y_e, T, tau, kappa, R_source, Q_source);
}
