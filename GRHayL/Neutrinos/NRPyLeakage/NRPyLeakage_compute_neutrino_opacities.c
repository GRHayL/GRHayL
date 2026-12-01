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
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities_with_config(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa) {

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

  // Opt-in coherent heavy-nucleus/alpha transport prefactor C_h [cm^-1
  // MeV^-2]; validated against the EOS free X_n/X_p, disabled states give
  // zero. Enabled point-alpha transport is included under the same terms.
  double coherent_prefactor_cgs;
  error = nrpyl_coherent_scattering_coefficient(
        medium, rho_cgs, X_n, X_p, &coherent_prefactor_cgs);
  if(error != ghl_success) {
    return error;
  }

  // Evaluate the adapted NRPy+ expressions.
  const double tmp_0 = exp(-tau->nue[0]);
  const double tmp_1 = (1.0 / (T));
  const double tmp_2 = mu_e * tmp_1;
  const double tmp_4
        = NRPyLeakage_eta_nue_0 * tmp_0 + (1 - tmp_0) * (-muhat * tmp_1 + tmp_2);
  double tmp_5_fd, tmp_7_fd, tmp_12_fd, tmp_15_fd;
  NRPYLEAKAGE_FD_OR_RETURN(tmp_5_fd, 4, tmp_4);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_7_fd, 2, tmp_4);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_12_fd, 5, tmp_4);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_15_fd, 3, tmp_4);
  const double tmp_5 = tmp_5_fd;
  const double tmp_6 = NRPyLeakage_N_A * NRPyLeakage_sigma_0 * ((T) * (T)) * rho_cgs
                       / ((NRPyLeakage_m_e_c2) * (NRPyLeakage_m_e_c2));
  const double tmp_7 = tmp_5 * tmp_6 / tmp_7_fd;
  const double tmp_9 = (5.0 / 24.0) * ((NRPyLeakage_alpha) * (NRPyLeakage_alpha));
  const double tmp_10 = B_n * (tmp_9 + 1.0 / 24.0);
  const double tmp_11
        = B_p * (tmp_9 + (1.0 / 6.0) * ((NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1)));
  const double tmp_12 = tmp_12_fd;
  const double tmp_13
        = (3.0 / 4.0) * ((NRPyLeakage_alpha) * (NRPyLeakage_alpha)) + 1.0 / 4.0;
  const double tmp_15 = tmp_12 / tmp_15_fd;
  const double tmp_17 = tmp_11 * tmp_6;
  const double tmp_18 = exp(-tau->anue[0]);
  const double tmp_20
        = NRPyLeakage_eta_anue_0 * tmp_18 + (1 - tmp_18) * (muhat * tmp_1 - tmp_2);
  double tmp_21_fd, tmp_22_fd, tmp_24_fd, tmp_26_fd;
  NRPYLEAKAGE_FD_OR_RETURN(tmp_21_fd, 4, tmp_20);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_22_fd, 2, tmp_20);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_24_fd, 5, tmp_20);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_26_fd, 3, tmp_20);
  nrpyl_beta_moments beta_nue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_absorption = { 0.0, 0.0 };
  // At an exact single-species endpoint these moments take their analytic
  // zero-product limit; do not form the divergent reaction shift.
  if(X_n > 0.0 && X_p > 0.0) {
    const double reaction_shift
          = nrpyl_compute_reaction_shift(T, muhat, eta_n_minus_eta_p);
    // Scattering already evaluated the unshifted integrals that absorption needs.
    const nrpyl_fermi_integrals nue_fermi
          = { .F2 = tmp_7_fd, .F3 = tmp_15_fd, .F4 = tmp_5_fd, .F5 = tmp_12_fd };
    const nrpyl_fermi_integrals anue_fermi
          = { .F2 = tmp_22_fd, .F3 = tmp_26_fd, .F4 = tmp_21_fd, .F5 = tmp_24_fd };
    error = nrpyl_selected_absorption_moments(
          config, medium, T, mu_e, tmp_4, 1, reaction_shift, &nue_fermi,
          &beta_nue_absorption);
    if(error == ghl_success) {
      error = nrpyl_selected_absorption_moments(
            config, medium, T, mu_e, tmp_20, -1, reaction_shift, &anue_fermi,
            &beta_anue_absorption);
    }
    if(error != ghl_success) {
      return error;
    }
  }
  double tmp_28_fd4, tmp_28_fd2, tmp_30_fd5, tmp_30_fd3;
  NRPYLEAKAGE_FD_OR_RETURN(tmp_28_fd4, 4, 0);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_28_fd2, 2, 0);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_30_fd5, 5, 0);
  NRPYLEAKAGE_FD_OR_RETURN(tmp_30_fd3, 3, 0);
  const double tmp_21 = tmp_21_fd;
  const double tmp_22 = tmp_21 / tmp_22_fd;
  const double tmp_24 = tmp_24_fd;
  const double tmp_26 = tmp_24 / tmp_26_fd;
  const double tmp_28 = tmp_28_fd4 / tmp_28_fd2;
  const double tmp_30 = tmp_30_fd5 / tmp_30_fd3;
  double wm_sc[3][2][2];
  error = nrpyl_select_nc_recoil(config, medium, B_n, B_p, T, tmp_4, tmp_20, wm_sc);
  if(error != ghl_success) {
    return error;
  }
  double heavy[3][2] = { { 0 } };
  if(coherent_prefactor_cgs > 0.0) {
    const double eta[3] = { tmp_4, tmp_20, 0.0 };
    const nrpyl_fermi_integrals fermi[3] = {
      { .F2 = tmp_7_fd, .F3 = tmp_15_fd, .F4 = tmp_5_fd, .F5 = tmp_12_fd },
      { .F2 = tmp_22_fd, .F3 = tmp_26_fd, .F4 = tmp_21_fd, .F5 = tmp_24_fd },
      { .F2 = tmp_28_fd2, .F3 = tmp_30_fd3, .F4 = tmp_28_fd4, .F5 = tmp_30_fd5 },
    };
    error = nrpyl_coherent_opacity_moments(
          coherent_prefactor_cgs * T * T, eta, fermi, heavy);
    if(error != ghl_success) {
      return error;
    }
  }
  kappa->nue[0]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_10 * tmp_7, 0, 0, 1)))
             + NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_11 * tmp_7, 0, 0, 0)))
             + (enable_nue_cc
                      ? EnsureFinite(tmp_6 * Y_np * tmp_13 * beta_nue_absorption.number)
                      : 0.0));
  kappa->nue[1]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_15 * tmp_17, 0, 1, 0)))
             + NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_10 * tmp_15 * tmp_6, 0, 1, 1)))
             + (enable_nue_cc
                      ? EnsureFinite(tmp_6 * Y_np * tmp_13 * beta_nue_absorption.energy)
                      : 0.0));
  kappa->anue[0]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_17 * tmp_22, 1, 0, 0)))
             + NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_10 * tmp_22 * tmp_6, 1, 0, 1)))
             + (enable_anue_cc
                      ? EnsureFinite(tmp_6 * Y_pn * tmp_13 * beta_anue_absorption.number)
                      : 0.0));
  kappa->anue[1]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_17 * tmp_26, 1, 1, 0)))
             + NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_10 * tmp_26 * tmp_6, 1, 1, 1)))
             + (enable_anue_cc
                      ? EnsureFinite(tmp_6 * Y_pn * tmp_13 * beta_anue_absorption.energy)
                      : 0.0));
  kappa->nux[0]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_17 * tmp_28, 2, 0, 0)))
             + NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_10 * tmp_28 * tmp_6, 2, 0, 1))));
  kappa->nux[1]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_17 * tmp_30, 2, 1, 0)))
             + NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(NRPYL_WM_SCATTER(tmp_10 * tmp_30 * tmp_6, 2, 1, 1))));

  if(coherent_prefactor_cgs > 0.0) {
    for(int j = 0; j < 2; ++j) {
      kappa->nue[j] += NRPyLeakage_units_geom_to_cgs_L * heavy[0][j];
      kappa->anue[j] += NRPyLeakage_units_geom_to_cgs_L * heavy[1][j];
      kappa->nux[j] += NRPyLeakage_units_geom_to_cgs_L * heavy[2][j];
    }
  }
  // Step 5: Make sure public results are finite; otherwise use the established floor.
  return nrpyl_sanitize_opacities(kappa) ? ghl_error_nrpyleakage_nonfinite_output
                                         : ghl_success;
}

/* Historical entry point: explicitly disabled medium corrections. */
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa) {
  return NRPyLeakage_compute_neutrino_opacities_with_medium(
        NULL, eos, rho, Y_e, T, tau, kappa);
}

/* Compatibility entry point: all implemented interactions selected. */
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities_with_medium(
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa) {
  return NRPyLeakage_compute_neutrino_opacities_with_config(
        NULL, medium, eos, rho, Y_e, T, tau, kappa);
}
