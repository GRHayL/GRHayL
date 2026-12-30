#include "ghl_radiation.h"

#ifndef GHL_DISABLE_HDF5
#include "NRPyLeakage_interactions.h"
#include "NRPyLeakage_rate_helpers.h"

/* Keep the generated name for the function that replaces nonfinite cgs values with the
 * floor. */
#define EnsureFinite(x) nrpyl_finite_cgs_or_floor(x)
#endif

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
#else
  // Step 1: Select the active reactions and scattering targets.
  const ghl_nrpyleakage_config defaults = NRPyLeakage_default_config();
  if(config == NULL) {
    config = &defaults;
  }
  ghl_nrpyleakage_medium selected_medium;
  medium = nrpyl_select_medium(config, medium, &selected_medium);

  const bool decay = medium != NULL && medium->use_decay;
  const bool enable_nue_cc = config->beta_nue || decay;
  const bool enable_anue_cc = config->beta_anue || decay;

  // Step 2: Get the EOS composition, chemical potentials and nucleon populations.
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

  // Step 3: Compute the coherent transport coefficient in cm^-1 MeV^-2.
  // It vanishes when both nuclear scattering channels are disabled.
  double coherent_prefactor_cgs;
  error = nrpyl_coherent_scattering_coefficient(
        medium, rho_cgs, X_n, X_p, &coherent_prefactor_cgs);
  if(error != ghl_success) {
    return error;
  }

  // Step 4: Evaluate the adapted NRPy+ expressions for the selected channels.
  const double tmp_0 = exp(-tau->nue[0]);
  const double tmp_1 = (1.0 / (T));
  const double tmp_2 = mu_e * tmp_1;
  const double tmp_4
        = NRPyLeakage_eta_nue_0 * tmp_0 + (1 - tmp_0) * (-muhat * tmp_1 + tmp_2);
  nrpyl_fermi_integrals nue_fd;
  error = nrpyl_fermi_moments(tmp_4, &nue_fd);
  if(error != ghl_success) {
    return error;
  }
  const double tmp_5 = nue_fd.F4;
  const double tmp_6 = nrpyl_nucleon_opacity_scale(T, rho_cgs);
  const double tmp_7 = tmp_5 * tmp_6 / nue_fd.F2;
  const double tmp_10 = nrpyl_free_neutron_strength(B_n);
  const double tmp_11 = nrpyl_free_proton_strength(B_p);
  const double tmp_12 = nue_fd.F5;
  const double tmp_15 = tmp_12 / nue_fd.F3;
  const double tmp_17 = tmp_11 * tmp_6;
  const double tmp_18 = exp(-tau->anue[0]);
  const double tmp_20
        = NRPyLeakage_eta_anue_0 * tmp_18 + (1 - tmp_18) * (muhat * tmp_1 - tmp_2);
  nrpyl_fermi_integrals anue_fd;
  error = nrpyl_fermi_moments(tmp_20, &anue_fd);
  if(error != ghl_success) {
    return error;
  }
  nrpyl_decay_tail decay_tail[2] = { 0 };
  nrpyl_beta_moments beta_nue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_absorption = { 0.0, 0.0 };
  // At an exact single-species endpoint these moments take their analytic
  // zero-product limit; do not form the divergent reaction shift.
  if(nrpyl_evaluate_beta_targets(medium, X_n, X_p)) {
    // Scattering already evaluated the unshifted integrals that absorption needs.
    error = nrpyl_selected_absorption_moments(
          config, medium, T, &material, tmp_4, 1, &nue_fd, &beta_nue_absorption,
          &decay_tail[0]);
    if(error == ghl_success) {
      error = nrpyl_selected_absorption_moments(
            config, medium, T, &material, tmp_20, -1, &anue_fd, &beta_anue_absorption,
            &decay_tail[1]);
    }
    if(error != ghl_success) {
      return error;
    }
  }
  nrpyl_fermi_integrals heavy_fd;
  error = nrpyl_fermi_moments(0, &heavy_fd);
  if(error != ghl_success) {
    return error;
  }
  const double tmp_21 = anue_fd.F4;
  const double tmp_22 = tmp_21 / anue_fd.F2;
  const double tmp_24 = anue_fd.F5;
  const double tmp_26 = tmp_24 / anue_fd.F3;
  const double tmp_28 = heavy_fd.F4 / heavy_fd.F2;
  const double tmp_30 = heavy_fd.F5 / heavy_fd.F3;
  double wm_sc[3][2][2];
  error = nrpyl_select_nc_recoil(
        config, medium, B_n, B_p, T, tmp_4, tmp_20, false, wm_sc);
  if(error != ghl_success) {
    return error;
  }
  double coherent_opacity[3][2] = { { 0 } };
  if(coherent_prefactor_cgs > 0.0) {
    const double eta[3] = { tmp_4, tmp_20, 0.0 };
    const nrpyl_fermi_integrals fermi[3] = {
      nue_fd,
      anue_fd,
      heavy_fd,
    };
    error = nrpyl_coherent_opacity_moments(
          coherent_prefactor_cgs * T * T, eta, fermi, coherent_opacity);
    if(error != ghl_success) {
      return error;
    }
  }
  kappa->nue[0]
        = NRPyLeakage_units_geom_to_cgs_L
                * (NRPYL_ENABLED(
                         config, scatter_neutrons,
                         EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_10 * tmp_7, 0, 0, 1)))
                   + NRPYL_ENABLED(
                         config, scatter_protons,
                         EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_11 * tmp_7, 0, 0, 0)))
                   + (enable_nue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                            tmp_6, Y_np, beta_nue_absorption.number))
                                    : 0.0)
                   + decay_tail[0].opacity.number)
          + decay_tail[0].geom_correction.number;
  kappa->nue[1]
        = NRPyLeakage_units_geom_to_cgs_L
                * (NRPYL_ENABLED(
                         config, scatter_protons,
                         EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_15 * tmp_17, 0, 1, 0)))
                   + NRPYL_ENABLED(
                         config, scatter_neutrons,
                         EnsureFinite(NRPYL_WM_SCATTER(
                               wm_sc, tmp_10 * tmp_15 * tmp_6, 0, 1, 1)))
                   + (enable_nue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                            tmp_6, Y_np, beta_nue_absorption.energy))
                                    : 0.0)
                   + decay_tail[0].opacity.energy)
          + decay_tail[0].geom_correction.energy;
  kappa->anue[0]
        = NRPyLeakage_units_geom_to_cgs_L
                * (NRPYL_ENABLED(
                         config, scatter_protons,
                         EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_17 * tmp_22, 1, 0, 0)))
                   + NRPYL_ENABLED(
                         config, scatter_neutrons,
                         EnsureFinite(NRPYL_WM_SCATTER(
                               wm_sc, tmp_10 * tmp_22 * tmp_6, 1, 0, 1)))
                   + (enable_anue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                             tmp_6, Y_pn, beta_anue_absorption.number))
                                     : 0.0)
                   + decay_tail[1].opacity.number)
          + decay_tail[1].geom_correction.number;
  kappa->anue[1]
        = NRPyLeakage_units_geom_to_cgs_L
                * (NRPYL_ENABLED(
                         config, scatter_protons,
                         EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_17 * tmp_26, 1, 1, 0)))
                   + NRPYL_ENABLED(
                         config, scatter_neutrons,
                         EnsureFinite(NRPYL_WM_SCATTER(
                               wm_sc, tmp_10 * tmp_26 * tmp_6, 1, 1, 1)))
                   + (enable_anue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                             tmp_6, Y_pn, beta_anue_absorption.energy))
                                     : 0.0)
                   + decay_tail[1].opacity.energy)
          + decay_tail[1].geom_correction.energy;
  kappa->nux[0]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_17 * tmp_28, 2, 0, 0)))
             + NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(
                         NRPYL_WM_SCATTER(wm_sc, tmp_10 * tmp_28 * tmp_6, 2, 0, 1))));
  kappa->nux[1]
        = NRPyLeakage_units_geom_to_cgs_L
          * (NRPYL_ENABLED(
                   config, scatter_protons,
                   EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_17 * tmp_30, 2, 1, 0)))
             + NRPYL_ENABLED(
                   config, scatter_neutrons,
                   EnsureFinite(
                         NRPYL_WM_SCATTER(wm_sc, tmp_10 * tmp_30 * tmp_6, 2, 1, 1))));

  if(coherent_prefactor_cgs > 0.0) {
    for(int j = 0; j < 2; ++j) {
      kappa->nue[j] += NRPyLeakage_units_geom_to_cgs_L * coherent_opacity[0][j];
      kappa->anue[j] += NRPyLeakage_units_geom_to_cgs_L * coherent_opacity[1][j];
      kappa->nux[j] += NRPyLeakage_units_geom_to_cgs_L * coherent_opacity[2][j];
    }
  }
  // The legacy opacity API floors nonfinite opacity components.
  return nrpyl_sanitize_opacities(kappa) ? ghl_error_nrpyleakage_nonfinite_output
                                         : ghl_success;
#endif
}

/* Use the default leakage channels without medium corrections. */
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa) {
  return NRPyLeakage_compute_neutrino_opacities_with_config(
        NULL, NULL, eos, rho, Y_e, T, tau, kappa);
}
