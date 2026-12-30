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
 * Compute neutrino luminosities following Siegel & Metzger (2018)
 * https://arxiv.org/pdf/1711.00868.pdf
 * Neutrino rates: https://adsabs.harvard.edu/pdf/1996A%26A...311..532R
 */
ghl_error_codes_t NRPyLeakage_compute_neutrino_luminosities_with_config(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double alpha,
      const double gammaxx,
      const double gammaxy,
      const double gammaxz,
      const double gammayy,
      const double gammayz,
      const double gammazz,
      const double rho,
      const double Y_e,
      const double T,
      const double W,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_luminosities *restrict lum) {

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
  const double tmp_0 = (1.0 / (T));
  const double tmp_1 = mu_e * tmp_0;
  double tmp_2_fd;
  NRPYLEAKAGE_FD_OR_RETURN(tmp_2_fd, 4, tmp_1);
  const double tmp_2 = tmp_2_fd;
  const double tmp_4 = exp(-tau->nue[0]);
  const double tmp_6
        = NRPyLeakage_eta_nue_0 * tmp_4 + (1 - tmp_4) * (-muhat * tmp_0 + tmp_1);
  const double tmp_7 = ((NRPyLeakage_alpha) * (NRPyLeakage_alpha));
  const double tmp_8 = M_PI / NRPyLeakage_hc3;
  const double tmp_10 = 8 * NRPyLeakage_N_A * NRPyLeakage_beta
                        * ((T) * (T) * (T) * (T) * (T)) * rho_cgs * tmp_8
                        * ((3.0 / 8.0) * tmp_7 + 1.0 / 8.0);
  const bool electron_brems = config->brems_nui_anui || config->brems_nue_anue;
  const bool heavy_brems = config->brems_nui_anui || config->brems_nux_anux;
  double brems_energy = 0.0;
  if(electron_brems || heavy_brems) {
    const double brems_number
          = EnsureFinite(nrpyl_bremsstrahlung_number_rate(T, rho_cgs, X_n, X_p));
    brems_energy = EnsureFinite(nrpyl_bremsstrahlung_energy_rate(T, brems_number));
  }
  const double tmp_12 = exp(-tau->anue[0]);
  const double tmp_14
        = NRPyLeakage_eta_anue_0 * tmp_12 + (1 - tmp_12) * (muhat * tmp_0 - tmp_1);
  nrpyl_beta_moments beta_nue_emission = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_emission = { 0.0, 0.0 };
  nrpyl_decay_tail decay_tail[2] = { 0 };
  nrpyl_beta_moments beta_nue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_absorption = { 0.0, 0.0 };
  double wm_sc[3][2][2];
  error = nrpyl_select_nc_recoil(
        config, medium, B_n, B_p, T, tmp_6, tmp_14, false, wm_sc);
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
  error = nrpyl_fermi_moments(tmp_14, &anue_fd);
  if(error != ghl_success) {
    return error;
  }
  if(nrpyl_evaluate_beta_targets(medium, X_n, X_p)) {
    error = nrpyl_selected_beta_source_moments(
          config, medium, T, &material, tmp_6, tmp_14, &nue_fd, &anue_fd,
          &beta_nue_emission, &beta_anue_emission, &beta_nue_absorption,
          &beta_anue_absorption, decay_tail);
    if(error != ghl_success) {
      return error;
    }
  }
  const double T8 = pow(T, 8);
  const nrpyl_plasmon_factors plasmon = nrpyl_compute_plasmon_factors(T, mu_e, T8);
  double electron_F3, positron_F4, positron_F3;
  NRPYLEAKAGE_FD_OR_RETURN(electron_F3, 3, tmp_1);
  NRPYLEAKAGE_FD_OR_RETURN(positron_F4, 4, -tmp_1);
  NRPYLEAKAGE_FD_OR_RETURN(positron_F3, 3, -tmp_1);
  const nrpyl_annihilation_factors pair = nrpyl_compute_annihilation_factors(
        electron_F3, tmp_2, positron_F3, positron_F4, T8, pow(T, 9));
  const double pair_prefactor = pair.phase_space * T8;
  const double tmp_38
        = (electron_brems ? brems_energy : 0.0)
          + NRPYL_ENABLED(
                config, pair_nue_anue,
                EnsureFinite(
                      pair.mean_energy
                      * EnsureFinite(nrpyl_blocked_thermal_rate(
                            NRPyLeakage_C1pC2_nue_anue * pair_prefactor,
                            pair.blocking_exponent + tmp_6,
                            tmp_14 + pair.blocking_exponent))))
          + NRPYL_ENABLED(
                config, plasmon_nue_anue,
                EnsureFinite(
                      plasmon.mean_energy
                      * EnsureFinite(nrpyl_blocked_thermal_rate(
                            NRPyLeakage_C_V * NRPyLeakage_C_V * plasmon.number_prefactor,
                            plasmon.blocking_exponent + tmp_6,
                            tmp_14 + plasmon.blocking_exponent))));
  const double tmp_39
        = tmp_38
          + (beta_nue_emission.energy != 0.0
                   ? EnsureFinite(T * Y_pn * tmp_10 * beta_nue_emission.energy)
                   : 0.0)
          + decay_tail[0].emission.energy;
  const double tmp_40 = nue_fd.F5;
  const double tmp_41 = nue_fd.F3;
  const double tmp_42 = nrpyl_nucleon_opacity_scale(T, rho_cgs);
  const double tmp_43 = tmp_40 * tmp_42 / tmp_41;
  const double tmp_45 = nrpyl_free_neutron_strength(B_n);
  const double tmp_46 = ((NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1));
  const double tmp_47 = nrpyl_free_proton_strength(B_p);
  const double tmp_49 = 4 * ((T) * (T) * (T) * (T)) * tmp_8;
  const double tmp_52
        = NRPyLeakage_units_cgs_to_geom_Q * W * ((alpha) * (alpha))
          * sqrt(
                gammaxx * gammayy * gammazz - gammaxx * ((gammayz) * (gammayz))
                - ((gammaxy) * (gammaxy)) * gammazz + 2 * gammaxy * gammaxz * gammayz
                - ((gammaxz) * (gammaxz)) * gammayy);
  const double tmp_54
        = tmp_38
          + (beta_anue_emission.energy != 0.0
                   ? EnsureFinite(T * Y_np * tmp_10 * beta_anue_emission.energy)
                   : 0.0)
          + decay_tail[1].emission.energy;
  nrpyl_fermi_integrals heavy_fd;
  error = nrpyl_fermi_moments(0, &heavy_fd);
  if(error != ghl_success) {
    return error;
  }
  const double tmp_55 = anue_fd.F5;
  const double tmp_56 = anue_fd.F3;
  const double tmp_57 = tmp_55 / tmp_56;
  const double tmp_60 = heavy_fd.F3;
  const double tmp_61 = heavy_fd.F5 / tmp_60;
  // Free energy emission rate of a single heavy-lepton species. It is both the
  // numerator and the free-emission timescale of the tau->nux[1] suppression.
  const double Q_free_nux
        = (heavy_brems ? brems_energy : 0.0)
          + NRPYL_ENABLED(
                config, pair_nux_anux,
                EnsureFinite(
                      pair.mean_energy
                      * EnsureFinite(nrpyl_blocked_thermal_rate(
                            NRPyLeakage_C1pC2_nux_anux * pair_prefactor,
                            pair.blocking_exponent, pair.blocking_exponent))))
          + NRPYL_ENABLED(
                config, plasmon_nux_anux,
                EnsureFinite(
                      plasmon.mean_energy
                      * EnsureFinite(nrpyl_blocked_thermal_rate(
                            plasmon.number_prefactor * tmp_46, plasmon.blocking_exponent,
                            plasmon.blocking_exponent))));
  double kappa_nue
        = NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_43 * tmp_45, 0, 1, 1)))
          + NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_43 * tmp_47, 0, 1, 0)))
          + (enable_nue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                   tmp_42, Y_np, beta_nue_absorption.energy))
                           : 0.0)
          + decay_tail[0].opacity.energy;
  double kappa_anue
        = NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_42 * tmp_45 * tmp_57, 1, 1, 1)))
          + NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_42 * tmp_47 * tmp_57, 1, 1, 0)))
          + (enable_anue_cc ? EnsureFinite(nrpyl_cc_opacity(
                                    tmp_42, Y_pn, beta_anue_absorption.energy))
                            : 0.0)
          + decay_tail[1].opacity.energy;
  double kappa_nux
        = NRPYL_ENABLED(
                config, scatter_neutrons,
                EnsureFinite(NRPYL_WM_SCATTER(wm_sc, tmp_42 * tmp_45 * tmp_61, 2, 1, 1)))
          + NRPYL_ENABLED(
                config, scatter_protons,
                EnsureFinite(
                      NRPYL_WM_SCATTER(wm_sc, tmp_42 * tmp_47 * tmp_61, 2, 1, 0)));
  if(coherent_prefactor_cgs > 0.0) {
    const double base = coherent_prefactor_cgs * T * T;
    const double heavy[3]
          = { nrpyl_coherent_opacity(base, tmp_6, nue_fd.F5, nue_fd.F3, true),
              nrpyl_coherent_opacity(base, tmp_14, anue_fd.F5, anue_fd.F3, true),
              nrpyl_coherent_opacity(base, 0.0, heavy_fd.F5, heavy_fd.F3, true) };
    for(int sp = 0; sp < 3; ++sp) {
      if(!robust_isfinite(heavy[sp])) {
        return ghl_error_nrpyleakage_medium_invalid;
      }
    }
    kappa_nue += heavy[0];
    kappa_anue += heavy[1];
    kappa_nux += heavy[2];
  }
  const double Q_eff_nue = nrpyl_effective_emission_with_decay(
        tmp_39, tau->nue[1], kappa_nue, tmp_41 * tmp_49, &decay_tail[0], 1);
  const double Q_eff_anue = nrpyl_effective_emission_with_decay(
        tmp_54, tau->anue[1], kappa_anue, tmp_49 * tmp_56, &decay_tail[1], 1);
  const double Q_eff_nux = nrpyl_effective_emission_rate(
        Q_free_nux, tau->nux[1], kappa_nux, tmp_49 * tmp_60);
  lum->nue = tmp_52 * Q_eff_nue;
  lum->anue = tmp_52 * Q_eff_anue;
  lum->nux = tmp_52 * Q_eff_nux;
  return nrpyl_sanitize_luminosities(lum) ? ghl_error_nrpyleakage_nonfinite_output
                                          : ghl_success;
#endif
}

/* Use the default leakage channels without medium corrections. */
ghl_error_codes_t NRPyLeakage_compute_neutrino_luminosities(
      const ghl_eos_parameters *restrict eos,
      const double alpha,
      const double gammaxx,
      const double gammaxy,
      const double gammaxz,
      const double gammayy,
      const double gammayz,
      const double gammazz,
      const double rho,
      const double Y_e,
      const double T,
      const double W,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_luminosities *restrict lum) {
  return NRPyLeakage_compute_neutrino_luminosities_with_config(
        NULL, NULL, eos, alpha, gammaxx, gammaxy, gammaxz, gammayy, gammayz, gammazz,
        rho, Y_e, T, W, tau, lum);
}
