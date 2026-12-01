#ifndef NRPYLEAKAGE_INTERACTIONS_H_
#define NRPYLEAKAGE_INTERACTIONS_H_

#include "NRPyLeakage_coherent_scattering.h"
#include "NRPyLeakage_rate_helpers.h"
#include "ghl_nrpyeos_tabulated.h"
#include "NRPyLeakage_nucleon_decay.h"

typedef struct {
  double muhat;
  double mu_e;
  double X_n;
  double X_p;
  double rho_cgs;
  double B_n;
  double B_p;
  double Y_np;
  double Y_pn;
  double eta_n_minus_eta_p;
} nrpyl_material_state;

/* Prepare the common EOS quantities and free-nucleon populations for the
 * generated leakage opacity, source, and luminosity expressions. */
static inline ghl_error_codes_t nrpyl_prepare_material(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      nrpyl_material_state *restrict material) {
  double mu_p, mu_n;
  ghl_error_codes_t error = ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T(
        eos, rho, Y_e, T, &material->muhat, &material->mu_e, &mu_p, &mu_n,
        &material->X_n, &material->X_p);
  if(error != ghl_success) {
    return error;
  }

  material->rho_cgs = rho * NRPyLeakage_units_geom_to_cgs_D;
  return nrpyl_compute_nucleon_blocking_with_fractions(
        material->rho_cgs, T, material->X_n, material->X_p, &material->B_n,
        &material->B_p, &material->Y_np, &material->Y_pn, &material->eta_n_minus_eta_p,
        &material->X_n, &material->X_p);
}

/* Filter per-call medium inputs before evaluating any optional channel. */
static inline const ghl_nrpyleakage_medium *nrpyl_select_medium(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      ghl_nrpyleakage_medium *restrict selected) {
  if(medium == NULL) {
    return NULL;
  }
  *selected = *medium;
  selected->use_decay &= config->nucleon_decay;
  selected->use_coherent_scattering &= config->coherent_scattering;
  selected->use_alpha_scattering &= config->alpha_scattering;
  return selected;
}

/* Legacy leakage uses unity factors. The M1 provider owns its separate
 * recoil selection and calls the shared table evaluator directly. */
static inline ghl_error_codes_t nrpyl_select_nc_recoil(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      double B_n,
      double B_p,
      double T,
      double eta_nue,
      double eta_anue,
      double factors[3][2][2]) {
  const bool has_targets = (config->scatter_neutrons && B_n > 0.0)
                           || (config->scatter_protons && B_p > 0.0);
  const bool enabled
        = config->nc_recoil && !(medium != NULL && medium->disable_nc_recoil);
#if NRPyLeakage_enable_nc_recoil_form_factors
  return nrpyl_nc_recoil_for_active_targets(
        has_targets, !enabled, T, eta_nue, eta_anue, factors);
#else
  (void)T;
  (void)eta_nue;
  (void)eta_anue;
  (void)factors;
  return has_targets && enabled ? ghl_error_nrpyleakage_blocking : ghl_success;
#endif
}

/* Keep the generated expressions lazy when the selected channel is disabled. */
#define NRPYL_ENABLED(config, field, expression) ((config)->field ? (expression) : 0.0)

/* Coherent grey number and energy opacities from the caller's FD integrals. */
static inline ghl_error_codes_t nrpyl_coherent_opacity_moments(
      const double base,
      const double eta[3],
      const nrpyl_fermi_integrals fermi[3],
      double opacity[3][2]) {
  for(int species = 0; species < 3; ++species) {
    opacity[species][0] = nrpyl_coherent_opacity(
          base, eta[species], fermi[species].F4, fermi[species].F2, false);
    opacity[species][1] = nrpyl_coherent_opacity(
          base, eta[species], fermi[species].F5, fermi[species].F3, true);
    if(!robust_isfinite(opacity[species][0]) || !robust_isfinite(opacity[species][1])) {
      return ghl_error_nrpyleakage_medium_invalid;
    }
  }
  return ghl_success;
}

/* Select capture and optional scalar decay for the same beta channel. */
static inline ghl_error_codes_t nrpyl_selected_moments(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      nrpyl_cc_decay_mode mode,
      const nrpyl_fermi_integrals *fermi,
      nrpyl_beta_moments *out) {
  const bool capture = sign > 0 ? config->beta_nue : config->beta_anue;
  *out = (nrpyl_beta_moments){ 0.0, 0.0 };
  if(capture) {
    const ghl_error_codes_t error
          = mode == nrpyl_cc_decay_blocked_emission
                  ? nrpyl_compute_beta_emission_moments(T, mu_e, eta, sign, q, out)
                  : nrpyl_compute_beta_absorption_moments_with_fermi(
                          T, mu_e, eta, sign, q, fermi, out);
    if(error != ghl_success) {
      return error;
    }
  }
  if(medium == NULL || !medium->use_decay) {
    return ghl_success;
  }

  double number, energy;
  const ghl_error_codes_t error
        = nrpyl_cc_decay_moments(T, mu_e, eta, sign, q, mode, &number, &energy);
  if(error != ghl_success) {
    return error;
  }
  if(capture) {
    number += out->number;
    energy += out->energy;
    if(!isfinite(number) || !isfinite(energy)) {
      return ghl_error_nrpyleakage_medium_invalid;
    }
  }
  *out = (nrpyl_beta_moments){ number, energy };
  return ghl_success;
}

static inline ghl_error_codes_t nrpyl_selected_emission_moments(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      nrpyl_beta_moments *out) {
  return nrpyl_selected_moments(
        config, medium, T, mu_e, eta, sign, q, nrpyl_cc_decay_blocked_emission, NULL,
        out);
}

static inline ghl_error_codes_t nrpyl_selected_absorption_moments(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      const nrpyl_fermi_integrals *fermi,
      nrpyl_beta_moments *out) {
  const bool scalar_decay = medium != NULL && medium->use_decay;
  const ghl_nrpyleakage_medium *capture = scalar_decay ? NULL : medium;
  ghl_error_codes_t error = nrpyl_selected_moments(
        config, capture, T, mu_e, eta, sign, q, nrpyl_cc_decay_inverse_absorption, fermi,
        out);
  if(error != ghl_success || !scalar_decay) {
    return error;
  }

  // Use the same inverse decay quadrature as the combined leakage driver.
  double inverse[2];
  error = nrpyl_cc_decay_joint_moments(T, mu_e, eta, sign, q, NULL, inverse, NULL);
  if(error != ghl_success) {
    return error;
  }
  inverse[0] += out->number;
  inverse[1] += out->energy;
  if(!isfinite(inverse[0]) || !isfinite(inverse[1])) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *out = (nrpyl_beta_moments){ inverse[0], inverse[1] };
  return ghl_success;
}

/* The combined leakage drivers need both directions at the same state.
 * Isolate scalar decay from capture so it can reuse the quadrature nodes.
 * The optional Fermi structs carry unshifted integrals the caller already
 * evaluated at the same etas, so absorption does not recompute them. */
static inline ghl_error_codes_t nrpyl_selected_beta_source_moments(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      const double T,
      const double mu_e,
      const double eta_nue,
      const double eta_anue,
      const double q,
      const nrpyl_fermi_integrals *nue_fermi,
      const nrpyl_fermi_integrals *anue_fermi,
      nrpyl_beta_moments *nue_emission,
      nrpyl_beta_moments *anue_emission,
      nrpyl_beta_moments *nue_absorption,
      nrpyl_beta_moments *anue_absorption) {
  const bool scalar_decay = medium != NULL && medium->use_decay;
  const ghl_nrpyleakage_medium *capture = scalar_decay ? NULL : medium;
  ghl_error_codes_t error = nrpyl_selected_emission_moments(
        config, capture, T, mu_e, eta_nue, 1, q, nue_emission);
  if(error == ghl_success) {
    error = nrpyl_selected_emission_moments(
          config, capture, T, mu_e, eta_anue, -1, q, anue_emission);
  }
  if(error == ghl_success) {
    error = nrpyl_selected_absorption_moments(
          config, capture, T, mu_e, eta_nue, 1, q, nue_fermi, nue_absorption);
  }
  if(error == ghl_success) {
    error = nrpyl_selected_absorption_moments(
          config, capture, T, mu_e, eta_anue, -1, q, anue_fermi, anue_absorption);
  }
  if(error == ghl_success && scalar_decay) {
    error = nrpyl_add_decay_pair(
          T, mu_e, eta_nue, 1, q, nue_emission, nue_absorption, NULL);
    if(error == ghl_success) {
      error = nrpyl_add_decay_pair(
            T, mu_e, eta_anue, -1, q, anue_emission, anue_absorption, NULL);
    }
  }
  return error;
}

#endif
