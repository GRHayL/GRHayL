#ifndef NRPYLEAKAGE_INTERACTIONS_H_
#define NRPYLEAKAGE_INTERACTIONS_H_

#include "NRPyLeakage_coherent_scattering.h"
#include "NRPyLeakage_nc_recoil_private.h"
#include "NRPyLeakage_rate_helpers.h"
#include "ghl_nrpyeos_tabulated.h"
#include "NRPyLeakage_nucleon_decay.h"

/* Shared free-nucleon and charged-current coefficients of the leakage and M1
 * raw opacity assembly. Callers keep their own Fermi-integral ratios,
 * per-species per-moment products, neutral-current recoil factors,
 * active-channel guards, and nonfinite policy. */

/* Common cgs opacity scale N_A sigma_0 (k_B T)^2 rho / (m_e c^2)^2. */
static inline double
nrpyl_nucleon_opacity_scale(const double T, const double rho_cgs) {
  return NRPyLeakage_N_A * NRPyLeakage_sigma_0 * ((T) * (T)) * rho_cgs
         / ((NRPyLeakage_m_e_c2) * (NRPyLeakage_m_e_c2));
}

/* Neutral-current free-neutron transport strength with blocking weight B_n. */
static inline double nrpyl_free_neutron_strength(const double B_n) {
  return B_n
         * ((5.0 / 24.0) * ((NRPyLeakage_alpha) * (NRPyLeakage_alpha)) + 1.0 / 24.0);
}

/* Neutral-current free-proton transport strength with blocking weight B_p. */
static inline double nrpyl_free_proton_strength(const double B_p) {
  const double vector2 = (NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1);
  return B_p * ((1.0 / 6.0) * vector2
                + (5.0 / 24.0) * ((NRPyLeakage_alpha) * (NRPyLeakage_alpha)));
}

/* Charged-current strength of the electron-flavor absorption terms. */
static inline double nrpyl_cc_strength(void) {
  return (3.0 / 4.0) * ((NRPyLeakage_alpha) * (NRPyLeakage_alpha)) + 1.0 / 4.0;
}

/* Raw charged-current absorption opacity: opacity scale times the free
 * target abundance (Y_np for nue, Y_pn for anue), the CC strength, and the
 * selected number or energy absorption moment. */
static inline double nrpyl_cc_opacity(
      const double scale,
      const double target,
      const double beta_moment) {
  return scale * target * nrpyl_cc_strength() * beta_moment;
}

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
  double reaction_gap;
} nrpyl_material_state;

/* Prepare the common EOS quantities and free-nucleon populations for the
 * generated leakage opacity, source, and luminosity expressions. */
static inline ghl_error_codes_t nrpyl_prepare_material(
      const ghl_nrpyleakage_medium *medium,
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
  double eta_n_minus_eta_p;
  error = nrpyl_prepare_nucleon_targets(
        medium, material->rho_cgs, T, material->X_n, material->X_p, &material->B_n,
        &material->B_p, &material->Y_np, &material->Y_pn, &eta_n_minus_eta_p,
        &material->X_n, &material->X_p);
  if(error == ghl_success) {
    material->reaction_gap = material->X_n > 0.0 && material->X_p > 0.0
          ? nrpyl_compute_reaction_shift(T, material->muhat, eta_n_minus_eta_p) : 0.0;
  }
  return error;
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

static inline ghl_error_codes_t nrpyl_selected_capture_emission(
      const bool capture,
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      nrpyl_beta_moments *out) {
  if(capture) {
    return nrpyl_compute_beta_emission_moments(T, mu_e, eta, sign, q, out);
  }
  *out = (nrpyl_beta_moments){ 0.0, 0.0 };
  return ghl_success;
}

static inline ghl_error_codes_t nrpyl_selected_capture_absorption(
      const bool capture,
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      const nrpyl_fermi_integrals *fermi,
      nrpyl_beta_moments *out) {
  if(capture) {
    return nrpyl_compute_beta_absorption_moments_with_fermi(
          T, mu_e, eta, sign, q, fermi, out);
  }
  *out = (nrpyl_beta_moments){ 0.0, 0.0 };
  return ghl_success;
}

/* Specialize the absorption kernel for each fixed lepton sign. */
static inline __attribute__((always_inline))
ghl_error_codes_t nrpyl_selected_absorption_moments(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      const nrpyl_fermi_integrals *fermi,
      nrpyl_beta_moments *out) {
  const bool capture = sign > 0 ? config->beta_nue : config->beta_anue;
  ghl_error_codes_t error = nrpyl_selected_capture_absorption(
        capture, T, mu_e, eta, sign, nrpyl_capture_shift(medium, q), fermi, out);
  if(error != ghl_success) {
    return error;
  }
  if(medium == NULL || !medium->use_decay) {
    return ghl_success;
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
  const double capture_q = nrpyl_capture_shift(medium, q);
  ghl_error_codes_t error = nrpyl_selected_capture_emission(
        config->beta_nue, T, mu_e, eta_nue, 1, capture_q, nue_emission);
  if(error == ghl_success) {
    error = nrpyl_selected_capture_emission(
          config->beta_anue, T, mu_e, eta_anue, -1, capture_q, anue_emission);
  }
  if(error == ghl_success) {
    error = nrpyl_selected_capture_absorption(
          config->beta_nue, T, mu_e, eta_nue, 1, capture_q, nue_fermi, nue_absorption);
  }
  if(error == ghl_success) {
    error = nrpyl_selected_capture_absorption(
          config->beta_anue, T, mu_e, eta_anue, -1, capture_q, anue_fermi, anue_absorption);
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

#endif // NRPYLEAKAGE_INTERACTIONS_H_
