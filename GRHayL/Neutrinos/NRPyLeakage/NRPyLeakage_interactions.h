#ifndef NRPYLEAKAGE_INTERACTIONS_H_
#define NRPYLEAKAGE_INTERACTIONS_H_

#include "NRPyLeakage_coherent_scattering.h"
#include "NRPyLeakage_nc_recoil_private.h"
#include "NRPyLeakage_nucleon_decay.h"
#include "NRPyLeakage_pair_range.h"
#include "NRPyLeakage_rate_helpers.h"
#include "ghl_nrpyeos_tabulated.h"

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
  double log_targets[2];
  double log_scattering[2];
} nrpyl_material_state;

/*
 * Prepare the common EOS quantities and free-nucleon populations for the
 * generated leakage opacity, source, and luminosity expressions.
 */
static inline ghl_error_codes_t nrpyl_finish_material(
      const ghl_nrpyleakage_medium *medium,
      double rho,
      double T,
      bool capture_logs,
      bool scattering_logs,
      nrpyl_material_state *material) {
  material->rho_cgs = rho * NRPyLeakage_units_geom_to_cgs_D;
  double eta_n_minus_eta_p;
  ghl_error_codes_t error = nrpyl_prepare_nucleon_targets(
        medium, material->rho_cgs, T, material->X_n, material->X_p, &material->B_n,
        &material->B_p, &material->Y_np, &material->Y_pn, &eta_n_minus_eta_p,
        &material->X_n, &material->X_p, capture_logs ? material->log_targets : NULL,
        scattering_logs ? material->log_scattering : NULL);
  if(error == ghl_success) {
    material->reaction_gap
          = material->X_n > 0.0 && material->X_p > 0.0
                  ? nrpyl_compute_reaction_shift(T, material->muhat, eta_n_minus_eta_p)
                  : 0.0;
  }
  return error;
}

static inline ghl_error_codes_t nrpyl_prepare_material(
      const ghl_nrpyleakage_medium *medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const bool capture_logs,
      const bool scattering_logs,
      nrpyl_material_state *restrict material) {
  if(eos == NULL || eos->eos_type != ghl_eos_tabulated
     || ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T == NULL) {
    return ghl_error_invalid_eos_type;
  }
  double mu_p, mu_n;
  ghl_error_codes_t error = ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T(
        eos, rho, Y_e, T, &material->muhat, &material->mu_e, &mu_p, &mu_n,
        &material->X_n, &material->X_p);
  if(error != ghl_success) {
    return error;
  }

  return nrpyl_finish_material(medium, rho, T, capture_logs, scattering_logs, material);
}

/* Filter per-call medium inputs before evaluating any optional channel. */
static inline const ghl_nrpyleakage_medium *nrpyl_select_medium(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      ghl_nrpyleakage_medium *restrict selected) {
  if(medium == NULL
     || ((!medium->use_coherent_scattering || config->coherent_scattering)
         && (!medium->use_alpha_scattering || config->alpha_scattering)
         && (!medium->use_decay || config->nucleon_decay))) {
    return medium;
  }
  *selected = *medium;
  selected->use_coherent_scattering &= config->coherent_scattering;
  selected->use_alpha_scattering &= config->alpha_scattering;
  selected->use_decay &= config->nucleon_decay;
  return selected;
}

/* Use unit recoil factors for free nucleons in the default leakage rates. */
static inline ghl_error_codes_t nrpyl_select_nc_recoil(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      double B_n,
      double B_p,
      double T,
      double eta_nue,
      double eta_anue,
      bool prepared,
      double factors[3][2][2]) {
  const bool has_targets = (config->scatter_neutrons && B_n > 0.0)
                           || (config->scatter_protons && B_p > 0.0);
  const bool enabled
        = config->nc_recoil && !(medium != NULL && medium->disable_nc_recoil);
#if NRPyLeakage_enable_nc_recoil_form_factors
  if(prepared && has_targets && enabled) {
    return nrpyl_nc_recoil_prepared(T, eta_nue, factors);
  }
  return nrpyl_nc_recoil_for_active_targets(
        has_targets, !enabled, T, eta_nue, eta_anue, factors);
#else
  (void)prepared;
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
  /*
   * Heavy flavors always use zero degeneracy. Handle that fixed knot
   * directly so the two electron-flavor evaluations keep their own eta.
   */
  opacity[2][0] = nrpyl_coherent_opacity(base, 0.0, fermi[2].F4, fermi[2].F2, false);
  opacity[2][1] = nrpyl_coherent_opacity(base, 0.0, fermi[2].F5, fermi[2].F3, true);
  if(!robust_isfinite(opacity[2][0]) || !robust_isfinite(opacity[2][1])) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  for(int species = 0; species < 2; ++species) {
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

/*
 * Preserve decay rates whose dimensionless or cgs intermediates lose
 * range. The opacity correction is applied after geometric conversion.
 */
typedef struct {
  nrpyl_beta_moments emission, opacity, geom_correction;
  double log_opacity[2];
  bool recovered;
} nrpyl_decay_tail;

static ghl_error_codes_t nrpyl_recover_decay_tail(
      const ghl_nrpyleakage_medium *medium,
      const nrpyl_material_state *state,
      double T,
      double eta,
      int sign,
      bool include_emission,
      nrpyl_decay_tail *tail) {
  double log_targets[2];
  if(nrpyl_isnormal(state->Y_np) && nrpyl_isnormal(state->Y_pn)) {
    log_targets[0] = log(state->Y_np);
    log_targets[1] = log(state->Y_pn);
  }
  else {
    double B_n, B_p, Y_np, Y_pn, degeneracy_difference;
    const ghl_error_codes_t error = nrpyl_prepare_nucleon_targets(
          medium, state->rho_cgs, T, state->X_n, state->X_p, &B_n, &B_p, &Y_np, &Y_pn,
          &degeneracy_difference, NULL, NULL, log_targets, NULL);
    if(error != ghl_success) {
      return error;
    }
  }

  const double log_opacity
        = log(NRPyLeakage_N_A * NRPyLeakage_sigma_0 * nrpyl_cc_strength()
              / (NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2))
          + log(state->rho_cgs) + 2.0 * log(T);
  double moments[2][2];
  for(int k = 0; k <= (int)include_emission; ++k) {
    double ignored_number, ignored_energy;
    const ghl_error_codes_t error = nrpyl_cc_decay_moments_with_logs(
          T, state->mu_e, eta, sign, state->reaction_gap,
          k == 0 ? nrpyl_cc_decay_inverse_absorption : nrpyl_cc_decay_blocked_emission,
          &ignored_number, &ignored_energy, moments[k]);
    if(error != ghl_success) {
      return error;
    }
  }
  const double scale = log_opacity + log_targets[sign < 0];
  const double units = NRPyLeakage_units_geom_to_cgs_L;
  // Finish both moments even on overflow. The leakage drivers sanitize
  // each public output separately, preserving finite sibling moments.
  ghl_error_codes_t status = ghl_success;
  double opacity[2], correction[2];
  for(int k = 0; k < 2; ++k) {
    const double value = scale + moments[0][k];
    tail->log_opacity[k] = value;
    opacity[k] = nrpyl_pair_exp(value);
    const double geometric = nrpyl_pair_exp(value + log(units));
    if(!robust_isfinite(opacity[k]) || !robust_isfinite(geometric)) {
      status = ghl_error_nrpyleakage_nonfinite_output;
      correction[k] = 0.0;
      continue;
    }
    correction[k] = nrpyl_isnormal(opacity[k]) ? 0.0 : geometric - units * opacity[k];
  }
  tail->opacity = (nrpyl_beta_moments){ opacity[0], opacity[1] };
  tail->recovered = true;
  tail->geom_correction = (nrpyl_beta_moments){ correction[0], correction[1] };
  if(include_emission) {
    const double log_T = log(T);
    const double log_emission
          = log_opacity + log_targets[sign > 0] + 3.0 * log_T
            + log(4.0 * M_PI * NRPyLeakage_c_light / NRPyLeakage_hc3);
    tail->emission
          = (nrpyl_beta_moments){ nrpyl_pair_exp(log_emission + moments[1][0]),
                                  nrpyl_pair_exp(log_emission + log_T + moments[1][1]) };
    if(!robust_isfinite(tail->emission.number)
       || !robust_isfinite(tail->emission.energy)) {
      status = ghl_error_nrpyleakage_nonfinite_output;
    }
  }
  return status;
}

/*
 * A cgs opacity can lose range before multiplication by the equilibrium
 * density in the diffusion-to-loss-time ratio.
 */
static inline double nrpyl_effective_emission_with_decay(
      double free_rate,
      double tau,
      double opacity,
      double phase_space,
      const nrpyl_decay_tail *tail,
      int weight) {
  if(tau == 0.0 || free_rate == 0.0) {
    return free_rate;
  }

  double log_opacity;
  if(!tail->recovered || nrpyl_isnormal(opacity)) {
    const double rate
          = nrpyl_effective_emission_rate(free_rate, tau, opacity, phase_space);
    // Even a normal opacity can give an overflowing diffusion ratio.
    // Retry only when division lost a potentially representable rate.
    if(rate != 0.0 || opacity == 0.0) {
      return rate;
    }
    log_opacity = log(opacity);
  }
  else {
    const double decay_opacity
          = weight == 0 ? tail->opacity.number : tail->opacity.energy;
    const double other_opacity = opacity - decay_opacity;
    log_opacity = tail->log_opacity[weight];
    if(other_opacity > 0.0) {
      log_opacity = nrpyl_cc_log_add(log_opacity, log(other_opacity));
    }
  }
  const double log_free_rate = log(free_rate);
  const double log_ratio = 2.0 * log(fabs(tau)) + log(6.0 / NRPyLeakage_c_light)
                           + log_free_rate - log_opacity
                           - log(fmax(phase_space, 1.0000000000000001e-15));
  return nrpyl_pair_exp(log_free_rate - nrpyl_pair_softplus(log_ratio));
}

static inline ghl_error_codes_t nrpyl_add_decay_pair(
      const ghl_nrpyleakage_medium *medium,
      const nrpyl_material_state *state,
      double T,
      double eta,
      int sign,
      nrpyl_beta_moments *emission,
      nrpyl_beta_moments *absorption,
      nrpyl_decay_tail *tail) {
  if(-sign * state->reaction_gap <= NRPyLeakage_m_e_c2) {
    return ghl_success;
  }
  double forward[2], inverse[2];
  const ghl_error_codes_t error = nrpyl_cc_decay_joint_moments(
        T, state->mu_e, eta, sign, state->reaction_gap, emission ? forward : NULL,
        inverse, NULL);
  if(error != ghl_success) {
    return error;
  }
  const double target = sign > 0 ? state->Y_np : state->Y_pn;
  const double scale
        = nrpyl_nucleon_opacity_scale(T, state->rho_cgs) * nrpyl_cc_strength();
  if(!nrpyl_isnormal(target) || !nrpyl_isnormal(inverse[0])
     || !nrpyl_isnormal(inverse[1]) || !nrpyl_isnormal(scale * target * inverse[0])
     || !nrpyl_isnormal(scale * target * inverse[1])
     || (emission
         && (!nrpyl_isnormal(forward[0]) || !nrpyl_isnormal(forward[1])
             || !nrpyl_isnormal(sign > 0 ? state->Y_pn : state->Y_np)))) {
    const ghl_error_codes_t recovery = nrpyl_recover_decay_tail(
          medium, state, T, eta, sign, emission != NULL, tail);
    // Range failures leave a complete tail for final output sanitization.
    // Input and quadrature errors still leave public outputs untouched.
    return recovery == ghl_error_nrpyleakage_nonfinite_output ? ghl_success : recovery;
  }
  inverse[0] += absorption->number;
  inverse[1] += absorption->energy;
  if(emission) {
    forward[0] += emission->number;
    forward[1] += emission->energy;
  }
  if(!robust_isfinite(inverse[0]) || !robust_isfinite(inverse[1])
     || (emission && (!robust_isfinite(forward[0]) || !robust_isfinite(forward[1])))) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *absorption = (nrpyl_beta_moments){ inverse[0], inverse[1] };
  if(emission) {
    *emission = (nrpyl_beta_moments){ forward[0], forward[1] };
  }
  return ghl_success;
}

/* Specialize the absorption kernel for each fixed lepton sign. */
static inline __attribute__((always_inline)) ghl_error_codes_t
nrpyl_selected_absorption_moments(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      double T,
      const nrpyl_material_state *material,
      double eta,
      int sign,
      const nrpyl_fermi_integrals *fermi,
      nrpyl_beta_moments *out,
      nrpyl_decay_tail *tail) {
  const bool capture = sign > 0 ? config->beta_nue : config->beta_anue;
  ghl_error_codes_t error = nrpyl_selected_capture_absorption(
        capture, T, material->mu_e, eta, sign,
        nrpyl_capture_shift(medium, material->reaction_gap), fermi, out);
  if(error != ghl_success || medium == NULL || !medium->use_decay) {
    return error;
  }
  return nrpyl_add_decay_pair(medium, material, T, eta, sign, NULL, out, tail);
}

/*
 * The combined leakage drivers need both directions at the same state.
 * The optional Fermi structs carry unshifted integrals the caller already
 * evaluated at the same etas, so absorption does not recompute them.
 */
static inline ghl_error_codes_t nrpyl_selected_beta_source_moments(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      const double T,
      const nrpyl_material_state *material,
      const double eta_nue,
      const double eta_anue,
      const nrpyl_fermi_integrals *nue_fermi,
      const nrpyl_fermi_integrals *anue_fermi,
      nrpyl_beta_moments *nue_emission,
      nrpyl_beta_moments *anue_emission,
      nrpyl_beta_moments *nue_absorption,
      nrpyl_beta_moments *anue_absorption,
      nrpyl_decay_tail tail[2]) {
  const double mu_e = material->mu_e;
  const double capture_q = nrpyl_capture_shift(medium, material->reaction_gap);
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
          config->beta_anue, T, mu_e, eta_anue, -1, capture_q, anue_fermi,
          anue_absorption);
  }
  if(error == ghl_success && medium != NULL && medium->use_decay) {
    error = nrpyl_add_decay_pair(
          medium, material, T, eta_nue, 1, nue_emission, nue_absorption, &tail[0]);
    if(error == ghl_success) {
      error = nrpyl_add_decay_pair(
            medium, material, T, eta_anue, -1, anue_emission, anue_absorption, &tail[1]);
    }
  }
  return error;
}

#endif // NRPYLEAKAGE_INTERACTIONS_H_
