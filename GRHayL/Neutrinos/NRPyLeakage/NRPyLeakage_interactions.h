#ifndef NRPYLEAKAGE_INTERACTIONS_H_
#define NRPYLEAKAGE_INTERACTIONS_H_

#include "ghl_nrpyleakage_mean_field.h"

/* Select existing capture/decay moments without changing either model. The
 * all-enabled path calls the original helper to preserve its arithmetic. */
static inline ghl_error_codes_t nrpyl_selected_moments(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      int mode,
      const nrpyl_fermi_integrals *fermi,
      nrpyl_beta_moments *out) {
  const bool capture = sign > 0 ? config->beta_nue : config->beta_anue;
  out->number = out->energy = 0.0;
  if(capture) {
    return mode == 1 ? nrpyl_medium_emission_moments(medium, T, mu_e, eta, sign, q, out)
                     : nrpyl_medium_absorption_moments(
                             medium, T, mu_e, eta, sign, q, fermi, out);
  }
  if(medium == NULL || !medium->use_decay) {
    return ghl_success;
  }
  if(!nrpyl_medium_enabled(medium)) {
    return nrpyl_cc_decay_moments(
          T, mu_e, eta, sign, q, mode, &out->number, &out->energy);
  }

  // The same quadrature and integrated overlap as nrpyl_medium_qp_moments,
  // selecting only its existing decay summand (no subtraction of close rates).
  // Public callers already enforce EOS consistency through nrpyl_medium_prepare.
  nrpyl_qp_state state;
  double densities[2], number = 0.0, energy = 0.0;
  ghl_error_codes_t error = nrpyl_qp_init(medium, T, q, &state, densities);
  if(error != ghl_success) {
    return error;
  }
  for(int i = 0; i < state.count; ++i) {
    double n, e;
    error = nrpyl_cc_decay_moments(T, mu_e, eta, sign, state.gap[i], mode, &n, &e);
    if(error != ghl_success) {
      return error;
    }
    const double weight = mode == 2 ? (sign > 0 ? state.np[i] : state.pn[i])
                                    : (sign > 0 ? state.pn[i] : state.np[i]);
    number += weight * n;
    energy += weight * e;
  }
  const double overlap = mode == 2 ? (sign > 0 ? state.Ynp : state.Ypn)
                                   : (sign > 0 ? state.Ypn : state.Ynp);
  if(!isfinite(number + energy)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  if(overlap == 0.0) {
    if(number != 0.0 || energy != 0.0) {
      return ghl_error_nrpyleakage_medium_invalid;
    }
  }
  else {
    out->number = number / overlap;
    out->energy = energy / overlap;
  }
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
  return nrpyl_selected_moments(config, medium, T, mu_e, eta, sign, q, 1, NULL, out);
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
  return nrpyl_selected_moments(config, medium, T, mu_e, eta, sign, q, 2, fermi, out);
}

#endif
