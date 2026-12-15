#ifndef NRPYLEAKAGE_MATERIAL_RATES_PRIVATE_H_
#define NRPYLEAKAGE_MATERIAL_RATES_PRIVATE_H_

#include "NRPyLeakage_interactions.h"
#include "NRPyLeakage_pair_range.h"
#include "ghl_nrpyleakage_material.h"

/* A linear product can conceal a range-limited intermediate. */
static bool nrpyl_material_all_normal(const double *values, size_t count) {
  for(size_t i = 0; i < count; ++i) {
    if(!nrpyl_isnormal(values[i])) {
      return false;
    }
  }
  return true;
}

static double nrpyl_material_log_add(double a, double b) {
  if(nrpyl_is_negative_infinity(a)) {
    return b;
  }
  return fmax(a, b) + log1p(exp(-fabs(a - b)));
}

/*
 * Convert only after the dimensional factors and the range-limited moment
 * have been combined. A positive result smaller than binary64 permits
 * rounds to zero. A nonrepresentable LTE target is rejected by the caller.
 */
static bool nrpyl_material_from_log(double logarithm, double *value) {
  if(nrpyl_is_negative_infinity(logarithm)) {
    *value = 0.0;
    return true;
  }
  if(!robust_isfinite(logarithm) || logarithm > log(DBL_MAX)) {
    return false;
  }
  *value = nrpyl_pair_exp(logarithm);
  return robust_isfinite(*value);
}

static double nrpyl_material_log_fermi(int order, double eta, double fd) {
  if(eta < -40.0 && !nrpyl_isnormal(fd)) {
    /* At eta < -40 the next fugacity term is below binary64 precision. */
    return lgamma(order + 1.0) + eta;
  }
  return log(fd);
}

static double
nrpyl_material_log_equilibrium(double T, double eta, double fd, int order) {
  return log(4.0 * M_PI / NRPyLeakage_hc3) + (order + 1) * log(T)
         + nrpyl_material_log_fermi(order, eta, fd);
}

static bool nrpyl_material_equilibrium(
      double T,
      double eta,
      double fd,
      double scale,
      int order,
      double *out) {
  if(nrpyl_isnormal(fd) && nrpyl_isnormal(scale)) {
    const double value = scale * fd;
    if(nrpyl_isnormal(value)) {
      *out = value;
      return true;
    }
  }
  return nrpyl_material_from_log(nrpyl_material_log_equilibrium(T, eta, fd, order), out);
}

/*
 * A shifted Boltzmann moment has a common fugacity. Take it out before
 * combining terms so neither F2 nor the raw emissivity need round first.
 */
static bool nrpyl_material_shifted_logs(double a, double b, double eta, double logs[2]) {
  // The caller supplies nonnegative thresholds from a finite reaction shift.
  if(!robust_isfinite(eta)) {
    return false;
  }
  nrpyl_fermi_integrals fermi = { 2.0, 6.0, 24.0, 120.0 };
  const double fugacity = eta < -40.0 ? eta : 0.0;
  if(eta >= -40.0) {
    (void)NRPyLeakage_Fermi_Dirac_integrals(2, eta, &fermi.F2);
    (void)NRPyLeakage_Fermi_Dirac_integrals(3, eta, &fermi.F3);
    (void)NRPyLeakage_Fermi_Dirac_integrals(4, eta, &fermi.F4);
    (void)NRPyLeakage_Fermi_Dirac_integrals(5, eta, &fermi.F5);
  }
  nrpyl_beta_moments scaled;
  if(nrpyl_combine_shifted_fermi_moments(a, b, &fermi, &scaled) == ghl_success) {
    logs[0] = log(scaled.number) + fugacity;
    logs[1] = log(scaled.energy) + fugacity;
    return true;
  }

  /*
   * The same positive polynomial can exceed binary64 before it is
   * multiplied by a dilute target or the dimensional prefactor.
   */
  const double la = log(a), lb = log(b);
  const double l2 = log(fermi.F2), l3 = log(fermi.F3);
  const double l4 = log(fermi.F4), l5 = log(fermi.F5);
  const double log2 = log(2.0), log3 = log(3.0);
  const double log_linear = nrpyl_material_log_add(la, lb);
  const double log_quadratic = nrpyl_material_log_add(2.0 * la, 2.0 * lb);
  const double number = nrpyl_material_log_add(
        l4, nrpyl_material_log_add(log2 + log_linear + l3, log_quadratic + l2));
  const double energy = nrpyl_material_log_add(
        nrpyl_material_log_add(l5, nrpyl_material_log_add(log3 + la, log2 + lb) + l4),
        nrpyl_material_log_add(
              nrpyl_material_log_add(log3 + 2.0 * la, 2.0 * lb) + l3, 3.0 * la + l2));
  logs[0] = number + fugacity;
  logs[1] = energy + fugacity;
  return robust_isfinite(logs[0]) && robust_isfinite(logs[1]);
}

/*
 * The inherited capture averages use a representative-energy vacancy for
 * each direction. Keep those definitions on the range-recovery path.
 */
static bool nrpyl_material_capture_logs(
      double T,
      double mu_e,
      double eta,
      int sign,
      double gap,
      const nrpyl_fermi_integrals *fermi,
      double unblocked[2],
      double blocked[2],
      double absorption[2]) {
  const double shift = sign * gap / T;
  if(!robust_isfinite(shift)) {
    return false;
  }
  const double a = fmax(0.0, -shift);
  const double b = fmax(0.0, shift);
  const double eta_e = sign * mu_e / T;
  double incoming[2];
  if(!nrpyl_material_shifted_logs(a, b, eta_e - b, unblocked)
     || !nrpyl_material_shifted_logs(a, b, eta - a, incoming)) {
    return false;
  }
  const double emission_mean = exp(unblocked[1] - unblocked[0]);
  const double absorption_mean = exp(incoming[1] - incoming[0]);
  const double log_neutrino_vacancy = -nrpyl_pair_softplus(eta - emission_mean);
  const double log_lepton_vacancy
        = -nrpyl_pair_softplus(eta_e - (absorption_mean + shift));
  blocked[0] = unblocked[0] + log_neutrino_vacancy;
  blocked[1] = unblocked[1] + log_neutrino_vacancy;
  absorption[0]
        = incoming[0] + log_lepton_vacancy - nrpyl_material_log_fermi(2, eta, fermi->F2);
  absorption[1]
        = incoming[1] + log_lepton_vacancy - nrpyl_material_log_fermi(3, eta, fermi->F3);
  return true;
}

static bool nrpyl_material_cc_moment(
      double T,
      int weight,
      double eta,
      double fd,
      double rho,
      double emit_target,
      double absorb_target,
      double log_emit_target,
      double log_absorb_target,
      double emission_scale,
      double opacity_scale,
      bool eligible,
      double equilibrium,
      double blocked,
      double unblocked,
      double absorption,
      const double *logs,
      double *eta_blocked,
      double *eta_unblocked,
      double *ordinary,
      double *relaxation) {
  const double temp_weight = weight == 0 ? 1.0 : T;
  const double weighted_scale = temp_weight * emission_scale;
  const double factor = weighted_scale * emit_target;
  const double absorb_factor = opacity_scale * absorb_target;
  *eta_blocked = factor * blocked;
  *eta_unblocked = factor * unblocked;
  *ordinary = absorb_factor * absorption;
  *relaxation = eligible && equilibrium > 0.0
                      ? *eta_unblocked / equilibrium / NRPyLeakage_c_light
                      : 0.0;
  const double linear[] = { weighted_scale, factor,       absorb_factor,  emit_target,
                            absorb_target,  *eta_blocked, *eta_unblocked, *ordinary };
  const double lte[] = { equilibrium, *relaxation };
  if(logs == NULL && nrpyl_material_all_normal(linear, sizeof linear / sizeof *linear)
     && (!eligible || nrpyl_material_all_normal(lte, sizeof lte / sizeof *lte))) {
    return true;
  }
  const double log_opacity
        = log(NRPyLeakage_N_A * NRPyLeakage_sigma_0 * nrpyl_cc_strength()
              / (NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2))
          + log(rho) + 2.0 * log(T);
  const double log_emission = log_opacity
                              + log(4.0 * M_PI * NRPyLeakage_c_light / NRPyLeakage_hc3)
                              + (3 + weight) * log(T) + log_emit_target;
  const bool emits = !nrpyl_is_negative_infinity(log_emit_target);
  const bool absorbs = !nrpyl_is_negative_infinity(log_absorb_target);
  const double log_unblocked
        = emits ? log_emission + (logs ? logs[0] : log(unblocked)) : -INFINITY;
  /*
   * A subnormal population can be published, but its rounded value can
   * lose most of the precision of the stimulated slope.
   */
  const double log_equilibrium
        = !eligible ? 0.0
          : nrpyl_isnormal(equilibrium)
                ? log(equilibrium)
                : nrpyl_material_log_equilibrium(T, eta, fd, 2 + weight);
  return nrpyl_material_from_log(
               (emits ? log_emission + (logs ? logs[1] : log(blocked)) : -INFINITY),
               eta_blocked)
         && nrpyl_material_from_log(log_unblocked, eta_unblocked)
         && nrpyl_material_from_log(
               (absorbs ? log_opacity + log_absorb_target
                                + (logs ? logs[2] : log(absorption))
                        : -INFINITY),
               ordinary)
         && (!eligible
             || nrpyl_material_from_log(
                   log_unblocked - log_equilibrium - log(NRPyLeakage_c_light),
                   relaxation));
}

static ghl_error_codes_t nrpyl_material_publish_cc(
      double T,
      double eta,
      const nrpyl_fermi_integrals *fermi,
      double rho,
      double emit_target,
      double absorb_target,
      double log_emit_target,
      double log_absorb_target,
      double emission_scale,
      double opacity_scale,
      bool eligible,
      const ghl_nrpyleakage_moment_pair_v1 *lte,
      nrpyl_beta_moments blocked,
      nrpyl_beta_moments unblocked,
      nrpyl_beta_moments absorption,
      double logs[2][3],
      ghl_nrpyleakage_cc_rates_v1 *out) {
  if(!nrpyl_material_cc_moment(
           T, 0, eta, fermi->F2, rho, emit_target, absorb_target, log_emit_target,
           log_absorb_target, emission_scale, opacity_scale, eligible, lte->number,
           blocked.number, unblocked.number, absorption.number, logs ? logs[0] : NULL,
           &out->eta_blocked.number, &out->eta_unblocked.number,
           &out->kappa_absorption.number, &out->kappa_relaxation.number)
     || !nrpyl_material_cc_moment(
           T, 1, eta, fermi->F3, rho, emit_target, absorb_target, log_emit_target,
           log_absorb_target, emission_scale, opacity_scale, eligible, lte->energy,
           blocked.energy, unblocked.energy, absorption.energy, logs ? logs[1] : NULL,
           &out->eta_blocked.energy, &out->eta_unblocked.energy,
           &out->kappa_absorption.energy, &out->kappa_relaxation.energy)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  return ghl_success;
}

/* Evaluate only the stimulated slopes for balanced capture. Leave the
 * logarithmic range handling and any decay contributions to fill_cc. */
static inline bool nrpyl_material_capture_slopes(
      const nrpyl_material_state *state,
      double T,
      double eta,
      int species,
      double emission_scale,
      double opacity_scale,
      ghl_nrpyleakage_material_rates_v1 *out) {
  const int sign = species == 0 ? 1 : -1;
  const double emit = sign > 0 ? state->Y_pn : state->Y_np;
  const double absorb = sign > 0 ? state->Y_np : state->Y_pn;
  const ghl_nrpyleakage_moment_pair_v1 *lte = &out->species[species].equilibrium;
  /* Keep the shifted arguments and vacancy exponents away from the
   * exponential tails. Reserve half the exponent range for the moments
   * and blocking factors in the full calculation. */
  const double scales[]
        = { emission_scale * emit, T * emission_scale * emit, opacity_scale * absorb };
  if(!(fabs(eta) <= 100.0 && fabs(state->mu_e) <= 100.0 * T
       && fabs(state->reaction_gap) <= 100.0 * T)
     || !nrpyl_isnormal(lte->number) || !nrpyl_isnormal(lte->energy)
     || !nrpyl_isnormal(emit) || !nrpyl_isnormal(absorb)) {
    return false;
  }
  for(size_t i = 0; i < sizeof scales / sizeof *scales; ++i) {
    if(!(scales[i] > 0x1p-500 && scales[i] < 0x1p500)) {
      return false;
    }
  }
  nrpyl_beta_moments raw;
  if(nrpyl_unblocked_capture_moments(T, state->mu_e, sign, state->reaction_gap, &raw)
     != ghl_success) {
    return false;
  }
  const double number = scales[0] * raw.number;
  const double energy = scales[1] * raw.energy;
  const double kn = number / lte->number / NRPyLeakage_c_light;
  const double ke = energy / lte->energy / NRPyLeakage_c_light;
  if(!nrpyl_isnormal(kn) || !nrpyl_isnormal(ke)) {
    return false;
  }
  out->capture[species].eta_unblocked
        = (ghl_nrpyleakage_moment_pair_v1){ number, energy };
  out->capture[species].kappa_relaxation = (ghl_nrpyleakage_moment_pair_v1){ kn, ke };
  return true;
}

static ghl_error_codes_t nrpyl_material_capture(
      const nrpyl_material_state *state,
      const nrpyl_fermi_integrals *fermi,
      double T,
      double eta,
      int sign,
      double shift,
      double emission_scale,
      double opacity_scale,
      bool eligible,
      const ghl_nrpyleakage_moment_pair_v1 *lte,
      ghl_nrpyleakage_cc_rates_v1 *out) {
  nrpyl_beta_moments blocked = { 0 }, unblocked = { 0 }, absorption = { 0 };
  const double emit = sign > 0 ? state->Y_pn : state->Y_np;
  const double absorb = sign > 0 ? state->Y_np : state->Y_pn;
  ghl_error_codes_t err = nrpyl_capture_emission_moments(
        T, state->mu_e, eta, sign, shift, &blocked, &unblocked);
  if(err == ghl_success) {
    err = nrpyl_compute_beta_absorption_moments_with_fermi(
          T, state->mu_e, eta, sign, shift, fermi, &absorption);
  }
  double logs[2][3];
  double (*log_moments)[3] = NULL;
  // A normal absorption ratio can still contain rounding errors from
  // subnormal Fermi integrals, even when the reaction threshold vanishes.
  // A normal blocked moment also guarantees a normal unblocked moment.
  // When F2 vanishes, the absorption helper already cancels the fugacity.
  if(err != ghl_success || (fermi->F2 > 0.0 && fermi->F2 < DBL_MIN)
     || !nrpyl_isnormal(blocked.number) || !nrpyl_isnormal(blocked.energy)
     || !nrpyl_isnormal(absorption.number) || !nrpyl_isnormal(absorption.energy)) {
    double log_unblocked[2], log_blocked[2], log_absorption[2];
    if(!nrpyl_material_capture_logs(
             T, state->mu_e, eta, sign, shift, fermi, log_unblocked, log_blocked,
             log_absorption)) {
      return err == ghl_success ? ghl_error_nrpyleakage_nonfinite_output : err;
    }
    for(int weight = 0; weight < 2; ++weight) {
      logs[weight][0] = log_unblocked[weight];
      logs[weight][1] = log_blocked[weight];
      logs[weight][2] = log_absorption[weight];
    }
    log_moments = logs;
  }
  return nrpyl_material_publish_cc(
        T, eta, fermi, state->rho_cgs, emit, absorb, state->log_targets[sign > 0],
        state->log_targets[sign < 0], emission_scale, opacity_scale, eligible, lte,
        blocked, unblocked, absorption, log_moments, out);
}

static ghl_error_codes_t nrpyl_material_fill_cc(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      const nrpyl_material_state *state,
      double T,
      double eta,
      const nrpyl_fermi_integrals *fermi,
      int species,
      double emission_scale,
      double opacity_scale,
      ghl_nrpyleakage_material_rates_v1 *out) {
  const int sign = species == 0 ? 1 : -1;
  const ghl_nrpyleakage_moment_pair_v1 *lte = &out->species[species].equilibrium;
  if(!nrpyl_evaluate_beta_targets(medium, state->X_n, state->X_p)) {
    return ghl_success;
  }
  ghl_nrpyleakage_cc_rates_v1 *const total = &out->capture[species];
  if(species == 0 ? config->beta_nue : config->beta_anue) {
    const ghl_error_codes_t error = nrpyl_material_capture(
          state, fermi, T, eta, sign, nrpyl_capture_shift(medium, state->reaction_gap),
          emission_scale, opacity_scale, out->capture_relaxation_eligible, lte, total);
    if(error != ghl_success) {
      return error;
    }
  }
  if(medium == NULL || !medium->use_decay || state->X_n == 0.0 || state->X_p == 0.0
     || -sign * state->reaction_gap <= NRPyLeakage_m_e_c2) {
    return ghl_success;
  }

  double blocked[2] = { 0 }, unblocked[2] = { 0 }, inverse[2] = { 0 };
  ghl_error_codes_t error = nrpyl_cc_decay_joint_moments(
        T, state->mu_e, eta, sign, state->reaction_gap, blocked, inverse, unblocked);
  double logs[2][3];
  double (*log_moments)[3] = NULL;
  const double moments[]
        = { blocked[0], blocked[1], unblocked[0], unblocked[1], inverse[0], inverse[1] };
  if(error != ghl_success
     || !nrpyl_material_all_normal(moments, sizeof moments / sizeof *moments)) {
    for(int mode = nrpyl_cc_decay_material_emission;
        mode <= nrpyl_cc_decay_inverse_absorption; ++mode) {
      double log_decay[2], number, energy;
      error = nrpyl_cc_decay_moments_with_logs(
            T, state->mu_e, eta, sign, state->reaction_gap, (nrpyl_cc_decay_mode)mode,
            &number, &energy, log_decay);
      if(error != ghl_success) {
        return error;
      }
      logs[0][mode] = log_decay[0];
      logs[1][mode] = log_decay[1];
    }
    log_moments = logs;
  }
  const double emit = sign > 0 ? state->Y_pn : state->Y_np;
  const double absorb = sign > 0 ? state->Y_np : state->Y_pn;
  ghl_nrpyleakage_cc_rates_v1 decay = { 0 };
  error = nrpyl_material_publish_cc(
        T, eta, fermi, state->rho_cgs, emit, absorb, state->log_targets[sign > 0],
        state->log_targets[sign < 0], emission_scale, opacity_scale,
        out->capture_relaxation_eligible, lte,
        (nrpyl_beta_moments){ blocked[0], blocked[1] },
        (nrpyl_beta_moments){ unblocked[0], unblocked[1] },
        (nrpyl_beta_moments){ inverse[0], inverse[1] }, log_moments, &decay);
  if(error != ghl_success) {
    return error;
  }
  total->eta_blocked.number += decay.eta_blocked.number;
  total->eta_blocked.energy += decay.eta_blocked.energy;
  total->eta_unblocked.number += decay.eta_unblocked.number;
  total->eta_unblocked.energy += decay.eta_unblocked.energy;
  total->kappa_absorption.number += decay.kappa_absorption.number;
  total->kappa_absorption.energy += decay.kappa_absorption.energy;
  total->kappa_relaxation.number += decay.kappa_relaxation.number;
  total->kappa_relaxation.energy += decay.kappa_relaxation.energy;
  if(!robust_isfinite(total->eta_blocked.number)
     || !robust_isfinite(total->eta_blocked.energy)
     || !robust_isfinite(total->eta_unblocked.number)
     || !robust_isfinite(total->eta_unblocked.energy)
     || !robust_isfinite(total->kappa_absorption.number)
     || !robust_isfinite(total->kappa_absorption.energy)
     || !robust_isfinite(total->kappa_relaxation.number)
     || !robust_isfinite(total->kappa_relaxation.energy)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  return ghl_success;
}

#endif
