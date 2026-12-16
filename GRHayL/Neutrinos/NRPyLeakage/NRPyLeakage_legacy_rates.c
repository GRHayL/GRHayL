#include "ghl_nrpyleakage_legacy_rates.h"

#include "NRPyLeakage_nucleon_blocking.h"
#include "NRPyLeakage_rate_helpers.h"

ghl_error_codes_t NRPyLeakage_normalize_free_fractions(
      double X_n,
      double X_p,
      double *restrict normalized_X_n,
      double *restrict normalized_X_p) {
  if(normalized_X_n == NULL || normalized_X_p == NULL) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  return ghl_nrpyleakage_normalize_nucleon_fractions(
        X_n, X_p, normalized_X_n, normalized_X_p);
}

static double
ghl_nrpyleakage_legacy_record_nonfinite_rate(const double x, bool *const rate_failure) {
  *rate_failure |= !robust_isfinite(x);
  return x;
}

/*
 * The generated approximation is positive for every finite argument.  Do not
 * replace a caller's finite degeneracy with a tail value: a finite positive
 * polynomial can still be evaluated accurately at large positive arguments.
 * Conversely, an overflow or an underflow to zero means that the required
 * positive intermediate is not representable, so report the rate failure.
 */
static ghl_error_codes_t
evaluate_fermi_dirac_integral(const int k, const double z, double *const integral) {
  if(!robust_isfinite(z)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  /* Call sites supply a local output and one of the supported keys 2--5. */
  (void)NRPyLeakage_Fermi_Dirac_integrals(k, z, integral);
  const bool invalid_integral = !robust_isfinite(*integral) || (*integral <= 0.0);
  if(invalid_integral) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  return ghl_success;
}

/*
 * Evaluate 1/(exp(x)+1) without forming an overflowing exp(x).  A positive
 * finite x whose reciprocal tail underflows cannot be represented as a
 * nonzero binary64 result; return an explicit microphysics failure instead of
 * silently turning that tail into a different rate.
 */
static ghl_error_codes_t evaluate_fermi_factor(const double x, double *const factor) {
  /*
   * All callers provide a local output. With finite x, these exponentials
   * have nonpositive arguments and cannot overflow.
   */
  *factor = 0.0;
  if(!robust_isfinite(x)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  *factor = nrpyl_fermi_vacancy(x);
  if(*factor == 0.0) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  return ghl_success;
}

static ghl_error_codes_t
validate_raw_species(const ghl_nrpyleakage_legacy_species_raw_rates *restrict r) {
  /*
   * Channel products are nonnegative: their factors are positive constants,
   * positive validated Fermi integrals, nonnegative blocking populations and
   * beta moments, and normalized fractions. EnsureFinite has already rejected
   * every nonfinite channel product before this check. Only the independently
   * formed equilibrium moments still need validation. Both fitted branches
   * give F3/F2 > 1, so multiplying the ratio by positive T cannot underflow
   * to zero. Finite J bounds the mean on the positive-degeneracy branch
   * for T >= 1. In the dilute tail F3/F2 <= 4 and the heavy flavor at
   * zero degeneracy bounds T through its own equilibrium energy density.
   */
  const bool invalid
        = !robust_isfinite(r->n_eq_cgs) || !robust_isfinite(r->J_eq_mev_cgs);
  if(invalid) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  return ghl_success;
}

ghl_error_codes_t NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
      const double rho,
      const double Ye,
      const double T,
      const double muhat,
      const double mu_e,
      const double mu_p,
      const double mu_n,
      const double X_n,
      const double X_p,
      ghl_nrpyleakage_legacy_thermo_state *restrict thermo) {
  if(thermo == NULL) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  const bool invalid_input = !robust_isfinite(rho) || (rho <= 0.0) || !robust_isfinite(T)
                             || (T <= 0.0) || !robust_isfinite(Ye) || (Ye < 0.0)
                             || (Ye > 1.0);
  if(invalid_input) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }

  ghl_nrpyleakage_legacy_thermo_state candidate = { .rho = rho,
                                                    .T = T,
                                                    .Ye = Ye,
                                                    .muhat = muhat,
                                                    .mu_e = mu_e,
                                                    .mu_p = mu_p,
                                                    .mu_n = mu_n,
                                                    .X_n = X_n,
                                                    .X_p = X_p };

  const double values[] = { candidate.muhat, candidate.mu_e, candidate.mu_p,
                            candidate.mu_n,  candidate.X_n,  candidate.X_p };
  for(size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
    if(!robust_isfinite(values[i])) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
  }
  double normalized_X_n, normalized_X_p;
  if(ghl_nrpyleakage_normalize_nucleon_fractions(
           candidate.X_n, candidate.X_p, &normalized_X_n, &normalized_X_p)
     != ghl_success) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  candidate.X_n = normalized_X_n;
  candidate.X_p = normalized_X_p;
  *thermo = candidate;
  return ghl_success;
}

#define EnsureFinite(value) \
  ghl_nrpyleakage_legacy_record_nonfinite_rate((value), &rate_failure)

/* Both pair channels require two electron-flavor vacancies and the
 * zero-degeneracy vacancy for each heavy flavor. */
static bool legacy_pair_vacancies(
      double exponent,
      const double eta[3],
      double *nue,
      double *anue,
      double *nux) {
  const double arguments[] = { eta[0] + exponent, eta[1] + exponent, exponent };
  double *const factors[] = { nue, anue, nux };
  for(int i = 0; i < 3; ++i) {
    if(evaluate_fermi_factor(arguments[i], factors[i]) != ghl_success) {
      return false;
    }
  }
  return true;
}

static ghl_error_codes_t compute_kernel(
      const ghl_nrpyleakage_legacy_thermo_state *restrict thermo,
      const double eta[ghl_nrpyleakage_legacy_species_count],
      const int channel_mask,
      ghl_nrpyleakage_legacy_raw_rates *restrict result) {
  const int valid_channels = ghl_nrpyleakage_legacy_channel_charged_current
                             | ghl_nrpyleakage_legacy_channel_nucleon_scattering
                             | ghl_nrpyleakage_legacy_channel_pair
                             | ghl_nrpyleakage_legacy_channel_bremsstrahlung
                             | ghl_nrpyleakage_legacy_channel_plasmon;
  if((channel_mask & ~valid_channels) != 0) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  bool rate_failure = false;
  for(int s = 0; s < ghl_nrpyleakage_legacy_species_count; ++s) {
    if(!robust_isfinite(eta[s])) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
  }

  const double T = thermo->T;
  const double mu_e = thermo->mu_e;
  const double rho_cgs = thermo->rho * NRPyLeakage_units_geom_to_cgs_D;
  double X_n, X_p;
  if(ghl_nrpyleakage_normalize_nucleon_fractions(thermo->X_n, thermo->X_p, &X_n, &X_p)
     != ghl_success) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  double B_n, B_p, Y_np, Y_pn, eta_n_minus_eta_p;
  ghl_error_codes_t err = NRPyLeakage_compute_nucleon_blocking(
        rho_cgs, T, X_n, X_p, &B_n, &B_p, &Y_np, &Y_pn, &eta_n_minus_eta_p);
  if(err != ghl_success) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  *result = (ghl_nrpyleakage_legacy_raw_rates){ 0 };
  result->nux_single_species_multiplicity = 1;

  const bool compute_pair = (channel_mask & ghl_nrpyleakage_legacy_channel_pair) != 0;
  const bool compute_plasmon
        = (channel_mask & ghl_nrpyleakage_legacy_channel_plasmon) != 0;
  const bool compute_bremsstrahlung
        = (channel_mask & ghl_nrpyleakage_legacy_channel_bremsstrahlung) != 0;
  const bool compute_scattering
        = (channel_mask & ghl_nrpyleakage_legacy_channel_nucleon_scattering) != 0;

  nrpyl_fermi_integrals leptons[2];
  const double eta_e = compute_pair ? mu_e * (1.0 / T) : 0.;
  if(compute_pair) {
    for(int i = 0; i < 2; ++i) {
      const double z = i == 0 ? eta_e : -eta_e;
      const ghl_error_codes_t f3 = evaluate_fermi_dirac_integral(3, z, &leptons[i].F3);
      const ghl_error_codes_t f4 = evaluate_fermi_dirac_integral(4, z, &leptons[i].F4);
      if(f3 != ghl_success || f4 != ghl_success) {
        return ghl_error_nrpyleakage_nonfinite_output;
      }
    }
  }
  /* Absorption also needs the unshifted moments. Only scattering publishes
   * F4 and F5, so do not reject unused high-order moments on other masks. */
  nrpyl_fermi_integrals fd[3];
  for(int s = 0; s < 3; ++s) {
    const double z = s == ghl_nrpyleakage_legacy_nux ? 0.0 : eta[s];
    if(nrpyl_fermi_moments(z, &fd[s]) != ghl_success) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
    const double moments[] = { fd[s].F2, fd[s].F3, fd[s].F4, fd[s].F5 };
    for(int k = 0; k < (compute_scattering ? 4 : 2); ++k) {
      if(!robust_isfinite(moments[k]) || moments[k] <= 0.) {
        return ghl_error_nrpyleakage_nonfinite_output;
      }
    }
  }
  const double beta_scale = nrpyl_beta_emission_scale(T, rho_cgs);
  nrpyl_beta_moments emission[2] = { { 0 } }, absorption[2] = { { 0 } };
  /*
   * At an exact single-species endpoint these moments take their analytic
   * zero-product limit; do not form the divergent reaction shift.
   */
  if((X_n > 0.0) && (X_p > 0.0)) {
    const double reaction_shift
          = nrpyl_compute_reaction_shift(T, thermo->muhat, eta_n_minus_eta_p);
    for(int s = 0; s < 2; ++s) {
      const int sign = s == ghl_nrpyleakage_legacy_nue ? 1 : -1;
      const ghl_error_codes_t emit = nrpyl_compute_beta_emission_moments(
            T, mu_e, eta[s], sign, reaction_shift, &emission[s]);
      const ghl_error_codes_t absorb = nrpyl_compute_beta_absorption_moments_with_fermi(
            T, mu_e, eta[s], sign, reaction_shift, &fd[s], &absorption[s]);
      if(emit != ghl_success || absorb != ghl_success) {
        return ghl_error_nrpyleakage_nonfinite_output;
      }
    }
  }
  const double tmp_11 = EnsureFinite(Y_pn * beta_scale * emission[0].number);
  const double tmp_12
        = compute_bremsstrahlung
                ? EnsureFinite(nrpyl_bremsstrahlung_number_rate(T, rho_cgs, X_n, X_p))
                : 0.0;
  const double tmp_26 = (compute_pair || compute_plasmon) ? pow(T, 8) : 0.0;
  const double tmp_47 = ((NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1));
  double tmp_29 = 0.0, pair_N_nux_factor = 0.0, pair_N_nux = 0.0;
  double pair_energy_coefficient = 0.0;
  double tmp_37 = 0.0, plasmon_N_nux_factor = 0.0, plasmon_N_nux = 0.0;
  double plasmon_energy_coefficient = 0.0;
  if(compute_pair) {
    const nrpyl_annihilation_factors pair = nrpyl_compute_annihilation_factors(
          T, eta_e, leptons[0].F3, leptons[0].F4, leptons[1].F3, leptons[1].F4, tmp_26,
          pow(T, 9));
    const double tmp_21 = pair.blocking_exponent;
    const double tmp_28 = pair.number_rate;
    double tmp_29_factor_anue, tmp_29_factor_nue;
    if(!legacy_pair_vacancies(
             tmp_21, eta, &tmp_29_factor_nue, &tmp_29_factor_anue, &pair_N_nux_factor)) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
    pair_energy_coefficient = pair.mean_energy;
    tmp_29 = EnsureFinite(
          NRPyLeakage_C1pC2_nue_anue * tmp_28 * tmp_29_factor_anue * tmp_29_factor_nue);
    pair_N_nux = EnsureFinite(
          NRPyLeakage_C1pC2_nux_anux * tmp_28 * pair_N_nux_factor * pair_N_nux_factor);
  }

  if(compute_plasmon) {
    const nrpyl_plasmon_factors plasmon = nrpyl_compute_plasmon_factors(T, mu_e, tmp_26);
    const double tmp_35 = plasmon.blocking_exponent;
    const double tmp_36 = plasmon.number_prefactor;
    plasmon_energy_coefficient = plasmon.mean_energy;
    double tmp_37_factor_anue, tmp_37_factor_nue;
    if(!legacy_pair_vacancies(
             tmp_35, eta, &tmp_37_factor_nue, &tmp_37_factor_anue,
             &plasmon_N_nux_factor)) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
    tmp_37 = EnsureFinite(
          ((NRPyLeakage_C_V) * (NRPyLeakage_C_V)) * tmp_36 * tmp_37_factor_anue
          * tmp_37_factor_nue);
    plasmon_N_nux
          = EnsureFinite(tmp_36 * tmp_47 * plasmon_N_nux_factor * plasmon_N_nux_factor);
  }
  const double tmp_38 = tmp_12 + tmp_29 + tmp_37;
  const double opacity = nrpyl_nucleon_opacity_scale(T, rho_cgs);
  const double neutron = nrpyl_free_neutron_strength(B_n) * opacity;
  const double proton = nrpyl_free_proton_strength(B_p) * opacity;
  const double number_scale = nrpyl_equilibrium_number_scale(T);
  const double energy_scale = nrpyl_equilibrium_energy_scale(T);
  const double tmp_58 = EnsureFinite(Y_np * beta_scale * emission[1].number);
  const double tmp_66 = compute_bremsstrahlung
                              ? EnsureFinite(nrpyl_bremsstrahlung_energy_rate(T, tmp_12))
                              : 0.0;
  const double pair_E
        = compute_pair ? EnsureFinite(tmp_29 * pair_energy_coefficient) : 0.0;
  const double plasmon_E
        = compute_plasmon ? EnsureFinite(tmp_37 * plasmon_energy_coefficient) : 0.0;
  const double tmp_75 = tmp_66 + pair_E + plasmon_E;
  const double beta_E_nue = EnsureFinite(T * Y_pn * beta_scale * emission[0].energy);
  const double tmp_76 = tmp_75 + beta_E_nue;
  const double beta_E_anue = EnsureFinite(T * Y_np * beta_scale * emission[1].energy);
  const double tmp_82 = tmp_75 + beta_E_anue;
  const double pair_E_nux
        = compute_pair ? EnsureFinite(pair_energy_coefficient * pair_N_nux) : 0.0;
  const double plasmon_E_nux
        = compute_plasmon ? EnsureFinite(plasmon_energy_coefficient * plasmon_N_nux)
                          : 0.0;

  const double eta_E_nux = tmp_66 + pair_E_nux + plasmon_E_nux;
  ghl_nrpyleakage_legacy_species_raw_rates *const nue = &result->species[0];
  ghl_nrpyleakage_legacy_species_raw_rates *const anue = &result->species[1];
  ghl_nrpyleakage_legacy_species_raw_rates *const nux = &result->species[2];
  for(int s = 0; s < 3; ++s) {
    ghl_nrpyleakage_legacy_species_raw_rates *const r = &result->species[s];
    r->neutrino_degeneracy = s == ghl_nrpyleakage_legacy_nux ? 0.0 : eta[s];
    r->F2 = fd[s].F2;
    r->F3 = fd[s].F3;
    if(r->neutrino_degeneracy < log(DBL_MIN)) {
      r->n_eq_cgs
            = exp(nrpyl_material_log_equilibrium(T, r->neutrino_degeneracy, r->F2, 2));
      r->J_eq_mev_cgs
            = exp(nrpyl_material_log_equilibrium(T, r->neutrino_degeneracy, r->F3, 3));
    }
    else {
      r->n_eq_cgs = number_scale * r->F2;
      r->J_eq_mev_cgs = energy_scale * r->F3;
    }
    r->mean_energy_mev = T * (r->F3 / r->F2);
    if(compute_scattering) {
      /* Cancel the dilute fugacity before applying the opacity scale. */
      r->F4 = fd[s].F4;
      r->F5 = fd[s].F5;
      const double number = r->F4 / r->F2;
      const double energy = r->F5 / r->F3;
      r->kappa_s_N_neutron_cgs = EnsureFinite(neutron * number);
      r->kappa_s_N_proton_cgs = EnsureFinite(proton * number);
      r->kappa_s_E_neutron_cgs = EnsureFinite(neutron * energy);
      r->kappa_s_E_proton_cgs = EnsureFinite(proton * energy);
    }
    r->eta_N_brems_cgs = tmp_12;
    r->eta_E_brems_mev_cgs = tmp_66;
  }
  nue->eta_N_beta_cgs = tmp_11;
  anue->eta_N_beta_cgs = tmp_58;
  nue->eta_E_beta_mev_cgs = beta_E_nue;
  anue->eta_E_beta_mev_cgs = beta_E_anue;
  nue->eta_N_pair_cgs = anue->eta_N_pair_cgs = tmp_29;
  nue->eta_E_pair_mev_cgs = anue->eta_E_pair_mev_cgs = pair_E;
  nue->eta_N_plasmon_cgs = anue->eta_N_plasmon_cgs = tmp_37;
  nue->eta_E_plasmon_mev_cgs = anue->eta_E_plasmon_mev_cgs = plasmon_E;
  nux->eta_N_pair_cgs = pair_N_nux;
  nux->eta_E_pair_mev_cgs = pair_E_nux;
  nux->eta_N_plasmon_cgs = plasmon_N_nux;
  nux->eta_E_plasmon_mev_cgs = plasmon_E_nux;
  nue->kappa_a_N_cc_cgs
        = EnsureFinite(nrpyl_cc_opacity(opacity, Y_np, absorption[0].number));
  nue->kappa_a_E_cc_cgs
        = EnsureFinite(nrpyl_cc_opacity(opacity, Y_np, absorption[0].energy));
  anue->kappa_a_N_cc_cgs
        = EnsureFinite(nrpyl_cc_opacity(opacity, Y_pn, absorption[1].number));
  anue->kappa_a_E_cc_cgs
        = EnsureFinite(nrpyl_cc_opacity(opacity, Y_pn, absorption[1].energy));

  bool aggregate_invalid = false;
  aggregate_invalid |= !robust_isfinite(tmp_11 + tmp_38);
  aggregate_invalid |= !robust_isfinite(tmp_38 + tmp_58);
  aggregate_invalid |= !robust_isfinite(tmp_12 + pair_N_nux + plasmon_N_nux);
  aggregate_invalid |= !robust_isfinite(tmp_76);
  aggregate_invalid |= !robust_isfinite(tmp_82);
  aggregate_invalid |= !robust_isfinite(eta_E_nux);
  if(rate_failure) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  for(int i = 0; i < ghl_nrpyleakage_legacy_species_count; ++i) {
    const ghl_nrpyleakage_legacy_species_raw_rates *r = &result->species[i];
    aggregate_invalid |= !robust_isfinite(
          r->kappa_s_N_proton_cgs + r->kappa_s_N_neutron_cgs + r->kappa_a_N_cc_cgs);
    aggregate_invalid |= !robust_isfinite(
          r->kappa_s_E_proton_cgs + r->kappa_s_E_neutron_cgs + r->kappa_a_E_cc_cgs);
    const ghl_error_codes_t err = validate_raw_species(r);
    if(err != ghl_success) {
      return err;
    }
  }
  const ghl_error_codes_t status[]
        = { ghl_success, ghl_error_nrpyleakage_nonfinite_output };
  return status[aggregate_invalid];
}
#undef EnsureFinite

ghl_error_codes_t NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
      const ghl_nrpyleakage_legacy_thermo_state *restrict thermo,
      const double eta[ghl_nrpyleakage_legacy_species_count],
      const int channel_mask,
      ghl_nrpyleakage_legacy_raw_rates *restrict raw) {
  ghl_nrpyleakage_legacy_raw_rates result;
  if((raw == NULL) || (thermo == NULL) || (eta == NULL)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  const double state_values[]
        = { thermo->rho,  thermo->T,    thermo->Ye,  thermo->muhat, thermo->mu_e,
            thermo->mu_p, thermo->mu_n, thermo->X_n, thermo->X_p };
  for(size_t i = 0; i < sizeof(state_values) / sizeof(state_values[0]); ++i) {
    if(!robust_isfinite(state_values[i])) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
  }
  const bool invalid_state = (thermo->rho <= 0.0) || (thermo->T <= 0.0)
                             || (thermo->Ye < 0.0) || (thermo->Ye > 1.0);
  if(invalid_state) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  ghl_error_codes_t err = compute_kernel(thermo, eta, channel_mask, &result);
  if(err != ghl_success) {
    return err;
  }
  /* Kernel evaluation validates every published raw species. */
  *raw = result;
  return ghl_success;
}

ghl_error_codes_t NRPyLeakage_compute_legacy_raw_rates_from_thermo(
      const ghl_nrpyleakage_legacy_thermo_state *restrict thermo,
      const double eta[ghl_nrpyleakage_legacy_species_count],
      ghl_nrpyleakage_legacy_raw_rates *restrict raw) {
  const int all_channels = ghl_nrpyleakage_legacy_channel_charged_current
                           | ghl_nrpyleakage_legacy_channel_nucleon_scattering
                           | ghl_nrpyleakage_legacy_channel_pair
                           | ghl_nrpyleakage_legacy_channel_bremsstrahlung
                           | ghl_nrpyleakage_legacy_channel_plasmon;
  return NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
        thermo, eta, all_channels, raw);
}
