#include "ghl_m1_nrpyleakage_kernel.h"

#include "ghl_neutrino_rate_provider.h"

#include "ghl_nrpyleakage_mean_field.h"
#include "ghl_nrpyleakage_rate_helpers.h"
#include "ghl_nrpyleakage_coherent_scattering.h"

static double
ghl_m1_nrpyleakage_record_nonfinite_rate(const double x, bool *const rate_failure) {
  *rate_failure |= !isfinite(x);
  return x;
}

/* The generated approximation is positive for every finite argument.  Do not
 * replace a caller's finite degeneracy with a tail value: a finite positive
 * polynomial can still be evaluated accurately at large positive arguments.
 * Conversely, an overflow or an underflow to zero means that the required
 * positive intermediate is not representable, so report the rate failure. */
static ghl_error_codes_t
evaluate_fermi_dirac_integral(const int k, const double z, double *const integral) {
  if(!isfinite(z)) {
    return ghl_error_m1_microphysics_failure;
  }
  /* Call sites supply a local output and one of the supported keys 2--5. */
  (void)NRPyLeakage_Fermi_Dirac_integrals(k, z, integral);
  const bool invalid_integral = !isfinite(*integral) || (*integral <= 0.0);
  if(invalid_integral) {
    return ghl_error_m1_microphysics_failure;
  }
  return ghl_success;
}

/* Evaluate 1/(exp(x)+1) without forming an overflowing exp(x).  A positive
 * finite x whose reciprocal tail underflows cannot be represented as a
 * nonzero binary64 result; return an explicit microphysics failure instead of
 * silently turning that tail into a different rate. */
static ghl_error_codes_t evaluate_fermi_factor(const double x, double *const factor) {
  /* All callers provide a local output. With finite x, these exponentials
   * have nonpositive arguments and cannot overflow. */
  *factor = 0.0;
  if(!isfinite(x)) {
    return ghl_error_m1_microphysics_failure;
  }
  if(x > 0.0) {
    const double exp_neg_x = exp(-x);
    if(exp_neg_x == 0.0) {
      return ghl_error_m1_microphysics_failure;
    }
    *factor = exp_neg_x / (1.0 + exp_neg_x);
  }
  else {
    *factor = 1.0 / (1.0 + exp(x));
  }
  return ghl_success;
}

/* Preserve the original evaluation whenever its target is nonzero. A zero
 * product before division by hc3 can discard a representable final density;
 * move that fixed conversion ahead of the positive FD moment only then.
 * Do not substitute a floor or make a zero FD integral admissible. */
static double nrpyl_equilibrium_density(const double direct,
                                      const double prefactor,
                                      const double moment) {
  if(direct == 0.0 && prefactor > 0.0 && moment > 0.0) {
    return (prefactor / NRPyLeakage_hc3) * moment;
  }
  return direct;
}

static ghl_error_codes_t
validate_raw_species(const ghl_m1_nrpyleakage_species_raw_rates *restrict r) {
  /* Channel products are nonnegative: their factors are positive constants,
   * positive validated Fermi integrals, nonnegative blocking populations and
   * beta moments, and normalized fractions. EnsureFinite has already rejected
   * every nonfinite channel product before this check. Only the independently
   * formed equilibrium moments and mean underflow still need validation.
   * The mean cannot overflow: for positive degeneracy F2 >= 1 and finite J
   * bounds T*F3 when T >= 1 (T < 1 already bounds it by finite F3). For the
   * exponential tail F3/F2 <= 4, while successful T^5 evaluation bounds T. */
  const bool invalid = !isfinite(r->n_eq_cgs) || !isfinite(r->J_eq_mev_cgs)
                       || r->mean_energy_mev <= 0.0;
  if(invalid) {
    return ghl_error_m1_microphysics_failure;
  }
  return ghl_success;
}

typedef struct {
  ghl_m1_nrpyleakage_raw_rates raw;
  double eta_N[ghl_m1_nrpyleakage_species_count];
  double eta_E[ghl_m1_nrpyleakage_species_count];
  double kappa_N[ghl_m1_nrpyleakage_species_count];
  double kappa_E[ghl_m1_nrpyleakage_species_count];
  double n_eq[ghl_m1_nrpyleakage_species_count];
  double J_eq[ghl_m1_nrpyleakage_species_count];
} ghl_m1_nrpyleakage_kernel_result;

static ghl_error_codes_t
validate_kernel_result(const ghl_m1_nrpyleakage_kernel_result *restrict result) {
  for(int s = 0; s < ghl_m1_nrpyleakage_species_count; ++s) {
    const ghl_error_codes_t err = validate_raw_species(&result->raw.species[s]);
    if(err != ghl_success) {
      return err;
    }
  }
  const double *const arrays[] = { result->eta_N,   result->eta_E, result->kappa_N,
                                   result->kappa_E, result->n_eq,  result->J_eq };
  bool validation_failure = false;
  for(size_t a = 0; a < sizeof(arrays) / sizeof(arrays[0]); ++a) {
    for(int s = 0; s < ghl_m1_nrpyleakage_species_count; ++s) {
      const bool invalid = !isfinite(arrays[a][s]);
      validation_failure |= invalid;
    }
  }
  const ghl_error_codes_t error_codes[]
        = { ghl_success, ghl_error_m1_microphysics_failure };
  return error_codes[validation_failure];
}

ghl_error_codes_t ghl_m1_nrpyleakage_build_thermo_state_from_eos_quantities(
      const double rho,
      const double Ye,
      const double T,
      const double muhat,
      const double mu_e,
      const double mu_p,
      const double mu_n,
      const double X_n,
      const double X_p,
      ghl_m1_nrpyleakage_thermo_state *restrict thermo) {
  if(thermo == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const bool invalid_input = !isfinite(rho) || (rho <= 0.0) || !isfinite(T) || (T <= 0.0)
                             || !isfinite(Ye) || (Ye < 0.0) || (Ye > 1.0);
  if(invalid_input) {
    return ghl_error_m1_microphysics_failure;
  }

  ghl_m1_nrpyleakage_thermo_state candidate = { .rho = rho,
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
    if(!isfinite(values[i])) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  double normalized_X_n, normalized_X_p;
  if(ghl_m1_nrpyleakage_normalize_nucleon_fractions(
           candidate.X_n, candidate.X_p, &normalized_X_n, &normalized_X_p)
     != ghl_success) {
    return ghl_error_m1_microphysics_failure;
  }
  candidate.X_n = normalized_X_n;
  candidate.X_p = normalized_X_p;
  *thermo = candidate;
  return ghl_success;
}

#define EnsureFinite(value) \
  ghl_m1_nrpyleakage_record_nonfinite_rate((value), &rate_failure)
#define EvaluateFermiDirac(out, k, z)                        \
  do {                                                       \
    (out) = 0.0;                                             \
    const ghl_error_codes_t evaluation_err                   \
          = evaluate_fermi_dirac_integral((k), (z), &(out)); \
    helper_failure |= evaluation_err != ghl_success;         \
  } while(0)
#define EvaluateFermiFactor(out, x)                                              \
  do {                                                                           \
    (out) = 0.0;                                                                 \
    const ghl_error_codes_t evaluation_err = evaluate_fermi_factor((x), &(out)); \
    helper_failure |= evaluation_err != ghl_success;                             \
  } while(0)
static ghl_error_codes_t compute_kernel(
      const ghl_m1_nrpyleakage_thermo_state *restrict thermo,
      const double eta[ghl_m1_nrpyleakage_species_count],
      const int channel_mask,
      ghl_m1_nrpyleakage_kernel_result *restrict result) {
  const int valid_channels
        = ghl_neutrino_rate_channel_charged_current
          | ghl_neutrino_rate_channel_nucleon_scattering | ghl_neutrino_rate_channel_pair
          | ghl_neutrino_rate_channel_bremsstrahlung | ghl_neutrino_rate_channel_plasmon;
  if((channel_mask & ~valid_channels) != 0) {
    return ghl_error_m1_microphysics_failure;
  }
  bool rate_failure = false;
  for(int s = 0; s < ghl_m1_nrpyleakage_species_count; ++s) {
    if(!isfinite(eta[s])) {
      return ghl_error_m1_microphysics_failure;
    }
  }

  const double T = thermo->T;
  const double mu_e = thermo->mu_e;
  const double rho_cgs = thermo->rho * NRPyLeakage_units_geom_to_cgs_D;
  double X_n, X_p;
  if(ghl_m1_nrpyleakage_normalize_nucleon_fractions(thermo->X_n, thermo->X_p, &X_n, &X_p)
     != ghl_success) {
    return ghl_error_m1_microphysics_failure;
  }
  double B_n, B_p, Y_np, Y_pn, eta_n_minus_eta_p;
  ghl_error_codes_t err = NRPyLeakage_compute_nucleon_blocking(
        rho_cgs, T, X_n, X_p, &B_n, &B_p, &Y_np, &Y_pn, &eta_n_minus_eta_p);
  if(err != ghl_success) {
    return ghl_error_m1_microphysics_failure;
  }
  const bool compute_scattering
        = (channel_mask & ghl_neutrino_rate_channel_nucleon_scattering) != 0;
  ghl_nrpyleakage_medium active_medium=thermo->medium;
  if(!compute_scattering) active_medium.use_coherent_scattering=false;
  if(!(channel_mask & ghl_neutrino_rate_channel_charged_current)) {
    active_medium.use_dU=false; active_medium.use_dm_eff=false;
    active_medium.use_decay=false;
  }
  const ghl_nrpyleakage_medium *medium=&active_medium;
  double heavy_coefficient=0.0;
  err=nrpyl_coherent_scattering_coefficient(medium,rho_cgs,X_n,X_p,
                                          &heavy_coefficient);
  if(err != ghl_success) return err;
  double reaction_shift;
  err=nrpyl_medium_density_validate(medium,rho_cgs);
  if(err != ghl_success) return err;
  err=nrpyl_medium_prepare(medium,T,thermo->muhat,X_n,X_p,
        X_n > 0.0 && X_p > 0.0
          ? nrpyl_compute_reaction_shift(T,thermo->muhat,eta_n_minus_eta_p) : 0.0,
        &reaction_shift,&Y_np,&Y_pn);
  if(err != ghl_success) return err;
  ghl_m1_nrpyleakage_kernel_result candidate = { 0 };
  candidate.raw.nux_single_species_multiplicity = 1;

  const bool compute_pair = (channel_mask & ghl_neutrino_rate_channel_pair) != 0;
  const bool compute_charged_current
        = (channel_mask & ghl_neutrino_rate_channel_charged_current) != 0;
  const bool compute_plasmon = (channel_mask & ghl_neutrino_rate_channel_plasmon) != 0;
  const bool compute_bremsstrahlung
        = (channel_mask & ghl_neutrino_rate_channel_bremsstrahlung) != 0;

  double tmp_2_fd = 0.0, tmp_16_fd = 0.0, tmp_18_fd = 0.0, tmp_19_fd = 0.0;
  bool helper_failure = false;
  if(compute_pair) {
    const double tmp_0 = (1.0 / T);
    const double tmp_1 = mu_e * tmp_0;
    EvaluateFermiDirac(tmp_2_fd, 4, tmp_1);
    EvaluateFermiDirac(tmp_16_fd, 3, tmp_1);
    EvaluateFermiDirac(tmp_18_fd, 4, -tmp_1);
    EvaluateFermiDirac(tmp_19_fd, 3, -tmp_1);
    if(helper_failure) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  helper_failure = false;
  const double tmp_6 = eta[ghl_m1_nrpyleakage_nue];
  const double tmp_15 = eta[ghl_m1_nrpyleakage_anue];
#if NRPyLeakage_enable_weak_magnetism_sc
  double wm_sc[3][2][2];
  if(compute_scattering && nrpyl_wm_scattering_table(T, tmp_6, tmp_15, wm_sc))
    return ghl_error_m1_microphysics_failure;
#endif
  const double tmp_7 = ((NRPyLeakage_alpha) * (NRPyLeakage_alpha));
  const double tmp_8 = M_PI / NRPyLeakage_hc3;
  const double tmp_10 = 8 * NRPyLeakage_N_A * NRPyLeakage_beta
                        * ((T) * (T) * (T) * (T) * (T)) * rho_cgs * tmp_8
                        * ((3.0 / 8.0) * tmp_7 + 1.0 / 8.0);
  nrpyl_beta_moments beta_nue_emission = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_emission = { 0.0, 0.0 };
  nrpyl_beta_moments beta_nue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_unblocked[2] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
  /* At an exact single-species endpoint these moments take their analytic
   * zero-product limit; do not form the divergent reaction shift. */
  if(nrpyl_medium_enabled(medium) || ((X_n > 0.0) && (X_p > 0.0))) {
    bool beta_failure = false;
    err = nrpyl_medium_emission_moments(
          medium,          T, mu_e, tmp_6, 1, reaction_shift, &beta_nue_emission);
    beta_failure |= err != ghl_success;
    err = nrpyl_medium_emission_moments(
          medium,          T, mu_e, tmp_15, -1, reaction_shift, &beta_anue_emission);
    beta_failure |= err != ghl_success;
    err = nrpyl_medium_absorption_moments(medium, T, mu_e, tmp_6, 1, reaction_shift, NULL, &beta_nue_absorption);
    beta_failure |= err != ghl_success;
    err = nrpyl_medium_absorption_moments(medium, T, mu_e, tmp_15, -1, reaction_shift, NULL, &beta_anue_absorption);
    beta_failure |= err != ghl_success;
    /* Material beta emission BEFORE final-neutrino blocking. The massive
     * option shares the NRPyLeakage spectral integrator; legacy retains the
     * shifted FD polynomial. Both are independent of the radiation bath. */
    for(int s = 0; compute_charged_current && s < 2; ++s) {
      const int sign = s == 0 ? 1 : -1;
      if(nrpyl_medium_enabled(medium)) {
        err=nrpyl_medium_qp_moments(medium,T,mu_e,0.0,sign,reaction_shift,0,
              &beta_unblocked[s]);
        beta_failure |= err != ghl_success;
      } else {
#if NRPyLeakage_enable_charged_lepton_mass
      err = nrpyl_cc_massive_moments(T, mu_e, 0.0, sign, reaction_shift, 0,
            &beta_unblocked[s].number, &beta_unblocked[s].energy);
      beta_failure |= err != ghl_success;
#else
      const double shift = sign * reaction_shift / T;
      const double a = fmax(0.0, -shift);
      const double b = fmax(0.0, shift);
      err = nrpyl_compute_shifted_fermi_moments(
            a, b, sign * mu_e / T - b, &beta_unblocked[s]);
      beta_failure |= err != ghl_success;
#if NRPyLeakage_enable_weak_magnetism_ab
      double wm_N, wm_E;
      if(nrpyl_wm_beta_factors(T, a, b, sign * mu_e / T - b, sign, &wm_N, &wm_E)) {
        beta_failure = true;
      } else {
        beta_unblocked[s].number *= wm_N;
        beta_unblocked[s].energy *= wm_E;
      }
#endif
#endif
      }
      err=nrpyl_medium_add_decay(medium,T,mu_e,0.0,sign,reaction_shift,0,
            &beta_unblocked[s]);
      beta_failure |= err != ghl_success;
    }
    if(beta_failure) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  const double tmp_11 = NRPyLeakage_enable_beta_nue
                        * EnsureFinite(Y_pn * tmp_10 * beta_nue_emission.number);
  const double tmp_12 = compute_bremsstrahlung
                              ? NRPyLeakage_enable_brems_nui_anui
                                      * EnsureFinite(nrpyl_bremsstrahlung_number_rate(
                                            T, rho_cgs, X_n, X_p))
                              : 0.0;
  const double tmp_22 = ((M_PI) * (M_PI));
  const double tmp_24 = (1.0 / ((NRPyLeakage_hc3) * (NRPyLeakage_hc3)));
  const double tmp_26 = (compute_pair || compute_plasmon) ? pow(T, 8) : 0.0;
  const double tmp_47 = ((NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1));
  double tmp_29 = 0.0, pair_N_nux_factor = 0.0, pair_N_nux = 0.0;
  double pair_energy_coefficient = 0.0;
  double tmp_37 = 0.0, plasmon_N_nux_factor = 0.0, plasmon_N_nux = 0.0;
  double plasmon_energy_coefficient = 0.0;
  if(compute_pair) {
    const double tmp_2 = tmp_2_fd;
    const double tmp_16 = tmp_16_fd;
    const double tmp_17 = 1.0 / tmp_16;
    const double tmp_18 = tmp_18_fd;
    const double tmp_19 = tmp_19_fd;
    const double tmp_20 = 1.0 / tmp_19;
    const double tmp_21 = -0.5 * tmp_17 * tmp_2 - 0.5 * tmp_18 * tmp_20;
    const double tmp_25 = tmp_16 * tmp_22 * tmp_24;
    const double tmp_28 = (16.0 / 9.0) * NRPyLeakage_beta * tmp_19 * tmp_25 * tmp_26;
    double tmp_29_factor_anue, tmp_29_factor_nue;
    EvaluateFermiFactor(tmp_29_factor_anue, tmp_15 + tmp_21);
    EvaluateFermiFactor(tmp_29_factor_nue, tmp_21 + tmp_6);
    EvaluateFermiFactor(pair_N_nux_factor, tmp_21);
    if(helper_failure) {
      return ghl_error_m1_microphysics_failure;
    }
    helper_failure = false;
    const double tmp_67 = 32 * pow(T, 9);
    pair_energy_coefficient
          = (1.0 / 64.0) * ((NRPyLeakage_hc3) * (NRPyLeakage_hc3)) * tmp_17 * tmp_20
            * (tmp_18 * tmp_25 * tmp_67 + tmp_19 * tmp_2 * tmp_22 * tmp_24 * tmp_67)
            / (tmp_22 * tmp_26);
    tmp_29 = NRPyLeakage_enable_pair_nue_anue
             * EnsureFinite(
                   NRPyLeakage_C1pC2_nue_anue * tmp_28 * tmp_29_factor_anue
                   * tmp_29_factor_nue);
    pair_N_nux = NRPyLeakage_enable_pair_nux_anux
                 * EnsureFinite(
                       NRPyLeakage_C1pC2_nux_anux * tmp_28 * pair_N_nux_factor
                       * pair_N_nux_factor);
  }

  if(compute_plasmon) {
    const double tmp_31 = (1.0 / 3.0) * tmp_22 + (mu_e * mu_e) / (T * T);
    const double tmp_32 = NRPyLeakage_gamma_0 * sqrt(tmp_31);
    const double tmp_34
          = NRPyLeakage_gamma_0 * NRPyLeakage_gamma_0 * tmp_31 / (tmp_32 + 1);
    const double tmp_35 = -0.5 * tmp_34 - 1;
    const double tmp_36 = (1.0 / 3.0) * (M_PI * M_PI * M_PI) * NRPyLeakage_beta
                          * pow(NRPyLeakage_gamma_0, 6) * tmp_24 * tmp_26
                          * (tmp_31 * tmp_31 * tmp_31) * (tmp_32 + 1) * exp(-tmp_32)
                          / NRPyLeakage_alpha_fs;
    plasmon_energy_coefficient = 0.5 * T * (tmp_34 + 2);
    double tmp_37_factor_anue, tmp_37_factor_nue;
    EvaluateFermiFactor(tmp_37_factor_anue, tmp_15 + tmp_35);
    EvaluateFermiFactor(tmp_37_factor_nue, tmp_35 + tmp_6);
    EvaluateFermiFactor(plasmon_N_nux_factor, tmp_35);
    if(helper_failure) {
      return ghl_error_m1_microphysics_failure;
    }
    helper_failure = false;
    tmp_37 = NRPyLeakage_enable_plasmon_nue_anue
             * EnsureFinite(
                   ((NRPyLeakage_C_V) * (NRPyLeakage_C_V)) * tmp_36 * tmp_37_factor_anue
                   * tmp_37_factor_nue);
    plasmon_N_nux = NRPyLeakage_enable_plasmon_nux_anux
                    * EnsureFinite(
                          tmp_36 * tmp_47 * plasmon_N_nux_factor * plasmon_N_nux_factor);
  }
  const double tmp_38 = tmp_12 + tmp_29 + tmp_37;
  const double tmp_41 = B_n * ((5.0 / 24.0) * tmp_7 + 1.0 / 24.0);
  const double tmp_42 = NRPyLeakage_N_A * NRPyLeakage_sigma_0 * ((T) * (T)) * rho_cgs
                        / ((NRPyLeakage_m_e_c2) * (NRPyLeakage_m_e_c2));
  double tmp_43_fd = 0.0, tmp_44_fd = 0.0, tmp_51_fd = 0.0, tmp_60_fd = 0.0,
         tmp_61_fd = 0.0, tmp_63_fd = 0.0, tmp_70_fd, tmp_71_fd = 0.0, tmp_78_fd,
         tmp_83_fd, tmp_87_fd4 = 0.0, tmp_87_fd2;
  EvaluateFermiDirac(tmp_43_fd, 2, tmp_6);
  EvaluateFermiDirac(tmp_60_fd, 2, tmp_15);
  EvaluateFermiDirac(tmp_70_fd, 3, 0);
  EvaluateFermiDirac(tmp_78_fd, 3, tmp_6);
  EvaluateFermiDirac(tmp_83_fd, 3, tmp_15);
  EvaluateFermiDirac(tmp_87_fd2, 2, 0);
  if(compute_scattering) {
    EvaluateFermiDirac(tmp_44_fd, 4, tmp_6);
    EvaluateFermiDirac(tmp_51_fd, 5, tmp_6);
    EvaluateFermiDirac(tmp_61_fd, 4, tmp_15);
    EvaluateFermiDirac(tmp_63_fd, 5, tmp_15);
    EvaluateFermiDirac(tmp_71_fd, 5, 0);
    EvaluateFermiDirac(tmp_87_fd4, 4, 0);
  }
  if(helper_failure) {
    return ghl_error_m1_microphysics_failure;
  }
  helper_failure = false;
  const double tmp_43 = tmp_43_fd;
  const double tmp_44 = tmp_44_fd;
  const double tmp_45 = compute_scattering ? tmp_44_fd / tmp_43 : 0.0;
  const double tmp_48 = B_p * ((1.0 / 6.0) * tmp_47 + (5.0 / 24.0) * tmp_7);
  const double tmp_49 = tmp_42 * tmp_48;
  const double tmp_50 = (3.0 / 4.0) * tmp_7 + 1.0 / 4.0;
  const double tmp_51 = tmp_51_fd;
  const double nue_N_p = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_45 * tmp_49,0,0,0)) : 0.0;
  const double nue_N_n
        = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_45,0,0,1)) : 0.0;
  const double nue_N_cc
        = EnsureFinite(tmp_42 * Y_np * tmp_50 * beta_nue_absorption.number);
  const double tmp_53 = nue_N_p + nue_N_n + nue_N_cc;
  const double tmp_55 = 4 * ((T) * (T) * (T)) * tmp_8;
  const double tmp_58 = NRPyLeakage_enable_beta_anue
                        * EnsureFinite(Y_np * tmp_10 * beta_anue_emission.number);
  const double tmp_60 = tmp_60_fd;
  const double tmp_61 = tmp_61_fd;
  const double tmp_62_first = compute_scattering ? tmp_42 * tmp_61_fd : 0.0;
  /* Keep the normal product-first result; only non-normal products need
   * quotient-first evaluation to avoid corrupting a representable average.
   * The disabled channel retains its original unevaluated arithmetic. */
  const double tmp_62 = compute_scattering
        ? (isnormal(tmp_62_first) ? tmp_62_first / tmp_60_fd
                                  : tmp_42 * (tmp_61_fd / tmp_60_fd))
        : 0.0;
  const double tmp_63 = tmp_63_fd;
  const double anue_N_n = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_62,1,0,1)) : 0.0;
  const double anue_N_p = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_48 * tmp_62,1,0,0)) : 0.0;
  const double anue_N_cc
        = EnsureFinite(tmp_42 * Y_pn * tmp_50 * beta_anue_absorption.number);
  const double tmp_65 = anue_N_n + anue_N_p + anue_N_cc;
  const double tmp_66 = compute_bremsstrahlung
                              ? EnsureFinite(nrpyl_bremsstrahlung_energy_rate(T, tmp_12))
                              : 0.0;
  const double tmp_70 = tmp_70_fd;
  const double tmp_71 = compute_scattering ? tmp_71_fd / tmp_70_fd : 0.0;
  const double nux_E_p = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_71,2,1,0)) : 0.0;
  const double nux_E_n
        = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_71,2,1,1)) : 0.0;
  const double tmp_73 = nux_E_p + nux_E_n;
  const double tmp_74 = 4 * ((T) * (T) * (T) * (T)) * tmp_8;
  const double pair_E
        = compute_pair ? EnsureFinite(tmp_29 * pair_energy_coefficient) : 0.0;
  const double plasmon_E
        = compute_plasmon ? EnsureFinite(tmp_37 * plasmon_energy_coefficient) : 0.0;
  const double tmp_75 = tmp_66 + pair_E + plasmon_E;
  const double beta_E_nue = NRPyLeakage_enable_beta_nue
                            * EnsureFinite(T * Y_pn * tmp_10 * beta_nue_emission.energy);
  const double tmp_76 = tmp_75 + beta_E_nue;
  const double tmp_78 = tmp_78_fd;
  const double tmp_79 = compute_scattering ? tmp_51_fd / tmp_78_fd : 0.0;
  const double nue_E_p = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_79,0,1,0)) : 0.0;
  const double nue_E_n
        = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_79,0,1,1)) : 0.0;
  const double nue_E_cc
        = EnsureFinite(tmp_42 * Y_np * tmp_50 * beta_nue_absorption.energy);
  const double tmp_81 = nue_E_p + nue_E_n + nue_E_cc;
  const double beta_E_anue
        = NRPyLeakage_enable_beta_anue
          * EnsureFinite(T * Y_np * tmp_10 * beta_anue_emission.energy);
  const double tmp_82 = tmp_75 + beta_E_anue;
  const double tmp_83 = tmp_83_fd;
  const double tmp_84 = compute_scattering ? tmp_63_fd / tmp_83_fd : 0.0;
  const double anue_E_p = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_84,1,1,0)) : 0.0;
  const double anue_E_n
        = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_84,1,1,1)) : 0.0;
  const double anue_E_cc
        = EnsureFinite(tmp_42 * Y_pn * tmp_50 * beta_anue_absorption.energy);
  const double tmp_86 = anue_E_p + anue_E_n + anue_E_cc;
  const double tmp_87 = compute_scattering ? tmp_87_fd4 / tmp_87_fd2 : 0.0;
  const double nux_N_p = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_87,2,0,0)) : 0.0;
  const double nux_N_n
        = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_87,2,0,1)) : 0.0;
  const double nux_N = nux_N_p + nux_N_n;
  const double pair_E_nux
        = compute_pair ? EnsureFinite(pair_energy_coefficient * pair_N_nux) : 0.0;
  const double plasmon_E_nux
        = compute_plasmon ? EnsureFinite(plasmon_energy_coefficient * plasmon_N_nux)
                          : 0.0;

  const double eta_E_nux = tmp_66 + pair_E_nux + plasmon_E_nux;
  ghl_m1_nrpyleakage_species_raw_rates *const nue = &candidate.raw.species[0];
  ghl_m1_nrpyleakage_species_raw_rates *const anue = &candidate.raw.species[1];
  ghl_m1_nrpyleakage_species_raw_rates *const nux = &candidate.raw.species[2];
  const double F2[3] = { tmp_43, tmp_60, tmp_87_fd2 };
  const double F3[3] = { tmp_78, tmp_83, tmp_70 };
  const double F4[3] = { tmp_44, tmp_61, tmp_87_fd4 };
  const double F5[3] = { tmp_51, tmp_63, tmp_71_fd };
  for(int s = 0; s < 3; ++s) {
    ghl_m1_nrpyleakage_species_raw_rates *const r = &candidate.raw.species[s];
    r->neutrino_degeneracy = eta[s];
    r->F2 = F2[s];
    r->F3 = F3[s];
    r->F4 = F4[s];
    r->F5 = F5[s];
    r->n_eq_cgs = nrpyl_equilibrium_density(
          4 * M_PI * ((T) * (T) * (T)) * F2[s] / NRPyLeakage_hc3,
          4 * M_PI * ((T) * (T) * (T)), F2[s]);
    r->J_eq_mev_cgs = nrpyl_equilibrium_density(
          4 * M_PI * ((T) * (T) * (T) * (T)) * F3[s] / NRPyLeakage_hc3,
          4 * M_PI * ((T) * (T) * (T) * (T)), F3[s]);
    const double mean_first = T * F3[s];
    /* A tiny intermediate can round coarsely or to zero although the
     * normalized mean is representable. Preserve normal-product arithmetic. */
    r->mean_energy_mev = isnormal(mean_first) ? mean_first / F2[s]
                                            : T * (F3[s] / F2[s]);
    r->eta_N_brems_cgs = tmp_12;
    r->eta_E_brems_mev_cgs = tmp_66;
    r->spectral = (ghl_m1_neutrino_spectral_data){
      /* Finite response includes capture and optional decay. */
      .available = !(compute_charged_current && s < 2 && medium->use_decay
                     && !nrpyl_medium_enabled(medium)),
      .use_quasiparticle_response = compute_charged_current && s < 2
                     && nrpyl_medium_enabled(medium) && (Y_np>0.0 || Y_pn>0.0)
                     && (s==0 ? NRPyLeakage_enable_beta_nue : NRPyLeakage_enable_beta_anue),
      .quasiparticles = *medium,
      .quasiparticle_Xn = X_n, .quasiparticle_Xp = X_p,
      .temperature_MeV = T,
      .mu_e_MeV = mu_e,
      .reaction_shift_MeV = reaction_shift,
      .eta = eta[s],
      .target_absorption = compute_charged_current && s < 2
            && (s == 0 ? NRPyLeakage_enable_beta_nue : NRPyLeakage_enable_beta_anue)
            ? (s == 0 ? Y_np : Y_pn) : 0.0,
      .target_emission = compute_charged_current && s < 2
            && (s == 0 ? NRPyLeakage_enable_beta_nue : NRPyLeakage_enable_beta_anue)
            ? (s == 0 ? Y_pn : Y_np) : 0.0,
      .scattering_neutron = compute_scattering ? tmp_41 : 0.0,
      .scattering_proton = compute_scattering ? tmp_48 : 0.0,
      .scattering_heavy = heavy_coefficient > 0.0
            ? heavy_coefficient / (NRPyLeakage_N_A*NRPyLeakage_sigma_0*rho_cgs
                         / (NRPyLeakage_m_e_c2*NRPyLeakage_m_e_c2)) : 0.0,
      .sign = s == 0 ? 1 : (s == 1 ? -1 : 0),
      .massive_phase = nrpyl_medium_enabled(medium)
    };
    if(heavy_coefficient > 0.0) {
      r->kappa_s_N_heavy_cgs=heavy_coefficient*T*T
            *nrpyl_coherent_moment_ratio(eta[s],F4[s],F2[s],12.0);
      r->kappa_s_E_heavy_cgs=heavy_coefficient*T*T
            *nrpyl_coherent_moment_ratio(eta[s],F5[s],F3[s],20.0);
      if(!isfinite(r->kappa_s_N_heavy_cgs) || !isfinite(r->kappa_s_E_heavy_cgs))
        return ghl_error_nrpyleakage_medium_invalid;
    }
  }
  nue->eta_N_beta_cgs = tmp_11;
  anue->eta_N_beta_cgs = tmp_58;
  nue->eta_E_beta_mev_cgs = beta_E_nue;
  anue->eta_E_beta_mev_cgs = beta_E_anue;
  if(compute_charged_current) {
    nue->eta_N_beta_unblocked_cgs = NRPyLeakage_enable_beta_nue
          * EnsureFinite(Y_pn * tmp_10 * beta_unblocked[0].number);
    anue->eta_N_beta_unblocked_cgs = NRPyLeakage_enable_beta_anue
          * EnsureFinite(Y_np * tmp_10 * beta_unblocked[1].number);
    nue->eta_E_beta_unblocked_mev_cgs = NRPyLeakage_enable_beta_nue
          * EnsureFinite(T * Y_pn * tmp_10 * beta_unblocked[0].energy);
    anue->eta_E_beta_unblocked_mev_cgs = NRPyLeakage_enable_beta_anue
          * EnsureFinite(T * Y_np * tmp_10 * beta_unblocked[1].energy);
  }
  nue->eta_N_pair_cgs = anue->eta_N_pair_cgs = tmp_29;
  nue->eta_E_pair_mev_cgs = anue->eta_E_pair_mev_cgs = pair_E;
  nue->eta_N_plasmon_cgs = anue->eta_N_plasmon_cgs = tmp_37;
  nue->eta_E_plasmon_mev_cgs = anue->eta_E_plasmon_mev_cgs = plasmon_E;
  nux->eta_N_pair_cgs = pair_N_nux;
  nux->eta_E_pair_mev_cgs = pair_E_nux;
  nux->eta_N_plasmon_cgs = plasmon_N_nux;
  nux->eta_E_plasmon_mev_cgs = plasmon_E_nux;
  nue->kappa_s_N_neutron_cgs = nue_N_n;
  nue->kappa_s_N_proton_cgs = nue_N_p;
  nue->kappa_a_N_cc_cgs = nue_N_cc;
  nue->kappa_s_E_neutron_cgs = nue_E_n;
  nue->kappa_s_E_proton_cgs = nue_E_p;
  nue->kappa_a_E_cc_cgs = nue_E_cc;
  anue->kappa_s_N_neutron_cgs = anue_N_n;
  anue->kappa_s_N_proton_cgs = anue_N_p;
  anue->kappa_a_N_cc_cgs = anue_N_cc;
  anue->kappa_s_E_neutron_cgs = anue_E_n;
  anue->kappa_s_E_proton_cgs = anue_E_p;
  anue->kappa_a_E_cc_cgs = anue_E_cc;
  nux->kappa_s_N_neutron_cgs = nux_N_n;
  nux->kappa_s_N_proton_cgs = nux_N_p;
  nux->kappa_s_E_neutron_cgs = nux_E_n;
  nux->kappa_s_E_proton_cgs = nux_E_p;

  candidate.eta_N[0] = tmp_11 + tmp_38;
  candidate.eta_N[1] = tmp_38 + tmp_58;
  candidate.eta_N[2] = tmp_12 + pair_N_nux + plasmon_N_nux;
  candidate.eta_E[0] = tmp_76;
  candidate.eta_E[1] = tmp_82;
  candidate.eta_E[2] = eta_E_nux;
  candidate.kappa_N[0] = tmp_53;
  candidate.kappa_N[1] = tmp_65;
  candidate.kappa_N[2] = nux_N;
  candidate.kappa_E[0] = tmp_81;
  candidate.kappa_E[1] = tmp_86;
  candidate.kappa_E[2] = tmp_73;
  candidate.n_eq[0] = tmp_43 * tmp_55;
  candidate.n_eq[1] = tmp_55 * tmp_60;
  candidate.n_eq[2] = tmp_87_fd2 * tmp_55;
  candidate.J_eq[0] = tmp_74 * tmp_78;
  candidate.J_eq[1] = tmp_74 * tmp_83;
  candidate.J_eq[2] = tmp_70 * tmp_74;
  if(heavy_coefficient > 0.0) {
    for(int s=0;s<3;++s) {
      candidate.kappa_N[s]+=candidate.raw.species[s].kappa_s_N_heavy_cgs;
      candidate.kappa_E[s]+=candidate.raw.species[s].kappa_s_E_heavy_cgs;
    }
  }
  if(rate_failure) {
    return ghl_error_m1_microphysics_failure;
  }
  const ghl_error_codes_t validation_err = validate_kernel_result(&candidate);
  if(validation_err != ghl_success) {
    return validation_err;
  }
  *result = candidate;
  return ghl_success;
}
#undef EnsureFinite
#undef EvaluateFermiDirac
#undef EvaluateFermiFactor

ghl_error_codes_t ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
      const ghl_m1_nrpyleakage_thermo_state *restrict thermo,
      const double eta[ghl_m1_nrpyleakage_species_count],
      const int channel_mask,
      ghl_m1_nrpyleakage_raw_rates *restrict raw) {
  ghl_m1_nrpyleakage_kernel_result result;
  if((raw == NULL) || (thermo == NULL) || (eta == NULL)) {
    return ghl_error_m1_null_pointer;
  }
  const double state_values[]
        = { thermo->rho,  thermo->T,    thermo->Ye,  thermo->muhat, thermo->mu_e,
            thermo->mu_p, thermo->mu_n, thermo->X_n, thermo->X_p };
  for(size_t i = 0; i < sizeof(state_values) / sizeof(state_values[0]); ++i) {
    if(!isfinite(state_values[i])) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  const bool invalid_state = (thermo->rho <= 0.0) || (thermo->T <= 0.0)
                             || (thermo->Ye < 0.0) || (thermo->Ye > 1.0);
  if(invalid_state) {
    return ghl_error_m1_microphysics_failure;
  }
  ghl_error_codes_t err = compute_kernel(thermo, eta, channel_mask, &result);
  if(err != ghl_success) {
    return err;
  }
  /* Kernel evaluation validates every published raw species. */
  *raw = result.raw;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_nrpyleakage_compute_raw_rates_from_thermo(
      const ghl_m1_nrpyleakage_thermo_state *restrict thermo,
      const double eta[ghl_m1_nrpyleakage_species_count],
      ghl_m1_nrpyleakage_raw_rates *restrict raw) {
  const int all_channels
        = ghl_neutrino_rate_channel_charged_current
          | ghl_neutrino_rate_channel_nucleon_scattering | ghl_neutrino_rate_channel_pair
          | ghl_neutrino_rate_channel_bremsstrahlung | ghl_neutrino_rate_channel_plasmon;
  return ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
        thermo, eta, all_channels, raw);
}
