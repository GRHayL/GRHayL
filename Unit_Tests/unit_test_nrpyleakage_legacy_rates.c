#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h"
#include "ghl_nrpyeos_tabulated.h"
#include "ghl_nrpyleakage_legacy_rates.h"
#include <float.h>

static void require_condition(
      const bool condition,
      const char *restrict message,
      const int case_index) {
  if(!condition) {
    ghl_error("NRPyLeakage legacy rate case %d: %s\n", case_index, message);
  }
}

static void require_error(
      const ghl_error_codes_t actual,
      const ghl_error_codes_t expected,
      const char *restrict operation,
      const int case_index) {
  if(actual != expected) {
    ghl_error(
          "NRPyLeakage legacy rate case %d: %s returned %d, expected %d\n", case_index,
          operation, (int)actual, (int)expected);
  }
}

static bool provider_values_close(const double lhs, const double rhs) {
  return fabs(lhs - rhs) <= 4096.0 * DBL_EPSILON * fmax(fabs(lhs), fabs(rhs));
}

static bool same_nrpyleakage_raw_species(
      const ghl_nrpyleakage_legacy_species_raw_rates *restrict lhs,
      const ghl_nrpyleakage_legacy_species_raw_rates *restrict rhs) {
  const double lhs_values[] = { lhs->neutrino_degeneracy,
                                lhs->F2,
                                lhs->F3,
                                lhs->F4,
                                lhs->F5,
                                lhs->n_eq_cgs,
                                lhs->J_eq_mev_cgs,
                                lhs->mean_energy_mev,
                                lhs->eta_N_beta_cgs,
                                lhs->eta_N_pair_cgs,
                                lhs->eta_N_plasmon_cgs,
                                lhs->eta_N_brems_cgs,
                                lhs->eta_E_beta_mev_cgs,
                                lhs->eta_E_pair_mev_cgs,
                                lhs->eta_E_plasmon_mev_cgs,
                                lhs->eta_E_brems_mev_cgs,
                                lhs->kappa_a_N_cc_cgs,
                                lhs->kappa_a_E_cc_cgs,
                                lhs->kappa_s_N_neutron_cgs,
                                lhs->kappa_s_N_proton_cgs,
                                lhs->kappa_s_E_neutron_cgs,
                                lhs->kappa_s_E_proton_cgs };
  const double rhs_values[] = { rhs->neutrino_degeneracy,
                                rhs->F2,
                                rhs->F3,
                                rhs->F4,
                                rhs->F5,
                                rhs->n_eq_cgs,
                                rhs->J_eq_mev_cgs,
                                rhs->mean_energy_mev,
                                rhs->eta_N_beta_cgs,
                                rhs->eta_N_pair_cgs,
                                rhs->eta_N_plasmon_cgs,
                                rhs->eta_N_brems_cgs,
                                rhs->eta_E_beta_mev_cgs,
                                rhs->eta_E_pair_mev_cgs,
                                rhs->eta_E_plasmon_mev_cgs,
                                rhs->eta_E_brems_mev_cgs,
                                rhs->kappa_a_N_cc_cgs,
                                rhs->kappa_a_E_cc_cgs,
                                rhs->kappa_s_N_neutron_cgs,
                                rhs->kappa_s_N_proton_cgs,
                                rhs->kappa_s_E_neutron_cgs,
                                rhs->kappa_s_E_proton_cgs };
  for(size_t i = 0; i < sizeof(lhs_values) / sizeof(lhs_values[0]); ++i) {
    if(lhs_values[i] != rhs_values[i]) {
      return false;
    }
  }
  return true;
}

static bool same_nrpyleakage_raw_rates(
      const ghl_nrpyleakage_legacy_raw_rates *restrict lhs,
      const ghl_nrpyleakage_legacy_raw_rates *restrict rhs) {
  if(lhs->nux_single_species_multiplicity != rhs->nux_single_species_multiplicity) {
    return false;
  }
  for(int species = 0; species < ghl_nrpyleakage_legacy_species_count; ++species) {
    if(!same_nrpyleakage_raw_species(&lhs->species[species], &rhs->species[species])) {
      return false;
    }
  }
  return true;
}

static double nrpyleakage_fraction_roundoff_envelope(void) {
  /* Use the fraction-sum tolerance in ghl_nrpyleakage_normalize_nucleon_fractions(). */
  const double gamma_64 = 64.0 * DBL_EPSILON / (1.0 - 64.0 * DBL_EPSILON);
  return 27.0 * gamma_64;
}

static void require_value_close(
      const double actual,
      const double expected,
      const char *restrict label,
      const int case_index) {
  require_condition(provider_values_close(actual, expected), label, case_index);
}

static void test_normalize_free_fractions(void) {
  double X_n = -1.0, X_p = -1.0;
  require_error(
        NRPyLeakage_normalize_free_fractions(0.75, 0.25, NULL, &X_p),
        ghl_error_nrpyleakage_medium_invalid, "missing neutron output", 3070);
  require_error(
        NRPyLeakage_normalize_free_fractions(0.75, 0.25, &X_n, NULL),
        ghl_error_nrpyleakage_medium_invalid, "missing proton output", 3070);
  require_condition(
        X_n == -1.0 && X_p == -1.0, "missing output changed fractions", 3070);

  const double rounded = -0.5 * nrpyleakage_fraction_roundoff_envelope();
  require_error(
        NRPyLeakage_normalize_free_fractions(1.0, rounded, &X_n, &X_p), ghl_success,
        "roundoff at neutron endpoint", 3070);
  require_condition(X_n == 1.0 && X_p == 0.0, "neutron endpoint changed", 3070);
  require_error(
        NRPyLeakage_normalize_free_fractions(0.0, 1.25, &X_n, &X_p),
        ghl_error_nrpyleakage_blocking, "proton fraction above one", 3070);
  require_condition(
        X_n == 1.0 && X_p == 0.0, "invalid composition changed fractions", 3070);
}

static void test_nrpyleakage_raw_kernel(void) {
  ghl_nrpyleakage_legacy_thermo_state thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.20, 8.0, 12.0, 18.0, 5.0, 20.0, 0.70, 0.20, &thermo),
        ghl_success, "direct NRPyLeakage thermo construction", 3070);
  const double eta[ghl_nrpyleakage_legacy_species_count] = { 0.30, -0.20, 0.10 };
  ghl_nrpyleakage_legacy_raw_rates raw;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, eta, &raw),
        ghl_success, "direct NRPyLeakage strict raw rates", 3071);
  require_condition(
        raw.species[ghl_nrpyleakage_legacy_nux].neutrino_degeneracy == 0.,
        "legacy heavy-lepton rate did not report its effective degeneracy", 3071);

  require_condition(
        raw.nux_single_species_multiplicity == 1,
        "direct NRPyLeakage raw multiplicity is not one", 3071);
  for(int species = 0; species < ghl_nrpyleakage_legacy_species_count; ++species) {
    require_condition(
          isfinite(raw.species[species].mean_energy_mev)
                && raw.species[species].mean_energy_mev > 0.0,
          "direct NRPyLeakage mean energy is not positive", 3071);
  }

  ghl_nrpyleakage_legacy_thermo_state roundoff_thermo = thermo;
  roundoff_thermo.X_n = -nrpyleakage_fraction_roundoff_envelope();
  ghl_nrpyleakage_legacy_raw_rates roundoff_raw;
  ghl_nrpyleakage_legacy_raw_rates normalized_raw;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &roundoff_thermo, eta, &roundoff_raw),
        ghl_success, "direct NRPyLeakage roundoff composition", 3071);
  ghl_nrpyleakage_legacy_thermo_state normalized_thermo = roundoff_thermo;
  normalized_thermo.X_n = 0.0;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &normalized_thermo, eta, &normalized_raw),
        ghl_success, "direct NRPyLeakage exact normalized composition", 3071);
  require_condition(
        same_nrpyleakage_raw_rates(&roundoff_raw, &normalized_raw),
        "roundoff composition raw rates differ from exact normalized rates", 3071);

  /*
   * Compare the legacy rate fields with the corresponding leakage helpers
   * to check channel prefactors and unit conversions.
   */
  const double rho_cgs = thermo.rho * NRPyLeakage_units_geom_to_cgs_D;
  double B_n, B_p, Y_np, Y_pn, eta_n_minus_eta_p;
  require_error(
        NRPyLeakage_compute_nucleon_blocking(
              rho_cgs, thermo.T, thermo.X_n, thermo.X_p, &B_n, &B_p, &Y_np, &Y_pn,
              &eta_n_minus_eta_p),
        ghl_success, "canonical mixed-composition nucleon blocking", 3072);
  const double reaction_shift
        = nrpyl_compute_reaction_shift(thermo.T, thermo.muhat, eta_n_minus_eta_p);
  require_condition(
        isfinite(reaction_shift) && fabs(reaction_shift - thermo.muhat) > 1.0e-12,
        "canonical kinetic reaction shift was not exercised", 3072);

  nrpyl_beta_moments beta_nue_emission, beta_anue_emission;
  nrpyl_beta_moments beta_nue_absorption, beta_anue_absorption;
  require_error(
        nrpyl_compute_beta_emission_moments(
              thermo.T, thermo.mu_e, eta[ghl_nrpyleakage_legacy_nue], 1, reaction_shift,
              &beta_nue_emission),
        ghl_success, "canonical nue emission moments", 3072);
  require_error(
        nrpyl_compute_beta_emission_moments(
              thermo.T, thermo.mu_e, eta[ghl_nrpyleakage_legacy_anue], -1,
              reaction_shift, &beta_anue_emission),
        ghl_success, "canonical anue emission moments", 3072);
  require_error(
        nrpyl_compute_beta_absorption_moments(
              thermo.T, thermo.mu_e, eta[ghl_nrpyleakage_legacy_nue], 1, reaction_shift,
              &beta_nue_absorption),
        ghl_success, "canonical nue absorption moments", 3072);
  require_error(
        nrpyl_compute_beta_absorption_moments(
              thermo.T, thermo.mu_e, eta[ghl_nrpyleakage_legacy_anue], -1,
              reaction_shift, &beta_anue_absorption),
        ghl_success, "canonical anue absorption moments", 3072);

  const double beta_prefactor
        = 8.0 * NRPyLeakage_N_A * NRPyLeakage_beta * pow(thermo.T, 5) * rho_cgs
          * (M_PI / NRPyLeakage_hc3)
          * ((3.0 / 8.0) * NRPyLeakage_alpha * NRPyLeakage_alpha + 1.0 / 8.0);
  const double opacity_prefactor = NRPyLeakage_N_A * NRPyLeakage_sigma_0 * thermo.T
                                   * thermo.T * rho_cgs
                                   / (NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2);
  const double cc_prefactor
        = opacity_prefactor
          * ((3.0 / 4.0) * NRPyLeakage_alpha * NRPyLeakage_alpha + 1.0 / 4.0);
  const double neutron_scattering_factor
        = B_n * ((5.0 / 24.0) * NRPyLeakage_alpha * NRPyLeakage_alpha + 1.0 / 24.0);
  const double proton_scattering_factor
        = B_p
          * ((1.0 / 6.0) * (NRPyLeakage_C_V - 1.0) * (NRPyLeakage_C_V - 1.0)
             + (5.0 / 24.0) * NRPyLeakage_alpha * NRPyLeakage_alpha);

  double nue_F2, nue_F3, nue_F4, nue_F5;
  double anue_F2, anue_F3, anue_F4, anue_F5;
  double nux_F2, nux_F3, nux_F4, nux_F5;
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(2, eta[0], &nue_F2), ghl_success,
        "canonical nue F2 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(3, eta[0], &nue_F3), ghl_success,
        "canonical nue F3 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(4, eta[0], &nue_F4), ghl_success,
        "canonical nue F4 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(5, eta[0], &nue_F5), ghl_success,
        "canonical nue F5 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(2, eta[1], &anue_F2), ghl_success,
        "canonical anue F2 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(3, eta[1], &anue_F3), ghl_success,
        "canonical anue F3 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(4, eta[1], &anue_F4), ghl_success,
        "canonical anue F4 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(5, eta[1], &anue_F5), ghl_success,
        "canonical anue F5 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(2, 0.0, &nux_F2), ghl_success,
        "canonical nux F2 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(3, 0.0, &nux_F3), ghl_success,
        "canonical nux F3 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(4, 0.0, &nux_F4), ghl_success,
        "canonical nux F4 oracle", 3072);
  require_error(
        NRPyLeakage_Fermi_Dirac_integrals(5, 0.0, &nux_F5), ghl_success,
        "canonical nux F5 oracle", 3072);

  const double expected_nue_scattering_n
        = opacity_prefactor * neutron_scattering_factor * nue_F4 / nue_F2;
  const double expected_nue_scattering_p
        = opacity_prefactor * proton_scattering_factor * nue_F4 / nue_F2;
  const double expected_anue_scattering_n
        = opacity_prefactor * neutron_scattering_factor * anue_F4 / anue_F2;
  const double expected_anue_scattering_p
        = opacity_prefactor * proton_scattering_factor * anue_F4 / anue_F2;
  const double expected_nux_scattering_n
        = opacity_prefactor * neutron_scattering_factor * nux_F4 / nux_F2;
  const double expected_nux_scattering_p
        = opacity_prefactor * proton_scattering_factor * nux_F4 / nux_F2;
  const double expected_nue_energy_n
        = opacity_prefactor * neutron_scattering_factor * nue_F5 / nue_F3;
  const double expected_nue_energy_p
        = opacity_prefactor * proton_scattering_factor * nue_F5 / nue_F3;
  const double expected_anue_energy_n
        = opacity_prefactor * neutron_scattering_factor * anue_F5 / anue_F3;
  const double expected_anue_energy_p
        = opacity_prefactor * proton_scattering_factor * anue_F5 / anue_F3;
  const double expected_nux_energy_n
        = opacity_prefactor * neutron_scattering_factor * nux_F5 / nux_F3;
  const double expected_nux_energy_p
        = opacity_prefactor * proton_scattering_factor * nux_F5 / nux_F3;
  require_value_close(
        raw.species[0].kappa_s_N_neutron_cgs, expected_nue_scattering_n,
        "canonical neutron blocking was not used for nue scattering", 3072);
  require_value_close(
        raw.species[0].kappa_s_N_proton_cgs, expected_nue_scattering_p,
        "canonical proton blocking was not used for nue scattering", 3072);
  require_value_close(
        raw.species[1].kappa_s_N_neutron_cgs, expected_anue_scattering_n,
        "canonical neutron blocking was not used for anue scattering", 3072);
  require_value_close(
        raw.species[1].kappa_s_N_proton_cgs, expected_anue_scattering_p,
        "canonical proton blocking was not used for anue scattering", 3072);
  require_value_close(
        raw.species[2].kappa_s_N_neutron_cgs, expected_nux_scattering_n,
        "canonical neutron blocking was not used for nux scattering", 3072);
  require_value_close(
        raw.species[2].kappa_s_N_proton_cgs, expected_nux_scattering_p,
        "canonical proton blocking was not used for nux scattering", 3072);
  require_value_close(
        raw.species[0].kappa_s_E_neutron_cgs, expected_nue_energy_n,
        "canonical neutron blocking was not used for nue energy scattering", 3072);
  require_value_close(
        raw.species[0].kappa_s_E_proton_cgs, expected_nue_energy_p,
        "canonical proton blocking was not used for nue energy scattering", 3072);
  require_value_close(
        raw.species[1].kappa_s_E_neutron_cgs, expected_anue_energy_n,
        "canonical neutron blocking was not used for anue energy scattering", 3072);
  require_value_close(
        raw.species[1].kappa_s_E_proton_cgs, expected_anue_energy_p,
        "canonical proton blocking was not used for anue energy scattering", 3072);
  require_value_close(
        raw.species[2].kappa_s_E_neutron_cgs, expected_nux_energy_n,
        "canonical neutron blocking was not used for nux energy scattering", 3072);
  require_value_close(
        raw.species[2].kappa_s_E_proton_cgs, expected_nux_energy_p,
        "canonical proton blocking was not used for nux energy scattering", 3072);

  require_value_close(
        raw.species[0].eta_N_beta_cgs, Y_pn * beta_prefactor * beta_nue_emission.number,
        "canonical nue emission number moment was not used", 3072);
  require_value_close(
        raw.species[1].eta_N_beta_cgs, Y_np * beta_prefactor * beta_anue_emission.number,
        "canonical anue emission number moment was not used", 3072);
  require_value_close(
        raw.species[0].eta_E_beta_mev_cgs,
        thermo.T * Y_pn * beta_prefactor * beta_nue_emission.energy,
        "canonical nue emission energy moment was not used", 3072);
  require_value_close(
        raw.species[1].eta_E_beta_mev_cgs,
        thermo.T * Y_np * beta_prefactor * beta_anue_emission.energy,
        "canonical anue emission energy moment was not used", 3072);
  require_value_close(
        raw.species[0].kappa_a_N_cc_cgs,
        cc_prefactor * Y_np * beta_nue_absorption.number,
        "canonical nue absorption number moment was not used", 3072);
  require_value_close(
        raw.species[1].kappa_a_N_cc_cgs,
        cc_prefactor * Y_pn * beta_anue_absorption.number,
        "canonical anue absorption number moment was not used", 3072);
  require_value_close(
        raw.species[0].kappa_a_E_cc_cgs,
        cc_prefactor * Y_np * beta_nue_absorption.energy,
        "canonical nue absorption energy moment was not used", 3072);
  require_value_close(
        raw.species[1].kappa_a_E_cc_cgs,
        cc_prefactor * Y_pn * beta_anue_absorption.energy,
        "canonical anue absorption energy moment was not used", 3072);

  const double expected_brems_number
        = nrpyl_bremsstrahlung_number_rate(thermo.T, rho_cgs, thermo.X_n, thermo.X_p);
  const double expected_brems_energy
        = nrpyl_bremsstrahlung_energy_rate(thermo.T, expected_brems_number);
  for(int species = 0; species < ghl_nrpyleakage_legacy_species_count; ++species) {
    require_value_close(
          raw.species[species].eta_N_brems_cgs, expected_brems_number,
          "canonical bremsstrahlung number helper was not used", 3072);
    require_value_close(
          raw.species[species].eta_E_brems_mev_cgs, expected_brems_energy,
          "canonical bremsstrahlung energy helper was not used", 3072);
  }

  ghl_nrpyleakage_legacy_thermo_state doubled_density = thermo;
  doubled_density.rho *= 2.0;
  ghl_nrpyleakage_legacy_raw_rates doubled_raw;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &doubled_density, eta, &doubled_raw),
        ghl_success, "doubled-density NRPyLeakage raw rates", 3073);
  require_value_close(
        doubled_raw.species[0].eta_N_brems_cgs / raw.species[0].eta_N_brems_cgs, 4.0,
        "bremsstrahlung number rate is not quadratic in density", 3073);
  require_value_close(
        doubled_raw.species[0].eta_E_brems_mev_cgs / raw.species[0].eta_E_brems_mev_cgs,
        4.0, "bremsstrahlung energy rate is not quadratic in density", 3073);

  /*
   * Exact one-species endpoints must take the helper's analytic zero-product
   * limit.  DBL_MAX chemical shifts make any accidental reaction-shift
   * evaluation observable as a failure without changing the endpoint oracle.
   */
  const struct {
    const char *label;
    double X_n;
    double X_p;
    double Ye;
    double muhat;
  } endpoints[] = { { "pure-neutron beta endpoint", 1.0, 0.0, 0.0, DBL_MAX },
                    { "pure-proton beta endpoint", 0.0, 1.0, 1.0, -DBL_MAX } };
  for(size_t endpoint = 0; endpoint < sizeof(endpoints) / sizeof(endpoints[0]);
      ++endpoint) {
    ghl_nrpyleakage_legacy_thermo_state endpoint_thermo;
    require_error(
          NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
                thermo.rho, endpoints[endpoint].Ye, thermo.T, endpoints[endpoint].muhat,
                thermo.mu_e, thermo.mu_p, thermo.mu_n, endpoints[endpoint].X_n,
                endpoints[endpoint].X_p, &endpoint_thermo),
          ghl_success, endpoints[endpoint].label, 3078 + (int)endpoint);
    double endpoint_B_n, endpoint_B_p, endpoint_Y_np, endpoint_Y_pn;
    double endpoint_eta_difference;
    require_error(
          NRPyLeakage_compute_nucleon_blocking(
                endpoint_thermo.rho * NRPyLeakage_units_geom_to_cgs_D, endpoint_thermo.T,
                endpoint_thermo.X_n, endpoint_thermo.X_p, &endpoint_B_n, &endpoint_B_p,
                &endpoint_Y_np, &endpoint_Y_pn, &endpoint_eta_difference),
          ghl_success, "canonical endpoint nucleon blocking", 3078 + (int)endpoint);
    require_condition(
          endpoint_eta_difference == 0.0 && endpoint_Y_np == endpoint_thermo.X_n
                && endpoint_Y_pn == endpoint_thermo.X_p,
          "canonical endpoint transition populations are wrong", 3078 + (int)endpoint);
    ghl_nrpyleakage_legacy_raw_rates endpoint_raw;
    require_error(
          NRPyLeakage_compute_legacy_raw_rates_from_thermo(
                &endpoint_thermo, eta, &endpoint_raw),
          ghl_success, "endpoint NRPyLeakage raw rates", 3078 + (int)endpoint);
    for(int species = ghl_nrpyleakage_legacy_nue; species <= ghl_nrpyleakage_legacy_anue;
        ++species) {
      require_condition(
            endpoint_raw.species[species].eta_N_beta_cgs == 0.0
                  && endpoint_raw.species[species].eta_E_beta_mev_cgs == 0.0
                  && endpoint_raw.species[species].kappa_a_N_cc_cgs == 0.0
                  && endpoint_raw.species[species].kappa_a_E_cc_cgs == 0.0,
            "endpoint beta channels are not exactly zero", 3078 + (int)endpoint);
    }
  }

  const ghl_nrpyleakage_legacy_raw_rates untouched
        = { .nux_single_species_multiplicity = 17 };
  for(int invalid_species = 0; invalid_species < ghl_nrpyleakage_legacy_species_count;
      ++invalid_species) {
    double invalid_eta[ghl_nrpyleakage_legacy_species_count]
          = { eta[0], eta[1], eta[2] };
    invalid_eta[invalid_species] = NAN;
    ghl_nrpyleakage_legacy_raw_rates staged = untouched;
    require_error(
          NRPyLeakage_compute_legacy_raw_rates_from_thermo(
                &thermo, invalid_eta, &staged),
          ghl_error_nrpyleakage_nonfinite_output,
          "direct NRPyLeakage invalid degeneracy", 3074 + invalid_species);
    require_condition(
          memcmp(&staged, &untouched, sizeof(staged)) == 0,
          "invalid NRPyLeakage degeneracy changed output", 3074 + invalid_species);
  }
  ghl_nrpyleakage_legacy_raw_rates staged = untouched;
  ghl_nrpyleakage_legacy_thermo_state invalid_thermo = thermo;
  invalid_thermo.T = -1.0;
  staged = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&invalid_thermo, eta, &staged),
        ghl_error_nrpyleakage_nonfinite_output, "direct NRPyLeakage invalid temperature",
        3075);
  require_condition(
        memcmp(&staged, &untouched, sizeof(staged)) == 0,
        "invalid NRPyLeakage temperature changed output", 3075);

  const double invalid_fractions[][2]
        = { { -0.01, 0.20 }, { 0.70, -0.01 }, { 1.01, 0.20 }, { 0.70, 1.01 } };
  for(size_t case_index = 0;
      case_index < sizeof(invalid_fractions) / sizeof(invalid_fractions[0]);
      ++case_index) {
    const ghl_nrpyleakage_legacy_thermo_state thermo_before = thermo;
    require_error(
          NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
                1.0e-4, 0.20, 8.0, 12.0, 18.0, 5.0, 20.0,
                invalid_fractions[case_index][0], invalid_fractions[case_index][1],
                &thermo),
          ghl_error_nrpyleakage_nonfinite_output,
          "NRPyLeakage out-of-range free-nucleon fraction", 3076 + (int)case_index);
    require_condition(
          memcmp(&thermo, &thermo_before, sizeof(thermo)) == 0,
          "invalid free-nucleon fraction changed thermodynamic output",
          3076 + (int)case_index);
  }
}

static void test_nrpyleakage_supported_thermo_boundaries(void) {
  /*
   * Check that invalid EOS quantities leave the supplied thermodynamic
   * state unchanged.
   */
  const ghl_nrpyleakage_legacy_thermo_state untouched = { .rho = 31.0,
                                                          .T = 33.0,
                                                          .Ye = 0.34,
                                                          .muhat = 35.0,
                                                          .mu_e = 36.0,
                                                          .mu_p = 37.0,
                                                          .mu_n = 38.0,
                                                          .X_n = 0.66,
                                                          .X_p = 0.34 };
  const struct {
    const char *label;
    double rho;
    double Ye;
    double T;
  } invalid_inputs[]
        = { { "strict adapter NaN density", NAN, 0.34, 1.0 },
            { "strict adapter nonpositive density", 0.0, 0.34, 1.0 },
            { "strict adapter NaN temperature", 1.0, 0.34, NAN },
            { "strict adapter nonpositive temperature", 1.0, 0.34, 0.0 },
            { "strict adapter NaN electron fraction", 1.0, NAN, 1.0 },
            { "strict adapter negative electron fraction", 1.0, -DBL_MIN, 1.0 },
            { "strict adapter electron fraction above one", 1.0, 1.0 + DBL_EPSILON,
              1.0 } };
  for(size_t i = 0; i < sizeof(invalid_inputs) / sizeof(invalid_inputs[0]); ++i) {
    ghl_nrpyleakage_legacy_thermo_state staged = untouched;
    const ghl_error_codes_t error
          = NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
                invalid_inputs[i].rho, invalid_inputs[i].Ye, invalid_inputs[i].T, 12.0,
                8.0, 5.0, 20.0, 0.66, 0.34, &staged);
    require_error(
          error, ghl_error_nrpyleakage_nonfinite_output, invalid_inputs[i].label,
          3130 + (int)i);
    require_condition(
          memcmp(&staged, &untouched, sizeof(staged)) == 0,
          "invalid strict adapter input changed thermodynamic output", 3130 + (int)i);
  }

  const struct {
    const char *label;
    double muhat;
    double mu_e;
    double mu_p;
    double mu_n;
    double X_n;
    double X_p;
  } invalid_eos_quantities[] = {
    { "strict adapter NaN muhat", NAN, 8.0, 5.0, 20.0, 0.66, 0.34 },
    { "strict adapter NaN electron chemical potential", 12.0, NAN, 5.0, 20.0, 0.66,
      0.34 },
    { "strict adapter NaN proton chemical potential", 12.0, 8.0, NAN, 20.0, 0.66, 0.34 },
    { "strict adapter NaN neutron chemical potential", 12.0, 8.0, 5.0, NAN, 0.66, 0.34 },
    { "strict adapter NaN neutron fraction", 12.0, 8.0, 5.0, 20.0, NAN, 0.34 },
    { "strict adapter positive-infinite neutron fraction", 12.0, 8.0, 5.0, 20.0,
      INFINITY, 0.34 },
    { "strict adapter negative-infinite neutron fraction", 12.0, 8.0, 5.0, 20.0,
      -INFINITY, 0.34 },
    { "strict adapter NaN proton fraction", 12.0, 8.0, 5.0, 20.0, 0.66, NAN },
    { "strict adapter positive-infinite proton fraction", 12.0, 8.0, 5.0, 20.0, 0.66,
      INFINITY },
    { "strict adapter negative-infinite proton fraction", 12.0, 8.0, 5.0, 20.0, 0.66,
      -INFINITY }
  };
  for(size_t i = 0;
      i < sizeof(invalid_eos_quantities) / sizeof(invalid_eos_quantities[0]); ++i) {
    ghl_nrpyleakage_legacy_thermo_state staged = untouched;
    require_error(
          NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
                1.0e-4, 0.34, 8.0, invalid_eos_quantities[i].muhat,
                invalid_eos_quantities[i].mu_e, invalid_eos_quantities[i].mu_p,
                invalid_eos_quantities[i].mu_n, invalid_eos_quantities[i].X_n,
                invalid_eos_quantities[i].X_p, &staged),
          ghl_error_nrpyleakage_nonfinite_output, invalid_eos_quantities[i].label,
          3140 + (int)i);
    require_condition(
          memcmp(&staged, &untouched, sizeof(staged)) == 0,
          "invalid strict adapter EOS quantity changed thermodynamic output",
          3140 + (int)i);
  }

  const double fraction_roundoff = nrpyleakage_fraction_roundoff_envelope();
  const struct {
    const char *label;
    double X_n;
    double X_p;
    double normalized_X_n;
    double normalized_X_p;
  } accepted_roundoff_compositions[]
        = { { "strict adapter lower composition roundoff", -fraction_roundoff, 0.34, 0.0,
              0.34 },
            { "strict adapter upper composition roundoff", 0.66, 1.0 + fraction_roundoff,
              0.66, 1.0 },
            { "strict adapter lower proton composition roundoff", 0.66,
              -fraction_roundoff, 0.66, 0.0 },
            { "strict adapter upper neutron composition roundoff",
              1.0 + fraction_roundoff, 0.34, 1.0, 0.34 } };
  for(size_t i = 0; i < sizeof(accepted_roundoff_compositions)
                              / sizeof(accepted_roundoff_compositions[0]);
      ++i) {
    ghl_nrpyleakage_legacy_thermo_state staged = untouched;
    require_error(
          NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
                1.0e-4, 0.34, 8.0, 12.0, 8.0, 5.0, 20.0,
                accepted_roundoff_compositions[i].X_n,
                accepted_roundoff_compositions[i].X_p, &staged),
          ghl_success, accepted_roundoff_compositions[i].label, 3150 + (int)i);
    require_condition(
          staged.X_n == accepted_roundoff_compositions[i].normalized_X_n
                && staged.X_p == accepted_roundoff_compositions[i].normalized_X_p,
          "accepted composition roundoff was not normalized", 3150 + (int)i);
  }

  const struct {
    const char *label;
    double X_n;
    double X_p;
  } rejected_adjacent_compositions[]
        = { { "strict adapter below lower neutron envelope",
              nextafter(-fraction_roundoff, -INFINITY), 0.34 },
            { "strict adapter above upper neutron envelope",
              nextafter(1.0 + fraction_roundoff, INFINITY), 0.34 },
            { "strict adapter below lower proton envelope", 0.66,
              nextafter(-fraction_roundoff, -INFINITY) },
            { "strict adapter above upper proton envelope", 0.66,
              nextafter(1.0 + fraction_roundoff, INFINITY) } };
  for(size_t i = 0; i < sizeof(rejected_adjacent_compositions)
                              / sizeof(rejected_adjacent_compositions[0]);
      ++i) {
    ghl_nrpyleakage_legacy_thermo_state staged = untouched;
    require_error(
          NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
                1.0e-4, 0.34, 8.0, 12.0, 8.0, 5.0, 20.0,
                rejected_adjacent_compositions[i].X_n,
                rejected_adjacent_compositions[i].X_p, &staged),
          ghl_error_nrpyleakage_nonfinite_output,
          rejected_adjacent_compositions[i].label, 3154 + (int)i);
    require_condition(
          memcmp(&staged, &untouched, sizeof(staged)) == 0,
          "adjacent out-of-envelope composition changed thermodynamic output",
          3154 + (int)i);
  }
}

static void test_nrpyleakage_boundary_paths(void) {
  ghl_nrpyleakage_legacy_thermo_state thermo = { 0 };
  const double eta[ghl_nrpyleakage_legacy_species_count] = { 0.0, 0.0, 0.0 };
  ghl_nrpyleakage_legacy_raw_rates raw = { 0 };

  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.20, 8.0, 12.0, 18.0, 5.0, 20.0, 0.70, 0.20, &thermo),
        ghl_success, "strict NRPyLeakage thermo construction", 3090);
  require_condition(
        thermo.X_n == 0.70 && thermo.X_p == 0.20,
        "strict thermo construction changed composition inputs", 3090);

  const double composition_cases[][2]
        = { { 0.80, 12.0 }, { 0.50, 12.0 }, { 0.20, -1000.0 } };
  for(size_t case_index = 0;
      case_index < sizeof(composition_cases) / sizeof(composition_cases[0]);
      ++case_index) {
    const double Ye = composition_cases[case_index][0];
    const double muhat = composition_cases[case_index][1];
    require_error(
          NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
                1.0e-4, Ye, 8.0, muhat, 18.0, 5.0, 20.0, 1.0 - Ye, Ye, &thermo),
          ghl_success, "thermo composition branch", 3091 + (int)case_index);
    require_condition(
          thermo.Ye == Ye && thermo.X_n == 1.0 - Ye && thermo.X_p == Ye,
          "thermo composition branch changed primitive composition",
          3091 + (int)case_index);
  }

  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.20, 8.0, 12.0, 18.0, 5.0, 20.0, 0.70, 0.20, NULL),
        ghl_error_nrpyleakage_medium_invalid, "NULL thermo output", 3094);

  const ghl_nrpyleakage_legacy_raw_rates untouched
        = { .nux_single_species_multiplicity = 23 };
  raw = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(NULL, eta, &raw),
        ghl_error_nrpyleakage_medium_invalid, "NULL raw thermo input", 3095);
  require_condition(
        memcmp(&raw, &untouched, sizeof(raw)) == 0,
        "NULL raw thermo input changed output", 3095);
  raw = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, NULL, &raw),
        ghl_error_nrpyleakage_medium_invalid, "NULL raw degeneracy input", 3096);
  require_condition(
        memcmp(&raw, &untouched, sizeof(raw)) == 0,
        "NULL raw degeneracy input changed output", 3096);
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, eta, NULL),
        ghl_error_nrpyleakage_medium_invalid, "NULL raw output", 3097);

  ghl_nrpyleakage_legacy_thermo_state invalid_thermo = thermo;
  invalid_thermo.rho = NAN;
  raw = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&invalid_thermo, eta, &raw),
        ghl_error_nrpyleakage_nonfinite_output, "nonfinite raw thermo state", 3104);
  require_condition(
        memcmp(&raw, &untouched, sizeof(raw)) == 0,
        "nonfinite raw thermo state changed output", 3104);

  /*
   * The public raw interface accepts a finite thermodynamic record but still
   * enforces nucleon-fraction normalization at the kernel boundary.
   */
  ghl_nrpyleakage_legacy_thermo_state invalid_composition = thermo;
  invalid_composition.X_n = 1.0 + 1.0e-6;
  raw = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &invalid_composition, eta, &raw),
        ghl_error_nrpyleakage_nonfinite_output, "out-of-range raw nucleon composition",
        3105);
  require_condition(
        memcmp(&raw, &untouched, sizeof(raw)) == 0,
        "out-of-range raw composition changed output", 3105);
}

static void test_masked_kernel_validation(void) {
  const double eta[] = { 0.0, 0.0, 0.0 };
  ghl_nrpyleakage_legacy_thermo_state thermo
        = { .rho = 1.e-4, .T = 8.0, .Ye = 0.5, .X_n = 1.0, .X_p = 0.0 };
  ghl_nrpyleakage_legacy_raw_rates raw = { .nux_single_species_multiplicity = 29 };
  const ghl_nrpyleakage_legacy_raw_rates before = raw;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(NULL, eta, 0, &raw),
        ghl_error_nrpyleakage_medium_invalid, "masked NULL thermo", 3800);
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &thermo, NULL, 0, &raw),
        ghl_error_nrpyleakage_medium_invalid, "masked NULL eta", 3801);
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &thermo, eta, 0, NULL),
        ghl_error_nrpyleakage_medium_invalid, "masked NULL raw", 3802);
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &thermo, eta, -1, &raw),
        ghl_error_nrpyleakage_nonfinite_output, "unknown raw channels", 3803);
  const double invalid_states[][3] = {
    { 0.0, 8.0, 0.5 }, { 1.e-4, 0.0, 0.5 }, { 1.e-4, 8.0, -0.1 }, { 1.e-4, 8.0, 1.1 }
  };
  for(size_t i = 0; i < sizeof(invalid_states) / sizeof(invalid_states[0]); ++i) {
    ghl_nrpyleakage_legacy_thermo_state bad = thermo;
    bad.rho = invalid_states[i][0];
    bad.T = invalid_states[i][1];
    bad.Ye = invalid_states[i][2];
    require_error(
          NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(&bad, eta, 0, &raw),
          ghl_error_nrpyleakage_nonfinite_output, "invalid masked thermodynamics",
          3806 + (int)i);
  }
  /*
   * With beta endpoint populations, density can be tiny while the positive
   * FD equilibrium moments overflow independently of every channel rate.
   */
  const double large_eta[] = { 1.e44, 1.e15 };
  for(size_t i = 0; i < sizeof(large_eta) / sizeof(large_eta[0]); ++i) {
    ghl_nrpyleakage_legacy_thermo_state hot = thermo;
    hot.rho = 1.e-300;
    hot.T = 1.e60;
    const double hot_eta[] = { large_eta[i], 0.0, 0.0 };
    require_error(
          NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
                &hot, hot_eta, 0, &raw),
          ghl_error_nrpyleakage_nonfinite_output, "overflowing FD equilibrium moment",
          3810 + (int)i);
  }
  /*
   * A finite electron potential can overflow its squared plasmon argument.
   * The pure-neutron endpoint avoids an unrelated beta shift failure.
   */
  thermo.mu_e = DBL_MAX;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &thermo, eta, ghl_nrpyleakage_legacy_channel_plasmon, &raw),
        ghl_error_nrpyleakage_nonfinite_output, "nonfinite plasmon factor", 3804);
  require_condition(
        memcmp(&raw, &before, sizeof(raw)) == 0, "masked input failure changed output",
        3804);
}

static void test_nrpyleakage_rate_overflow(void) {
  /*
   * The strict raw interface must reject an intermediate rate overflow and
   * leave the output record unchanged.
   */
  ghl_nrpyleakage_legacy_thermo_state thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.20, 1.0e100, 12.0, 8.0, 18.0, 5.0, 0.70, 0.20, &thermo),
        ghl_success, "large finite NRPyLeakage thermo construction", 3110);
  const double eta[ghl_nrpyleakage_legacy_species_count]
        = { -(thermo.mu_e - thermo.muhat) / thermo.T, 0.0, 0.0 };
  const ghl_nrpyleakage_legacy_raw_rates untouched
        = { .nux_single_species_multiplicity = 37 };
  ghl_nrpyleakage_legacy_raw_rates strict_raw = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, eta, &strict_raw),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict NRPyLeakage rate-overflow rejection", 3110);
  require_condition(
        memcmp(&strict_raw, &untouched, sizeof(strict_raw)) == 0,
        "strict NRPyLeakage rate overflow changed output", 3110);
}

static void test_nrpyleakage_kernel_representability_edges(void) {
  /*
   * With mu_e/T = 800, the disabled pair-channel F3(-mu_e/T) tail is below
   * binary64 range. The full raw interface still rejects that requested
   * channel set, while a zero mask needs only the finite equilibrium moments
   * and unmasked beta/Kirchhoff diagnostics.
   */
  ghl_nrpyleakage_legacy_thermo_state cold_degenerate_thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.50, 0.05, 40.0, 40.0, 0.0, 40.0, 0.50, 0.50,
              &cold_degenerate_thermo),
        ghl_success, "cold degenerate NRPyLeakage thermodynamic state", 3128);
  const double cold_degenerate_eta[ghl_nrpyleakage_legacy_species_count]
        = { 0.0, 0.0, 0.0 };
  const ghl_nrpyleakage_legacy_raw_rates cold_degenerate_untouched
        = { .nux_single_species_multiplicity = 47 };
  ghl_nrpyleakage_legacy_raw_rates cold_full = cold_degenerate_untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &cold_degenerate_thermo, cold_degenerate_eta, &cold_full),
        ghl_error_nrpyleakage_nonfinite_output, "enabled cold pair-channel tail", 3128);
  require_condition(
        memcmp(&cold_full, &cold_degenerate_untouched, sizeof(cold_full)) == 0,
        "enabled cold pair-channel failure changed raw output", 3128);

  ghl_nrpyleakage_legacy_raw_rates cold_masked = cold_degenerate_untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &cold_degenerate_thermo, cold_degenerate_eta, 0, &cold_masked),
        ghl_success, "zero-mask cold degenerate raw rates", 3128);
  require_condition(
        cold_masked.nux_single_species_multiplicity == 1,
        "zero-mask cold raw multiplicity changed", 3128);
  for(int species = 0; species < ghl_nrpyleakage_legacy_species_count; ++species) {
    const ghl_nrpyleakage_legacy_species_raw_rates *const rate
          = &cold_masked.species[species];
    require_condition(
          isfinite(rate->n_eq_cgs) && rate->n_eq_cgs > 0.0
                && isfinite(rate->J_eq_mev_cgs) && rate->J_eq_mev_cgs > 0.0
                && isfinite(rate->mean_energy_mev) && rate->mean_energy_mev > 0.0,
          "zero-mask cold equilibrium moments are invalid", 3128);
    require_condition(
          rate->eta_N_pair_cgs == 0.0 && rate->eta_E_pair_mev_cgs == 0.0
                && rate->eta_N_plasmon_cgs == 0.0 && rate->eta_E_plasmon_mev_cgs == 0.0
                && rate->eta_N_brems_cgs == 0.0 && rate->eta_E_brems_mev_cgs == 0.0
                && rate->kappa_s_N_neutron_cgs == 0.0
                && rate->kappa_s_N_proton_cgs == 0.0
                && rate->kappa_s_E_neutron_cgs == 0.0
                && rate->kappa_s_E_proton_cgs == 0.0,
          "zero-mask cold raw channel fields are nonzero", 3128);
  }

  /*
   * The public state remains finite, but the cgs density conversion can
   * overflow before the canonical blocking helper is entered.
   */
  ghl_nrpyleakage_legacy_thermo_state blocking_failure_thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              DBL_MAX, 0.50, 1.0, 0.0, 0.0, 0.0, 0.0, 0.50, 0.50,
              &blocking_failure_thermo),
        ghl_success, "finite thermo with overflowing blocking density", 3127);
  const double blocking_failure_eta[ghl_nrpyleakage_legacy_species_count]
        = { 0.0, 0.0, 0.0 };
  const ghl_nrpyleakage_legacy_raw_rates blocking_untouched
        = { .nux_single_species_multiplicity = 43 };
  ghl_nrpyleakage_legacy_raw_rates blocking_staged = blocking_untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &blocking_failure_thermo, blocking_failure_eta, &blocking_staged),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict rejection of overflowing blocking density", 3127);
  require_condition(
        memcmp(&blocking_staged, &blocking_untouched, sizeof(blocking_staged)) == 0,
        "overflowing blocking density changed raw output", 3127);

  /*
   * A positive FD moment can be representable while its product with T
   * underflows. The strict raw mean energy must stay positive, so reject this
   * finite-input endpoint without publishing the partially computed rates.
   */
  ghl_nrpyleakage_legacy_thermo_state cold_thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.50, 1.0e-30, 0.0, 0.0, 0.0, 0.0, 0.50, 0.50, &cold_thermo),
        ghl_success, "cold thermo with nonrepresentable mean energy", 3124);
  const double cold_eta[ghl_nrpyleakage_legacy_species_count] = { -700.0, 0.0, 0.0 };
  const ghl_nrpyleakage_legacy_raw_rates cold_untouched
        = { .nux_single_species_multiplicity = 41 };
  ghl_nrpyleakage_legacy_raw_rates cold_staged = cold_untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &cold_thermo, cold_eta, &cold_staged),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict rejection of underflowing mean energy", 3124);
  require_condition(
        memcmp(&cold_staged, &cold_untouched, sizeof(cold_staged)) == 0,
        "underflowing mean energy changed raw output", 3124);

  /*
   * Keep the first FD group and all Fermi factors representable, then make a
   * later species moment underflow.  The adapter must collect that later
   * helper failure and leave the output record unchanged.
   */
  ghl_nrpyleakage_legacy_thermo_state late_fd_thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.50, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, &late_fd_thermo),
        ghl_success, "thermo for later FD failure", 3126);
  const double late_fd_eta[ghl_nrpyleakage_legacy_species_count] = { -1000.0, 0.0, 0.0 };
  ghl_nrpyleakage_legacy_raw_rates late_fd_staged = cold_untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &late_fd_thermo, late_fd_eta, &late_fd_staged),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict rejection of later nonpositive FD moment", 3126);
  require_condition(
        memcmp(&late_fd_staged, &cold_untouched, sizeof(late_fd_staged)) == 0,
        "later nonpositive FD moment changed raw output", 3126);

  /*
   * The pair channel is disabled, leaving the plasmon Fermi factor as the
   * first unrepresentable helper result for this finite degeneracy.
   */
  const double plasmon_tail_eta[ghl_nrpyleakage_legacy_species_count]
        = { 800.0, 0.0, 0.0 };
  ghl_nrpyleakage_legacy_raw_rates plasmon_staged = cold_untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &late_fd_thermo, plasmon_tail_eta, ghl_nrpyleakage_legacy_channel_plasmon,
              &plasmon_staged),
        ghl_error_nrpyleakage_nonfinite_output, "plasmon Fermi tail underflow", 3129);
  require_condition(
        memcmp(&plasmon_staged, &cold_untouched, sizeof(plasmon_staged)) == 0,
        "plasmon helper failure changed raw output", 3129);

  ghl_nrpyleakage_legacy_thermo_state thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.50, 1.0, 0.0, 0.0, 0.0, 0.0, 0.50, 0.50, &thermo),
        ghl_success, "finite thermo with overflowing FD moment", 3120);
  /* At a single-nucleon endpoint absorption vanishes. F5 overflows
   * while the equilibrium moments remain finite, so only scattering
   * requires rejection. */
  ghl_nrpyleakage_legacy_thermo_state endpoint = thermo;
  endpoint.X_n = 1.;
  endpoint.X_p = 0.;
  const double high_eta[3] = { 1.e60, 0., 0. };
  ghl_nrpyleakage_legacy_raw_rates low_order;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &endpoint, high_eta, 0, &low_order),
        ghl_success, "unused F5 overflow", 3131);
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &endpoint, high_eta, ghl_nrpyleakage_legacy_channel_nucleon_scattering,
              &low_order),
        ghl_error_nrpyleakage_nonfinite_output, "scattering F5 overflow", 3131);

  /* With both nucleons present the absorption moment requires F5. */
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &thermo, high_eta, ghl_nrpyleakage_legacy_channel_charged_current,
              &low_order),
        ghl_error_nrpyleakage_nonfinite_output, "absorption F5 overflow", 3132);

  /* F3 is still finite at this degeneracy, but the electron F4 overflows. */
  endpoint.mu_e = 1.e65;
  const double zero_eta[3] = { 0., 0., 0. };
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &endpoint, zero_eta, ghl_nrpyleakage_legacy_channel_pair, &low_order),
        ghl_error_nrpyleakage_nonfinite_output, "pair F4 overflow", 3133);

  /* A finite electron potential can overflow the pair FD polynomial.
   * Reject the result without publishing a partial record. */
  thermo.mu_e = 1.0e100;
  const double eta[ghl_nrpyleakage_legacy_species_count] = { 0.0, 0.0, 0.0 };
  const ghl_nrpyleakage_legacy_raw_rates untouched
        = { .nux_single_species_multiplicity = 41 };
  ghl_nrpyleakage_legacy_raw_rates staged = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, eta, &staged),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict rejection of overflowing FD moment", 3120);
  require_condition(
        memcmp(&staged, &untouched, sizeof(staged)) == 0,
        "overflowing FD moment changed raw output", 3120);

  /*
   * The low-z approximation is a finite caller path too.  At z=-1000 its
   * positive FD approximation underflows to zero, so the strict evaluator
   * takes its nonpositive-integral guard before any raw field is published.
   */
  thermo.mu_e = -1000.0;
  staged = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, eta, &staged),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict rejection of nonpositive FD moment", 3120);
  require_condition(
        memcmp(&staged, &untouched, sizeof(staged)) == 0,
        "nonpositive FD moment changed raw output", 3120);

  /*
   * A finite density/temperature pair can still make mu_e/T nonrepresentable
   * at the first FD call.  This exercises the finite-input wrapper's
   * nonfinite FD-argument guard rather than the caller-side state validation.
   */
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.50, 1.0e-4, 0.0, DBL_MAX, 0.0, 0.0, 0.50, 0.50, &thermo),
        ghl_success, "finite thermo with nonrepresentable FD argument", 3121);
  staged = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, eta, &staged),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict rejection of nonfinite FD argument", 3121);
  require_condition(
        memcmp(&staged, &untouched, sizeof(staged)) == 0,
        "nonfinite FD argument changed raw output", 3121);

  /*
   * eta_nue enters the first blocking factor directly.  At 1000 the
   * exp(-x) tail rounds to zero, so the strict kernel has to reject that
   * unsupported nonzero factor instead of silently changing the rate.
   */
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.20, 8.0, 12.0, 18.0, 5.0, 20.0, 0.70, 0.20, &thermo),
        ghl_success, "finite thermo for FD-factor tail", 3122);
  const double extreme_eta[ghl_nrpyleakage_legacy_species_count] = { 1000.0, 0.0, 0.0 };
  staged = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, extreme_eta, &staged),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict rejection of underflowing FD factor", 3122);
  require_condition(
        memcmp(&staged, &untouched, sizeof(staged)) == 0,
        "underflowing FD factor changed raw output", 3122);

  /*
   * Exercise the representable positive-x branch of the Fermi blocking
   * factor.  The extreme case above deliberately stops before assigning the
   * factor; this moderate degeneracy must reach the finite assignment and
   * publish a positive pair rate.
   */
  const double positive_factor_eta[ghl_nrpyleakage_legacy_species_count]
        = { 10.0, 0.0, 0.0 };
  ghl_nrpyleakage_legacy_raw_rates positive_factor_rates = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &thermo, positive_factor_eta, &positive_factor_rates),
        ghl_success, "strict acceptance of representable positive FD factor", 3122);
  require_condition(
        isfinite(
              positive_factor_rates.species[ghl_nrpyleakage_legacy_nue].eta_N_pair_cgs)
              && positive_factor_rates.species[ghl_nrpyleakage_legacy_nue].eta_N_pair_cgs
                       > 0.0,
        "representable positive FD factor did not produce a pair rate", 3122);

  /*
   * The equilibrium moments are products of positive FD moments and powers
   * of T.  At this finite positive temperature, the generated pair-energy
   * ratio is 0/0 before the raw moments can be published; preserve the caller
   * record while that strict representability failure is reported.
   */
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.50, 1.0e-100, 0.0, 0.0, 0.0, 0.0, 0.50, 0.50, &thermo),
        ghl_success, "finite thermo at pair-ratio underflow boundary", 3123);
  staged = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, eta, &staged),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict rejection of nonrepresentable pair ratio", 3123);
  require_condition(
        memcmp(&staged, &untouched, sizeof(staged)) == 0,
        "nonrepresentable pair ratio changed raw output", 3123);

  /*
   * A finite EOS state can still make the canonical reaction-energy shift
   * nonfinite: use the smallest representable neutron fraction to produce a
   * large negative kinetic degeneracy difference, then add it to DBL_MAX.
   * Check that the raw rate call reports the error and preserves its output.
   */
  ghl_nrpyleakage_legacy_thermo_state shift_failure_thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.50, 9.0e304, DBL_MAX, 0.0, 0.0, 0.0, DBL_MIN, 1.0,
              &shift_failure_thermo),
        ghl_success, "finite thermo with overflowing reaction shift", 3125);
  const double shift_failure_eta[ghl_nrpyleakage_legacy_species_count]
        = { 0.0, 0.0, 0.0 };
  ghl_nrpyleakage_legacy_raw_rates shift_failure_staged = untouched;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo(
              &shift_failure_thermo, shift_failure_eta, &shift_failure_staged),
        ghl_error_nrpyleakage_nonfinite_output,
        "strict rejection of nonfinite reaction shift", 3125);
  require_condition(
        memcmp(&shift_failure_staged, &untouched, sizeof(shift_failure_staged)) == 0,
        "nonfinite reaction shift changed raw output", 3125);
}

static void test_dilute_scattering(void) {
  const double eta[3] = { 735., -735., 0. };
  const ghl_nrpyleakage_legacy_thermo_state state
        = { .rho = 1.e-10, .T = .01, .Ye = .1, .X_n = .9, .X_p = .1 };
  ghl_nrpyleakage_legacy_raw_rates raw;
  require_error(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &state, eta, ghl_nrpyleakage_legacy_channel_nucleon_scattering, &raw),
        ghl_success, "dilute scattering", 3130);
  const ghl_nrpyleakage_legacy_species_raw_rates *r = &raw.species[1];
  require_condition(
        provider_values_close(r->kappa_s_N_neutron_cgs / r->kappa_s_E_neutron_cgs, .6)
              && provider_values_close(
                    r->kappa_s_N_proton_cgs / r->kappa_s_E_proton_cgs, .6),
        "dilute scattering ratio", 3130);
  const double scale = 4. * M_PI / NRPyLeakage_hc3;
  require_condition(
        r->n_eq_cgs > 0. && r->J_eq_mev_cgs > 0.
              && provider_values_close(r->n_eq_cgs, scale * 1.e-6 * r->F2)
              && provider_values_close(r->J_eq_mev_cgs, scale * 1.e-8 * r->F3),
        "dilute equilibrium densities", 3130);
}

int main(void) {
  test_dilute_scattering();
  test_normalize_free_fractions();
  test_masked_kernel_validation();
  test_nrpyleakage_raw_kernel();
  test_nrpyleakage_boundary_paths();
  test_nrpyleakage_supported_thermo_boundaries();
  test_nrpyleakage_rate_overflow();
  test_nrpyleakage_kernel_representability_edges();
  return 0;
}
