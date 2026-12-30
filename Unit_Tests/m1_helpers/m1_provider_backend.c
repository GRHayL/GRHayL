#include "../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.h"
#include "../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "ghl_nrpyleakage_legacy_rates.h"
#include "ghl_nrpyleakage_material.h"

#include <math.h>
#include <string.h>
#include <unistd.h>

#include "m1_provider_checks.h"

#ifdef GHL_DISABLE_HDF5
static void require_disabled_provider_failure(
      const ghl_neutrino_rate_provider_context *provider,
      const ghl_eos_parameters *eos,
      const ghl_primitive_quantities *prims,
      const ghl_error_codes_t expected_error,
      const int case_index) {
  // Exercise every combination of optional cache and diagnostics pointers.
  // A context error or unavailable microphysics must leave the rates unchanged.
  for(int use_cache = 0; use_cache <= 1; ++use_cache) {
    for(int use_diagnostics = 0; use_diagnostics <= 1; ++use_diagnostics) {
      ghl_neutrino_rate_provider_cache cache;
      memset(&cache, 0xa5, sizeof(cache));
      unsigned char cache_before[sizeof(cache)];
      memcpy(cache_before, &cache, sizeof(cache));
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
      initialize_sentinel_rates(rates);
      unsigned char rates_before[sizeof(rates)];
      memcpy(rates_before, rates, sizeof(rates));
      ghl_neutrino_rate_provider_diagnostics diagnostics
            = { .failures = 7,
                .table_bound_hits = 3,
                .cache_hits = 5,
                .cache_misses = 9,
                .clamped_inputs = 4,
                .transparent_recoveries = 2,
                .equilibrium_recoveries = 6,
                .active_channel_mask = ghl_neutrino_rate_channel_pair,
                .last_error = ghl_error_m1_invalid_state,
                .last_recovery = ghl_neutrino_rate_recovery_equilibrium,
                .beta_kirchhoff_relative_mismatch = { 0.25, 0.5, 0.75 },
                .beta_kirchhoff_mismatch_valid = { true, false, true } };
      ghl_neutrino_rate_provider_diagnostics expected_diagnostics;
      memcpy(&expected_diagnostics, &diagnostics, sizeof(diagnostics));
      expected_diagnostics.failures++;
      expected_diagnostics.last_error = expected_error;
      expected_diagnostics.last_recovery = ghl_neutrino_rate_recovery_none;
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  provider, use_cache ? &cache : NULL,
                  use_diagnostics ? &diagnostics : NULL, eos, prims, rates),
            expected_error, "disabled provider error precedence", case_index);
      require_condition(
            memcmp(cache_before, &cache, sizeof(cache)) == 0
                  && memcmp(rates_before, rates, sizeof(rates)) == 0,
            "disabled provider published cache or rates", case_index);
      if(use_diagnostics) {
        require_condition(
              memcmp(&expected_diagnostics, &diagnostics, sizeof(diagnostics)) == 0,
              "disabled provider changed unrelated diagnostics", case_index);
      }
    }
  }
}

static int disabled_provider_adapter_calls;
static ghl_error_codes_t disabled_provider_medium_adapter(
      const ghl_eos_parameters *eos,
      const double rho,
      const double T,
      const double Ye,
      const void *adapter_context,
      ghl_nrpyleakage_medium *medium) {
  (void)eos;
  (void)rho;
  (void)T;
  (void)Ye;
  (void)adapter_context;
  (void)medium;
  disabled_provider_adapter_calls++;
  return ghl_success;
}

void test_disabled_provider_contract(void) {
  require_error(
        ghl_neutrino_rate_provider_initialize_default(NULL), ghl_error_m1_null_pointer,
        "disabled default initializer NULL output", 3840);
  require_error(
        ghl_neutrino_rate_provider_initialize_nrpyleakage(NULL),
        ghl_error_m1_null_pointer, "disabled NRPyLeakage initializer NULL output", 3841);
  ghl_neutrino_rate_provider_cache_initialize(NULL);
  ghl_neutrino_rate_provider_cache cache;
  memset(&cache, 0xa5, sizeof(cache));
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  const ghl_m1_neutrino_rates zero_rates[ghl_m1_neutrino_species_count] = { { 0 } };
  require_condition(
        !cache.thermo_valid && !cache.rates_valid && cache.eos_snapshot == NULL
              && cache.thermo_rho == 0.0 && cache.thermo_T == 0.0
              && cache.thermo_Ye == 0.0 && cache.rho == 0.0 && cache.T == 0.0
              && cache.Ye == 0.0 && cache.provider_snapshot.eos_generation == 0
              && same_rate_bundle(cache.rates, zero_rates),
        "disabled cache initializer did not clear its record", 3842);

  const ghl_neutrino_rate_provider_context valid
        = { .channel_mask = ghl_neutrino_rate_channel_charged_current,
            .failure_policy = ghl_neutrino_rate_failure_return_error,
            .table_bounds_policy = ghl_neutrino_rate_table_bounds_return_error,
            .nu_x_multiplicity = 4.0,
            .equilibrium_recovery_rate = 1.0 };
  const ghl_primitive_quantities prims = { .rho = 1.0, .temperature = 1.0, .Y_e = 0.5 };
  ghl_neutrino_rate_provider_context invalid[]
        = { valid, valid, valid, valid, valid, valid, valid, valid, valid };
  invalid[0].nu_x_multiplicity = NAN;
  invalid[1].nu_x_multiplicity = 3.0;
  invalid[2].channel_mask = ~0;
  invalid[3].failure_policy = (ghl_neutrino_rate_failure_policy_t)-1;
  invalid[4].failure_policy = ghl_neutrino_rate_failure_equilibrium + 1;
  invalid[5].table_bounds_policy = (ghl_neutrino_rate_table_bounds_policy_t)-1;
  invalid[6].table_bounds_policy = ghl_neutrino_rate_table_bounds_clamp + 1;
  invalid[7].equilibrium_recovery_rate = NAN;
  invalid[8].equilibrium_recovery_rate = 0.0;
  for(size_t i = 0; i < sizeof(invalid) / sizeof(invalid[0]); ++i) {
    require_disabled_provider_failure(
          &invalid[i], NULL, &prims, ghl_error_m1_microphysics_failure, 3843 + (int)i);
  }
  require_disabled_provider_failure(
        &valid, NULL, &prims, ghl_error_used_disabled_hdf5, 3852);
  ghl_neutrino_rate_provider_context valid_with_adapter = valid;
  valid_with_adapter.medium_eos_adapter = disabled_provider_medium_adapter;
  disabled_provider_adapter_calls = 0;
  require_disabled_provider_failure(
        &valid_with_adapter, NULL, &prims, ghl_error_used_disabled_hdf5, 3905);
  require_condition(
        disabled_provider_adapter_calls == 0,
        "disabled-HDF5 provider evaluated a medium adapter", 3905);
  const ghl_primitive_quantities invalid_prims
        = { .rho = NAN, .temperature = -1.0, .Y_e = NAN };
  const ghl_eos_parameters invalid_eos = { 0 };
  require_disabled_provider_failure(
        &valid, &invalid_eos, &invalid_prims, ghl_error_used_disabled_hdf5, 3853);
  require_disabled_provider_failure(
        &invalid[0], &invalid_eos, &invalid_prims, ghl_error_m1_microphysics_failure,
        3854);

  // Each required-pointer guard precedes context checking and any diagnostic
  // mutation, including when other inputs would also be invalid.
  for(int missing = 0; missing < 3; ++missing) {
    ghl_neutrino_rate_provider_diagnostics diagnostics
          = { .failures = 7,
              .last_error = ghl_error_m1_invalid_state,
              .last_recovery = ghl_neutrino_rate_recovery_equilibrium };
    unsigned char diagnostics_before[sizeof(diagnostics)];
    memcpy(diagnostics_before, &diagnostics, sizeof(diagnostics));
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(rates);
    unsigned char rates_before[sizeof(rates)];
    memcpy(rates_before, rates, sizeof(rates));
    unsigned char cache_before[sizeof(cache)];
    memcpy(cache_before, &cache, sizeof(cache));
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                missing == 0 ? NULL : &invalid[0], &cache, &diagnostics, &invalid_eos,
                missing == 1 ? NULL : &invalid_prims, missing == 2 ? NULL : rates),
          ghl_error_m1_null_pointer, "disabled required pointer precedence", 3855);
    require_condition(
          memcmp(diagnostics_before, &diagnostics, sizeof(diagnostics)) == 0
                && memcmp(cache_before, &cache, sizeof(cache)) == 0
                && memcmp(rates_before, rates, sizeof(rates)) == 0,
          "disabled required-pointer rejection changed outputs", 3855);
  }
}

void test_disabled_backend_entrypoints(void) {
  require_error(
        ghl_m1_neutrino_rate_backend_initialize(), ghl_error_used_disabled_hdf5,
        "disabled private backend initializer", 3856);
  double T = 12.0;
  require_error(
        ghl_m1_neutrino_rate_backend_temperature_from_eps(NULL, NAN, NAN, NAN, &T),
        ghl_error_used_disabled_hdf5, "disabled private temperature lookup", 3857);
  require_condition(T == 12.0, "disabled temperature lookup changed T", 3857);
  double thermo[] = { 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
  const double thermo_before[] = { 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
  require_error(
        ghl_m1_neutrino_rate_backend_thermo_from_T(
              NULL, NAN, NAN, NAN, &thermo[0], &thermo[1], &thermo[2], &thermo[3],
              &thermo[4], &thermo[5]),
        ghl_error_used_disabled_hdf5, "disabled private thermodynamics lookup", 3858);
  require_condition(
        memcmp(thermo, thermo_before, sizeof(thermo)) == 0,
        "disabled thermodynamics lookup changed outputs", 3858);
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(rates);
  unsigned char rates_before[sizeof(rates)];
  memcpy(rates_before, rates, sizeof(rates));
  double mismatch[] = { 0.25, 0.5, 0.75 };
  const double mismatch_before[] = { 0.25, 0.5, 0.75 };
  bool valid[] = { true, false, true };
  const bool valid_before[] = { true, false, true };
  require_error(
        ghl_m1_neutrino_rate_backend_assemble(
              0, 4.0, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, rates, mismatch,
              valid),
        ghl_error_used_disabled_hdf5, "disabled private rate assembly", 3859);
  require_condition(
        memcmp(rates_before, rates, sizeof(rates)) == 0
              && memcmp(mismatch_before, mismatch, sizeof(mismatch)) == 0
              && memcmp(valid_before, valid, sizeof(valid)) == 0,
        "disabled private rate assembly changed outputs", 3859);
}

static int disabled_medium_adapter_calls;

static ghl_error_codes_t disabled_medium_adapter(
      const ghl_eos_parameters *eos,
      double rho,
      double T,
      double Ye,
      const void *context,
      ghl_nrpyleakage_medium *medium) {
  (void)eos;
  (void)rho;
  (void)T;
  (void)Ye;
  (void)context;
  (void)medium;
  ++disabled_medium_adapter_calls;
  return ghl_error_nrpyleakage_medium_invalid;
}

void test_disabled_provider_backend(void) {
  ghl_neutrino_rate_provider_context provider;
  memset(&provider, 0xa5, sizeof(provider));
  const ghl_neutrino_rate_provider_context provider_before = provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_default(&provider),
        ghl_error_used_disabled_hdf5, "disabled default-provider initializer", 3825);
  require_condition(
        memcmp(&provider, &provider_before, sizeof(provider)) == 0,
        "disabled default initializer changed its output", 3825);
  require_error(
        ghl_neutrino_rate_provider_initialize_nrpyleakage(&provider),
        ghl_error_used_disabled_hdf5, "disabled NRPyLeakage initializer", 3826);
  require_condition(
        memcmp(&provider, &provider_before, sizeof(provider)) == 0,
        "disabled NRPyLeakage initializer changed its output", 3826);

  provider = (ghl_neutrino_rate_provider_context){
    .channel_mask
    = ghl_neutrino_rate_channel_charged_current
      | ghl_neutrino_rate_channel_nucleon_scattering | ghl_neutrino_rate_channel_pair
      | ghl_neutrino_rate_channel_bremsstrahlung | ghl_neutrino_rate_channel_plasmon,
    .failure_policy = ghl_neutrino_rate_failure_return_error,
    .table_bounds_policy = ghl_neutrino_rate_table_bounds_return_error,
    .nu_x_multiplicity = 4.0,
    .equilibrium_recovery_rate = 1.0
  };
  ghl_neutrino_rate_provider_cache cache;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  const ghl_neutrino_rate_provider_cache cache_before = cache;
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(rates);
  const ghl_m1_neutrino_rates rates_before[ghl_m1_neutrino_species_count]
        = { rates[0], rates[1], rates[2] };
  const ghl_primitive_quantities prims = { .rho = 1.0, .temperature = 1.0, .Y_e = 0.5 };
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  const ghl_error_codes_t error = ghl_neutrino_rate_provider_compute_cell(
        &provider, &cache, &diagnostics, NULL, &prims, rates);
  require_error(
        error, ghl_error_used_disabled_hdf5, "disabled production compute", 3827);
  require_condition(
        memcmp(&cache, &cache_before, sizeof(cache)) == 0
              && same_rate_bundle(rates, rates_before) && diagnostics.failures == 1
              && diagnostics.last_error == error,
        "disabled production call changed cache or rates", 3827);

  provider.medium_eos_adapter = disabled_medium_adapter;
  disabled_medium_adapter_calls = 0;
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, NULL, &prims, rates),
        ghl_error_used_disabled_hdf5, "disabled production with EOS adapter", 3899);
  require_condition(
        disabled_medium_adapter_calls == 0
              && memcmp(&cache, &cache_before, sizeof(cache)) == 0
              && same_rate_bundle(rates, rates_before)
              && diagnostics.last_error == ghl_error_used_disabled_hdf5,
        "disabled provider invoked its EOS adapter or published outputs", 3899);
}
#endif

#ifndef GHL_DISABLE_HDF5
/*
 * Supply EOS callbacks that report success with invalid thermodynamic values.
 */
static ghl_error_codes_t provider_test_temperature_result(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Ye,
      const double eps,
      double *restrict T) {
  (void)eos;
  (void)rho;
  (void)Ye;
  *T = eps;
  return ghl_success;
}

static int provider_test_bad_chemical_potential;
static bool provider_test_outside_heavy_material;
static ghl_error_codes_t provider_test_thermo_result(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Ye,
      const double T,
      double *restrict muhat,
      double *restrict mu_e,
      double *restrict mu_p,
      double *restrict mu_n,
      double *restrict X_n,
      double *restrict X_p) {
  (void)eos;
  (void)rho;
  (void)Ye;
  double *const chemical_potentials[] = { muhat, mu_e, mu_p, mu_n };
  for(size_t i = 0; i < sizeof(chemical_potentials) / sizeof(chemical_potentials[0]);
      ++i) {
    *chemical_potentials[i] = (int)i == provider_test_bad_chemical_potential ? NAN : 0.0;
  }
  if(provider_test_outside_heavy_material) {
    *muhat = *mu_e = -11. * T;
  }
  *X_n = 0.5;
  *X_p = 0.5;
  return ghl_success;
}

void test_backend_opacity_options(void) {
  ghl_nrpyleakage_legacy_thermo_state thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.e-4, 0.2, 10.0, 12.0, 8.0, 18.0, 5.0, 0.7, 0.2, &thermo),
        ghl_success, "opacity option thermodynamics", 3864);
  const int mask = ghl_neutrino_rate_channel_beta_nue
                   | ghl_neutrino_rate_channel_beta_anue
                   | ghl_neutrino_rate_channel_electron_pair;
  ghl_nrpyleakage_medium medium = { 0 };
  ghl_nrpyleakage_material_rates_v1 raw;
  const ghl_nrpyleakage_composition composition = { 12., 8., .7, .2 };
  require_error(
        NRPyLeakage_compute_prepared_material_rates_v1(
              NULL, &medium, &composition, thermo.rho, thermo.Ye, thermo.T, &raw, NULL),
        ghl_success, "ordinary material opacities", 3864);
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  double mismatch[ghl_m1_neutrino_species_count];
  bool mismatch_valid[ghl_m1_neutrino_species_count];
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              &medium, true, mask, 4.0, thermo.rho, thermo.T, thermo.Ye, thermo.muhat,
              thermo.mu_e, thermo.mu_p, thermo.mu_n, thermo.X_n, thermo.X_p, rates,
              mismatch, mismatch_valid),
        ghl_success, "assemble opacities without stimulated absorption", 3864);
  for(int s = ghl_m1_neutrino_nue; s <= ghl_m1_neutrino_anue; ++s) {
    const double length = NRPyLeakage_units_geom_to_cgs_L;
    require_condition(
          rates[s].kappa_a_N_cc > 0.0 && rates[s].kappa_a_E > 0.0
                && rates[s].kappa_a_N_cc
                         == length * raw.capture[s].kappa_absorption.number
                && rates[s].kappa_a_E == length * raw.capture[s].kappa_absorption.energy,
          "unstimulated absorption must use the raw absorption opacities", 3864);
    require_condition(
          rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_pair] > 0.0,
          "disabling inverse blocking retains pair emission", 3864);
  }

  for(int bad = 0; bad < 4; ++bad) {
    require_error(
          ghl_m1_neutrino_rate_backend_assemble_with_medium(
                &medium, false, mask, 4., thermo.rho, thermo.T, thermo.Ye,
                bad == 0 ? NAN : thermo.muhat, bad == 1 ? NAN : thermo.mu_e,
                bad == 2 ? NAN : thermo.mu_p, bad == 3 ? NAN : thermo.mu_n, thermo.X_n,
                thermo.X_p, rates, NULL, mismatch_valid),
          ghl_error_m1_microphysics_failure, "nonfinite backend potential", 3864);
  }
  ghl_nrpyleakage_medium unblocked = { .disable_nucleon_blocking = true };
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              &unblocked, false, mask, 4., thermo.rho, thermo.T, thermo.Ye, thermo.muhat,
              thermo.mu_e, thermo.mu_p, thermo.mu_n, thermo.X_n, thermo.X_p, rates, NULL,
              mismatch_valid),
        ghl_success, "capture without nucleon blocking", 3864);
  require_condition(
        mismatch_valid[0] && mismatch_valid[1] && !mismatch_valid[2]
              && rates[0].kappa_a_N_cc > 0.,
        "capture selection without mismatch values", 3864);

  // At finite temperature the inverse pair channels remove neutrinos.
  for(int channel = 0; channel < 3; ++channel) {
    const ghl_nrpyleakage_medium medium = {
      .m1_inverse_annihilation = channel != 0,
      .m1_brems_blocking = channel != 1,
    };
    const unsigned int channels
          = (medium.m1_inverse_annihilation ? ghl_neutrino_rate_channel_electron_pair
                                            : 0)
            | (medium.m1_brems_blocking
                     ? ghl_neutrino_rate_channel_electron_bremsstrahlung
                     : 0);
    require_error(
          ghl_m1_neutrino_rate_backend_assemble_with_medium(
                &medium, false, channels, 4., thermo.rho, thermo.T, thermo.Ye,
                thermo.muhat, thermo.mu_e, thermo.mu_p, thermo.mu_n, thermo.X_n,
                thermo.X_p, rates, NULL, NULL),
          ghl_success, "inverse pair channels", 3864);
    for(int s = 0; s < 2; ++s) {
      require_condition(
            rates[s].block_brems == medium.m1_brems_blocking
                  && rates[s].inverse_annihilation == medium.m1_inverse_annihilation
                  && rates[s].inverse_number > 0 && rates[s].inverse_energy > 0,
            "positive inverse pair rates", 3864);
    }
  }

  // At fixed temperature and chemical potentials the plasmon rate is fixed.
  // Increasing density restores the bremsstrahlung number gain before its energy gain.
  const ghl_nrpyleakage_medium brems = { .m1_brems_blocking = true };
  const int channels = ghl_neutrino_rate_channel_electron_bremsstrahlung
                       | ghl_neutrino_rate_channel_electron_plasmon;
  ghl_m1_neutrino_rates dilute[3];
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              &brems, false, channels, 4., 1.e-80, 1.e-47, thermo.Ye, 0., 0., 0., 0.,
              thermo.X_n, thermo.X_p, dilute, NULL, NULL),
        ghl_success, "cold plasmon limit", 3864);
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              &brems, false, channels, 4., 1.e-76, 1.e-47, thermo.Ye, 0., 0., 0., 0.,
              thermo.X_n, thermo.X_p, rates, NULL, NULL),
        ghl_success, "cold plasmon and bremsstrahlung rates", 3864);
  const int br = ghl_m1_neutrino_pair_process_bremsstrahlung;
  require_condition(
        dilute[0].eta_N_pair[br] == 0. && rates[0].eta_N_pair[br] > 0.
              && rates[0].eta_E_pair[br] == 0.
              && rates[0].inverse_number > dilute[0].inverse_number
              && rates[0].inverse_energy == dilute[0].inverse_energy
              && dilute[0].inverse_energy > 0.,
        "cold bremsstrahlung adds only to number extinction", 3864);

  // At zero chemical potential the annihilation energy emissivity scales as T^9.
  // Compare the logarithmic rate with a warmer, normal double-precision rate.
  double warm_energy = 0.;
  for(int i = 0; i < 2; ++i) {
    const double T = i ? 1.e-33 : 1.e-32;
    require_error(
          ghl_m1_neutrino_rate_backend_assemble_with_medium(
                NULL, false, ghl_neutrino_rate_channel_electron_pair, 4., thermo.rho, T,
                thermo.Ye, 0., 0., 0., 0., thermo.X_n, thermo.X_p, rates, NULL, NULL),
          ghl_success, "cold annihilation rate", 3864);
    if(i == 0) {
      warm_energy = rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_pair];
    }
    else {
      const ghl_m1_neutrino_log_annihilation *log_rate = &rates[0].log_annihilation;
      const double blocked = log_rate->log_energy - log1p(exp(log_rate->log_odds[0]))
                             - log1p(exp(log_rate->log_odds[1]));
      require_condition(
            log_rate->active
                  && fabs(blocked - (log(warm_energy) - 9. * log(10.))) < 1.e-10,
            "cold annihilation energy scaling", 3864);
    }
  }

  // A dilute minority retains forward bremsstrahlung even with inverse
  // reactions disabled.
  ghl_nrpyleakage_medium emission
        = { .pair_inverse = ghl_pair_inverse_off, .m1_brems_blocking = true };
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              &emission, false, ghl_neutrino_rate_channel_electron_bremsstrahlung, 4.,
              thermo.rho, thermo.T, thermo.Ye, 710. * thermo.T, 0., thermo.mu_p,
              thermo.mu_n, thermo.X_n, thermo.X_p, rates, NULL, NULL),
        ghl_success, "dilute emission only", 3864);
  require_condition(
        rates[0].dilute_lte && rates[0].inverse_number == 0.
              && rates[0].inverse_energy == 0.
              && rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] > 0.,
        "dilute forward emission", 3864);
  require_error(
        ghl_m1_validate_neutrino_rates(rates, NULL), ghl_success, "valid dilute rates",
        3864);

  const ghl_nrpyleakage_medium fixed_vacancy = { .disable_pair_vacancy = true };
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              &fixed_vacancy, false, ghl_neutrino_rate_channel_electron_pair, 4.,
              thermo.rho, 1.e-33, thermo.Ye, 0., 0., 0., 0., thermo.X_n, thermo.X_p,
              rates, NULL, NULL),
        ghl_success, "cold emission with fixed vacancy", 3864);
  require_condition(
        rates[0].log_annihilation.active && !rates[0].log_annihilation.use_trial_vacancy,
        "cold fixed vacancy should be independent of trial density", 3864);
  if(M1_TEST_SCALED_PAIR_TAIL) {
    // At eta_nue = -725 only the antineutrino unblocking odds survive.
    // The logarithmic emission must still respond to the trial vacancy.
    require_error(
          ghl_m1_neutrino_rate_backend_assemble_with_medium(
                NULL, false, ghl_neutrino_rate_channel_electron_pair, 4., thermo.rho, .1,
                thermo.Ye, 77.5, 5., thermo.mu_p, thermo.mu_n, thermo.X_n, thermo.X_p,
                rates, NULL, NULL),
          ghl_success, "asymmetric pair vacancy", 3864);
    const ghl_m1_neutrino_log_annihilation *asymmetric = &rates[0].log_annihilation;
    require_condition(
          asymmetric->active && asymmetric->use_trial_vacancy
                && rates[0].annihilation_vacuum.unblocking[0] == 0.
                && rates[0].annihilation_vacuum.unblocking[1] > 0.
                && asymmetric->log_odds[1]
                         == log(rates[0].annihilation_vacuum.unblocking[1]),
          "antineutrino vacancy in logarithmic pair emission", 3864);
    const ghl_nrpyleakage_medium inverse = { .m1_inverse_annihilation = true };
    require_error(
          ghl_m1_neutrino_rate_backend_assemble_with_medium(
                &inverse, false, ghl_neutrino_rate_channel_electron_pair, 4., thermo.rho,
                thermo.T, thermo.Ye, 940. * thermo.T, 940. * thermo.T, thermo.mu_p,
                thermo.mu_n, thermo.X_n, thermo.X_p, rates, NULL, NULL),
          ghl_success, "logarithmic inverse annihilation", 3864);
    require_condition(
          rates[0].log_annihilation.active && rates[0].inverse_annihilation
                && rates[0].inverse_number > 0.,
          "logarithmic pair loss", 3864);
    // Equal chemical potentials give eta_nue = 0. At this electron
    // degeneracy the positron population and both pair gains round to zero.
    require_error(
          ghl_m1_neutrino_rate_backend_assemble_with_medium(
                &inverse, false, ghl_neutrino_rate_channel_electron_pair, 4., thermo.rho,
                1., thermo.Ye, 16384., 16384., thermo.mu_p, thermo.mu_n, thermo.X_n,
                thermo.X_p, rates, NULL, NULL),
          ghl_success, "annihilation without positrons", 3864);
    require_condition(
          rates[0].J_eq > 0.
                && rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_pair] == 0.
                && rates[0].inverse_number == 0. && rates[0].inverse_energy == 0.,
          "vanishing annihilation gain and loss", 3864);
    for(int veto = 0; veto < 2; ++veto) {
      ghl_nrpyleakage_medium fixed = { .disable_pair_vacancy = true };
      require_error(
            ghl_m1_neutrino_rate_backend_assemble_with_medium(
                  veto ? &fixed : NULL, false, ghl_neutrino_rate_channel_electron_pair,
                  4., thermo.rho, thermo.T, thermo.Ye, 940. * thermo.T, 940. * thermo.T,
                  thermo.mu_p, thermo.mu_n, thermo.X_n, thermo.X_p, rates, NULL, NULL),
            ghl_success, "logarithmic annihilation tail", 3864);
      require_condition(
            rates[0].log_annihilation.active
                  && rates[0].log_annihilation.use_trial_vacancy == !veto,
            "logarithmic pair vacancy selection", 3864);
    }
  }

  // Use separately assembled coherent opacity as the reference for a mixed
  // material packet. The absorption includes capture or heavy thermal pairs.
  ghl_nrpyleakage_medium targets = { .use_coherent_scattering = true,
                                     .has_X_h = true,
                                     .has_Abar = true,
                                     .has_Zbar = true,
                                     .X_h = .08,
                                     .Abar = 56.,
                                     .Zbar = 26. };
  ghl_m1_neutrino_rates coherent[ghl_m1_neutrino_species_count];
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              &targets, false, ghl_neutrino_rate_channel_coherent_targets, 4.,
              thermo.rho, thermo.T, thermo.Ye, thermo.muhat, thermo.mu_e, thermo.mu_p,
              thermo.mu_n, thermo.X_n, thermo.X_p, coherent, mismatch, mismatch_valid),
        ghl_success, "assemble point nuclei alone", 3864);
  const int mixed_mask = ghl_neutrino_rate_channel_charged_current
                         | ghl_neutrino_rate_channel_heavy_pair
                         | ghl_neutrino_rate_channel_nucleon_scattering;
  const ghl_m1_neutrino_parameters transported = { .transported_spectrum = true };
  for(int veto = 0; veto <= 1; ++veto) {
    targets.disable_nc_recoil = veto != 0;
    require_error(
          ghl_m1_neutrino_rate_backend_assemble_with_medium(
                &targets, false, mixed_mask, 4., thermo.rho, thermo.T, thermo.Ye,
                thermo.muhat, thermo.mu_e, thermo.mu_p, thermo.mu_n, thermo.X_n,
                thermo.X_p, rates, mismatch, mismatch_valid),
          ghl_success, "assemble mixed physical opacities", 3864);
    for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
      const ghl_m1_neutrino_rates *r = &rates[s];
      ghl_m1_neutrino_opacities op;
      require_error(
            ghl_m1_compute_neutrino_spectral_opacities(
                  &transported, r, 2. * r->J_eq, r->n_eq, &op),
            ghl_success, "dilate the physical scattering spectrum", 3864);
      require_condition(
            coherent[s].kappa_s > 0. && r->kappa_s > coherent[s].kappa_s
                  && r->kappa_a_N > 0. && r->kappa_a_E > 0.
                  && op.kappa_a_N == r->kappa_a_N && op.kappa_a_E == r->kappa_a_E,
            "physical absorption must keep both material coefficients", 3864);
      const double quadratic = NRPyLeakage_enable_nc_recoil_form_factors && !veto
                                     ? coherent[s].kappa_s
                                     : r->kappa_s;
      require_value_close(
            op.kappa_s, r->kappa_s + 3. * quadratic, "mixed elastic scattering", 3864);
      require_value_close(
            op.kappa_tr, r->kappa_a_E + op.kappa_s, "mixed transport sum", 3864);
    }
  }

  require_condition(
        !ghl_pair_inverse_valid(1u << 3),
        "retired density-only inverse selection must be rejected", 3864);
  medium.pair_inverse = ghl_pair_inverse_default;
  const int decay_pair_mask = ghl_neutrino_rate_channel_nucleon_decay
                              | ghl_neutrino_rate_channel_electron_pair;
  for(int decay = 0; decay < 2; ++decay) {
    medium.use_decay = decay != 0;
    require_error(
          ghl_m1_neutrino_rate_backend_assemble_with_medium(
                &medium, false, decay_pair_mask, 4.0, thermo.rho, thermo.T, thermo.Ye,
                thermo.muhat, thermo.mu_e, thermo.mu_p, thermo.mu_n, thermo.X_n,
                thermo.X_p, rates, mismatch, mismatch_valid),
          ghl_success, "decay and forward annihilation assembly", 3864);
    for(int s = ghl_m1_neutrino_nue; s <= ghl_m1_neutrino_anue; ++s) {
      require_condition(
            rates[s].pair_inverse == ghl_pair_inverse_default
                  && rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_pair] > 0.0,
            "disabling inverse annihilation must retain pair emission", 3864);
    }
    const double opacity = rates[ghl_m1_neutrino_nue].kappa_a_N_cc
                           + rates[ghl_m1_neutrino_anue].kappa_a_N_cc;
    require_condition(
          decay != 0 ? opacity > 0.0 : opacity == 0.0,
          "decay-only charged-current opacity must follow the decay switch", 3864);
  }

  // Here positron suppression rounds the forward coefficients to zero.
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              NULL, false, ghl_neutrino_rate_channel_electron_pair, 4.0, 1.e-4, .05, .5,
              570., 570., 0., 570., .5, .5, rates, mismatch, mismatch_valid),
        ghl_success, "cold pair extinction rate assembly", 3864);
  for(int s = ghl_m1_neutrino_nue; s <= ghl_m1_neutrino_anue; ++s) {
    require_condition(
          rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_pair] == 0.0
                && rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_pair] == 0.0,
          "cold forward-only annihilation coefficients", 3864);
  }
}

void test_backend_lookup_postconditions(void) {
  require_error(
        ghl_m1_neutrino_rate_backend_initialize(), ghl_success,
        "enabled private backend initializer", 3860);
  ghl_error_codes_t (*saved_temperature_lookup)(
        const ghl_eos_parameters *restrict, const double, const double, const double,
        double *restrict) = ghl_tabulated_compute_T_from_eps;
  ghl_tabulated_compute_T_from_eps = provider_test_temperature_result;
  const double invalid_temperatures[] = { NAN, 0.0, -1.0 };
  for(size_t i = 0; i < sizeof(invalid_temperatures) / sizeof(invalid_temperatures[0]);
      ++i) {
    double T = 12.0;
    require_error(
          ghl_m1_neutrino_rate_backend_temperature_from_eps(
                NULL, 1.0, 0.5, invalid_temperatures[i], &T),
          ghl_error_m1_microphysics_failure, "invalid successful EOS temperature", 3860);
    require_condition(T == 12.0, "invalid EOS temperature was published", 3860);
  }
  ghl_tabulated_compute_T_from_eps = saved_temperature_lookup;

  ghl_error_codes_t (*saved_thermo_lookup)(
        const ghl_eos_parameters *restrict, const double, const double, const double,
        double *restrict, double *restrict, double *restrict, double *restrict,
        double *restrict, double *restrict)
        = ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T;
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = provider_test_thermo_result;
  for(provider_test_bad_chemical_potential = 0; provider_test_bad_chemical_potential < 4;
      ++provider_test_bad_chemical_potential) {
    double thermo[] = { 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
    const double before[] = { 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
    require_error(
          ghl_m1_neutrino_rate_backend_thermo_from_T(
                NULL, 1.0, 0.5, 1.0, &thermo[0], &thermo[1], &thermo[2], &thermo[3],
                &thermo[4], &thermo[5]),
          ghl_error_m1_microphysics_failure, "invalid successful EOS chemical potential",
          3861);
    require_condition(
          memcmp(thermo, before, sizeof(thermo)) == 0,
          "invalid EOS chemical potential was published", 3861);
  }
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = saved_thermo_lookup;
}

void test_provider_composition_lookup_error(void) {
  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_default(&provider), ghl_success,
        "composition lookup provider initialization", 3865);
  provider.channel_mask = ghl_neutrino_rate_channel_nucleon_scattering;
  provider.medium.use_alpha_scattering = true;
  // The provider accepts the legacy density range. Composition interpolation
  // uses table_rho_max and rejects the input before reading table storage.
  double table_placeholder;
  const ghl_eos_parameters eos = {
    .eos_type = ghl_eos_tabulated,
    .table_type = ghl_eos_table_stellarcollapse,
    .rho_min = 1.e-10,
    .rho_max = 1.0,
    .table_T_min = 1.0,
    .table_T_max = 10.0,
    .table_Y_e_max = 1.0,
    .N_rho = 2,
    .N_T = 2,
    .N_Ye = 2,
    .table_all = &table_placeholder,
  };
  const ghl_primitive_quantities prims
        = { .rho = 1.e-5, .temperature = 3.0, .Y_e = 0.2 };
  ghl_error_codes_t (*saved_lookup)(
        const ghl_eos_parameters *restrict, const double, const double, const double,
        double *restrict, double *restrict, double *restrict, double *restrict,
        double *restrict, double *restrict)
        = ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T;
  provider_test_bad_chemical_potential = -1;
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = provider_test_thermo_result;
  ghl_neutrino_rate_provider_cache cache;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  const ghl_neutrino_rate_provider_cache before_cache = cache;
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(rates);
  const ghl_m1_neutrino_rates before_rates[] = { rates[0], rates[1], rates[2] };
  const ghl_error_codes_t error = ghl_neutrino_rate_provider_compute_cell(
        &provider, &cache, &diagnostics, &eos, &prims, rates);
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = saved_lookup;
  require_error(error, ghl_error_table_max_rho, "composition lookup bounds error", 3865);
  require_condition(
        memcmp(&cache, &before_cache, sizeof cache) == 0
              && same_rate_bundle(rates, before_rates) && diagnostics.failures == 1
              && diagnostics.last_error == error,
        "failed composition lookup must preserve the cache and rates", 3865);

  provider.medium.pair_inverse = (unsigned int)-1;
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, NULL, &eos, &prims, rates),
        ghl_error_m1_microphysics_failure, "unsupported inverse pair option", 3865);
  require_condition(
        memcmp(&cache, &before_cache, sizeof cache) == 0
              && same_rate_bundle(rates, before_rates),
        "invalid pair option must preserve the cache and rates", 3865);
}

void test_inelastic_material_cache(void) {
  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_default(&provider), ghl_success,
        "inelastic cache provider initialization", 3863);
  const ghl_eos_parameters eos = {
    .eos_type = ghl_eos_tabulated,
    .table_type = ghl_eos_table_stellarcollapse,
    .table_rho_min = 1.e-10,
    .table_rho_max = 1.0,
    .table_T_min = 1.0,
    .table_T_max = 10.0,
    .table_Y_e_max = 1.0,
  };
  const ghl_primitive_quantities prims
        = { .rho = 1.e-5, .temperature = 3.0, .Y_e = 0.2 };
  ghl_error_codes_t (*saved_thermo_lookup)(
        const ghl_eos_parameters *restrict, const double, const double, const double,
        double *restrict, double *restrict, double *restrict, double *restrict,
        double *restrict, double *restrict)
        = ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T;
  provider_test_bad_chemical_potential = -1;
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = provider_test_thermo_result;

  ghl_neutrino_rate_provider_cache cache;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  double J[ghl_m1_neutrino_species_count] = { 0 };
  double n_com[ghl_m1_neutrino_species_count] = { 0 };
  const ghl_m1_neutrino_species_t heavy = ghl_m1_neutrino_nux;
  require_error(
        ghl_m1_neutrino_inelastic_equilibrium_moments(
              prims.temperature, 0.0, 4.0, &n_com[heavy], &J[heavy]),
        ghl_success, "inelastic cache equilibrium moments", 3863);
  ghl_m1_neutrino_rates first[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_rates reused[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_rates fresh[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_inelastic_coefficients initial[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_inelastic_coefficients cached[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_inelastic_coefficients uncached[ghl_m1_neutrino_species_count];
  for(int missing = 0; missing < 5; ++missing) {
    require_error(
          ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
                missing == 0 ? NULL : &provider, &cache, NULL, &eos, &prims,
                missing == 1 ? NULL : J, missing == 2 ? NULL : n_com,
                missing == 3 ? NULL : first, missing == 4 ? NULL : initial),
          ghl_error_m1_null_pointer, "missing inelastic rate input or output", 3863);
  }
  require_error(
        ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
              &provider, &cache, &diagnostics, &eos, &prims, J, n_com, first, initial),
        ghl_success, "inelastic cache fill", 3863);
  J[heavy] *= 1.1;
  require_error(
        ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
              &provider, &cache, &diagnostics, &eos, &prims, J, n_com, reused, cached),
        ghl_success, "inelastic cache hit with changed energy", 3863);
  require_error(
        ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
              &provider, NULL, NULL, &eos, &prims, J, n_com, fresh, uncached),
        ghl_success, "inelastic fresh control with changed energy", 3863);
  require_condition(
        diagnostics.cache_misses == 1 && diagnostics.cache_hits == 1
              && same_rate_bundle(first, reused) && same_rate_bundle(reused, fresh),
        "changed radiation moments prevented exact material-rate reuse", 3863);
  const ghl_m1_neutrino_inelastic_coefficients cached_heavy = cached[heavy];
  const ghl_m1_neutrino_inelastic_coefficients fresh_heavy = uncached[heavy];
  require_condition(
        cached_heavy.J_eq_number == fresh_heavy.J_eq_number
              && cached_heavy.energy_relaxation == fresh_heavy.energy_relaxation
              && cached_heavy.momentum_relaxation == fresh_heavy.momentum_relaxation
              && cached_heavy.energy_source == fresh_heavy.energy_source
              && cached_heavy.temperature_ratio == fresh_heavy.temperature_ratio
              && cached_heavy.eta_number_equilibrium
                       == fresh_heavy.eta_number_equilibrium
              && cached_heavy.momentum_bound_applied
                       == fresh_heavy.momentum_bound_applied
              && cached_heavy.energy_source < 0.0
              && cached_heavy.energy_source < initial[heavy].energy_source,
        "reused material rates changed or froze trial-dependent coefficients", 3863);
  for(int s = ghl_m1_neutrino_nue; s <= ghl_m1_neutrino_anue; ++s) {
    require_condition(
          cached[s].energy_relaxation == 0.0 && cached[s].momentum_relaxation == 0.0
                && cached[s].energy_source == 0.0,
          "heavy inelastic channel affected an electron flavor", 3863);
  }

  const int electron_flags[] = {
    ghl_neutrino_rate_channel_nue_inelastic_scattering,
    ghl_neutrino_rate_channel_anue_inelastic_scattering,
  };
  for(int s = ghl_m1_neutrino_nue; s <= ghl_m1_neutrino_anue; ++s) {
    require_error(
          ghl_m1_neutrino_inelastic_equilibrium_moments(
                prims.temperature, 0.0, 1.0, &n_com[s], &J[s]),
          ghl_success, "electron inelastic equilibrium moments", 3863);
    J[s] *= 1.1;
  }
  for(unsigned enabled = 0; enabled < sizeof(electron_flags) / sizeof(electron_flags[0]);
      ++enabled) {
    ghl_neutrino_rate_provider_context electron_provider = provider;
    electron_provider.channel_mask = electron_flags[enabled];
    require_error(
          ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
                &electron_provider, &cache, &diagnostics, &eos, &prims, J, n_com, reused,
                cached),
          ghl_success, "single electron inelastic channel", 3863);
    for(unsigned s = 0; s < ghl_m1_neutrino_species_count; ++s) {
      require_condition(
            reused[s].inelastic_scattering == (s == enabled)
                  && (cached[s].energy_source < 0.0) == (s == enabled)
                  && (cached[s].momentum_relaxation > 0.0) == (s == enabled),
            "provider activated an unexpected species", 3863);
    }
  }
  provider.channel_mask |= ghl_neutrino_rate_channel_electron_inelastic_scattering;
  require_error(
        ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
              &provider, &cache, &diagnostics, &eos, &prims, J, n_com, first, initial),
        ghl_success, "all inelastic channels", 3863);
  J[ghl_m1_neutrino_nue] *= 1.1;
  require_error(
        ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
              &provider, &cache, &diagnostics, &eos, &prims, J, n_com, reused, cached),
        ghl_success, "all inelastic channels with cached material", 3863);
  require_condition(
        diagnostics.cache_misses == 4 && diagnostics.cache_hits == 2
              && cached[ghl_m1_neutrino_nue].energy_source
                       < initial[ghl_m1_neutrino_nue].energy_source
              && cached[ghl_m1_neutrino_anue].energy_source
                       == initial[ghl_m1_neutrino_anue].energy_source,
        "reused electron material rates froze the wrong moments", 3863);

  // A bad radiation moment must not overwrite the material data or the
  // coefficients already computed for another flavor.
  for(unsigned s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    memcpy(fresh, reused, sizeof fresh);
    memcpy(uncached, cached, sizeof uncached);
    const double saved_number = n_com[s];
    n_com[s] = -1.0;
    require_error(
          ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
                &provider, &cache, NULL, &eos, &prims, J, n_com, fresh, uncached),
          ghl_error_m1_invalid_state, "inelastic radiation failure", 3863);
    require_condition(
          !memcmp(fresh, reused, sizeof fresh)
                && !memcmp(uncached, cached, sizeof uncached),
          "radiation failure published a partial inelastic packet", 3863);
    n_com[s] = saved_number;
  }

  // Finite thermodynamics can put the material below the scattering
  // table. The omission policy must agree with disabling that channel.
  provider_test_outside_heavy_material = true;
  provider.channel_mask &= ~ghl_neutrino_rate_channel_electron_inelastic_scattering;
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, NULL, &diagnostics, &eos, &prims, reused),
        ghl_success, "heavy scattering outside the material table", 3863);
  require_condition(
        diagnostics.heavy_inelastic_omitted && !reused[heavy].inelastic_scattering
              && !(diagnostics.active_channel_mask
                   & ghl_neutrino_rate_channel_inelastic_scattering),
        "omitted heavy scattering remained active", 3863);
  provider.channel_mask &= ~ghl_neutrino_rate_channel_inelastic_scattering;
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, NULL, NULL, &eos, &prims, fresh),
        ghl_success, "heavy scattering disabled control", 3863);
  require_condition(
        same_rate_bundle(reused, fresh), "omission changed other rates", 3863);
  provider_test_outside_heavy_material = false;
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = saved_thermo_lookup;
}

#endif
