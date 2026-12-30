#include "ghl_nrpyleakage_legacy_rates.h"
#include "ghl_nrpyleakage_material.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <string.h>
#include <unistd.h>

#include "m1_provider_checks.h"

#ifndef GHL_DISABLE_HDF5
void test_production_provider_context_validation(
      const ghl_neutrino_rate_provider_context *restrict baseline,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims) {
  static const char *const labels[] = { "production multiplicity",
                                        "production unknown channel mask",
                                        "production failure policy below enum",
                                        "production failure policy above enum",
                                        "production table bounds policy below enum",
                                        "production table bounds policy above enum",
                                        "production recovery rate zero",
                                        "production recovery rate NaN",
                                        "production NULL EOS",
                                        "production hybrid EOS",
                                        "production unknown table family" };
  for(int variant = 0; variant < (int)(sizeof(labels) / sizeof(labels[0])); ++variant) {
    ghl_neutrino_rate_provider_context provider = *baseline;
    ghl_eos_parameters bad_eos = *eos;
    const ghl_eos_parameters *eos_argument = &bad_eos;
    switch(variant) {
      case 0:
        provider.nu_x_multiplicity = 3.0;
        break;
      case 1:
        provider.channel_mask |= 1 << 20;
        break;
      case 2:
        provider.failure_policy = (ghl_neutrino_rate_failure_policy_t)-1;
        break;
      case 3:
        provider.failure_policy = (ghl_neutrino_rate_failure_policy_t)3;
        break;
      case 4:
        provider.table_bounds_policy = (ghl_neutrino_rate_table_bounds_policy_t)-1;
        break;
      case 5:
        provider.table_bounds_policy = (ghl_neutrino_rate_table_bounds_policy_t)2;
        break;
      case 6:
        provider.equilibrium_recovery_rate = 0.0;
        break;
      case 7:
        provider.equilibrium_recovery_rate = NAN;
        break;
      case 8:
        eos_argument = NULL;
        break;
      case 9:
        bad_eos.eos_type = ghl_eos_hybrid;
        break;
      case 10:
        bad_eos.table_type = ghl_eos_table_unknown;
        break;
      default:
        provider_test_error("Unknown production provider context variant");
    }
    ghl_neutrino_rate_provider_cache cache;
    ghl_neutrino_rate_provider_cache_initialize(&cache);
    const ghl_neutrino_rate_provider_cache cache_before = cache;
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(rates);
    const ghl_m1_neutrino_rates rates_before[ghl_m1_neutrino_species_count]
          = { rates[0], rates[1], rates[2] };
    ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
    const ghl_error_codes_t error = ghl_neutrino_rate_provider_compute_cell(
          &provider, &cache, &diagnostics, eos_argument, prims, rates);
    require_error(
          error, ghl_error_m1_microphysics_failure, labels[variant], 3060 + variant);
    require_condition(
          memcmp(&cache, &cache_before, sizeof(cache)) == 0
                && same_rate_bundle(rates, rates_before) && diagnostics.failures == 1
                && diagnostics.last_error == error,
          "production context rejection changed transactional outputs", 3060 + variant);
  }
}

void test_production_recovery_publication_overflow(void) {
  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_default(&provider), ghl_success,
        "overflow recovery provider initialization", 3862);
  provider.channel_mask = ghl_neutrino_rate_channel_pair;
  provider.failure_policy = ghl_neutrino_rate_failure_equilibrium;
  ghl_eos_parameters eos = { 0 };
  eos.eos_type = ghl_eos_tabulated;
  eos.table_type = ghl_eos_table_stellarcollapse;
  eos.table_rho_min = 1.e-301;
  eos.table_rho_max = 1.0;
  eos.table_T_min = 1.e-120;
  eos.table_T_max = 1.e61;
  eos.table_Y_e_max = 1.0;
  const ghl_primitive_quantities prims
        = { .rho = 1.e-300, .temperature = 1.e60, .Y_e = 0.5 };
  const double recovery_rates[] = { 1.0, DBL_MAX };
  for(size_t i = 0; i < sizeof(recovery_rates) / sizeof(recovery_rates[0]); ++i) {
    provider.equilibrium_recovery_rate = recovery_rates[i];
    // Supply thermodynamic values directly from the cache,
    // independently of table interpolation, while rate assembly is real.
    ghl_neutrino_rate_provider_cache cache = { 0 };
    cache.thermo_valid = true;
    cache.thermo_rho = prims.rho;
    cache.thermo_T = prims.temperature;
    cache.thermo_Ye = prims.Y_e;
    cache.X_n = 1.0;
    cache.provider_snapshot = provider;
    cache.eos_snapshot = &eos;
    unsigned char cache_before[sizeof(cache)];
    memcpy(cache_before, &cache, sizeof(cache));
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(rates);
    unsigned char rates_before[sizeof(rates)];
    memcpy(rates_before, rates, sizeof(rates));
    ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &cache, &diagnostics, &eos, &prims, rates),
          ghl_error_m1_microphysics_failure, "pair failure with equilibrium recovery",
          3862);
    require_condition(
          memcmp(cache_before, &cache, sizeof(cache)) == 0 && diagnostics.failures == 1
                && diagnostics.last_error == ghl_error_m1_microphysics_failure,
          "failed primary assembly committed a cache record", 3862);
    if(i == 0) {
      validate_rate_bundle(rates, 3862);
      require_condition(
            diagnostics.last_recovery == ghl_neutrino_rate_recovery_equilibrium
                  && diagnostics.equilibrium_recoveries == 1,
            "representable equilibrium recovery was not published", 3862);
    }
    else {
      require_condition(
            memcmp(rates_before, rates, sizeof(rates)) == 0
                  && diagnostics.last_recovery == ghl_neutrino_rate_recovery_none
                  && diagnostics.equilibrium_recoveries == 0,
            "overflowed equilibrium recovery published rates or recovery status", 3862);
    }
  }
}

void test_production_recovery_validation_failures(void) {
  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_default(&provider), ghl_success,
        "validation recovery provider initialization", 3863);
  provider.channel_mask = 0;
  provider.failure_policy = ghl_neutrino_rate_failure_transparent;
  ghl_eos_parameters eos = { 0 };
  eos.eos_type = ghl_eos_tabulated;
  eos.table_type = ghl_eos_table_stellarcollapse;
  eos.table_rho_min = 1.e-301;
  eos.table_rho_max = 1.0;
  eos.table_T_min = 1.e-120;
  eos.table_T_max = 2.0;
  eos.table_Y_e_max = 1.0;
  const int saved_rounding = fegetround();
  // Tiny T rejects the mask-zero recovery assembly itself. With ordinary T
  // and upward rounding, real assembly succeeds but the rate validator
  // rejects the unsupported rounding mode, including its recovery target.
  const double temperatures[] = { 1.e-110, 1.0 };
  for(size_t i = 0; i < sizeof(temperatures) / sizeof(temperatures[0]); ++i) {
    const ghl_primitive_quantities prims
          = { .rho = 1.e-300, .temperature = temperatures[i], .Y_e = 0.5 };
    ghl_neutrino_rate_provider_cache cache = { 0 };
    cache.thermo_valid = true;
    cache.thermo_rho = prims.rho;
    cache.thermo_T = prims.temperature;
    cache.thermo_Ye = prims.Y_e;
    cache.X_n = 1.0;
    cache.provider_snapshot = provider;
    cache.eos_snapshot = &eos;
    unsigned char cache_before[sizeof(cache)];
    memcpy(cache_before, &cache, sizeof(cache));
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(rates);
    unsigned char rates_before[sizeof(rates)];
    memcpy(rates_before, rates, sizeof(rates));
    ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
    require_condition(
          fesetround(i == 0 ? FE_TONEAREST : FE_UPWARD) == 0,
          "could not select provider validation rounding mode", 3863);
    const ghl_error_codes_t error = ghl_neutrino_rate_provider_compute_cell(
          &provider, &cache, &diagnostics, &eos, &prims, rates);
    require_condition(
          fesetround(saved_rounding) == 0, "could not restore provider rounding mode",
          3863);
    require_error(
          error, ghl_error_m1_microphysics_failure,
          "recovery assembly or candidate validation failure", 3863);
    require_condition(
          memcmp(cache_before, &cache, sizeof(cache)) == 0
                && memcmp(rates_before, rates, sizeof(rates)) == 0
                && diagnostics.failures == 1 && diagnostics.last_error == error
                && diagnostics.last_recovery == ghl_neutrino_rate_recovery_none
                && diagnostics.transparent_recoveries == 0,
          "failed recovery validation published rates, cache or status", 3863);
  }
}

/*
 * Check cached and newly computed rates in the same way, so
 * a rounding mode the validator rejects cannot be bypassed by a warm cache.
 */
void test_production_cache_hit_rounding_validation(void) {
  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_default(&provider), ghl_success,
        "cache-hit rounding provider initialization", 3864);
  provider.channel_mask = 0;
  ghl_eos_parameters eos = { 0 };
  eos.eos_type = ghl_eos_tabulated;
  eos.table_type = ghl_eos_table_stellarcollapse;
  eos.table_rho_min = 1.e-301;
  eos.table_rho_max = 1.0;
  eos.table_T_min = 1.e-120;
  eos.table_T_max = 2.0;
  eos.table_Y_e_max = 1.0;
  const ghl_primitive_quantities prims
        = { .rho = 1.e-300, .temperature = 1.0, .Y_e = 0.5 };
  ghl_neutrino_rate_provider_cache cache = { 0 };
  cache.thermo_valid = true;
  cache.thermo_rho = prims.rho;
  cache.thermo_T = prims.temperature;
  cache.thermo_Ye = prims.Y_e;
  cache.X_n = 1.0;
  cache.provider_snapshot = provider;
  cache.eos_snapshot = &eos;

  ghl_m1_neutrino_rates warm_rates[ghl_m1_neutrino_species_count];
  ghl_neutrino_rate_provider_diagnostics warm_diagnostics = { 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &warm_diagnostics, &eos, &prims, warm_rates),
        ghl_success, "cache warm-up", 3864);
  require_condition(
        cache.rates_valid && warm_diagnostics.cache_misses == 1
              && warm_diagnostics.cache_hits == 0,
        "warm-up did not populate the rate cache", 3864);

  // The same key now hits the cache, but the unsupported rounding mode must
  // still be rejected without changing the output.
  const int saved_rounding = fegetround();
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(rates);
  unsigned char rates_before[sizeof(rates)];
  memcpy(rates_before, rates, sizeof(rates));
  unsigned char cache_before[sizeof(cache)];
  memcpy(cache_before, &cache, sizeof(cache));
  ghl_neutrino_rate_provider_diagnostics rejected_diagnostics = { 0 };
  require_condition(
        fesetround(FE_UPWARD) == 0, "could not select upward rounding", 3864);
  const ghl_error_codes_t rejected = ghl_neutrino_rate_provider_compute_cell(
        &provider, &cache, &rejected_diagnostics, &eos, &prims, rates);
  require_condition(
        fesetround(saved_rounding) == 0, "could not restore rounding mode", 3864);
  require_error(
        rejected, ghl_error_m1_microphysics_failure, "cached call under upward rounding",
        3864);
  require_condition(
        memcmp(cache_before, &cache, sizeof(cache)) == 0
              && memcmp(rates_before, rates, sizeof(rates)) == 0
              && rejected_diagnostics.failures == 1
              && rejected_diagnostics.last_error == rejected,
        "rejected cache hit published rates or changed the cache", 3864);

  // The rejected hit leaves the cache usable under the supported mode.
  ghl_neutrino_rate_provider_diagnostics hit_diagnostics = { 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &hit_diagnostics, &eos, &prims, rates),
        ghl_success, "cached call under nearest rounding", 3864);
  require_condition(
        hit_diagnostics.cache_hits == 1 && hit_diagnostics.cache_misses == 0
              && same_rate_bundle(rates, warm_rates),
        "cache hit did not reproduce the warm-up bundle", 3864);
}

void test_production_conversion_boundaries(void) {
  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_nrpyleakage(&provider), ghl_success,
        "conversion provider initialization", 3820);
  provider.channel_mask = 0;
  ghl_eos_parameters eos = { 0 };
  eos.eos_type = ghl_eos_tabulated;
  eos.table_type = ghl_eos_table_stellarcollapse;
  eos.table_rho_min = 1.e-301;
  eos.table_rho_max = 1.;
  eos.table_T_min = 1.e-120;
  eos.table_T_max = 1.e61;
  eos.table_Y_e_min = 0.;
  eos.table_Y_e_max = 1.;
  const double temperatures[] = { 1.e-110, 1.e-80, 8., 1.e60, 1.e-70 };
  for(size_t i = 0; i < sizeof(temperatures) / sizeof(temperatures[0]); ++i) {
    ghl_primitive_quantities prims = { 0 };
    prims.rho = 1.e-300;
    prims.temperature = temperatures[i];
    prims.Y_e = 0.5;
    ghl_neutrino_rate_provider_cache cache = { 0 };
    cache.thermo_valid = true;
    cache.thermo_rho = prims.rho;
    cache.thermo_T = prims.temperature;
    cache.thermo_Ye = prims.Y_e;
    cache.X_n = 1.;
    cache.X_p = 0.;
    cache.provider_snapshot = provider;
    cache.eos_snapshot = &eos;
    // Public cached thermodynamics are validated again at the raw boundary.
    if(i == 2) {
      cache.mu_e = NAN;
    }
    if(i == 3) {
      cache.mu_e = 700.0 * prims.temperature;
    }
    const ghl_neutrino_rate_provider_cache before = cache;
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(rates);
    ghl_m1_neutrino_rates unchanged[ghl_m1_neutrino_species_count];
    memcpy(unchanged, rates, sizeof(rates));
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &cache, NULL, &eos, &prims, rates),
          i < 3 ? ghl_error_m1_microphysics_failure : ghl_success,
          "converted equilibrium representability", 3821 + (int)i);
    if(i < 3) {
      require_condition(
            memcmp(&cache, &before, sizeof(cache)) == 0
                  && same_rate_bundle(rates, unchanged),
            "conversion failure changed outputs", 3821 + (int)i);
    }
    else {
      validate_rate_bundle(rates, 3821 + (int)i);
      for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
        require_condition(
              rates[species].n_eq > 0.0 && rates[species].J_eq > 0.0
                    && isfinite(rates[species].mean_energy)
                    && rates[species].mean_energy > 0.0,
              "extreme equilibrium moment is not representable", 3821 + (int)i);
      }
    }
  }
}

static void test_production_equilibrium_moments(
      const ghl_neutrino_rate_provider_context *restrict provider) {
  // Keep this test independent of the optional table's temperature
  // range. Store valid thermodynamic values in the cache so
  // compute_cell calculates the rates without interpolating the EOS.
  static const double temperatures[] = { 0.1, 0.3, 0.4, 1.0 };
  const double rho = 1.0;
  const double Ye = 0.5;
  ghl_eos_parameters eos = { 0 };
  eos.eos_type = ghl_eos_tabulated;
  eos.table_type = ghl_eos_table_stellarcollapse;
  eos.table_rho_min = 0.5;
  eos.table_rho_max = 2.0;
  eos.table_T_min = 0.05;
  eos.table_T_max = 2.0;
  eos.table_Y_e_min = 0.25;
  eos.table_Y_e_max = 0.75;

  const double L0 = NRPyLeakage_units_geom_to_cgs_L;
  const double E0
        = NRPyLeakage_units_geom_to_cgs_M * NRPyLeakage_c_light * NRPyLeakage_c_light;
  const double volume = L0 * L0 * L0;
  const double time = NRPyLeakage_units_geom_to_cgs_T;
  const double energy_density_conversion = 1.602176634e-6 * volume / E0;
  const double number_emissivity_conversion = volume * time;
  const double energy_emissivity_conversion = 1.602176634e-6 * volume * time / E0;

  ghl_m1_parameters m1_params = { 0 };
  require_error(
        ghl_m1_initialize(
              1.0e-10, 1.0e-30, 1.0e-8, 1.0e-6, 1.0e-12, 20, 1.0e-10, &m1_params),
        ghl_success, "equilibrium-source M1 initialization", 3050);
  ghl_metric_quantities metric = { 0 };
  metric.lapse = 1.0;
  metric.lapseinv = 1.0;
  metric.lapseinv2 = 1.0;
  metric.detgamma = 1.0;
  metric.sqrt_detgamma = 1.0;
  for(int i = 0; i < 3; ++i) {
    metric.gammaDD[i][i] = 1.0;
    metric.gammaUU[i][i] = 1.0;
  }
  ghl_m1_neutrino_parameters nu_params = { 0 };

  for(size_t temperature_index = 0;
      temperature_index < sizeof(temperatures) / sizeof(temperatures[0]);
      ++temperature_index) {
    const double T = temperatures[temperature_index];
    const int case_index = 3051 + (int)temperature_index;
    ghl_primitive_quantities prims = { 0 };
    prims.rho = rho;
    prims.temperature = T;
    prims.Y_e = Ye;
    prims.eps = 1.0;

    ghl_nrpyleakage_legacy_thermo_state thermo;
    require_error(
          NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
                rho, Ye, T, 0.0, 0.0, 0.0, 0.0, 0.5, 0.5, &thermo),
          ghl_success, "equilibrium fixture thermodynamic state", case_index);
    const double eta[ghl_nrpyleakage_legacy_species_count] = { 0.0, 0.0, 0.0 };
    ghl_nrpyleakage_legacy_raw_rates raw;
    require_error(
          NRPyLeakage_compute_legacy_raw_rates_from_thermo(&thermo, eta, &raw),
          ghl_success, "independent equilibrium raw rates", case_index);

    ghl_neutrino_rate_provider_cache cache;
    ghl_neutrino_rate_provider_cache_initialize(&cache);
    cache.thermo_valid = true;
    cache.thermo_rho = rho;
    cache.thermo_T = T;
    cache.thermo_Ye = Ye;
    cache.muhat = 0.0;
    cache.mu_e = 0.0;
    cache.mu_p = 0.0;
    cache.mu_n = 0.0;
    cache.X_n = 0.5;
    cache.X_p = 0.5;
    cache.provider_snapshot = *provider;
    cache.eos_snapshot = &eos;
    ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                provider, &cache, &diagnostics, &eos, &prims, rates),
          ghl_success, "seeded-cache production provider call", case_index);
    validate_rate_bundle(rates, case_index);
    require_condition(
          diagnostics.cache_misses == 1 && diagnostics.cache_hits == 0
                && cache.thermo_valid && cache.rates_valid,
          "equilibrium fixture did not preserve its seeded thermodynamics", case_index);
    const int nux = ghl_m1_neutrino_nux;
    const double expected_n
          = provider->nu_x_multiplicity * raw.species[nux].n_eq_cgs * volume;
    const double expected_J = provider->nu_x_multiplicity * raw.species[nux].J_eq_mev_cgs
                              * energy_density_conversion;
    const double expected_mean = expected_J / expected_n;
    const double expected_eta_N
          = provider->nu_x_multiplicity
            * (raw.species[nux].eta_N_brems_cgs + raw.species[nux].eta_N_pair_cgs
               + raw.species[nux].eta_N_plasmon_cgs)
            * number_emissivity_conversion;
    const double expected_eta_E
          = provider->nu_x_multiplicity
            * (raw.species[nux].eta_E_brems_mev_cgs + raw.species[nux].eta_E_pair_mev_cgs
               + raw.species[nux].eta_E_plasmon_mev_cgs)
            * energy_emissivity_conversion;
    const double physical_mean_energy_mev = rates[nux].mean_energy * E0 / 1.602176634e-6;
    const bool below_physical_threshold = T <= 0.3;
    require_condition(
          (below_physical_threshold ? raw.species[nux].mean_energy_mev < 1.0
                                    : raw.species[nux].mean_energy_mev > 1.0)
                && provider_values_close(rates[nux].n_eq, expected_n)
                && provider_values_close(rates[nux].J_eq, expected_J)
                && provider_values_close(rates[nux].mean_energy, expected_mean),
          "production provider changed the independent raw FD moments", case_index);
    require_condition(
          isfinite(expected_eta_N) && expected_eta_N > 0.0 && isfinite(expected_eta_E)
                && expected_eta_E > 0.0,
          "independent production emissivity is not positive", case_index);
    require_condition(
          provider_values_close(
                physical_mean_energy_mev, raw.species[nux].mean_energy_mev),
          "production mean energy did not cross the physical 1-MeV threshold",
          case_index);
    if(T > 0.3) {
      require_condition(
            physical_mean_energy_mev > 1.0,
            "production mean energy was clipped at 1 MeV", case_index);
    }

    // Construct the source state from the independent raw FD targets.  The
    // calculated rates enter only as fixed inputs to the source calculation and
    // for checking the relative source residual.
    ghl_m1_neutrino_state state
          = { .N = expected_n, .E = expected_J, .F = { 0.0, 0.0, 0.0 } };
    ghl_m1_sources sources = { 0 };
    double N_source = NAN;
    require_error(
          ghl_m1_compute_neutrino_interaction_sources(
                &m1_params, &nu_params, &metric, &prims, &state, &rates[nux], &sources,
                &N_source),
          ghl_success, "production equilibrium interaction source", case_index);
    const double source_tolerance = 1.0e-12;
    require_condition(
          fabs(sources.S_E) <= source_tolerance * fmax(expected_eta_E, DBL_MIN)
                && fabs(N_source) <= source_tolerance * fmax(expected_eta_N, DBL_MIN),
          "physical equilibrium produced a nonzero relative source", case_index);
    for(int i = 0; i < 3; ++i) {
      require_condition(
            fabs(sources.S[i]) <= source_tolerance * fmax(expected_eta_E, DBL_MIN),
            "physical equilibrium produced a momentum source", case_index);
    }
  }
}

static void test_production_zero_mask_cold_table(void) {
  const char *table_path = create_provider_fixture(true, false);
  require_condition(
        table_path != NULL, "could not create cold degenerate provider fixture", 3129);

  ghl_eos_parameters eos = { 0 };
  require_error(
        initialize_provider_eos(table_path, 0.1, &eos), ghl_success,
        "cold degenerate EOS fixture initialization", 3129);
  require_condition(
        provider_values_close(eos.table_T_min, 0.05),
        "cold degenerate fixture does not begin at 0.05 MeV", 3129);

  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_nrpyleakage(&provider), ghl_success,
        "cold table production provider initialization", 3129);
  provider.channel_mask = 0;
  ghl_primitive_quantities prims = { 0 };
  prims.rho = sqrt(eos.table_rho_min * eos.table_rho_max);
  prims.temperature = 0.05;
  prims.Y_e = 0.5;
  prims.eps = 1.0;

  ghl_neutrino_rate_provider_cache cache;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(rates);
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &eos, &prims, rates),
        ghl_success, "cold degenerate zero-mask EOS-backed provider call", 3129);
  validate_rate_bundle(rates, 3129);
  require_condition(
        cache.thermo_valid && cache.rates_valid
              && provider_values_close(cache.mu_e, 40.0)
              && provider_values_close(cache.muhat, 40.0),
        "cold provider fixture did not reproduce mu_e=muhat=40 MeV", 3129);
  require_condition(
        diagnostics.active_channel_mask == 0
              && !diagnostics.beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_nue]
              && !diagnostics.beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_anue]
              && !diagnostics.beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_nux]
              && isfinite(
                    diagnostics.beta_kirchhoff_relative_mismatch[ghl_m1_neutrino_nue])
              && isfinite(
                    diagnostics.beta_kirchhoff_relative_mismatch[ghl_m1_neutrino_anue]),
        "disabled captures must not advertise measured beta diagnostics", 3129);
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    require_condition(
          isfinite(rates[species].n_eq) && rates[species].n_eq > 0.0
                && isfinite(rates[species].J_eq) && rates[species].J_eq > 0.0
                && isfinite(rates[species].mean_energy)
                && rates[species].mean_energy > 0.0,
          "zero-mask production equilibrium targets are invalid", 3129);
    require_condition(
          rates[species].eta_N == 0.0 && rates[species].eta_E == 0.0
                && rates[species].kappa_a_N == 0.0 && rates[species].kappa_a_E == 0.0
                && rates[species].kappa_a_N_cc == 0.0 && rates[species].kappa_s == 0.0
                && rates[species].kappa_tr == 0.0 && rates[species].eta_N_cc == 0.0,
          "zero-mask production call published a channel rate", 3129);
    for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
      require_condition(
            rates[species].eta_N_pair[process] == 0.0
                  && rates[species].eta_E_pair[process] == 0.0,
            "zero-mask production call published a pair-process rate", 3129);
    }
  }

  cleanup_provider_fixture();
}

static void test_production_recovery_from_generated_table(void) {
  const char *table_path = create_provider_fixture(false, true);
  require_condition(
        table_path != NULL, "could not create high-temperature recovery fixture", 3130);
  ghl_eos_parameters eos = { 0 };
  require_error(
        initialize_provider_eos(table_path, 1.5e39, &eos), ghl_success,
        "high-temperature recovery EOS initialization", 3130);

  ghl_primitive_quantities prims = { 0 };
  prims.rho = sqrt(eos.table_rho_min * eos.table_rho_max);
  prims.temperature = sqrt(eos.table_T_min * eos.table_T_max);
  prims.Y_e = 0.5 * (eos.table_Y_e_min + eos.table_Y_e_max);
  prims.eps = 1.0;

  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_nrpyleakage(&provider), ghl_success,
        "generated-table recovery provider initialization", 3130);
  provider.channel_mask = 0;
  ghl_neutrino_rate_provider_cache target_cache;
  ghl_neutrino_rate_provider_cache_initialize(&target_cache);
  ghl_m1_neutrino_rates physical_targets[ghl_m1_neutrino_species_count];
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &target_cache, NULL, &eos, &prims, physical_targets),
        ghl_success, "mask-zero generated-table physical targets", 3130);
  validate_rate_bundle(physical_targets, 3130);
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    require_condition(
          physical_targets[species].n_eq > 0.0 && physical_targets[species].J_eq > 0.0,
          "generated-table physical recovery targets are not positive", 3130);
  }

  // Recovery returns rates even when diagnostics are omitted.
  {
    ghl_m1_neutrino_rates silent_recovery[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(silent_recovery);
    ghl_neutrino_rate_provider_context silent_provider = provider;
    silent_provider.channel_mask = ghl_neutrino_rate_channel_pair;
    silent_provider.failure_policy = ghl_neutrino_rate_failure_transparent;
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &silent_provider, NULL, NULL, &eos, &prims, silent_recovery),
          ghl_error_m1_microphysics_failure,
          "generated-table recovery without diagnostics", 3134);
    validate_rate_bundle(silent_recovery, 3134);
  }

  static const struct {
    ghl_neutrino_rate_failure_policy_t policy;
    int channels;
    bool decay;
  } cases[] = {
    { ghl_neutrino_rate_failure_transparent, ghl_neutrino_rate_channel_pair, false },
    { ghl_neutrino_rate_failure_equilibrium, ghl_neutrino_rate_channel_pair, false },
    { ghl_neutrino_rate_failure_equilibrium,
      ghl_neutrino_rate_channel_pair | ghl_neutrino_rate_channel_charged_current,
      false },
    { ghl_neutrino_rate_failure_equilibrium,
      ghl_neutrino_rate_channel_pair | ghl_neutrino_rate_channel_nucleon_decay, true },
  };
  for(size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
    provider.channel_mask = cases[i].channels;
    provider.failure_policy = cases[i].policy;
    provider.medium.use_decay = cases[i].decay;
    const bool transparent
          = provider.failure_policy == ghl_neutrino_rate_failure_transparent;
    const bool charged_current
          = cases[i].decay
            || (provider.channel_mask & ghl_neutrino_rate_channel_charged_current) != 0;
    ghl_neutrino_rate_provider_cache cache;
    ghl_neutrino_rate_provider_cache_initialize(&cache);
    const ghl_neutrino_rate_provider_cache cache_before = cache;
    ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
    ghl_m1_neutrino_rates recovered[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(recovered);
    const ghl_error_codes_t error = ghl_neutrino_rate_provider_compute_cell(
          &provider, &cache, &diagnostics, &eos, &prims, recovered);
    const int case_index = 3131 + (int)i;
    require_error(
          error, ghl_error_m1_microphysics_failure,
          "kernel failure with generated-table recovery", case_index);
    validate_rate_bundle(recovered, case_index);
    require_condition(
          memcmp(&cache, &cache_before, sizeof(cache)) == 0 && diagnostics.failures == 1
                && diagnostics.last_error == error
                && diagnostics.last_recovery
                         == (transparent ? ghl_neutrino_rate_recovery_transparent
                                         : ghl_neutrino_rate_recovery_equilibrium),
          "generated-table recovery changed cache or error metadata", case_index);
    if(transparent) {
      require_condition(
            diagnostics.transparent_recoveries == 1
                  && diagnostics.equilibrium_recoveries == 0,
            "transparent generated-table recovery was not counted", case_index);
    }
    else {
      require_condition(
            diagnostics.transparent_recoveries == 0
                  && diagnostics.equilibrium_recoveries == 1,
            "equilibrium generated-table recovery was not counted", case_index);
    }
    for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
      require_condition(
            recovered[species].n_eq == physical_targets[species].n_eq
                  && recovered[species].J_eq == physical_targets[species].J_eq
                  && recovered[species].mean_energy
                           == physical_targets[species].mean_energy,
            "generated-table recovery changed physical equilibrium moments", case_index);
      const bool electron = species != ghl_m1_neutrino_nux;
      if(transparent || (electron && !charged_current)) {
        require_condition(
              recovered[species].kappa_a_N == 0.0 && recovered[species].kappa_a_E == 0.0
                    && recovered[species].kappa_s == 0.0
                    && recovered[species].eta_N == 0.0 && recovered[species].eta_E == 0.0
                    && recovered[species].kappa_a_N_cc == 0.0
                    && recovered[species].eta_N_cc == 0.0,
              "generated-table recovery enabled a masked interaction", case_index);
      }
      else {
        require_condition(
              recovered[species].kappa_a_N == provider.equilibrium_recovery_rate
                    && recovered[species].kappa_a_E == provider.equilibrium_recovery_rate
                    && recovered[species].eta_N
                             == provider.equilibrium_recovery_rate
                                      * physical_targets[species].n_eq
                    && recovered[species].eta_E
                             == provider.equilibrium_recovery_rate
                                      * physical_targets[species].J_eq
                    && recovered[species].kappa_a_N_cc
                             == (electron ? recovered[species].kappa_a_N : 0.0)
                    && recovered[species].eta_N_cc
                             == (electron ? recovered[species].eta_N : 0.0),
              "equilibrium generated-table recovery lost its physical targets",
              case_index);
      }
    }
  }
  cleanup_provider_fixture();
}

static void test_production_representability_transaction(
      const ghl_neutrino_rate_provider_context *restrict provider) {
  // Bypass EOS interpolation through a valid cached thermodynamic record so
  // the raw representability boundary is exercised without table access.
  const double T = 1.0e-100;
  ghl_eos_parameters eos = { 0 };
  eos.eos_type = ghl_eos_tabulated;
  eos.table_type = ghl_eos_table_stellarcollapse;
  eos.table_rho_min = 0.5;
  eos.table_rho_max = 2.0;
  eos.table_T_min = 1.0e-101;
  eos.table_T_max = 1.0e-99;
  eos.table_Y_e_min = 0.25;
  eos.table_Y_e_max = 0.75;
  ghl_primitive_quantities prims = { 0 };
  prims.rho = 1.0;
  prims.temperature = T;
  prims.Y_e = 0.5;
  prims.eps = 1.0;

  ghl_neutrino_rate_provider_cache cache;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  cache.thermo_valid = true;
  cache.thermo_rho = prims.rho;
  cache.thermo_T = prims.temperature;
  cache.thermo_Ye = prims.Y_e;
  cache.muhat = 0.0;
  cache.mu_e = 0.0;
  cache.mu_p = 0.0;
  cache.mu_n = 0.0;
  cache.X_n = 0.5;
  cache.X_p = 0.5;
  cache.provider_snapshot = *provider;
  cache.eos_snapshot = &eos;
  const ghl_neutrino_rate_provider_cache cache_before = cache;

  const ghl_nrpyleakage_composition material = { 0., 0., .5, .5 };
  ghl_nrpyleakage_config config = NRPyLeakage_default_config();
  config.nc_recoil = NRPyLeakage_enable_nc_recoil_form_factors;
  const ghl_error_codes_t raw_error = NRPyLeakage_compute_prepared_material_rates_v1(
        &config, &provider->medium, &material, prims.rho, prims.Y_e, T,
        &(ghl_nrpyleakage_material_rates_v1){ 0 }, NULL);
  require_condition(
        raw_error != ghl_success,
        "representability fixture did not fail at the raw boundary", 3060);

  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(rates);
  const ghl_m1_neutrino_rates rates_before[ghl_m1_neutrino_species_count]
        = { rates[0], rates[1], rates[2] };
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  const ghl_error_codes_t error = ghl_neutrino_rate_provider_compute_cell(
        provider, &cache, &diagnostics, &eos, &prims, rates);
  require_error(
        error, ghl_error_m1_microphysics_failure, "representability failure", 3060);
  require_condition(
        memcmp(&cache, &cache_before, sizeof(cache)) == 0
              && same_rate_bundle(rates, rates_before),
        "representability failure changed staged outputs", 3060);
  require_condition(
        diagnostics.failures == 1 && diagnostics.last_error == error,
        "representability failure diagnostics are incomplete", 3060);
}

void test_production_provider_regressions(void) {
  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_nrpyleakage(&provider), ghl_success,
        "unconditional production provider initialization", 3049);
  test_production_equilibrium_moments(&provider);
  test_production_zero_mask_cold_table();
  test_production_recovery_from_generated_table();
  test_production_representability_transaction(&provider);
}
#endif
