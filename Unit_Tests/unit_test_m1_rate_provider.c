#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "ghl_nrpyleakage_legacy_rates.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "m1_helpers/m1_provider_checks.h"

#include "m1_neutrino_rate_provider_reference.h"
/*
 * Check the frozen M1 rates for different primitive variables, channel
 * masks, cache entries, generation counters and recovery options.
 * With HDF5 enabled, a supplied table also exercises the EOS lookup.
 */

void validate_rate_bundle(
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      const int case_index) {
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    const ghl_error_codes_t error
          = ghl_m1_validate_neutrino_rates(&rates[species], NULL);
    require_error(error, ghl_success, "published rate validation", case_index);
    require_condition(
          rates[species].species == (ghl_m1_neutrino_species_t)species,
          "published rate species is not indexed consistently", case_index);
    require_condition(
          isfinite(rates[species].mean_energy) && rates[species].mean_energy > 0.0,
          "published mean energy is not positive and finite", case_index);
  }
}

static void
make_primitives(m1_test_rng *restrict rng, ghl_primitive_quantities *restrict prims) {
  *prims = (ghl_primitive_quantities){ 0 };
  prims->rho = exp(m1_test_rng_between(rng, log(0.05), log(20.0)));
  prims->temperature = exp(m1_test_rng_between(rng, log(0.05), log(20.0)));
  prims->Y_e = m1_test_rng_between(rng, 0.02, 0.98);
  prims->eps = prims->temperature;
  prims->press = prims->rho * prims->eps * 0.1;
  prims->entropy = m1_test_rng_between(rng, 0.05, 2.0);
}

static double reference_safe_exp(const double x) {
  const double bounded = fmin(40.0, fmax(-40.0, x));
  return exp(bounded);
}

/*
 * Compute the expected rates directly from the formulas so that a missing
 * channel is detectable even when all rates are finite.
 */
static void compute_expected_reference_rates(
      const m1_test_reference_provider_context *restrict provider,
      const ghl_primitive_quantities *restrict prims,
      ghl_m1_neutrino_rates expected[ghl_m1_neutrino_species_count]) {
  const double rho = prims->rho;
  const double T = prims->temperature;
  const double Ye = prims->Y_e;
  const double X_p = Ye;
  const double X_n = 1.0 - Ye;
  const double mu_e = T * log(Ye / (1.0 - Ye));
  const double mu_p = T * log(fmax(X_p, 1.0e-12));
  const double mu_n = T * log(fmax(X_n, 1.0e-12));
  const double mu_nue = mu_e + mu_p - mu_n;
  const double theta
        = fmax(T * provider->temperature_code_to_mev, provider->min_mean_energy);
  const double thermal_number = rho / fmax(provider->baryon_mass_code, DBL_MIN);
  const int mask = provider->channel_mask;

  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    const double lepton_weight = species == ghl_m1_neutrino_nue    ? 1.0
                                 : species == ghl_m1_neutrino_anue ? -1.0
                                                                   : 0.0;
    const double mu_nu = species == ghl_m1_neutrino_nue    ? mu_nue
                         : species == ghl_m1_neutrino_anue ? -mu_nue
                                                           : 0.0;
    const double degeneracy = mu_nu / theta;
    const double exp_degeneracy = reference_safe_exp(degeneracy);
    const double occupancy = exp_degeneracy / (1.0 + exp_degeneracy);
    const double multiplicity
          = species == ghl_m1_neutrino_nux ? provider->nu_x_multiplicity : 1.0;
    const double mean_energy
          = fmax(provider->min_mean_energy, theta * (3.1514 + 0.25 * fabs(degeneracy)));
    double n_eq = multiplicity * thermal_number * 1.0e-3 * occupancy;
    double kappa_a_N = 0.0;
    double kappa_a_E = 0.0;
    double kappa_a_N_cc = 0.0;
    double kappa_s = 0.0;

    expected[species] = (ghl_m1_neutrino_rates){ 0 };
    expected[species].species = (ghl_m1_neutrino_species_t)species;
    expected[species].mean_energy = mean_energy;
    expected[species].lepton_weight = lepton_weight;

    if((mask & ghl_neutrino_rate_channel_charged_current) != 0) {
      if(species == ghl_m1_neutrino_nue) {
        kappa_a_N_cc = provider->charged_current_scale * rho * X_n;
      }
      else if(species == ghl_m1_neutrino_anue) {
        kappa_a_N_cc = provider->charged_current_scale * rho * X_p;
      }
      kappa_a_N += kappa_a_N_cc;
      kappa_a_E += kappa_a_N_cc * mean_energy * mean_energy;
    }
    if((mask & ghl_neutrino_rate_channel_nucleon_scattering) != 0) {
      kappa_s = provider->scattering_scale * rho * fmax(X_n + X_p, 0.0) * mean_energy
                * mean_energy;
    }
    if((mask & ghl_neutrino_rate_channel_pair) != 0) {
      if(species == ghl_m1_neutrino_nux) {
        const double pair_kappa = provider->pair_scale * rho * theta * theta;
        kappa_a_N += pair_kappa;
        kappa_a_E += pair_kappa * mean_energy;
      }
      n_eq += multiplicity * thermal_number * 1.0e-4;
    }
    if((mask & ghl_neutrino_rate_channel_bremsstrahlung) != 0
       && species == ghl_m1_neutrino_nux) {
      const double brems_kappa = provider->bremsstrahlung_scale * rho * rho;
      kappa_a_N += brems_kappa;
      kappa_a_E += brems_kappa * mean_energy;
    }
    if((mask & ghl_neutrino_rate_channel_plasmon) != 0
       && species == ghl_m1_neutrino_nux) {
      const double plasmon_kappa = provider->plasmon_scale * theta * theta * theta;
      kappa_a_N += plasmon_kappa;
      kappa_a_E += plasmon_kappa * mean_energy;
    }

    expected[species].kappa_a_N = fmax(0.0, kappa_a_N);
    expected[species].kappa_a_E = fmax(0.0, kappa_a_E);
    expected[species].kappa_s = fmax(0.0, kappa_s);
    expected[species].kappa_tr = expected[species].kappa_a_E + expected[species].kappa_s;
    expected[species].n_eq = fmax(0.0, n_eq);
    expected[species].J_eq = mean_energy * expected[species].n_eq;
    expected[species].eta_N = expected[species].kappa_a_N * expected[species].n_eq;
    expected[species].eta_E = expected[species].kappa_a_E * expected[species].J_eq;
    expected[species].kappa_a_N_cc = lepton_weight == 0.0 ? 0.0 : kappa_a_N_cc;
    expected[species].eta_N_cc = expected[species].kappa_a_N_cc * expected[species].n_eq;
  }

  const int process_masks[]
        = { ghl_neutrino_rate_channel_pair, ghl_neutrino_rate_channel_plasmon,
            ghl_neutrino_rate_channel_bremsstrahlung };
  const double process_scales[] = { provider->pair_scale * rho * theta * theta,
                                    provider->plasmon_scale * theta * theta * theta,
                                    provider->bremsstrahlung_scale * rho * rho };
  const double electron_n_eq_geometric_mean
        = sqrt(expected[ghl_m1_neutrino_nue].n_eq)
          * sqrt(expected[ghl_m1_neutrino_anue].n_eq);
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    if((mask & process_masks[process]) == 0) {
      continue;
    }
    const double kappa_N = process_scales[process];
    for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
      expected[species].eta_N_pair[process] = kappa_N * electron_n_eq_geometric_mean;
      expected[species].eta_E_pair[process]
            = kappa_N * expected[species].mean_energy * expected[species].J_eq;
    }
  }
}

static void compare_reference_rates(
      const m1_test_reference_provider_context *restrict provider,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates actual[ghl_m1_neutrino_species_count],
      const int case_index) {
  ghl_m1_neutrino_rates expected[ghl_m1_neutrino_species_count];
  compute_expected_reference_rates(provider, prims, expected);
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    const double actual_scalars[]
          = { actual[species].eta_N,       actual[species].eta_E,
              actual[species].kappa_a_N,   actual[species].kappa_a_E,
              actual[species].kappa_s,     actual[species].kappa_tr,
              actual[species].n_eq,        actual[species].J_eq,
              actual[species].mean_energy, actual[species].lepton_weight,
              actual[species].eta_N_cc,    actual[species].kappa_a_N_cc };
    const double expected_scalars[]
          = { expected[species].eta_N,       expected[species].eta_E,
              expected[species].kappa_a_N,   expected[species].kappa_a_E,
              expected[species].kappa_s,     expected[species].kappa_tr,
              expected[species].n_eq,        expected[species].J_eq,
              expected[species].mean_energy, expected[species].lepton_weight,
              expected[species].eta_N_cc,    expected[species].kappa_a_N_cc };
    for(size_t i = 0; i < sizeof(actual_scalars) / sizeof(actual_scalars[0]); ++i) {
      require_condition(
            fabs(actual_scalars[i] - expected_scalars[i])
                  <= 2.0e-11 * fmax(1.0, fabs(expected_scalars[i])),
            "reference provider formula mismatch", case_index);
    }
    for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
      require_condition(
            fabs(actual[species].eta_N_pair[process]
                 - expected[species].eta_N_pair[process])
                        <= 2.0e-11
                                 * fmax(1.0, fabs(expected[species].eta_N_pair[process]))
                  && fabs(actual[species].eta_E_pair[process]
                          - expected[species].eta_E_pair[process])
                           <= 2.0e-11
                                    * fmax(
                                          1.0,
                                          fabs(expected[species].eta_E_pair[process])),
            "reference provider process mismatch", case_index);
    }
  }
}

void initialize_sentinel_rates(
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]) {
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    rates[species] = (ghl_m1_neutrino_rates){ 0 };
    rates[species].species = (ghl_m1_neutrino_species_t)species;
    rates[species].eta_N = -11.0 - species;
    rates[species].eta_E = -21.0 - species;
    rates[species].kappa_a_N = -31.0 - species;
    rates[species].kappa_a_E = -41.0 - species;
    rates[species].kappa_s = -51.0 - species;
    rates[species].kappa_tr = -61.0 - species;
    rates[species].n_eq = -71.0 - species;
    rates[species].J_eq = -81.0 - species;
    rates[species].mean_energy = -91.0 - species;
    rates[species].lepton_weight = -101.0 - species;
    rates[species].eta_N_cc = -111.0 - species;
    rates[species].kappa_a_N_cc = -121.0 - species;
    for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
      rates[species].eta_N_pair[process] = -131.0 - process - species;
      rates[species].eta_E_pair[process] = -141.0 - process - species;
    }
  }
}

static void
test_invalid_provider_contexts(const ghl_primitive_quantities *restrict prims) {
  static const char *const labels[] = { "unknown channel bit",
                                        "failure policy below enum range",
                                        "failure policy above enum range",
                                        "table policy below enum range",
                                        "table policy above enum range",
                                        "nonpositive temperature conversion",
                                        "nonpositive baryon mass",
                                        "negative charged-current scale",
                                        "negative scattering scale",
                                        "negative pair scale",
                                        "negative bremsstrahlung scale",
                                        "negative plasmon scale",
                                        "nonpositive minimum mean energy",
                                        "nonpositive equilibrium recovery rate" };
  const int variant_count = (int)(sizeof(labels) / sizeof(labels[0]));

  for(int variant = 0; variant < variant_count; ++variant) {
    m1_test_reference_provider_context provider;
    require_error(
          m1_test_reference_provider_initialize(&provider), ghl_success,
          "invalid-context baseline initialization", 4000 + variant);
    switch(variant) {
      case 0:
        provider.channel_mask = 1 << 8;
        break;
      case 1:
        provider.failure_policy = (ghl_neutrino_rate_failure_policy_t)-1;
        break;
      case 2:
        provider.failure_policy = (ghl_neutrino_rate_failure_policy_t)4;
        break;
      case 3:
        provider.table_bounds_policy = (ghl_neutrino_rate_table_bounds_policy_t)-1;
        break;
      case 4:
        provider.table_bounds_policy = (ghl_neutrino_rate_table_bounds_policy_t)2;
        break;
      case 5:
        provider.temperature_code_to_mev = 0.0;
        break;
      case 6:
        provider.baryon_mass_code = 0.0;
        break;
      case 7:
        provider.charged_current_scale = -1.0;
        break;
      case 8:
        provider.scattering_scale = -1.0;
        break;
      case 9:
        provider.pair_scale = -1.0;
        break;
      case 10:
        provider.bremsstrahlung_scale = -1.0;
        break;
      case 11:
        provider.plasmon_scale = -1.0;
        break;
      case 12:
        provider.min_mean_energy = 0.0;
        break;
      case 13:
        provider.equilibrium_recovery_rate = 0.0;
        break;
      default:
        provider_test_error(
              "M1 rate-provider invalid-context test has an unknown variant");
    }

    m1_test_reference_provider_cache cache;
    m1_test_reference_provider_cache_initialize(&cache);
    const m1_test_reference_provider_cache cache_before = cache;
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(rates);
    const ghl_m1_neutrino_rates rates_before[ghl_m1_neutrino_species_count]
          = { rates[0], rates[1], rates[2] };
    ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
    const ghl_error_codes_t error = m1_test_reference_provider_compute_cell(
          &provider, &cache, &diagnostics, NULL, prims, rates);
    require_error(
          error, ghl_error_m1_microphysics_failure, labels[variant], 4000 + variant);
    require_condition(
          memcmp(&cache, &cache_before, sizeof(cache)) == 0
                && same_rate_bundle(rates, rates_before),
          "invalid provider context was not transactional", 4000 + variant);
    require_condition(
          diagnostics.failures == 1 && diagnostics.last_error == error,
          "invalid provider context diagnostics are incomplete", 4000 + variant);
  }
}

static void
test_nonfinite_provider_contexts(const ghl_primitive_quantities *restrict prims) {
  static const char *const labels[] = { "nonfinite multiplicity",
                                        "nonfinite charged-current scale",
                                        "nonfinite scattering scale",
                                        "nonfinite pair scale",
                                        "nonfinite bremsstrahlung scale",
                                        "nonfinite plasmon scale",
                                        "nonfinite temperature conversion",
                                        "nonfinite baryon mass",
                                        "nonfinite equilibrium recovery rate",
                                        "nonfinite minimum mean energy" };

  for(int variant = 0; variant < (int)(sizeof(labels) / sizeof(labels[0])); ++variant) {
    m1_test_reference_provider_context provider;
    require_error(
          m1_test_reference_provider_initialize(&provider), ghl_success,
          "nonfinite-context baseline initialization", 4050 + variant);
    switch(variant) {
      case 0:
        provider.nu_x_multiplicity = NAN;
        break;
      case 1:
        provider.charged_current_scale = NAN;
        break;
      case 2:
        provider.scattering_scale = NAN;
        break;
      case 3:
        provider.pair_scale = NAN;
        break;
      case 4:
        provider.bremsstrahlung_scale = NAN;
        break;
      case 5:
        provider.plasmon_scale = NAN;
        break;
      case 6:
        provider.temperature_code_to_mev = NAN;
        break;
      case 7:
        provider.baryon_mass_code = NAN;
        break;
      case 8:
        provider.equilibrium_recovery_rate = NAN;
        break;
      case 9:
        provider.min_mean_energy = NAN;
        break;
      default:
        provider_test_error(
              "M1 rate-provider nonfinite-context test has an unknown variant");
    }

    m1_test_reference_provider_cache cache;
    m1_test_reference_provider_cache_initialize(&cache);
    const m1_test_reference_provider_cache cache_before = cache;
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(rates);
    const ghl_m1_neutrino_rates rates_before[ghl_m1_neutrino_species_count]
          = { rates[0], rates[1], rates[2] };
    ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
    const ghl_error_codes_t error = m1_test_reference_provider_compute_cell(
          &provider, &cache, &diagnostics, NULL, prims, rates);
    require_error(
          error, ghl_error_m1_microphysics_failure, labels[variant], 4050 + variant);
    require_condition(
          memcmp(&cache, &cache_before, sizeof(cache)) == 0
                && same_rate_bundle(rates, rates_before),
          "nonfinite provider context was not transactional", 4050 + variant);
    require_condition(
          diagnostics.failures == 1 && diagnostics.last_error == error,
          "nonfinite provider context diagnostics are incomplete", 4050 + variant);
  }
}

static void test_invalid_primitive_keys(void) {
  m1_test_reference_provider_context provider;
  require_error(
        m1_test_reference_provider_initialize(&provider), ghl_success,
        "invalid-key provider initialization", 4100);
  m1_test_reference_provider_cache cache;
  m1_test_reference_provider_cache_initialize(&cache);
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  ghl_primitive_quantities prims = { 0 };
  prims.rho = 1.0;
  prims.temperature = 1.0;
  prims.Y_e = 0.5;
  prims.eps = 1.0;
  ghl_m1_neutrino_rates valid_rates[ghl_m1_neutrino_species_count];
  require_error(
        m1_test_reference_provider_compute_cell(
              &provider, &cache, &diagnostics, NULL, &prims, valid_rates),
        ghl_success, "invalid-key cache seed", 4100);

  ghl_primitive_quantities invalid[] = { prims, prims, prims, prims, prims, prims };
  invalid[0].rho = 0.0;
  invalid[1].temperature = -1.0;
  invalid[1].eps = 0.0;
  invalid[2].Y_e = -0.01;
  invalid[3].Y_e = 1.01;
  invalid[4].rho = NAN;
  invalid[5].Y_e = NAN;
  for(int case_index = 0; case_index < 6; ++case_index) {
    m1_test_reference_provider_cache cache_before = cache;
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    memcpy(rates, valid_rates, sizeof(rates));
    const ghl_m1_neutrino_rates rates_before[ghl_m1_neutrino_species_count]
          = { rates[0], rates[1], rates[2] };
    const ghl_error_codes_t error = m1_test_reference_provider_compute_cell(
          &provider, &cache, &diagnostics, NULL, &invalid[case_index], rates);
    require_error(
          error, ghl_error_m1_microphysics_failure, "invalid primitive key",
          4101 + case_index);
    require_condition(
          memcmp(&cache, &cache_before, sizeof(cache)) == 0
                && same_rate_bundle(rates, rates_before),
          "invalid primitive key was not transactional", 4101 + case_index);
  }
}

static void test_temperature_recovery(void) {
  m1_test_reference_provider_context provider;
  require_error(
        m1_test_reference_provider_initialize(&provider), ghl_success,
        "temperature-recovery provider initialization", 4200);
  ghl_primitive_quantities prims = { 0 };
  prims.rho = 0.8;
  prims.temperature = NAN;
  prims.eps = 0.65;
  prims.Y_e = 0.41;
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  const ghl_error_codes_t error = m1_test_reference_provider_compute_cell(
        &provider, NULL, NULL, NULL, &prims, rates);
  require_error(error, ghl_success, "temperature recovered from epsilon", 4200);
  validate_rate_bundle(rates, 4200);
  ghl_primitive_quantities expected_prims = prims;
  expected_prims.temperature = prims.eps;
  compare_reference_rates(&provider, &expected_prims, rates, 4200);

  const double nonpositive_temperatures[] = { 0.0, -1.0 };
  for(size_t i = 0;
      i < sizeof(nonpositive_temperatures) / sizeof(nonpositive_temperatures[0]); ++i) {
    prims.temperature = nonpositive_temperatures[i];
    prims.eps = 0.65;
    require_error(
          m1_test_reference_provider_compute_cell(
                &provider, NULL, NULL, NULL, &prims, rates),
          ghl_success, "nonpositive temperature recovered from epsilon", 4201 + (int)i);
    validate_rate_bundle(rates, 4201 + (int)i);
    expected_prims = prims;
    expected_prims.temperature = prims.eps;
    compare_reference_rates(&provider, &expected_prims, rates, 4201 + (int)i);
  }

  const double invalid_eps[] = { 0.0, NAN, -1.0 };
  for(size_t i = 0; i < sizeof(invalid_eps) / sizeof(invalid_eps[0]); ++i) {
    prims.temperature = NAN;
    prims.eps = invalid_eps[i];
    initialize_sentinel_rates(rates);
    const ghl_m1_neutrino_rates rates_before[ghl_m1_neutrino_species_count]
          = { rates[0], rates[1], rates[2] };
    require_error(
          m1_test_reference_provider_compute_cell(
                &provider, NULL, NULL, NULL, &prims, rates),
          ghl_error_m1_microphysics_failure,
          "invalid epsilon rejected during temperature recovery", 4203 + (int)i);
    require_condition(
          same_rate_bundle(rates, rates_before),
          "invalid epsilon changed rates during temperature recovery", 4203 + (int)i);
  }
}

static void test_default_provider(m1_test_rng *restrict rng) {
  m1_test_reference_provider_context provider;
  require_error(
        m1_test_reference_provider_initialize(&provider), ghl_success,
        "default provider initialization", 0);
  require_error(
        m1_test_reference_provider_initialize(NULL), ghl_error_m1_null_pointer,
        "NULL default provider initialization", 0);

  m1_test_reference_provider_cache cache;
  m1_test_reference_provider_cache_initialize(&cache);
  m1_test_reference_provider_cache_initialize(NULL);
  require_condition(
        !cache.thermo_valid && !cache.rates_valid,
        "cache initializer published a valid record", 0);

  static const int channel_masks[]
        = { 0,
            ghl_neutrino_rate_channel_charged_current
                  | ghl_neutrino_rate_channel_nucleon_scattering,
            ghl_neutrino_rate_channel_pair,
            ghl_neutrino_rate_channel_plasmon,
            ghl_neutrino_rate_channel_bremsstrahlung,
            ghl_neutrino_rate_channel_charged_current
                  | ghl_neutrino_rate_channel_nucleon_scattering
                  | ghl_neutrino_rate_channel_pair | ghl_neutrino_rate_channel_plasmon
                  | ghl_neutrino_rate_channel_bremsstrahlung };
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };

  for(int case_index = 0; case_index < PROVIDER_RANDOM_CASES; ++case_index) {
    ghl_primitive_quantities prims;
    make_primitives(rng, &prims);
    provider.channel_mask = channel_masks
          [case_index % (int)(sizeof(channel_masks) / sizeof(channel_masks[0]))];
    provider.eos_generation = (uint64_t)case_index;
    provider.charged_current_scale = m1_test_rng_between(rng, 1.0e-4, 2.0e-2);
    provider.scattering_scale = m1_test_rng_between(rng, 1.0e-4, 2.0e-2);
    provider.pair_scale = m1_test_rng_between(rng, 1.0e-6, 2.0e-4);
    provider.bremsstrahlung_scale = m1_test_rng_between(rng, 1.0e-6, 2.0e-4);
    provider.plasmon_scale = m1_test_rng_between(rng, 1.0e-7, 2.0e-5);

    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    const ghl_error_codes_t error = m1_test_reference_provider_compute_cell(
          &provider, &cache, &diagnostics, NULL, &prims, rates);
    require_error(error, ghl_success, "random reference provider call", case_index);
    validate_rate_bundle(rates, case_index);
    compare_reference_rates(&provider, &prims, rates, case_index);
    require_condition(
          diagnostics.active_channel_mask == provider.channel_mask,
          "diagnostics lost the active channel mask", case_index);
  }

  // Repeated calls with identical inputs must reuse the cache and return the same
  // frozen rates. Changing the context generation must invalidate the cache.
  require_error(
        m1_test_reference_provider_initialize(&provider), ghl_success,
        "cache test provider initialization", 1000);
  provider.channel_mask
        = ghl_neutrino_rate_channel_charged_current
          | ghl_neutrino_rate_channel_nucleon_scattering | ghl_neutrino_rate_channel_pair
          | ghl_neutrino_rate_channel_plasmon | ghl_neutrino_rate_channel_bremsstrahlung;
  provider.eos_generation = 17;
  m1_test_reference_provider_cache_initialize(&cache);
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  ghl_primitive_quantities prims = { 0 };
  prims.rho = 1.25;
  prims.temperature = 0.8;
  prims.Y_e = 0.37;
  prims.eps = prims.temperature;
  ghl_m1_neutrino_rates first[ghl_m1_neutrino_species_count];
  ghl_error_codes_t error = m1_test_reference_provider_compute_cell(
        &provider, &cache, &diagnostics, NULL, &prims, first);
  require_error(error, ghl_success, "initial cache provider call", 1000);
  require_condition(
        diagnostics.cache_misses == 1 && diagnostics.cache_hits == 0,
        "initial provider call did not record a cache miss", 1000);
  validate_rate_bundle(first, 1000);

  ghl_m1_neutrino_rates second[ghl_m1_neutrino_species_count];
  error = m1_test_reference_provider_compute_cell(
        &provider, &cache, &diagnostics, NULL, &prims, second);
  require_error(error, ghl_success, "repeated cache provider call", 1001);
  require_condition(
        diagnostics.cache_hits == 1, "repeated provider call did not hit the cache",
        1001);
  require_condition(
        same_rate_bundle(first, second), "cache hit changed the frozen rate bundle",
        1001);

  prims.rho *= 1.01;
  error = m1_test_reference_provider_compute_cell(
        &provider, &cache, &diagnostics, NULL, &prims, second);
  require_error(error, ghl_success, "changed-key provider call", 1002);
  require_condition(
        diagnostics.cache_misses == 2, "changed primitive key did not miss the cache",
        1002);
  prims.rho = 1.25;
  prims.temperature *= 1.01;
  error = m1_test_reference_provider_compute_cell(
        &provider, &cache, &diagnostics, NULL, &prims, second);
  require_error(error, ghl_success, "changed-temperature provider call", 1005);
  require_condition(
        diagnostics.cache_misses == 3, "changed temperature key did not miss the cache",
        1005);
  prims.temperature = 0.8;
  prims.Y_e = 0.38;
  error = m1_test_reference_provider_compute_cell(
        &provider, &cache, &diagnostics, NULL, &prims, second);
  require_error(error, ghl_success, "changed-electron-fraction provider call", 1006);
  require_condition(
        diagnostics.cache_misses == 4,
        "changed electron-fraction key did not miss the cache", 1006);
  const uint64_t old_generation = provider.eos_generation;
  provider.eos_generation++;
  error = m1_test_reference_provider_compute_cell(
        &provider, &cache, &diagnostics, NULL, &prims, second);
  require_error(error, ghl_success, "changed-generation provider call", 1003);
  require_condition(
        provider.eos_generation != old_generation && diagnostics.cache_misses == 5,
        "EOS generation change did not invalidate the cache", 1003);
  validate_rate_bundle(second, 1003);

  // Check the rates with the cache disabled.
  error = m1_test_reference_provider_compute_cell(
        &provider, NULL, NULL, NULL, &prims, second);
  require_error(error, ghl_success, "uncached reference provider call", 1004);
  validate_rate_bundle(second, 1004);
}

static void test_provider_cache_provenance(void) {
  static const char *const labels[]
        = { "channel-mask cache provenance",   "failure-policy cache provenance",
            "table-policy cache provenance",   "temperature conversion cache provenance",
            "baryon-mass cache provenance",    "charged-current cache provenance",
            "scattering cache provenance",     "pair cache provenance",
            "bremsstrahlung cache provenance", "plasmon cache provenance",
            "minimum-energy cache provenance", "equilibrium-rate cache provenance" };

  for(int variant = 0; variant < (int)(sizeof(labels) / sizeof(labels[0])); ++variant) {
    m1_test_reference_provider_context provider;
    require_error(
          m1_test_reference_provider_initialize(&provider), ghl_success,
          "cache-provenance provider initialization", 1100 + variant);
    m1_test_reference_provider_cache cache;
    m1_test_reference_provider_cache_initialize(&cache);
    ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
    ghl_primitive_quantities prims = { 0 };
    prims.rho = 1.25;
    prims.temperature = 0.8;
    prims.Y_e = 0.37;
    prims.eps = prims.temperature;
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];

    require_error(
          m1_test_reference_provider_compute_cell(
                &provider, &cache, &diagnostics, NULL, &prims, rates),
          ghl_success, "cache-provenance seed", 1100 + variant);
    switch(variant) {
      case 0:
        provider.channel_mask = 0;
        break;
      case 1:
        provider.failure_policy = ghl_neutrino_rate_failure_transparent;
        break;
      case 2:
        provider.table_bounds_policy = ghl_neutrino_rate_table_bounds_clamp;
        break;
      case 3:
        provider.temperature_code_to_mev = 2.0;
        break;
      case 4:
        provider.baryon_mass_code = 2.0;
        break;
      case 5:
        provider.charged_current_scale = 2.0e-2;
        break;
      case 6:
        provider.scattering_scale = 1.0e-2;
        break;
      case 7:
        provider.pair_scale = 2.0e-4;
        break;
      case 8:
        provider.bremsstrahlung_scale = 2.0e-4;
        break;
      case 9:
        provider.plasmon_scale = 2.0e-5;
        break;
      case 10:
        provider.min_mean_energy = 2.0e-12;
        break;
      case 11:
        provider.equilibrium_recovery_rate = 2.0;
        break;
      default:
        provider_test_error(
              "M1 rate-provider cache-provenance test has an unknown variant");
    }

    require_error(
          m1_test_reference_provider_compute_cell(
                &provider, &cache, &diagnostics, NULL, &prims, rates),
          ghl_success, labels[variant], 1100 + variant);
    validate_rate_bundle(rates, 1100 + variant);
    require_condition(
          diagnostics.cache_hits == 0 && diagnostics.cache_misses == 2
                && memcmp(&cache.provider_snapshot, &provider, sizeof(provider)) == 0,
          "provider context change incorrectly reused cache", 1100 + variant);
  }
}

static void test_provider_cache_snapshot_mismatches(void) {
  // The current provider configuration is valid. Only the cached
  // copy differs, which lets same_provider_configuration compare each
  // field without being stopped by validate_provider_context.
  static const char *const labels[]
        = { "cached temperature conversion mismatch", "cached baryon mass mismatch",
            "cached failure policy mismatch", "cached recovery rate mismatch",
            "cached EOS pointer mismatch" };
  for(int variant = 0; variant < (int)(sizeof(labels) / sizeof(labels[0])); ++variant) {
    m1_test_reference_provider_context provider;
    require_error(
          m1_test_reference_provider_initialize(&provider), ghl_success,
          "snapshot-mismatch provider initialization", 1120 + variant);
    m1_test_reference_provider_cache cache;
    m1_test_reference_provider_cache_initialize(&cache);
    ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
    ghl_primitive_quantities prims = { 0 };
    prims.rho = 1.25;
    prims.temperature = 0.8;
    prims.Y_e = 0.37;
    prims.eps = prims.temperature;
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    require_error(
          m1_test_reference_provider_compute_cell(
                &provider, &cache, &diagnostics, NULL, &prims, rates),
          ghl_success, "snapshot-mismatch cache seed", 1120 + variant);

    const ghl_eos_parameters *eos_argument = NULL;
    ghl_eos_parameters dummy_eos = { 0 };
    if(variant == 0) {
      cache.provider_snapshot.temperature_code_to_mev = 2.0;
    }
    else if(variant == 1) {
      cache.provider_snapshot.baryon_mass_code = 2.0;
    }
    else if(variant == 2) {
      cache.provider_snapshot.failure_policy = ghl_neutrino_rate_failure_transparent;
    }
    else if(variant == 3) {
      cache.provider_snapshot.equilibrium_recovery_rate = 2.0;
    }
    else {
      eos_argument = &dummy_eos;
      require_condition(
            cache.eos_snapshot == NULL,
            "snapshot-mismatch seed unexpectedly retained EOS", 1120 + variant);
    }

    require_error(
          m1_test_reference_provider_compute_cell(
                &provider, &cache, &diagnostics, eos_argument, &prims, rates),
          ghl_success, labels[variant], 1120 + variant);
    validate_rate_bundle(rates, 1120 + variant);
    require_condition(
          diagnostics.cache_hits == 0 && diagnostics.cache_misses == 2
                && memcmp(&cache.provider_snapshot, &provider, sizeof(provider)) == 0
                && cache.eos_snapshot == eos_argument,
          "stale cache provenance was reused or not refreshed", 1120 + variant);
  }
}

static void test_provider_cache_same_rho_temperature_changed_ye(void) {
  // Keep rho and temperature equal while changing only Ye.  This makes the
  // final equality in both cached-key predicates reachable; changing more
  // than one key would return through an earlier short-circuit operand.
  m1_test_reference_provider_context provider;
  require_error(
        m1_test_reference_provider_initialize(&provider), ghl_success,
        "same-key provider initialization", 1130);
  m1_test_reference_provider_cache cache;
  m1_test_reference_provider_cache_initialize(&cache);
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  ghl_primitive_quantities prims = { 0 };
  prims.rho = 1.25;
  prims.temperature = 0.8;
  prims.Y_e = 0.37;
  prims.eps = prims.temperature;
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  require_error(
        m1_test_reference_provider_compute_cell(
              &provider, &cache, &diagnostics, NULL, &prims, rates),
        ghl_success, "same-key cache seed", 1130);
  prims.Y_e = 0.38;
  require_error(
        m1_test_reference_provider_compute_cell(
              &provider, &cache, &diagnostics, NULL, &prims, rates),
        ghl_success, "same-rho-temperature changed-Ye call", 1131);
  validate_rate_bundle(rates, 1131);
  require_condition(
        diagnostics.cache_hits == 0 && diagnostics.cache_misses == 2
              && cache.thermo_Ye == prims.Y_e && cache.Ye == prims.Y_e,
        "changed Ye reused a cached key", 1131);
}

static void test_provider_cache_incomplete_rate_record(void) {
  // A cache may contain valid thermodynamics before the final rates have been
  // calculated. Keep the thermodynamic inputs unchanged so same_rates_key()
  // must reject only the missing rates_valid flag.
  m1_test_reference_provider_context provider;
  require_error(
        m1_test_reference_provider_initialize(&provider), ghl_success,
        "incomplete-cache provider initialization", 1140);
  m1_test_reference_provider_cache cache;
  m1_test_reference_provider_cache_initialize(&cache);
  cache.thermo_valid = true;
  cache.thermo_rho = 1.25;
  cache.thermo_T = 0.8;
  cache.thermo_Ye = 0.37;
  cache.muhat = 0.0;
  cache.mu_e = 0.0;
  cache.mu_p = 0.0;
  cache.mu_n = 0.0;
  cache.X_n = 0.63;
  cache.X_p = 0.37;
  cache.provider_snapshot = provider;
  cache.eos_snapshot = NULL;

  ghl_primitive_quantities prims = { 0 };
  prims.rho = cache.thermo_rho;
  prims.temperature = cache.thermo_T;
  prims.Y_e = cache.thermo_Ye;
  prims.eps = prims.temperature;
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  require_error(
        m1_test_reference_provider_compute_cell(
              &provider, &cache, &diagnostics, NULL, &prims, rates),
        ghl_success, "incomplete-cache rate publication", 1140);
  validate_rate_bundle(rates, 1140);
  require_condition(
        diagnostics.cache_hits == 0 && diagnostics.cache_misses == 1 && cache.rates_valid
              && cache.thermo_valid,
        "incomplete cache was treated as a complete rate record", 1140);
}

static void test_recovery_and_transactional_failures(void) {
  m1_test_reference_provider_context provider;
  require_error(
        m1_test_reference_provider_initialize(&provider), ghl_success,
        "recovery provider initialization", 2000);
  m1_test_reference_provider_cache cache;
  m1_test_reference_provider_cache_initialize(&cache);
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  ghl_primitive_quantities prims = { 0 };
  prims.rho = 1.0;
  prims.temperature = 1.0;
  prims.Y_e = 0.5;
  prims.eps = 1.0;
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(rates);
  const ghl_error_codes_t initial_error = m1_test_reference_provider_compute_cell(
        &provider, &cache, &diagnostics, NULL, &prims, rates);
  require_error(initial_error, ghl_success, "recovery cache seed", 2000);
  validate_rate_bundle(rates, 2000);

  const m1_test_reference_provider_cache cache_before = cache;
  const ghl_m1_neutrino_rates rates_before[ghl_m1_neutrino_species_count]
        = { rates[0], rates[1], rates[2] };
  ghl_primitive_quantities invalid_prims = prims;
  invalid_prims.rho = NAN;

  ghl_neutrino_rate_provider_diagnostics abort_diagnostics = { 0 };
  ghl_m1_neutrino_rates abort_rates[ghl_m1_neutrino_species_count];
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    abort_rates[species] = rates[species];
  }
  const ghl_error_codes_t abort_error = m1_test_reference_provider_compute_cell(
        &provider, &cache, &abort_diagnostics, NULL, &invalid_prims, abort_rates);
  require_error(
        abort_error, ghl_error_m1_microphysics_failure,
        "return-error-policy invalid primitive", 2001);
  require_condition(
        memcmp(&cache, &cache_before, sizeof(cache)) == 0,
        "return-error-policy failure changed the cache", 2001);
  require_condition(
        same_rate_bundle(abort_rates, rates_before),
        "return-error-policy failure changed output rates", 2001);
  require_condition(
        abort_diagnostics.failures == 1 && abort_diagnostics.last_error == abort_error,
        "return-error-policy failure diagnostics are incomplete", 2001);

  provider.failure_policy = ghl_neutrino_rate_failure_transparent;
  m1_test_reference_provider_cache transparent_cache;
  m1_test_reference_provider_cache_initialize(&transparent_cache);
  ghl_neutrino_rate_provider_diagnostics transparent_diagnostics = { 0 };
  ghl_m1_neutrino_rates transparent_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(transparent_rates);
  const ghl_m1_neutrino_rates transparent_before[ghl_m1_neutrino_species_count]
        = { transparent_rates[0], transparent_rates[1], transparent_rates[2] };
  const m1_test_reference_provider_cache transparent_cache_before = transparent_cache;
  const ghl_error_codes_t transparent_error = m1_test_reference_provider_compute_cell(
        &provider, &transparent_cache, &transparent_diagnostics, NULL, &invalid_prims,
        transparent_rates);
  require_error(
        transparent_error, ghl_error_m1_microphysics_failure, "transparent recovery",
        2002);
  require_condition(
        same_rate_bundle(transparent_rates, transparent_before)
              && memcmp(
                       &transparent_cache, &transparent_cache_before,
                       sizeof(transparent_cache))
                       == 0
              && transparent_diagnostics.last_recovery == ghl_neutrino_rate_recovery_none
              && transparent_diagnostics.transparent_recoveries == 0
              && transparent_diagnostics.failures == 1
              && transparent_diagnostics.last_error == transparent_error,
        "transparent recovery fabricated targets without validated thermo", 2002);

  provider.failure_policy = ghl_neutrino_rate_failure_equilibrium;
  ghl_neutrino_rate_provider_diagnostics equilibrium_diagnostics = { 0 };
  ghl_m1_neutrino_rates equilibrium_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(equilibrium_rates);
  const ghl_m1_neutrino_rates equilibrium_before[ghl_m1_neutrino_species_count]
        = { equilibrium_rates[0], equilibrium_rates[1], equilibrium_rates[2] };
  const ghl_error_codes_t equilibrium_error = m1_test_reference_provider_compute_cell(
        &provider, NULL, &equilibrium_diagnostics, NULL, &invalid_prims,
        equilibrium_rates);
  require_error(
        equilibrium_error, ghl_error_m1_microphysics_failure, "equilibrium recovery",
        2003);
  require_condition(
        same_rate_bundle(equilibrium_rates, equilibrium_before)
              && equilibrium_diagnostics.last_recovery == ghl_neutrino_rate_recovery_none
              && equilibrium_diagnostics.equilibrium_recoveries == 0
              && equilibrium_diagnostics.failures == 1
              && equilibrium_diagnostics.last_error == equilibrium_error,
        "equilibrium recovery fabricated targets without validated thermo", 2003);

  // The recovery itself must not require diagnostics storage.  This also
  // checks the equilibrium calculation without the optional
  // diagnostics argument.
  ghl_m1_neutrino_rates equilibrium_no_diagnostics[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(equilibrium_no_diagnostics);
  const ghl_m1_neutrino_rates
        equilibrium_no_diagnostics_before[ghl_m1_neutrino_species_count]
        = { equilibrium_no_diagnostics[0], equilibrium_no_diagnostics[1],
            equilibrium_no_diagnostics[2] };
  require_error(
        m1_test_reference_provider_compute_cell(
              &provider, NULL, NULL, NULL, &invalid_prims, equilibrium_no_diagnostics),
        ghl_error_m1_microphysics_failure, "equilibrium recovery without diagnostics",
        2025);
  require_condition(
        same_rate_bundle(equilibrium_no_diagnostics, equilibrium_no_diagnostics_before),
        "recovery without physical thermo changed rates", 2025);

  // Provider-context errors are non-recoverable and are checked before cache
  // lookup or any microphysics calculation.
  require_error(
        m1_test_reference_provider_initialize(&provider), ghl_success,
        "multiplicity provider initialization", 2006);
  provider.nu_x_multiplicity = 3.0;
  m1_test_reference_provider_cache bad_context_cache;
  m1_test_reference_provider_cache_initialize(&bad_context_cache);
  ghl_neutrino_rate_provider_diagnostics bad_context_diagnostics = { 0 };
  ghl_m1_neutrino_rates bad_context_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(bad_context_rates);
  const m1_test_reference_provider_cache bad_context_cache_before = bad_context_cache;
  const ghl_m1_neutrino_rates bad_context_rates_before[ghl_m1_neutrino_species_count]
        = { bad_context_rates[0], bad_context_rates[1], bad_context_rates[2] };
  const ghl_error_codes_t context_error = m1_test_reference_provider_compute_cell(
        &provider, &bad_context_cache, &bad_context_diagnostics, NULL, &prims,
        bad_context_rates);
  require_error(
        context_error, ghl_error_m1_microphysics_failure, "invalid multiplicity context",
        2006);
  require_condition(
        memcmp(&bad_context_cache, &bad_context_cache_before, sizeof(bad_context_cache))
                    == 0
              && same_rate_bundle(bad_context_rates, bad_context_rates_before),
        "invalid context changed transactional outputs", 2006);

  require_error(
        m1_test_reference_provider_compute_cell(NULL, NULL, NULL, NULL, &prims, rates),
        ghl_error_m1_null_pointer, "NULL provider", 2007);
  require_error(
        m1_test_reference_provider_compute_cell(
              &provider, NULL, NULL, NULL, NULL, rates),
        ghl_error_m1_null_pointer, "NULL primitive input", 2008);
  require_error(
        m1_test_reference_provider_compute_cell(
              &provider, NULL, NULL, NULL, &prims, NULL),
        ghl_error_m1_null_pointer, "NULL rate output", 2009);

  test_invalid_provider_contexts(&prims);
  test_nonfinite_provider_contexts(&prims);
  test_invalid_primitive_keys();
}

static void test_recovery_publication_and_post_thermo_failures(void) {
  ghl_primitive_quantities prims = { 0 };
  prims.rho = 1.0;
  prims.temperature = 1.0;
  prims.Y_e = 0.5;
  prims.eps = 1.0;

  // The synthetic channel scale overflows a rate product after finite
  // synthetic thermo has been validated. Recovery retains its same-cell
  // equilibrium moments and removes interactions without changing the error.
  m1_test_reference_provider_context transparent_provider;
  require_error(
        m1_test_reference_provider_initialize(&transparent_provider), ghl_success,
        "same-cell transparent recovery initialization", 2020);
  transparent_provider.channel_mask = ghl_neutrino_rate_channel_charged_current;
  transparent_provider.charged_current_scale = DBL_MAX;
  transparent_provider.failure_policy = ghl_neutrino_rate_failure_transparent;
  m1_test_reference_provider_context target_provider = transparent_provider;
  target_provider.channel_mask = 0;
  ghl_m1_neutrino_rates expected_targets[ghl_m1_neutrino_species_count];
  compute_expected_reference_rates(&target_provider, &prims, expected_targets);

  m1_test_reference_provider_cache transparent_cache;
  m1_test_reference_provider_cache_initialize(&transparent_cache);
  const m1_test_reference_provider_cache transparent_cache_before = transparent_cache;
  ghl_neutrino_rate_provider_diagnostics transparent_diagnostics = { 0 };
  ghl_m1_neutrino_rates transparent_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(transparent_rates);
  const ghl_error_codes_t transparent_error = m1_test_reference_provider_compute_cell(
        &transparent_provider, &transparent_cache, &transparent_diagnostics, NULL,
        &prims, transparent_rates);
  require_error(
        transparent_error, ghl_error_m1_microphysics_failure,
        "same-cell transparent recovery original error", 2020);
  validate_rate_bundle(transparent_rates, 2020);
  require_condition(
        memcmp(&transparent_cache, &transparent_cache_before, sizeof(transparent_cache))
                    == 0
              && transparent_diagnostics.failures == 1
              && transparent_diagnostics.last_error == transparent_error
              && transparent_diagnostics.transparent_recoveries == 1
              && transparent_diagnostics.last_recovery
                       == ghl_neutrino_rate_recovery_transparent,
        "same-cell transparent recovery did not preserve transaction metadata", 2020);
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    require_condition(
          transparent_rates[species].n_eq == expected_targets[species].n_eq
                && transparent_rates[species].J_eq == expected_targets[species].J_eq
                && transparent_rates[species].mean_energy
                         == expected_targets[species].mean_energy
                && transparent_rates[species].eta_N == 0.0
                && transparent_rates[species].eta_E == 0.0
                && transparent_rates[species].kappa_a_N == 0.0
                && transparent_rates[species].kappa_a_E == 0.0,
          "transparent recovery did not retain validated same-cell moments", 2020);
  }

  // Equilibrium recovery uses the same physical cache targets and applies its
  // recovery opacity only after reconstructing those targets successfully.
  m1_test_reference_provider_context equilibrium_provider = transparent_provider;
  equilibrium_provider.failure_policy = ghl_neutrino_rate_failure_equilibrium;
  equilibrium_provider.equilibrium_recovery_rate = 0.25;
  m1_test_reference_provider_context equilibrium_target_provider = equilibrium_provider;
  equilibrium_target_provider.channel_mask = 0;
  compute_expected_reference_rates(
        &equilibrium_target_provider, &prims, expected_targets);
  ghl_neutrino_rate_provider_diagnostics equilibrium_diagnostics = { 0 };
  ghl_m1_neutrino_rates equilibrium_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(equilibrium_rates);
  const ghl_error_codes_t equilibrium_error = m1_test_reference_provider_compute_cell(
        &equilibrium_provider, NULL, &equilibrium_diagnostics, NULL, &prims,
        equilibrium_rates);
  require_error(
        equilibrium_error, ghl_error_m1_microphysics_failure,
        "same-cell equilibrium recovery original error", 2021);
  validate_rate_bundle(equilibrium_rates, 2021);
  require_condition(
        equilibrium_diagnostics.failures == 1
              && equilibrium_diagnostics.last_error == equilibrium_error
              && equilibrium_diagnostics.equilibrium_recoveries == 1
              && equilibrium_diagnostics.last_recovery
                       == ghl_neutrino_rate_recovery_equilibrium,
        "same-cell equilibrium recovery was not diagnosed", 2021);
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    require_condition(
          equilibrium_rates[species].n_eq == expected_targets[species].n_eq
                && equilibrium_rates[species].J_eq == expected_targets[species].J_eq
                && equilibrium_rates[species].mean_energy
                         == expected_targets[species].mean_energy
                && equilibrium_rates[species].kappa_a_N == 0.25
                && equilibrium_rates[species].kappa_a_E == 0.25
                && equilibrium_rates[species].kappa_tr == 0.25
                && equilibrium_rates[species].eta_N
                         == 0.25 * expected_targets[species].n_eq
                && equilibrium_rates[species].eta_E
                         == 0.25 * expected_targets[species].J_eq,
          "equilibrium recovery changed physical targets", 2021);
  }
}

static void test_reference_cache_without_diagnostics(void) {
  m1_test_reference_provider_context provider;
  require_error(
        m1_test_reference_provider_initialize(&provider), ghl_success,
        "reference cache initialization", 3830);
  m1_test_reference_provider_cache cache = { 0 };
  ghl_primitive_quantities prims = { .rho = 1.e-4, .temperature = 1., .Y_e = 0.5 };
  ghl_m1_neutrino_rates first[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_rates second[ghl_m1_neutrino_species_count];
  require_error(
        m1_test_reference_provider_compute_cell(
              &provider, &cache, NULL, NULL, &prims, first),
        ghl_success, "reference cache seed without diagnostics", 3830);
  require_error(
        m1_test_reference_provider_compute_cell(
              &provider, &cache, NULL, NULL, &prims, second),
        ghl_success, "reference cache hit without diagnostics", 3830);
  require_condition(
        same_rate_bundle(first, second),
        "reference cache without diagnostics changed rates", 3830);
}

static void test_backend_scattering_calibration_failure(void) {
  /*
   * The inelastic scattering block calibrates the FD scattering coordinates
   * to the provider's LTE equilibrium moments. Invalid values
   * for the nux multiplicity (the provider only ever sends 4.0) must be
   * rejected by the cold-matter calibration check to avoid returning
   * non-finite scattering scales. The raw equilibrium checks succeed for
   * every species, so the rejection lands exactly in the calibration.
   */
#if !defined(GHL_DISABLE_HDF5)
  ghl_nrpyleakage_legacy_thermo_state thermo;
  require_error(
        NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
              1.0e-4, 0.20, 10.0, 12.0, 8.0, 18.0, 5.0, 0.70, 0.20, &thermo),
        ghl_success, "calibration-failure thermo construction", 9100);
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  double mismatch[ghl_m1_neutrino_species_count];
  bool mismatch_valid[ghl_m1_neutrino_species_count];
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              NULL, false, ghl_neutrino_rate_channel_inelastic_scattering, INFINITY,
              thermo.rho, thermo.T, thermo.Ye, thermo.muhat, thermo.mu_e, thermo.mu_p,
              thermo.mu_n, thermo.X_n, thermo.X_p, rates, mismatch, mismatch_valid),
        ghl_error_m1_microphysics_failure,
        "nonfinite multiplicity calibration rejection", 9101);
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              NULL, false, ghl_neutrino_rate_channel_inelastic_scattering, 1.0e300,
              thermo.rho, thermo.T, thermo.Ye, thermo.muhat, thermo.mu_e, thermo.mu_p,
              thermo.mu_n, thermo.X_n, thermo.X_p, rates, mismatch, mismatch_valid),
        ghl_error_m1_microphysics_failure, "overflow multiplicity calibration rejection",
        9102);
#else
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  double mismatch[ghl_m1_neutrino_species_count];
  bool mismatch_valid[ghl_m1_neutrino_species_count];
  require_error(
        ghl_m1_neutrino_rate_backend_assemble_with_medium(
              NULL, false, ghl_neutrino_rate_channel_inelastic_scattering, INFINITY,
              1.0e-4, 10.0, 0.20, 12.0, 8.0, 18.0, 5.0, 0.70, 0.20, rates, mismatch,
              mismatch_valid),
        ghl_error_used_disabled_hdf5, "disabled-backend calibration route refusal",
        9101);
#endif
}

static void test_inverse_rate_validation(void) {
  const ghl_m1_neutrino_rates electron = { .species = ghl_m1_neutrino_nue,
                                           .lepton_weight = 1.,
                                           .mean_energy = 1.,
                                           .n_eq = 1.,
                                           .J_eq = 1. };
  for(int i = 0; i < 8; ++i) {
    ghl_m1_neutrino_rates bad = electron;
    switch(i) {
      case 0:
        bad.inverse_energy = NAN;
        break;
      case 1:
        bad.inverse_energy = -1.;
        break;
      case 2:
        bad.inverse_energy = 1.;
        break;
      case 3:
        bad.inverse_number = 1.;
        break;
      case 4:
        bad.dilute_lte = true;
        break;
      case 5:
        bad.dilute_lte = true;
        bad.species = ghl_m1_neutrino_nux;
        bad.lepton_weight = 0.;
        break;
      case 6:
        bad.spectral.available = true;
        break;
      case 7:
        bad.eta_N_pair[0] = 1.;
        bad.J_eq = 0.;
        break;
    }
    ghl_m1_neutrino_diagnostics d = { 0 };
    require_error(
          ghl_m1_validate_neutrino_rates(&bad, &d), ghl_error_m1_microphysics_failure,
          "inconsistent rate metadata", 9200 + i);
    require_condition(
          d.provider_validation_failures == 1, "rate rejection count", 9200 + i);
    require_error(
          ghl_m1_validate_neutrino_rates(&bad, NULL), ghl_error_m1_microphysics_failure,
          "rate rejection without diagnostics", 9200 + i);
  }
}

int main(int argc, char **argv) {
  if(argc > 2) {
    ghl_error(
          "Usage: %s [StellarCollapse EOS table path|--generated-fixture]\n", argv[0]);
  }

  m1_test_rng rng = { .state = UINT64_C(0x4d3150524f564944) };
  test_inverse_rate_validation();
  test_reference_cache_without_diagnostics();
  test_default_provider(&rng);
  test_provider_cache_provenance();
  test_provider_cache_snapshot_mismatches();
  test_provider_cache_same_rho_temperature_changed_ye();
  test_provider_cache_incomplete_rate_record();
  test_recovery_and_transactional_failures();
  test_recovery_publication_and_post_thermo_failures();
  test_temperature_recovery();
  m1_test_reference_provider_context bad_context;
  (void)m1_test_reference_provider_initialize(&bad_context);
  bad_context.nu_x_multiplicity = 0.0;
  ghl_primitive_quantities prim = { 0 };
  ghl_m1_neutrino_rates untouched_rates[ghl_m1_neutrino_species_count];
  require_error(
        m1_test_reference_provider_compute_cell(
              &bad_context, NULL, NULL, NULL, &prim, untouched_rates),
        ghl_error_m1_microphysics_failure, "invalid context without diagnostics", 3813);

  test_backend_scattering_calibration_failure();

#ifndef GHL_DISABLE_HDF5
  test_backend_opacity_options();
  test_backend_lookup_postconditions();
  test_provider_composition_lookup_error();
  test_inelastic_material_cache();
  test_production_conversion_boundaries();
  test_production_recovery_publication_overflow();
  test_production_recovery_validation_failures();
  test_production_cache_hit_rounding_validation();
  test_production_provider_regressions();
  if(argc == 2) {
    const bool generated = strcmp(argv[1], "--generated-fixture") == 0;
    const char *table_path = generated ? create_provider_fixture(false, false) : argv[1];
    if(table_path == NULL) {
      provider_test_error("Could not create the generated provider EOS fixture");
    }
    test_table_provider(table_path, generated);
  }
#else
  test_disabled_provider_backend();
  test_disabled_provider_contract();
  test_disabled_backend_entrypoints();
#endif

  ghl_info(
        "M1 rate-provider randomized/property tests passed (%d reference cases%s)\n",
        PROVIDER_RANDOM_CASES,
#ifndef GHL_DISABLE_HDF5
        argc == 2 ? ", table-backed cases" : ""
#else
        ""
#endif
  );
  return 0;
}
