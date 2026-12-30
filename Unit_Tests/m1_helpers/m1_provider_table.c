#include "../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil_private.h"
#include "../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.h"
#include "../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "ghl_neutrino_rate_provider.h"
#include "ghl_nrpyleakage_legacy_rates.h"
#include "ghl_nrpyleakage_material.h"
#include "ghl_radiation.h"

#ifndef GHL_DISABLE_HDF5
#include "ghl_nrpyeos_tabulated.h"
#endif
#include "ghl_nrpyleakage_nc_recoil.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>

#include "m1_provider_checks.h"

#ifndef GHL_DISABLE_HDF5
static double nrpyleakage_fraction_roundoff_envelope(void) {
  // Use the same roundoff bound as the original blocking interpolation.
  const double gamma_64 = 64.0 * DBL_EPSILON / (1.0 - 64.0 * DBL_EPSILON);
  return 27.0 * gamma_64;
}

/*
 * Locate the cell containing the table midpoint using the same offset
 * as the EOS interpolator. The cell depends on the supplied table.
 */
static void
provider_midpoint_table_cell(const ghl_eos_parameters *restrict eos, int lower[3]) {
  const double logrho = log(sqrt(eos->table_rho_min * eos->table_rho_max));
  const double logT = log(sqrt(eos->table_T_min * eos->table_T_max));
  const double Ye = 0.5 * (eos->table_Y_e_min + eos->table_Y_e_max);
  lower[0] = ghl_iclamp(
                   1 + (int)((logrho - eos->table_logrho[0] - 1.e-10) * eos->drhoi), 1,
                   eos->N_rho - 1)
             - 1;
  lower[1] = ghl_iclamp(
                   1 + (int)((logT - eos->table_logT[0] - 1.e-10) * eos->dtempi), 1,
                   eos->N_T - 1)
             - 1;
  lower[2] = ghl_iclamp(
                   1 + (int)((Ye - eos->table_Y_e[0] - 1.e-10) * eos->dyei), 1,
                   eos->N_Ye - 1)
             - 1;
}

/*
 * Change the eight interpolation corners in memory and restore their
 * values before the next EOS lookup test.
 */
static void provider_set_table_corners(
      ghl_eos_parameters *restrict eos,
      const int key,
      const double replacement,
      double saved[8]) {
  int lower[3];
  provider_midpoint_table_cell(eos, lower);
  int corner = 0;
  for(int ir = 0; ir < 2; ++ir) {
    for(int it = 0; it < 2; ++it) {
      for(int iy = 0; iy < 2; ++iy) {
        const size_t index = (size_t)NRPYEOS_IDX3D(
              eos, lower[0] + ir, lower[1] + it, lower[2] + iy, key);
        saved[corner++] = eos->table_all[index];
        eos->table_all[index] = replacement;
      }
    }
  }
}

static void provider_restore_table_corners(
      ghl_eos_parameters *restrict eos,
      const int key,
      const double saved[8]) {
  int lower[3];
  provider_midpoint_table_cell(eos, lower);
  int corner = 0;
  for(int ir = 0; ir < 2; ++ir) {
    for(int it = 0; it < 2; ++it) {
      for(int iy = 0; iy < 2; ++iy) {
        const size_t index = (size_t)NRPYEOS_IDX3D(
              eos, lower[0] + ir, lower[1] + it, lower[2] + iy, key);
        eos->table_all[index] = saved[corner++];
      }
    }
  }
}

/*
 * Detect exponential underflow away from the rounding boundary. The
 * logarithmic LTE calculation can still represent a dilute population.
 */
static bool table_fd_tail_unrepresentable(const double eta) {
  const double zero_rounding_boundary = log(nextafter(0.0, 1.0)) - log(2.0);
  return isfinite(eta) && eta < nextafter(zero_rounding_boundary, -INFINITY)
         && exp(eta) == 0.0;
}

static const char *table_fd_tail_rejection_reason(
      const double T,
      const double muhat,
      const double mu_e,
      const int channel_mask,
      const bool recoil_required) {
#if NRPyLeakage_enable_nc_recoil_form_factors
  // The prepared LTE tables extend the public grey recoil domain.
  double factors[3][2][2];
  if(recoil_required
     && nrpyl_nc_recoil_prepared(T, (mu_e - muhat) / T, factors)
              == ghl_error_nrpyleakage_blocking) {
    return "outside the prepared LTE recoil table domain";
  }
#else
  (void)muhat;
  (void)recoil_required;
#endif
  if(!M1_TEST_SCALED_PAIR_TAIL && (channel_mask & ghl_neutrino_rate_channel_pair) != 0
     && table_fd_tail_unrepresentable(-fabs(mu_e * (1.0 / T)))) {
    return "pair electron/positron FD exponential underflow";
  }
  return NULL;
}

static void test_table_fd_tail_classifier(void) {
#if NRPyLeakage_enable_nc_recoil_form_factors
  require_condition(
        table_fd_tail_rejection_reason(0.01, 0.0, 20.0, 0, true) == NULL
              && table_fd_tail_rejection_reason(0.25, 0.0, 20.0, 0, true) == NULL
              && table_fd_tail_rejection_reason(1.0, 0.0, 41.0, 0, true) != NULL
              && table_fd_tail_rejection_reason(1.0, 0.0, 41.0, 0, false) == NULL,
        "incorrect prepared LTE recoil domain", 3061);
#endif
  const double min_subnormal = nextafter(0.0, 1.0);
  const double boundary = log(min_subnormal) - log(2.0);
  require_condition(
        table_fd_tail_unrepresentable(-818.5536117177104),
        "SFHo negative equilibrium tail was not classified", 3061);
  require_condition(
        !table_fd_tail_unrepresentable(0.0)
              && !table_fd_tail_unrepresentable(log(min_subnormal))
              && !table_fd_tail_unrepresentable(boundary)
              && !table_fd_tail_unrepresentable(nextafter(boundary, -INFINITY))
              && !table_fd_tail_unrepresentable(NAN),
        "equilibrium tail classifier excused an unproved rejection", 3061);
  require_condition(
        (table_fd_tail_rejection_reason(
               1.0, 940.0, 940.0, ghl_neutrino_rate_channel_pair, false)
         == NULL) == (M1_TEST_SCALED_PAIR_TAIL != 0)
              && table_fd_tail_rejection_reason(1.0, 940.0, 940.0, 0, false) == NULL
              && table_fd_tail_rejection_reason(1.0, 818.5536117177104, 0.0, 0, false)
                       == NULL,
        "FD tail classifier ignored required-moment channel semantics", 3061);
}

typedef struct {
  ghl_error_codes_t result;
  double marker;
  bool change_use_switch;
  bool flip_alpha_switch;
  bool flip_recoil_switch;
  bool provide_composition;
  int *calls;
  double *last_rho;
  double *last_T;
  double *last_Ye;
} provider_medium_adapter_fixture;

static ghl_error_codes_t provider_test_medium_adapter(
      const ghl_eos_parameters *eos,
      const double rho,
      const double T,
      const double Ye,
      const void *adapter_context,
      ghl_nrpyleakage_medium *medium) {
  (void)eos;
  const provider_medium_adapter_fixture *const fixture = adapter_context;
  if(fixture->calls != NULL) {
    ++*fixture->calls;
  }
  if(fixture->last_rho != NULL) {
    *fixture->last_rho = rho;
  }
  if(fixture->last_T != NULL) {
    *fixture->last_T = T;
  }
  if(fixture->last_Ye != NULL) {
    *fixture->last_Ye = Ye;
  }
  // Supply a heavy-nucleus fraction even with scattering disabled so the
  // cache can distinguish different supplied composition packets.
  medium->has_X_h = true;
  medium->X_h = fixture->marker;
  if(fixture->provide_composition) {
    medium->has_X_a = medium->has_Abar = medium->has_Zbar = true;
    medium->X_a = 0.02;
    medium->Abar = 56.0;
    medium->Zbar = 26.0;
  }
  if(fixture->change_use_switch) {
    medium->use_decay = !medium->use_decay;
  }
  if(fixture->flip_alpha_switch) {
    medium->use_alpha_scattering = !medium->use_alpha_scattering;
  }
  if(fixture->flip_recoil_switch) {
    medium->disable_nc_recoil = !medium->disable_nc_recoil;
  }
  return fixture->result;
}

static ghl_error_codes_t provider_test_medium_adapter_alternate(
      const ghl_eos_parameters *eos,
      const double rho,
      const double T,
      const double Ye,
      const void *adapter_context,
      ghl_nrpyleakage_medium *medium) {
  return provider_test_medium_adapter(eos, rho, T, Ye, adapter_context, medium);
}

static void test_provider_medium_eos_adapter(
      const ghl_neutrino_rate_provider_context *restrict base_provider,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims) {
  int callback_calls = 0;
  double callback_rho = NAN, callback_T = NAN, callback_Ye = NAN;
  provider_medium_adapter_fixture fixture = {
    .result = ghl_success,
    .marker = 0.0,
    .calls = &callback_calls,
    .last_rho = &callback_rho,
    .last_T = &callback_T,
    .last_Ye = &callback_Ye,
  };
  ghl_neutrino_rate_provider_context provider = *base_provider;
  provider.medium_eos_adapter = provider_test_medium_adapter;
  provider.medium_eos_adapter_context = &fixture;

  ghl_neutrino_rate_provider_cache cache;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  ghl_m1_neutrino_rates first[ghl_m1_neutrino_species_count];
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, eos, prims, first),
        ghl_success, "EOS medium adapter initial call", 3890);
  require_condition(
        callback_calls == 1 && callback_rho == prims->rho
              && callback_T == prims->temperature && callback_Ye == prims->Y_e
              && diagnostics.cache_misses == 1 && cache.rates_valid
              && cache.rate_medium_snapshot.X_h == 0.0,
        "EOS medium adapter did not receive and cache the evaluated state", 3890);

  ghl_m1_neutrino_rates second[ghl_m1_neutrino_species_count];
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, eos, prims, second),
        ghl_success, "EOS medium adapter cache hit", 3891);
  require_condition(
        callback_calls == 2 && diagnostics.cache_hits == 1
              && same_rate_bundle(first, second),
        "EOS medium adapter was skipped or changed an exact cache hit", 3891);

  // A changed adapter output breaks the rate key even at identical rho,T,Ye.
  fixture.marker = 1.0;
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, eos, prims, second),
        ghl_success, "EOS medium adapter output change", 3892);
  require_condition(
        callback_calls == 3 && diagnostics.cache_misses == 1
              && diagnostics.cache_hits == 0 && cache.rate_medium_snapshot.X_h == 1.0,
        "changed EOS medium adapter output reused stale rates", 3892);

  // The cache key includes both the callback and its context pointer.
  provider.medium_eos_adapter = provider_test_medium_adapter_alternate;
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, eos, prims, second),
        ghl_success, "EOS medium adapter function identity change", 3900);
  require_condition(
        callback_calls == 4 && diagnostics.cache_misses == 1,
        "EOS medium adapter function change reused cached rates", 3900);

  provider_medium_adapter_fixture alternate_fixture = fixture;
  provider.medium_eos_adapter_context = &alternate_fixture;
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, eos, prims, second),
        ghl_success, "EOS medium adapter context identity change", 3901);
  require_condition(
        callback_calls == 5 && diagnostics.cache_misses == 1,
        "EOS medium adapter context change reused cached rates", 3901);

  // eos_generation also invalidates mutable EOS/adapter-side data.
  provider.eos_generation++;
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, eos, prims, second),
        ghl_success, "EOS medium adapter generation change", 3893);
  require_condition(
        callback_calls == 6 && diagnostics.cache_misses == 1,
        "EOS generation change reused stale medium rates", 3893);

  // Invalid primitive state fails before adapter evaluation.
  ghl_primitive_quantities invalid_prims = *prims;
  invalid_prims.rho = NAN;
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, NULL, &diagnostics, eos, &invalid_prims, second),
        ghl_error_m1_microphysics_failure, "invalid state before EOS medium adapter",
        3894);
  require_condition(
        callback_calls == 6, "EOS medium adapter ran before state validation", 3894);

  // Temperature recovery completes before the adapter receives coordinates.
  double eps = NAN;
  require_error(
        NRPyEOS_eps_from_rho_Ye_T(eos, prims->rho, prims->Y_e, prims->temperature, &eps),
        ghl_success, "EOS adapter temperature-recovery epsilon", 3895);
  ghl_primitive_quantities recovered_prims = *prims;
  recovered_prims.temperature = NAN;
  recovered_prims.eps = eps;
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, NULL, &diagnostics, eos, &recovered_prims, second),
        ghl_success, "EOS adapter receives recovered temperature", 3895);
  require_condition(
        callback_calls == 7 && provider_values_close(callback_T, prims->temperature),
        "EOS medium adapter did not receive recovered temperature", 3895);

  // Bounds clamping also precedes callback evaluation.
  provider.table_bounds_policy = ghl_neutrino_rate_table_bounds_clamp;
  ghl_primitive_quantities clamped_prims = *prims;
  clamped_prims.rho = 0.5 * eos->table_rho_min;
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, NULL, &diagnostics, eos, &clamped_prims, second),
        ghl_success, "EOS adapter receives clamped coordinates", 3896);
  require_condition(
        callback_calls == 8 && callback_rho == eos->table_rho_min
              && diagnostics.clamped_inputs > 0,
        "EOS medium adapter did not receive clamped density", 3896);

  // If the adapter fails, the default policy preserves the outputs, and existing
  // physical recovery remains available after valid thermodynamics.
  provider.medium_eos_adapter = provider_test_medium_adapter;
  provider.medium_eos_adapter_context = &fixture;
  fixture.result = ghl_error_nrpyleakage_medium_invalid;
  provider.table_bounds_policy = ghl_neutrino_rate_table_bounds_return_error;
  ghl_neutrino_rate_provider_cache failure_cache;
  ghl_neutrino_rate_provider_cache_initialize(&failure_cache);
  const ghl_neutrino_rate_provider_cache failure_cache_before = failure_cache;
  ghl_m1_neutrino_rates failed_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(failed_rates);
  const ghl_m1_neutrino_rates failed_rates_before[ghl_m1_neutrino_species_count]
        = { failed_rates[0], failed_rates[1], failed_rates[2] };
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &failure_cache, &diagnostics, eos, prims, failed_rates),
        fixture.result, "EOS medium adapter failure", 3897);
  require_condition(
        memcmp(&failure_cache, &failure_cache_before, sizeof(failure_cache)) == 0
              && same_rate_bundle(failed_rates, failed_rates_before)
              && diagnostics.last_recovery == ghl_neutrino_rate_recovery_none
              && callback_calls == 9,
        "EOS medium adapter failure partially published rates or cache", 3897);

  provider.failure_policy = ghl_neutrino_rate_failure_transparent;
  ghl_neutrino_rate_provider_cache_initialize(&failure_cache);
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &failure_cache, &diagnostics, eos, prims, failed_rates),
        fixture.result, "EOS medium adapter transparent recovery", 3898);
  require_condition(
        diagnostics.last_recovery == ghl_neutrino_rate_recovery_transparent
              && diagnostics.transparent_recoveries == 1 && !failure_cache.rates_valid
              && callback_calls == 10,
        "EOS medium adapter failure did not use the configured recovery", 3898);
  validate_rate_bundle(failed_rates, 3898);
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    require_condition(
          failed_rates[species].kappa_a_N == 0.0
                && failed_rates[species].kappa_a_E == 0.0,
          "transparent EOS adapter recovery published nontransparent rates", 3898);
  }

  // The callback may fill data, but it cannot turn a model on or off.
  fixture.result = ghl_success;
  fixture.change_use_switch = true;
  provider.failure_policy = ghl_neutrino_rate_failure_return_error;
  ghl_neutrino_rate_provider_cache_initialize(&failure_cache);
  initialize_sentinel_rates(failed_rates);
  const ghl_m1_neutrino_rates switch_rates_before[ghl_m1_neutrino_species_count]
        = { failed_rates[0], failed_rates[1], failed_rates[2] };
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &failure_cache, &diagnostics, eos, prims, failed_rates),
        ghl_error_nrpyleakage_medium_invalid, "EOS medium adapter use-switch mutation",
        3899);
  require_condition(
        same_rate_bundle(failed_rates, switch_rates_before)
              && !failure_cache.rates_valid,
        "EOS medium adapter changed mode selection or published partial output", 3899);
  fixture.change_use_switch = false;
  fixture.flip_recoil_switch = true;
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &failure_cache, &diagnostics, eos, prims, failed_rates),
        ghl_error_nrpyleakage_medium_invalid, "EOS medium adapter changed recoil mode",
        3899);
  require_condition(
        same_rate_bundle(failed_rates, switch_rates_before)
              && !failure_cache.rates_valid,
        "recoil mode rejection published rates", 3899);
}

static void test_production_alpha_scattering(
      const ghl_neutrino_rate_provider_context *restrict base_provider,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims) {
  /*
   * The test table is near saturation. Its explicit alpha
   * fraction plus the free nucleons exceed unity, so an enabled alpha
   * evaluation must detect the invalid composition and leave the outputs unchanged.
   * Reaching that guard also proves the provider requested the Xa column
   * at its evaluated coordinates.
   */
  ghl_neutrino_rate_provider_context alpha_provider = *base_provider;
  alpha_provider.medium.use_alpha_scattering = true;

  ghl_neutrino_rate_provider_cache baseline_cache;
  ghl_neutrino_rate_provider_cache_initialize(&baseline_cache);
  ghl_neutrino_rate_provider_diagnostics baseline_diagnostics = { 0 };
  ghl_m1_neutrino_rates baseline[ghl_m1_neutrino_species_count];
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              base_provider, &baseline_cache, &baseline_diagnostics, eos, prims,
              baseline),
        ghl_success, "alpha provider disabled baseline", 3220);
  validate_rate_bundle(baseline, 3220);
  require_condition(
        baseline_diagnostics.cache_misses == 1 && baseline_diagnostics.cache_hits == 0,
        "alpha provider baseline was not a fresh evaluation", 3220);

  ghl_m1_neutrino_rates guarded_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(guarded_rates);
  const ghl_m1_neutrino_rates guarded_before[ghl_m1_neutrino_species_count]
        = { guarded_rates[0], guarded_rates[1], guarded_rates[2] };
  ghl_neutrino_rate_provider_cache alpha_cache;
  ghl_neutrino_rate_provider_cache_initialize(&alpha_cache);
  const ghl_neutrino_rate_provider_cache alpha_cache_before = alpha_cache;
  ghl_neutrino_rate_provider_diagnostics alpha_diagnostics = { 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &alpha_provider, &alpha_cache, &alpha_diagnostics, eos, prims,
              guarded_rates),
        ghl_error_nrpyleakage_medium_invalid, "overcounted alpha composition", 3221);
  require_condition(
        same_rate_bundle(guarded_rates, guarded_before)
              && memcmp(&alpha_cache, &alpha_cache_before, sizeof(alpha_cache)) == 0
              && alpha_diagnostics.failures == 1
              && alpha_diagnostics.last_error == ghl_error_nrpyleakage_medium_invalid
              && alpha_diagnostics.cache_misses == 1
              && alpha_diagnostics.cache_hits == 0,
        "overcounted alpha evaluation was not transactional", 3221);

  // The same table also has positive X_h on top of its full free-nucleon
  // fraction. A coherent-scattering call must read its composition and
  // reject it without changing the rates or cache.
  ghl_neutrino_rate_provider_context coherent_provider = *base_provider;
  coherent_provider.medium.use_coherent_scattering = true;
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &coherent_provider, &alpha_cache, NULL, eos, prims, guarded_rates),
        ghl_error_nrpyleakage_medium_invalid, "overcounted heavy-nucleus composition",
        3221);
  require_condition(
        same_rate_bundle(guarded_rates, guarded_before)
              && !memcmp(&alpha_cache, &alpha_cache_before, sizeof alpha_cache),
        "overcounted coherent scattering was not transactional", 3221);

  // The alpha switch is provider-snapshot provenance: the same table key
  // must not hit a cache seeded with the switch off.
  ghl_neutrino_rate_provider_diagnostics provenance_diagnostics = { 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &alpha_provider, &baseline_cache, &provenance_diagnostics, eos, prims,
              guarded_rates),
        ghl_error_nrpyleakage_medium_invalid, "alpha cache provenance", 3222);
  require_condition(
        provenance_diagnostics.cache_hits == 0
              && provenance_diagnostics.cache_misses == 1,
        "alpha switch reused a disabled provider snapshot", 3222);
  // The failed enabled call cannot poison the seeded cache.
  ghl_neutrino_rate_provider_diagnostics restore_diagnostics = { 0 };
  ghl_m1_neutrino_rates restored[ghl_m1_neutrino_species_count];
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              base_provider, &baseline_cache, &restore_diagnostics, eos, prims,
              restored),
        ghl_success, "alpha provider cache restores", 3223);
  require_condition(
        restore_diagnostics.cache_hits == 1 && same_rate_bundle(restored, baseline),
        "failed alpha evaluation poisoned the seeded cache", 3223);

  // Disabling nucleon scattering also disables alpha scattering before the EOS
  // composition lookup, giving the same rates as when both are disabled.
  ghl_neutrino_rate_provider_context gated_baseline_provider = *base_provider;
  gated_baseline_provider.channel_mask &= ~ghl_neutrino_rate_channel_nucleon_scattering;
  ghl_neutrino_rate_provider_context gated_alpha_provider = gated_baseline_provider;
  gated_alpha_provider.medium.use_alpha_scattering = true;
  ghl_m1_neutrino_rates gated_baseline[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_rates gated_active[ghl_m1_neutrino_species_count];
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &gated_baseline_provider, NULL, NULL, eos, prims, gated_baseline),
        ghl_success, "scattering-gated alpha baseline", 3224);
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &gated_alpha_provider, NULL, NULL, eos, prims, gated_active),
        ghl_success, "scattering-gated alpha evaluation", 3225);
  require_condition(
        same_rate_bundle(gated_baseline, gated_active),
        "scattering mask reached the alpha composition lookup", 3226);

  ghl_neutrino_rate_provider_context gated_coherent_provider = gated_baseline_provider;
  gated_coherent_provider.medium.use_coherent_scattering = true;
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &gated_coherent_provider, NULL, NULL, eos, prims, gated_active),
        ghl_success, "scattering-gated heavy-nucleus evaluation", 3226);
  require_condition(
        same_rate_bundle(gated_baseline, gated_active),
        "scattering mask reached the heavy-nucleus composition lookup", 3226);

  // An explicit zero heavy fraction needs no mean nuclear mass or charge.
  // A positive fraction needs both, and the provider uses the adapter's
  // supplied values when all three fields are present.
  provider_medium_adapter_fixture composition_fixture = { .result = ghl_success };
  coherent_provider.medium_eos_adapter = provider_test_medium_adapter;
  coherent_provider.medium_eos_adapter_context = &composition_fixture;
  ghl_neutrino_rate_provider_cache supplied_cache;
  ghl_neutrino_rate_provider_cache_initialize(&supplied_cache);
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &coherent_provider, &supplied_cache, NULL, eos, prims, gated_active),
        ghl_success, "adapter supplied zero heavy-nucleus fraction", 3226);
  require_condition(
        same_rate_bundle(baseline, gated_active)
              && supplied_cache.rate_medium_snapshot.has_X_h
              && !supplied_cache.rate_medium_snapshot.has_Abar
              && !supplied_cache.rate_medium_snapshot.has_Zbar,
        "zero heavy fraction required nuclear mass or charge", 3226);

  composition_fixture.marker = DBL_EPSILON;
  composition_fixture.provide_composition = true;
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &coherent_provider, &supplied_cache, NULL, eos, prims, gated_active),
        ghl_success, "adapter supplied heavy-nucleus composition", 3226);
  require_condition(
        supplied_cache.rate_medium_snapshot.X_h == composition_fixture.marker
              && supplied_cache.rate_medium_snapshot.Abar == 56.0
              && supplied_cache.rate_medium_snapshot.Zbar == 26.0,
        "provider did not publish the supplied heavy-nucleus composition", 3226);

  // A callback cannot flip the provider-configured alpha switch.
  int flip_calls = 0;
  provider_medium_adapter_fixture flip_fixture = {
    .result = ghl_success,
    .marker = 0.0,
    .change_use_switch = false,
    .flip_alpha_switch = true,
    .calls = &flip_calls,
    .last_rho = NULL,
    .last_T = NULL,
    .last_Ye = NULL,
  };
  ghl_neutrino_rate_provider_context adapter_provider = *base_provider;
  adapter_provider.medium_eos_adapter = provider_test_medium_adapter;
  adapter_provider.medium_eos_adapter_context = &flip_fixture;
  ghl_neutrino_rate_provider_diagnostics flip_diagnostics = { 0 };
  initialize_sentinel_rates(guarded_rates);
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &adapter_provider, NULL, &flip_diagnostics, eos, prims, guarded_rates),
        ghl_error_nrpyleakage_medium_invalid, "alpha adapter switch flip", 3227);
  require_condition(
        flip_calls == 1 && flip_diagnostics.failures == 1
              && flip_diagnostics.last_error == ghl_error_nrpyleakage_medium_invalid,
        "alpha adapter switch flip was not rejected", 3227);
}

void test_table_provider(const char *table_path, const bool generated) {
  test_table_fd_tail_classifier();
  ghl_eos_parameters eos = { 0 };
  require_error(
        initialize_provider_eos(table_path, 2.0, &eos), ghl_success,
        "table initialization", 3000);
  require_condition(
        isfinite(eos.table_rho_min) && eos.table_rho_min > 0.0
              && eos.table_rho_min < eos.table_rho_max && isfinite(eos.table_T_min)
              && eos.table_T_min > 0.0 && eos.table_T_min < eos.table_T_max
              && eos.table_Y_e_min >= 0.0 && eos.table_Y_e_min < eos.table_Y_e_max,
        "table initialization published invalid bounds", 3000);

  ghl_neutrino_rate_provider_context provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_nrpyleakage(&provider), ghl_success,
        "table-backed provider initialization", 3000);
  ghl_neutrino_rate_provider_context default_provider;
  require_error(
        ghl_neutrino_rate_provider_initialize_default(&default_provider), ghl_success,
        "default production provider initialization", 3000);
  const int pair_families = ghl_neutrino_rate_channel_pair
                            | ghl_neutrino_rate_channel_plasmon
                            | ghl_neutrino_rate_channel_bremsstrahlung;
  const int default_additions = ghl_neutrino_rate_channel_heavy_pair
                                | ghl_neutrino_rate_channel_heavy_plasmon
                                | ghl_neutrino_rate_channel_heavy_bremsstrahlung
                                | ghl_neutrino_rate_channel_inelastic_scattering;
  require_condition(
        (provider.channel_mask & pair_families) == pair_families
              && default_provider.channel_mask
                       == ((provider.channel_mask & ~pair_families) | default_additions),
        "default and explicit providers selected the wrong pair, plasmon, "
        "bremsstrahlung, or "
        "inelastic scattering channels",
        3000);
  require_condition(
        default_provider.omit_heavy_inelastic_outside_material_domain
              && !provider.omit_heavy_inelastic_outside_material_domain,
        "default and explicit providers selected the wrong heavy scattering domain "
        "policy",
        3000);
  require_condition(
        default_provider.medium.disable_nc_recoil && !provider.medium.disable_nc_recoil,
        "default and explicit providers selected the wrong recoil policy", 3000);
  default_provider.channel_mask = provider.channel_mask;
  default_provider.medium.disable_nc_recoil = provider.medium.disable_nc_recoil;
  default_provider.omit_heavy_inelastic_outside_material_domain
        = provider.omit_heavy_inelastic_outside_material_domain;
  require_condition(
        memcmp(&default_provider, &provider, sizeof(provider)) == 0,
        "default initializer did not select the installed production provider", 3000);
  ghl_primitive_quantities context_prims = { 0 };
  context_prims.rho = sqrt(eos.table_rho_min * eos.table_rho_max);
  context_prims.temperature = sqrt(eos.table_T_min * eos.table_T_max);
  context_prims.Y_e = 0.5 * (eos.table_Y_e_min + eos.table_Y_e_max);
  context_prims.eps = 1.0;
  // Only the generated table has the composition used by the alpha test.
  if(generated) {
    test_production_alpha_scattering(&provider, &eos, &context_prims);
  }
  test_production_provider_context_validation(&provider, &eos, &context_prims);
  test_provider_medium_eos_adapter(&provider, &eos, &context_prims);

  // Check the provider inputs and the cache key.
  {
    ghl_m1_neutrino_rates boundary_rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(boundary_rates);
    const ghl_m1_neutrino_rates boundary_before[ghl_m1_neutrino_species_count]
          = { boundary_rates[0], boundary_rates[1], boundary_rates[2] };

    // Optional-output guards accept NULL directly.
    ghl_neutrino_rate_provider_cache_initialize(NULL);
    require_error(
          ghl_neutrino_rate_provider_initialize_default(NULL), ghl_error_m1_null_pointer,
          "NULL default provider initialization", 3002);
    require_error(
          ghl_neutrino_rate_provider_initialize_nrpyleakage(NULL),
          ghl_error_m1_null_pointer, "production NULL provider initialization", 3002);

    // Pass NULL for the provider, primitives and rates in turn.
    ghl_neutrino_rate_provider_cache boundary_cache;
    ghl_neutrino_rate_provider_cache_initialize(&boundary_cache);
    ghl_neutrino_rate_provider_diagnostics boundary_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                NULL, &boundary_cache, &boundary_diagnostics, &eos, &context_prims,
                boundary_rates),
          ghl_error_m1_null_pointer, "production NULL provider", 3002);
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &boundary_cache, &boundary_diagnostics, &eos, NULL,
                boundary_rates),
          ghl_error_m1_null_pointer, "production NULL primitives", 3003);
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &boundary_cache, &boundary_diagnostics, &eos, &context_prims,
                NULL),
          ghl_error_m1_null_pointer, "production NULL rates", 3004);
    require_condition(
          same_rate_bundle(boundary_rates, boundary_before),
          "production NULL boundary changed rates", 3004);

    // The provider must reject a nonfinite nu_x multiplicity.
    ghl_neutrino_rate_provider_context nan_multiplicity = provider;
    nan_multiplicity.nu_x_multiplicity = NAN;
    ghl_neutrino_rate_provider_diagnostics multiplicity_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &nan_multiplicity, &boundary_cache, &multiplicity_diagnostics, &eos,
                &context_prims, boundary_rates),
          ghl_error_m1_microphysics_failure, "production NaN multiplicity", 3005);

    // Check each invalid density and electron fraction separately during
    // validation.
    static const struct {
      double rho;
      double Ye;
      const char *label;
    } invalid_inputs[] = { { NAN, 0.5, "production NaN rho" },
                           { 0.0, 0.5, "production nonpositive rho" },
                           { -1.0, 0.5, "production negative rho" },
                           { 1.0, NAN, "production NaN electron fraction" },
                           { 1.0, -0.5, "production negative electron fraction" },
                           { 1.0, 1.5, "production super-unit electron fraction" } };
    for(size_t variant = 0; variant < sizeof(invalid_inputs) / sizeof(invalid_inputs[0]);
        ++variant) {
      ghl_primitive_quantities invalid_prims = context_prims;
      invalid_prims.rho = invalid_inputs[variant].rho;
      invalid_prims.Y_e = invalid_inputs[variant].Ye;
      ghl_neutrino_rate_provider_diagnostics invalid_diagnostics = { 0 };
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  &provider, &boundary_cache, &invalid_diagnostics, &eos, &invalid_prims,
                  boundary_rates),
            ghl_error_m1_microphysics_failure, invalid_inputs[variant].label,
            3006 + (int)variant);
      require_condition(
            same_rate_bundle(boundary_rates, boundary_before)
                  && invalid_diagnostics.failures == 1,
            "production invalid inputs were not transactional", 3006 + (int)variant);
    }

    // Check that the calculation succeeds when the caller omits the cache and
    // diagnostics.
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, NULL, NULL, &eos, &context_prims, boundary_rates),
          ghl_success, "production diagnostics-free call", 3012);
    validate_rate_bundle(boundary_rates, 3012);

    // Changing a provider or medium field requires recomputing the same rates.
    {
      const provider_medium_adapter_fixture snapshot_composition
            = { .result = ghl_success, .marker = 0.0, .provide_composition = true };
      ghl_neutrino_rate_provider_context seed_provider = provider;
      seed_provider.medium_eos_adapter = provider_test_medium_adapter;
      seed_provider.medium_eos_adapter_context = &snapshot_composition;
      ghl_m1_neutrino_rates seed_rates[ghl_m1_neutrino_species_count];
      enum {
        isolate_channel_mask,
        isolate_failure_policy,
        isolate_table_bounds_policy,
        isolate_nu_x_multiplicity,
        isolate_eos_generation,
        isolate_equilibrium_recovery_rate,
        isolate_omit_heavy,
        isolate_provider_recoil,
        isolate_alpha,
        isolate_medium_recoil,
        isolate_has_alpha,
        isolate_X_a,
        isolate_has_X_h,
        isolate_has_Abar,
        isolate_has_Zbar,
        isolate_Abar,
        isolate_Zbar,
        isolate_count
      };
      ghl_neutrino_rate_provider_cache seeded;
      ghl_neutrino_rate_provider_cache_initialize(&seeded);
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  &seed_provider, &seeded, NULL, &eos, &context_prims, seed_rates),
            ghl_success, "production cache seed", 3030);
      for(int variant = 0; variant < isolate_count; ++variant) {
        ghl_neutrino_rate_provider_cache isolate_cache = seeded;
        switch(variant) {
          case isolate_channel_mask:
            isolate_cache.provider_snapshot.channel_mask = 0;
            break;
          case isolate_failure_policy:
            isolate_cache.provider_snapshot.failure_policy
                  = ghl_neutrino_rate_failure_transparent;
            break;
          case isolate_table_bounds_policy:
            isolate_cache.provider_snapshot.table_bounds_policy
                  = ghl_neutrino_rate_table_bounds_clamp;
            break;
          case isolate_nu_x_multiplicity:
            isolate_cache.provider_snapshot.nu_x_multiplicity = 2.0;
            break;
          case isolate_eos_generation:
            isolate_cache.provider_snapshot.eos_generation += 1;
            break;
          case isolate_equilibrium_recovery_rate:
            isolate_cache.provider_snapshot.equilibrium_recovery_rate = 0.5;
            break;
          case isolate_omit_heavy:
            isolate_cache.provider_snapshot.omit_heavy_inelastic_outside_material_domain
                  ^= true;
            break;
          case isolate_provider_recoil:
            isolate_cache.provider_snapshot.medium.disable_nc_recoil ^= true;
            break;
          case isolate_alpha:
            isolate_cache.rate_medium_snapshot.use_alpha_scattering ^= true;
            break;
          case isolate_medium_recoil:
            isolate_cache.rate_medium_snapshot.disable_nc_recoil ^= true;
            break;
          case isolate_has_alpha:
            isolate_cache.rate_medium_snapshot.has_X_a ^= true;
            break;
          case isolate_X_a:
            isolate_cache.rate_medium_snapshot.X_a += .25;
            break;
          case isolate_has_X_h:
            isolate_cache.rate_medium_snapshot.has_X_h ^= true;
            break;
          case isolate_has_Abar:
            isolate_cache.rate_medium_snapshot.has_Abar ^= true;
            break;
          case isolate_has_Zbar:
            isolate_cache.rate_medium_snapshot.has_Zbar ^= true;
            break;
          case isolate_Abar:
            isolate_cache.rate_medium_snapshot.Abar += 1.;
            break;
          case isolate_Zbar:
            isolate_cache.rate_medium_snapshot.Zbar += 1.;
            break;
        }
        ghl_m1_neutrino_rates isolate_rates[ghl_m1_neutrino_species_count];
        ghl_neutrino_rate_provider_diagnostics isolate_diagnostics = { 0 };
        require_error(
              ghl_neutrino_rate_provider_compute_cell(
                    &seed_provider, &isolate_cache, &isolate_diagnostics, &eos,
                    &context_prims, isolate_rates),
              ghl_success, "production isolate-field miss", 3030 + variant);
        require_condition(
              isolate_diagnostics.cache_hits == 0
                    && isolate_diagnostics.cache_misses == 1
                    && same_rate_bundle(seed_rates, isolate_rates),
              "production snapshot-field change reused the cache", 3030 + variant);
        validate_rate_bundle(isolate_rates, 3030 + variant);
      }

      // Only the thermodynamic validity flag changed. The recomputed record
      // still matches the key for the cached rates, so the rates can be reused.
      ghl_neutrino_rate_provider_cache validity_cache;
      ghl_neutrino_rate_provider_cache_initialize(&validity_cache);
      ghl_neutrino_rate_provider_diagnostics validity_seed_diagnostics = { 0 };
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  &seed_provider, &validity_cache, &validity_seed_diagnostics, &eos,
                  &context_prims, seed_rates),
            ghl_success, "production validity-flag seed", 3040);
      ghl_neutrino_rate_provider_cache stale_thermo_cache = validity_cache;
      stale_thermo_cache.thermo_valid = false;
      ghl_m1_neutrino_rates stale_thermo_rates[ghl_m1_neutrino_species_count];
      ghl_neutrino_rate_provider_diagnostics stale_thermo_diagnostics = { 0 };
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  &seed_provider, &stale_thermo_cache, &stale_thermo_diagnostics, &eos,
                  &context_prims, stale_thermo_rates),
            ghl_success, "production stale thermo record call", 3041);
      require_condition(
            stale_thermo_diagnostics.cache_hits == 1,
            "production stale thermo record was reused", 3041);
    }

    /*
     * Trailing electron-fraction operands: seed on one key, then change only
     * Ye.  The first call evaluates rho and temperature before Ye rejects the
     * thermodynamic key; after the recomputed record moves the key, the
     * successful second call evaluates the same leading operands before Ye
     * rejects the key for the cached rates.
     */
    {
      ghl_neutrino_rate_provider_cache ye_key_cache;
      ghl_neutrino_rate_provider_cache_initialize(&ye_key_cache);
      ghl_neutrino_rate_provider_diagnostics ye_seed_diagnostics = { 0 };
      ghl_neutrino_rate_provider_context ye_seed_provider = provider;
      ghl_m1_neutrino_rates ye_seed_rates[ghl_m1_neutrino_species_count];
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  &ye_seed_provider, &ye_key_cache, &ye_seed_diagnostics, &eos,
                  &context_prims, ye_seed_rates),
            ghl_success, "production trailing-Ye seed", 3042);
      ghl_primitive_quantities changed_ye_prims = context_prims;
      changed_ye_prims.Y_e = 0.5 * (context_prims.Y_e + eos.table_Y_e_max);
      ghl_m1_neutrino_rates changed_ye_rates[ghl_m1_neutrino_species_count];
      ghl_neutrino_rate_provider_diagnostics changed_ye_diagnostics = { 0 };
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  &ye_seed_provider, &ye_key_cache, &changed_ye_diagnostics, &eos,
                  &changed_ye_prims, changed_ye_rates),
            ghl_success, "production trailing-Ye thermo miss", 3043);
      require_condition(
            changed_ye_diagnostics.cache_hits == 0
                  && changed_ye_diagnostics.cache_misses == 1,
            "production trailing-Ye call reused the thermo record", 3043);
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  &ye_seed_provider, &ye_key_cache, &changed_ye_diagnostics, &eos,
                  &changed_ye_prims, changed_ye_rates),
            ghl_success, "production trailing-Ye rates hit", 3044);
      validate_rate_bundle(changed_ye_rates, 3044);
    }

    // Cache-identity false edges: same cache, changed thermodynamics key.
    ghl_neutrino_rate_provider_cache identity_cache;
    ghl_neutrino_rate_provider_cache_initialize(&identity_cache);
    ghl_m1_neutrino_rates identity_first[ghl_m1_neutrino_species_count];
    ghl_neutrino_rate_provider_diagnostics identity_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &identity_cache, &identity_diagnostics, &eos, &context_prims,
                identity_first),
          ghl_success, "production identity cache seed", 3013);
    ghl_primitive_quantities shifted_prims = context_prims;
    shifted_prims.rho = 0.8 * context_prims.rho;
    ghl_m1_neutrino_rates identity_second[ghl_m1_neutrino_species_count];
    ghl_neutrino_rate_provider_diagnostics shifted_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &identity_cache, &shifted_diagnostics, &eos, &shifted_prims,
                identity_second),
          ghl_success, "production identity cache miss", 3013);
    require_condition(
          shifted_diagnostics.cache_misses == 1 && shifted_diagnostics.cache_hits == 0,
          "production changed-thermo call did not miss the cache", 3013);
    // Same rho, changed temperature and electron fraction drive the
    // two comparisons in the thermodynamic cache key independently.
    ghl_primitive_quantities shifted_temperature = context_prims;
    double admitted_max_temperature = eos.table_T_max;
#if NRPyLeakage_enable_nc_recoil_form_factors
    // This cache-key check needs two valid material states. The recoil
    // table covers only 0.1 through 50 MeV, even when the EOS extends higher.
    admitted_max_temperature = fmin(admitted_max_temperature, 50.0);
#endif
    shifted_temperature.temperature
          = 0.5 * (context_prims.temperature + admitted_max_temperature);
    ghl_m1_neutrino_rates temperature_rates[ghl_m1_neutrino_species_count];
    ghl_neutrino_rate_provider_diagnostics temperature_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &identity_cache, &temperature_diagnostics, &eos,
                &shifted_temperature, temperature_rates),
          ghl_success, "production changed-temperature cache miss", 3013);
    require_condition(
          temperature_diagnostics.cache_misses == 1
                && temperature_diagnostics.cache_hits == 0,
          "production changed-temperature call reused the cache", 3013);
#if NRPyLeakage_enable_nc_recoil_form_factors
    if(eos.table_T_max > 50.0) {
      ghl_primitive_quantities outside_recoil_domain = context_prims;
      outside_recoil_domain.temperature = 0.5 * (50.0 + eos.table_T_max);
      ghl_m1_neutrino_rates rejected_rates[ghl_m1_neutrino_species_count];
      memset(rejected_rates, 0, sizeof rejected_rates);
      unsigned char before[sizeof rejected_rates];
      memcpy(before, rejected_rates, sizeof before);
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  &provider, &identity_cache, NULL, &eos, &outside_recoil_domain,
                  rejected_rates),
            ghl_error_m1_microphysics_failure, "production recoil temperature bound",
            3013);
      require_condition(
            memcmp(before, rejected_rates, sizeof before) == 0,
            "out-of-domain recoil changed output rates", 3013);
    }
#endif
    ghl_primitive_quantities shifted_ye = context_prims;
    shifted_ye.Y_e = 0.5 * (context_prims.Y_e + eos.table_Y_e_max);
    ghl_m1_neutrino_rates ye_rates[ghl_m1_neutrino_species_count];
    ghl_neutrino_rate_provider_diagnostics ye_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &identity_cache, &ye_diagnostics, &eos, &shifted_ye,
                ye_rates),
          ghl_success, "production changed-Ye cache miss", 3013);

    // Each differing provider-configuration field breaks cache provenance on
    // its own comparison term.
    static const struct {
      const char *label;
      void (*mutate)(ghl_neutrino_rate_provider_context *restrict);
    } configuration_variants[] = { { 0 } };
    (void)configuration_variants;
    ghl_neutrino_rate_provider_context masked_provider = provider;
    masked_provider.channel_mask = 0;
    ghl_m1_neutrino_rates masked_rates[ghl_m1_neutrino_species_count];
    ghl_neutrino_rate_provider_diagnostics masked_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &masked_provider, &identity_cache, &masked_diagnostics, &eos,
                &context_prims, masked_rates),
          ghl_success, "production mask-changed provenance", 3014);
    require_condition(
          masked_diagnostics.cache_misses == 1,
          "production mask-changed call did not miss the cache", 3014);
    ghl_neutrino_rate_provider_context bounds_provider = provider;
    bounds_provider.table_bounds_policy = ghl_neutrino_rate_table_bounds_clamp;
    ghl_m1_neutrino_rates bounds_rates[ghl_m1_neutrino_species_count];
    ghl_neutrino_rate_provider_diagnostics bounds_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &bounds_provider, &identity_cache, &bounds_diagnostics, &eos,
                &context_prims, bounds_rates),
          ghl_success, "production bounds-changed provenance", 3014);
    ghl_neutrino_rate_provider_context policy_provider = provider;
    policy_provider.failure_policy = ghl_neutrino_rate_failure_transparent;
    ghl_m1_neutrino_rates policy_rates[ghl_m1_neutrino_species_count];
    ghl_neutrino_rate_provider_diagnostics policy_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &policy_provider, &identity_cache, &policy_diagnostics, &eos,
                &context_prims, policy_rates),
          ghl_success, "production policy-changed provenance", 3014);
    ghl_neutrino_rate_provider_context recovery_provider = provider;
    recovery_provider.equilibrium_recovery_rate = 0.5;
    ghl_m1_neutrino_rates recovery_rates[ghl_m1_neutrino_species_count];
    ghl_neutrino_rate_provider_diagnostics recovery_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &recovery_provider, &identity_cache, &recovery_diagnostics, &eos,
                &context_prims, recovery_rates),
          ghl_success, "production recovery-changed provenance", 3014);

    // A failed context validation with a NULL diagnostics output still
    // fails without writing any output.
    ghl_neutrino_rate_provider_context invalid_context_provider = provider;
    invalid_context_provider.channel_mask |= 1 << 20;
    ghl_m1_neutrino_rates invalid_context_rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(invalid_context_rates);
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &invalid_context_provider, &identity_cache, NULL, &eos, &context_prims,
                invalid_context_rates),
          ghl_error_m1_microphysics_failure,
          "production invalid context without diagnostics", 3016);
  }

  ghl_neutrino_rate_provider_cache cache;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  // Keep a populated cache even when the first random cell is rejected, and
  // ensure this invocation performs a successful table-backed validation.
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &eos, &context_prims, rates),
        ghl_success, "random table provider control", 3000);
  validate_rate_bundle(rates, 3000);
  // The logarithmic LTE calculation supports the dilute neutrino tail.
  // Its degeneracy exceeds the table domain for recoil corrections to free
  // nucleon scattering. The second case probes the positron tail.
  const bool recoil_enabled
        = NRPyLeakage_enable_nc_recoil_form_factors && !provider.medium.disable_nc_recoil
          && (provider.channel_mask & ghl_neutrino_rate_channel_nucleon_scattering);
  for(int tail_case = 0; tail_case < 2; ++tail_case) {
    ghl_neutrino_rate_provider_cache tail_cache = cache;
    tail_cache.rates_valid = false;
    tail_cache.mu_e = tail_case == 0 ? 0.0 : 940.0 * context_prims.temperature;
    tail_cache.muhat = tail_case == 0 ? 818.5536117177104 * context_prims.temperature
                                      : tail_cache.mu_e;
    const ghl_neutrino_rate_provider_cache tail_cache_before = tail_cache;
    const bool rejected = table_fd_tail_rejection_reason(
                                context_prims.temperature, tail_cache.muhat,
                                tail_cache.mu_e, provider.channel_mask,
                                recoil_enabled && (cache.X_n > 0.0 || cache.X_p > 0.0))
                          != NULL;
    ghl_m1_neutrino_rates tail_rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(tail_rates);
    ghl_m1_neutrino_rates tail_rates_before[ghl_m1_neutrino_species_count];
    memcpy(tail_rates_before, tail_rates, sizeof(tail_rates));
    ghl_neutrino_rate_provider_diagnostics tail_diagnostics = { 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &tail_cache, &tail_diagnostics, &eos, &context_prims,
                tail_rates),
          rejected ? ghl_error_m1_microphysics_failure : ghl_success,
          "cached FD tail disposition", 3062 + tail_case);
    if(rejected) {
      require_condition(
            memcmp(&tail_cache, &tail_cache_before, sizeof(tail_cache)) == 0
                  && same_rate_bundle(tail_rates, tail_rates_before)
                  && tail_diagnostics.failures == 1
                  && tail_diagnostics.last_error == ghl_error_m1_microphysics_failure
                  && tail_diagnostics.last_recovery == ghl_neutrino_rate_recovery_none,
            "cached FD tail rejection violated the failure transaction",
            3062 + tail_case);
    }
    else {
      validate_rate_bundle(tail_rates, 3062 + tail_case);
      const int pair = ghl_m1_neutrino_pair_process_pair;
      require_condition(
            tail_cache.rates_valid && tail_diagnostics.failures == 0
                  && tail_diagnostics.last_recovery == ghl_neutrino_rate_recovery_none
                  && tail_rates[0].eta_N_pair[pair] == tail_rates[1].eta_N_pair[pair],
            "cached FD tail failed to publish a balanced bundle", 3062 + tail_case);
      // For T <= 10^3 MeV, even the unblocked pair moments in code units
      // lie below half of the least subnormal. At eta_e=940 the electron
      // moments grow polynomially while the positron moments carry exp(-940).
      if(tail_case == 1 && context_prims.temperature <= 1.0e3) {
        require_condition(
              tail_rates[0].eta_N_pair[pair] == 0.0
                    && tail_rates[0].eta_E_pair[pair] == 0.0
                    && tail_rates[1].eta_E_pair[pair] == 0.0,
              "scaled electron-positron tail did not round to zero", 3063);
      }
    }
  }
  m1_test_rng table_rng = { .state = UINT64_C(0x4d315f5441424c45) };

  for(int case_index = 0; case_index < TABLE_RANDOM_CASES; ++case_index) {
    const double rho_fraction = m1_test_rng_between(&table_rng, 0.05, 0.95);
    const double temperature_fraction = m1_test_rng_between(&table_rng, 0.05, 0.95);
    const double ye_fraction = m1_test_rng_between(&table_rng, 0.05, 0.95);
    ghl_primitive_quantities prims = { 0 };
    prims.rho
          = exp(log(eos.table_rho_min)
                + rho_fraction * (log(eos.table_rho_max) - log(eos.table_rho_min)));
    prims.temperature
          = exp(log(eos.table_T_min)
                + temperature_fraction * (log(eos.table_T_max) - log(eos.table_T_min)));
    prims.Y_e
          = eos.table_Y_e_min + ye_fraction * (eos.table_Y_e_max - eos.table_Y_e_min);
    prims.eps = 1.0;
    double muhat, mu_e, mu_p, mu_n, X_n, X_p;
    require_error(
          ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T(
                &eos, prims.rho, prims.Y_e, prims.temperature, &muhat, &mu_e, &mu_p,
                &mu_n, &X_n, &X_p),
          ghl_success, "random table classifier thermodynamics", 3001 + case_index);
    const double negative_eta = -fabs((mu_e - muhat) / prims.temperature);
    const char *rejection_reason = table_fd_tail_rejection_reason(
          prims.temperature, muhat, mu_e, provider.channel_mask,
          recoil_enabled && (X_n > 0.0 || X_p > 0.0));
    const bool expected_rejection = rejection_reason != NULL;
    initialize_sentinel_rates(rates);
    ghl_m1_neutrino_rates rates_before[ghl_m1_neutrino_species_count];
    memcpy(rates_before, rates, sizeof(rates));
    const ghl_neutrino_rate_provider_cache cache_before = cache;
    const ghl_neutrino_rate_provider_diagnostics diagnostics_before = diagnostics;
    const ghl_error_codes_t error = ghl_neutrino_rate_provider_compute_cell(
          &provider, &cache, &diagnostics, &eos, &prims, rates);
    if(error != (expected_rejection ? ghl_error_m1_microphysics_failure : ghl_success)) {
      ghl_warn(
            "Table sample %d: rho=%.17g T=%.17g Ye=%.17g eta_tail=%.17g (%s)\n",
            case_index, prims.rho, prims.temperature, prims.Y_e, negative_eta,
            expected_rejection ? rejection_reason : "no rejection proof");
    }
    require_error(
          error, expected_rejection ? ghl_error_m1_microphysics_failure : ghl_success,
          "random table provider call", 3001 + case_index);
    if(expected_rejection) {
      require_condition(
            memcmp(&cache, &cache_before, sizeof(cache)) == 0
                  && same_rate_bundle(rates, rates_before),
            "random table rejection changed staged outputs", 3001 + case_index);
      require_condition(
            diagnostics.failures == diagnostics_before.failures + 1
                  && diagnostics.last_error == error
                  && diagnostics.last_recovery == ghl_neutrino_rate_recovery_none,
            "random table rejection diagnostics are incomplete", 3001 + case_index);
      continue;
    }
    validate_rate_bundle(rates, 3001 + case_index);
    require_condition(
          diagnostics.beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_nue]
                && diagnostics.beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_anue],
          "table provider omitted beta Kirchhoff diagnostics", 3001 + case_index);
    for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
      require_condition(
            rates[ghl_m1_neutrino_nue].eta_N_pair[process] >= 0.0
                  && rates[ghl_m1_neutrino_anue].eta_N_pair[process] >= 0.0
                  && rates[ghl_m1_neutrino_nue].eta_E_pair[process] >= 0.0
                  && rates[ghl_m1_neutrino_anue].eta_E_pair[process] >= 0.0
                  && isfinite(rates[ghl_m1_neutrino_nue].eta_N_pair[process])
                  && isfinite(rates[ghl_m1_neutrino_anue].eta_N_pair[process])
                  && isfinite(rates[ghl_m1_neutrino_nue].eta_E_pair[process])
                  && isfinite(rates[ghl_m1_neutrino_anue].eta_E_pair[process]),
            "table provider published invalid electron pair process rates",
            3001 + case_index);
      require_condition(
            fabs(rates[ghl_m1_neutrino_nue].eta_N_pair[process]
                 - rates[ghl_m1_neutrino_anue].eta_N_pair[process])
                  <= 2.0e-12
                           * fmax(
                                 1.0, fmax(fabs(rates[ghl_m1_neutrino_nue]
                                                      .eta_N_pair[process]),
                                           fabs(rates[ghl_m1_neutrino_anue]
                                                      .eta_N_pair[process]))),
            "table provider broke shared electron number emissivity", 3001 + case_index);
      require_condition(
            rates[ghl_m1_neutrino_nux].eta_N_pair[process] == 0.0
                  && rates[ghl_m1_neutrino_nux].eta_E_pair[process] == 0.0,
            "table provider populated nu_x process arrays", 3001 + case_index);
    }
  }

  // Each channel can be disabled independently. Exercise masks that
  // enter the raw-rate assembly with a single channel as well as the empty
  // mask, so every species/channel predicate is observed true and false.
  const int production_channel_masks[]
        = { 0,
            ghl_neutrino_rate_channel_charged_current,
            ghl_neutrino_rate_channel_nucleon_scattering,
            ghl_neutrino_rate_channel_pair,
            ghl_neutrino_rate_channel_plasmon,
            ghl_neutrino_rate_channel_bremsstrahlung,
            ghl_neutrino_rate_channel_pair | ghl_neutrino_rate_channel_plasmon,
            ghl_neutrino_rate_channel_pair | ghl_neutrino_rate_channel_bremsstrahlung,
            ghl_neutrino_rate_channel_plasmon
                  | ghl_neutrino_rate_channel_bremsstrahlung };
  const int saved_channel_mask = provider.channel_mask;
  for(size_t mask_index = 0; mask_index < sizeof(production_channel_masks)
                                                / sizeof(production_channel_masks[0]);
      ++mask_index) {
    provider.channel_mask = production_channel_masks[mask_index];
    ghl_neutrino_rate_provider_cache mask_cache;
    ghl_neutrino_rate_provider_cache_initialize(&mask_cache);
    ghl_neutrino_rate_provider_diagnostics mask_diagnostics = { 0 };
    ghl_m1_neutrino_rates mask_rates[ghl_m1_neutrino_species_count];
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &mask_cache, &mask_diagnostics, &eos, &context_prims,
                mask_rates),
          ghl_success, "production channel-mask assembly", 3030 + (int)mask_index);
    validate_rate_bundle(mask_rates, 3030 + (int)mask_index);
    require_condition(
          mask_diagnostics.cache_misses == 1 && mask_diagnostics.cache_hits == 0,
          "production channel-mask call did not publish a fresh bundle",
          3030 + (int)mask_index);
  }
  provider.channel_mask = saved_channel_mask;

  // A repeated table key must reuse the cached thermodynamics and final rates.
  ghl_primitive_quantities cached_prims = { 0 };
  cached_prims.rho = sqrt(eos.table_rho_min * eos.table_rho_max);
  cached_prims.temperature = sqrt(eos.table_T_min * eos.table_T_max);
  cached_prims.Y_e = 0.5 * (eos.table_Y_e_min + eos.table_Y_e_max);
  cached_prims.eps = 1.0;

  /*
   * The provider looks up the table values and passes the resulting EOS
   * quantities through the strict adapter.  Corrupt only the interpolation
   * corners in memory, check that a failed call leaves the outputs unchanged, and
   * restore the table entries before the next case.
   */
  const int malformed_table_keys[]
        = { NRPyEOS_mu_e_key, NRPyEOS_X_n_key, NRPyEOS_X_p_key, NRPyEOS_mu_p_key,
            NRPyEOS_mu_n_key, NRPyEOS_X_n_key, NRPyEOS_X_p_key };
  const double malformed_table_values[]
        = { NAN, -1.0e-6, 1.0 + 1.0e-6, NAN, NAN, NAN, NAN };
  const char *const malformed_table_names[]
        = { "table NaN chemical potential",     "table negative neutron fraction",
            "table super-unit proton fraction", "table NaN proton potential",
            "table NaN neutron potential",      "table NaN neutron fraction",
            "table NaN proton fraction" };
  for(size_t malformed = 0;
      malformed < sizeof(malformed_table_keys) / sizeof(malformed_table_keys[0]);
      ++malformed) {
    double saved_table_corners[8];
    provider_set_table_corners(
          &eos, malformed_table_keys[malformed], malformed_table_values[malformed],
          saved_table_corners);
    ghl_neutrino_rate_provider_cache malformed_cache;
    ghl_neutrino_rate_provider_cache_initialize(&malformed_cache);
    const ghl_neutrino_rate_provider_cache malformed_cache_before = malformed_cache;
    ghl_m1_neutrino_rates malformed_rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(malformed_rates);
    const ghl_m1_neutrino_rates malformed_rates_before[ghl_m1_neutrino_species_count]
          = { malformed_rates[0], malformed_rates[1], malformed_rates[2] };
    ghl_neutrino_rate_provider_diagnostics malformed_diagnostics = { 0 };
    const ghl_error_codes_t malformed_table_error
          = ghl_neutrino_rate_provider_compute_cell(
                &provider, &malformed_cache, &malformed_diagnostics, &eos, &cached_prims,
                malformed_rates);
    require_error(
          malformed_table_error, ghl_error_m1_microphysics_failure,
          malformed_table_names[malformed], 3150 + malformed);
    require_condition(
          memcmp(&malformed_cache, &malformed_cache_before, sizeof(malformed_cache)) == 0
                && same_rate_bundle(malformed_rates, malformed_rates_before)
                && malformed_diagnostics.failures == 1
                && malformed_diagnostics.last_error == malformed_table_error,
          "malformed table changed public provider outputs", 3150 + malformed);
    provider_restore_table_corners(
          &eos, malformed_table_keys[malformed], saved_table_corners);
  }

  const double fraction_roundoff = nrpyleakage_fraction_roundoff_envelope();
  double saved_roundoff_table_corners[8];
  provider_set_table_corners(
        &eos, NRPyEOS_X_n_key, -fraction_roundoff, saved_roundoff_table_corners);
  ghl_neutrino_rate_provider_cache roundoff_cache;
  ghl_neutrino_rate_provider_cache_initialize(&roundoff_cache);
  ghl_neutrino_rate_provider_diagnostics roundoff_diagnostics = { 0 };
  ghl_m1_neutrino_rates roundoff_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(roundoff_rates);
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &roundoff_cache, &roundoff_diagnostics, &eos, &cached_prims,
              roundoff_rates),
        ghl_success, "table roundoff composition", 3153);
  validate_rate_bundle(roundoff_rates, 3153);
  require_condition(
        roundoff_cache.thermo_valid && roundoff_cache.X_n == 0.0
              && roundoff_cache.X_p > 0.0 && roundoff_cache.X_p <= 1.0,
        "table roundoff composition was not normalized in the cache", 3153);
  provider_restore_table_corners(&eos, NRPyEOS_X_n_key, saved_roundoff_table_corners);

  // Re-run the same table point with exact zero corners and an independent
  // cache. Both calls must give identical rates after normalization.
  double saved_exact_table_corners[8];
  provider_set_table_corners(&eos, NRPyEOS_X_n_key, 0.0, saved_exact_table_corners);
  ghl_neutrino_rate_provider_cache exact_cache;
  ghl_neutrino_rate_provider_cache_initialize(&exact_cache);
  ghl_neutrino_rate_provider_diagnostics exact_diagnostics = { 0 };
  ghl_m1_neutrino_rates exact_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(exact_rates);
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &exact_cache, &exact_diagnostics, &eos, &cached_prims,
              exact_rates),
        ghl_success, "table exact normalized composition", 3154);
  validate_rate_bundle(exact_rates, 3154);
  require_condition(
        same_rate_bundle(roundoff_rates, exact_rates),
        "table roundoff rates differ from exact normalized rates", 3154);
  provider_restore_table_corners(&eos, NRPyEOS_X_n_key, saved_exact_table_corners);

  ghl_neutrino_rate_provider_cache_initialize(&cache);
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  ghl_m1_neutrino_rates first[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_rates second[ghl_m1_neutrino_species_count];
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &eos, &cached_prims, first),
        ghl_success, "table cache seed", 3041);
  validate_rate_bundle(first, 3041);
  require_condition(
        diagnostics.cache_misses == 1 && diagnostics.cache_hits == 0 && cache.rates_valid
              && cache.thermo_valid,
        "table cache seed did not publish a complete production record", 3041);
  double seeded_beta_kirchhoff_relative_mismatch[ghl_m1_neutrino_species_count];
  bool seeded_beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_species_count];
  memcpy(
        seeded_beta_kirchhoff_relative_mismatch,
        diagnostics.beta_kirchhoff_relative_mismatch,
        sizeof(seeded_beta_kirchhoff_relative_mismatch));
  memcpy(
        seeded_beta_kirchhoff_mismatch_valid, diagnostics.beta_kirchhoff_mismatch_valid,
        sizeof(seeded_beta_kirchhoff_mismatch_valid));
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &eos, &cached_prims, second),
        ghl_success, "table cache hit", 3041);
  require_condition(
        diagnostics.cache_hits == 1 && same_rate_bundle(first, second),
        "table cache hit was not exact", 3041);
  require_condition(
        memcmp(
              diagnostics.beta_kirchhoff_relative_mismatch,
              seeded_beta_kirchhoff_relative_mismatch,
              sizeof(seeded_beta_kirchhoff_relative_mismatch))
                    == 0
              && memcmp(
                       diagnostics.beta_kirchhoff_mismatch_valid,
                       seeded_beta_kirchhoff_mismatch_valid,
                       sizeof(seeded_beta_kirchhoff_mismatch_valid))
                       == 0,
        "production cache hit did not preserve its table diagnostics", 3041);

  // A missing primitive temperature is recovered through the table's
  // inverse EOS using an independently obtained table-consistent epsilon.
  double recovery_eps = NAN;
  require_error(
        NRPyEOS_eps_from_rho_Ye_T(
              &eos, cached_prims.rho, cached_prims.Y_e, cached_prims.temperature,
              &recovery_eps),
        ghl_success, "table-consistent recovery epsilon", 3044);
  ghl_primitive_quantities recovered_temperature = cached_prims;
  recovered_temperature.temperature = NAN;
  recovered_temperature.eps = recovery_eps;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &eos, &recovered_temperature, rates),
        ghl_success, "table temperature recovery", 3044);
  validate_rate_bundle(rates, 3044);
  recovered_temperature.temperature = 0.0;
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, NULL, NULL, &eos, &recovered_temperature, rates),
        ghl_success, "zero table temperature recovery", 3812);
  require_condition(
        cache.thermo_valid && isfinite(cache.thermo_T) && cache.thermo_T > 0.0,
        "table temperature recovery did not publish thermodynamics", 3044);

  ghl_eos_parameters missing_ye_bounds = eos;
  missing_ye_bounds.table_Y_e_min = 0.0;
  missing_ye_bounds.table_Y_e_max = 0.0;
  missing_ye_bounds.Y_e_min = NAN;
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, NULL, NULL, &missing_ye_bounds, &cached_prims, rates),
        ghl_error_m1_microphysics_failure, "missing zero-based Ye table bounds", 3824);

  // The legacy bound fields are a supported fallback when table-specific
  // bounds are absent. Use the table limits as the fallback
  // values so the EOS interpolation still sees the same table.
  ghl_eos_parameters fallback_bounds = eos;
  fallback_bounds.rho_min = eos.table_rho_min;
  fallback_bounds.rho_max = eos.table_rho_max;
  fallback_bounds.T_min = eos.table_T_min;
  fallback_bounds.T_max = eos.table_T_max;
  fallback_bounds.Y_e_min = eos.table_Y_e_min;
  fallback_bounds.Y_e_max = eos.table_Y_e_max;
  fallback_bounds.table_rho_min = 0.0;
  fallback_bounds.table_rho_max = 0.0;
  fallback_bounds.table_T_min = 0.0;
  fallback_bounds.table_T_max = 0.0;
  fallback_bounds.table_Y_e_min = -1.0;
  fallback_bounds.table_Y_e_max = 0.0;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  const ghl_neutrino_rate_provider_cache fallback_cache_before = cache;
  const ghl_m1_neutrino_rates fallback_rates_before[ghl_m1_neutrino_species_count]
        = { rates[0], rates[1], rates[2] };
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  const ghl_error_codes_t fallback_error = ghl_neutrino_rate_provider_compute_cell(
        &provider, &cache, &diagnostics, &fallback_bounds, &cached_prims, rates);
  require_error(
        fallback_error, ghl_error_table_max_rho, "legacy table-bound fallback", 3045);
  require_condition(
        memcmp(&cache, &fallback_cache_before, sizeof(cache)) == 0
              && same_rate_bundle(rates, fallback_rates_before),
        "invalid legacy table bounds changed transactional outputs", 3045);

  // Malformed table metadata is rejected before the EOS callback and leaves
  // both the cache and the caller's rates unchanged.
  ghl_eos_parameters malformed_bounds = eos;
  malformed_bounds.table_T_min = NAN;
  malformed_bounds.T_min = NAN;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  const ghl_neutrino_rate_provider_cache malformed_cache_before = cache;
  ghl_m1_neutrino_rates malformed_rates[ghl_m1_neutrino_species_count];
  initialize_sentinel_rates(malformed_rates);
  const ghl_m1_neutrino_rates malformed_rates_before[ghl_m1_neutrino_species_count]
        = { malformed_rates[0], malformed_rates[1], malformed_rates[2] };
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &malformed_bounds, &cached_prims,
              malformed_rates),
        ghl_error_m1_microphysics_failure, "malformed table bounds", 3046);
  require_condition(
        memcmp(&cache, &malformed_cache_before, sizeof(cache)) == 0
              && same_rate_bundle(malformed_rates, malformed_rates_before),
        "malformed table bounds changed transactional outputs", 3046);

  // Temperature recovery validates table metadata before the inverse EOS.
  ghl_eos_parameters malformed_recovery_bounds = eos;
  malformed_recovery_bounds.table_T_min = NAN;
  malformed_recovery_bounds.T_min = NAN;
  ghl_primitive_quantities malformed_recovery_prims = cached_prims;
  malformed_recovery_prims.temperature = NAN;
  malformed_recovery_prims.eps = 1.0;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  initialize_sentinel_rates(malformed_rates);
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &malformed_recovery_bounds,
              &malformed_recovery_prims, malformed_rates),
        ghl_error_m1_microphysics_failure, "malformed recovery temperature bounds",
        3047);

  static const char *const recovery_failure_names[]
        = { "nonfinite upper recovery temperature bound",
            "nonpositive lower recovery temperature bound",
            "reversed recovery temperature bounds", "nonfinite recovery epsilon" };
  for(size_t recovery_case = 0;
      recovery_case < sizeof(recovery_failure_names) / sizeof(recovery_failure_names[0]);
      ++recovery_case) {
    ghl_eos_parameters bad_recovery = eos;
    ghl_primitive_quantities bad_recovery_prims = cached_prims;
    bad_recovery_prims.temperature = NAN;
    bad_recovery_prims.eps = 1.0;
    switch(recovery_case) {
      case 0:
        bad_recovery.table_T_max = NAN;
        bad_recovery.T_max = NAN;
        break;
      case 1:
        bad_recovery.table_T_min = 0.0;
        bad_recovery.T_min = 0.0;
        break;
      case 2:
        bad_recovery.table_T_min = 2.0 * eos.table_T_max;
        break;
      case 3:
        bad_recovery_prims.eps = NAN;
        break;
      default:
        ghl_error("M1 rate-provider recovery test has an unknown variant\n");
    }
    ghl_neutrino_rate_provider_cache_initialize(&cache);
    initialize_sentinel_rates(malformed_rates);
    diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
    require_error(
          ghl_neutrino_rate_provider_compute_cell(
                &provider, &cache, &diagnostics, &bad_recovery, &bad_recovery_prims,
                malformed_rates),
          ghl_error_m1_microphysics_failure, recovery_failure_names[recovery_case],
          3055 + (int)recovery_case);
  }

  // A recovered temperature can also fail validation after the provisional
  // geometric temperature is formed, or fail inside the inverse EOS itself.
  ghl_primitive_quantities out_of_bounds_recovery = cached_prims;
  out_of_bounds_recovery.temperature = NAN;
  out_of_bounds_recovery.eps = 1.0;
  out_of_bounds_recovery.rho = 0.5 * eos.table_rho_min;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  initialize_sentinel_rates(malformed_rates);
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &eos, &out_of_bounds_recovery,
              malformed_rates),
        ghl_error_m1_microphysics_failure, "out-of-bounds recovered temperature input",
        3048);

  ghl_primitive_quantities inverse_failure_prims = cached_prims;
  inverse_failure_prims.temperature = NAN;
  inverse_failure_prims.eps = DBL_MAX;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  initialize_sentinel_rates(malformed_rates);
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  const ghl_error_codes_t inverse_failure_error
        = ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &eos, &inverse_failure_prims,
              malformed_rates);
  require_condition(
        inverse_failure_error != ghl_success,
        "inverse EOS failure was silently accepted", 3049);

  // Exercise each table-bound metadata disjunct independently.  The table
  // lookup must reject malformed bounds before reading any table data.
  static const char *const malformed_bound_names[]
        = { "nonfinite lower density bound",
            "nonfinite upper density bound",
            "nonpositive lower density bound",
            "reversed density bounds",
            "nonfinite lower temperature bound",
            "nonfinite upper temperature bound",
            "nonpositive lower temperature bound",
            "reversed temperature bounds",
            "nonfinite lower electron-fraction bound",
            "nonfinite upper electron-fraction bound",
            "negative lower electron-fraction bound",
            "super-unit upper electron-fraction bound",
            "reversed electron-fraction bounds" };
  for(size_t bound_case = 0;
      bound_case < sizeof(malformed_bound_names) / sizeof(malformed_bound_names[0]);
      ++bound_case) {
    ghl_eos_parameters bad_bounds = eos;
    switch(bound_case) {
      case 0:
        bad_bounds.table_rho_min = NAN;
        bad_bounds.rho_min = NAN;
        break;
      case 1:
        bad_bounds.table_rho_max = NAN;
        bad_bounds.rho_max = NAN;
        break;
      case 2:
        bad_bounds.table_rho_min = 0.0;
        bad_bounds.rho_min = 0.0;
        break;
      case 3:
        bad_bounds.table_rho_min = 2.0 * eos.table_rho_max;
        break;
      case 4:
        bad_bounds.table_T_min = NAN;
        bad_bounds.T_min = NAN;
        break;
      case 5:
        bad_bounds.table_T_max = NAN;
        bad_bounds.T_max = NAN;
        break;
      case 6:
        bad_bounds.table_T_min = 0.0;
        bad_bounds.T_min = 0.0;
        break;
      case 7:
        bad_bounds.table_T_min = 2.0 * eos.table_T_max;
        break;
      case 8:
        bad_bounds.table_Y_e_min = NAN;
        bad_bounds.Y_e_min = NAN;
        break;
      case 9:
        bad_bounds.table_Y_e_max = NAN;
        bad_bounds.Y_e_max = NAN;
        break;
      case 10:
        bad_bounds.table_Y_e_min = -1.0;
        bad_bounds.Y_e_min = -1.0;
        break;
      case 11:
        bad_bounds.table_Y_e_max = 2.0;
        break;
      case 12:
        bad_bounds.table_Y_e_min = 0.8;
        bad_bounds.table_Y_e_max = 0.2;
        break;
      default:
        ghl_error("M1 rate-provider malformed-bound test has an unknown variant\n");
    }
    ghl_neutrino_rate_provider_cache bad_bounds_cache;
    ghl_neutrino_rate_provider_cache_initialize(&bad_bounds_cache);
    const ghl_neutrino_rate_provider_cache bad_bounds_cache_before = bad_bounds_cache;
    ghl_m1_neutrino_rates bad_bounds_rates[ghl_m1_neutrino_species_count];
    initialize_sentinel_rates(bad_bounds_rates);
    const ghl_m1_neutrino_rates bad_bounds_rates_before[ghl_m1_neutrino_species_count]
          = { bad_bounds_rates[0], bad_bounds_rates[1], bad_bounds_rates[2] };
    ghl_neutrino_rate_provider_diagnostics bad_bounds_diagnostics = { 0 };
    const ghl_error_codes_t bad_bounds_error = ghl_neutrino_rate_provider_compute_cell(
          &provider, &bad_bounds_cache, &bad_bounds_diagnostics, &bad_bounds,
          &cached_prims, bad_bounds_rates);
    require_error(
          bad_bounds_error, ghl_error_m1_microphysics_failure,
          malformed_bound_names[bound_case], 3048 + (int)bound_case);
    require_condition(
          memcmp(&bad_bounds_cache, &bad_bounds_cache_before, sizeof(bad_bounds_cache))
                      == 0
                && same_rate_bundle(bad_bounds_rates, bad_bounds_rates_before)
                && bad_bounds_diagnostics.failures == 1,
          "malformed table metadata changed transactional outputs",
          3048 + (int)bound_case);
  }

  require_condition(
        eos.table_Y_e_max < 1.0, "generated table cannot exercise an upper Ye bound",
        3047);
  const double bounds[2][3]
        = { { .5 * eos.table_rho_min, .5 * eos.table_T_min, .5 * eos.table_Y_e_min },
            { 2. * eos.table_rho_max, 2. * eos.table_T_max,
              .5 * (eos.table_Y_e_max + 1.) } };
  const char *const bound_names[3] = { "rho", "temperature", "Ye" };
  for(int upper = 0; upper < 2; ++upper) {
    for(int bound = 0; bound < 3; ++bound) {
      // If the table reaches Ye = 0, only the upper bound can be exceeded physically.
      if(!upper && bound == 2 && eos.table_Y_e_min == 0.) {
        continue;
      }
      const int index = (upper ? 3047 : 3042) + bound;
      ghl_primitive_quantities outside = cached_prims;
      double *fields[] = { &outside.rho, &outside.temperature, &outside.Y_e };
      *fields[bound] = bounds[upper][bound];
      ghl_m1_neutrino_rates unchanged[ghl_m1_neutrino_species_count];
      memcpy(unchanged, first, sizeof unchanged);
      const ghl_neutrino_rate_provider_cache cache_before = cache;
      diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
      require_error(
            ghl_neutrino_rate_provider_compute_cell(
                  &provider, &cache, &diagnostics, &eos, &outside, unchanged),
            ghl_error_m1_microphysics_failure, "abort-policy table bounds", index);
      require_condition(
            memcmp(&cache, &cache_before, sizeof cache) == 0
                  && same_rate_bundle(unchanged, first),
            "abort-policy table bounds changed outputs", index);
      require_condition(diagnostics.table_bound_hits == 1, bound_names[bound], index);
    }
  }

  provider.table_bounds_policy = ghl_neutrino_rate_table_bounds_clamp;
  ghl_neutrino_rate_provider_cache_initialize(&cache);
  diagnostics = (ghl_neutrino_rate_provider_diagnostics){ 0 };
  ghl_primitive_quantities out_of_bounds = cached_prims;
  out_of_bounds.rho = bounds[0][0];
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, &diagnostics, &eos, &out_of_bounds, rates),
        ghl_success, "clamped table bounds", 3043);
  validate_rate_bundle(rates, 3043);
  require_condition(
        diagnostics.table_bound_hits > 0 && diagnostics.clamped_inputs > 0,
        "clamped table bounds were not diagnosed", 3043);

  ghl_neutrino_rate_provider_cache_initialize(&cache);
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, NULL, &eos, &out_of_bounds, rates),
        ghl_success, "clamped table bounds without diagnostics", 3049);
  validate_rate_bundle(rates, 3049);
  ghl_m1_neutrino_rates cached_rates[ghl_m1_neutrino_species_count];
  require_error(
        ghl_neutrino_rate_provider_compute_cell(
              &provider, &cache, NULL, &eos, &out_of_bounds, cached_rates),
        ghl_success, "cache hit without diagnostics", 3805);
  require_condition(
        same_rate_bundle(rates, cached_rates),
        "cache hit without diagnostics changed rates", 3805);

  cleanup_provider_fixture();
}
#endif
