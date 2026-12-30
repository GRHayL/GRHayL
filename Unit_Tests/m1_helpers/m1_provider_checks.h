#ifndef M1_PROVIDER_CHECKS_H_
#define M1_PROVIDER_CHECKS_H_

#include "../m1_test_utils.h"
#include "ghl_neutrino_rate_provider.h"
#include <float.h>

/*
 * The scaled pair path requires wider binary long double arithmetic. Match
 * its platform envelope here so builds outside that envelope still exercise
 * the original pair-tail rejection.
 */
#if !defined(NRPYL_PAIR_SCALED_FORCE_UNSUPPORTED) && !defined(__FAST_MATH__)        \
      && FLT_RADIX == 2 && LDBL_MANT_DIG > DBL_MANT_DIG && LDBL_MIN_10_EXP <= -4910 \
      && LDBL_MAX_10_EXP >= 4910
#define M1_TEST_SCALED_PAIR_TAIL 1
#else
#define M1_TEST_SCALED_PAIR_TAIL 0
#endif

enum { PROVIDER_RANDOM_CASES = 128, TABLE_RANDOM_CASES = 32 };
void validate_rate_bundle(
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      const int case_index);
void initialize_sentinel_rates(
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]);
void cleanup_provider_fixture(void);
void provider_test_error(const char *restrict message);
void require_condition(
      const bool condition,
      const char *restrict message,
      const int case_index);
void require_error(
      const ghl_error_codes_t actual,
      const ghl_error_codes_t expected,
      const char *restrict operation,
      const int case_index);
bool same_rate_bundle(
      const ghl_m1_neutrino_rates lhs[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rhs[ghl_m1_neutrino_species_count]);
#ifndef GHL_DISABLE_HDF5
bool provider_values_close(const double lhs, const double rhs);
void require_value_close(
      const double actual,
      const double expected,
      const char *restrict label,
      const int case_index);
ghl_error_codes_t initialize_provider_eos(
      const char *table_path,
      const double T_atm,
      ghl_eos_parameters *eos);
const char *create_provider_fixture(
      const bool cold_degenerate_fixture,
      const bool high_temperature_fixture);
void test_production_provider_context_validation(
      const ghl_neutrino_rate_provider_context *restrict baseline,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims);
void test_production_recovery_publication_overflow(void);
void test_production_recovery_validation_failures(void);
void test_production_cache_hit_rounding_validation(void);
void test_production_conversion_boundaries(void);
void test_production_provider_regressions(void);
void test_table_provider(const char *table_path, bool generated);
void test_backend_opacity_options(void);
void test_backend_lookup_postconditions(void);
void test_provider_composition_lookup_error(void);
void test_inelastic_material_cache(void);

#else
void test_disabled_provider_contract(void);
void test_disabled_backend_entrypoints(void);
void test_disabled_provider_backend(void);
#endif

#endif
