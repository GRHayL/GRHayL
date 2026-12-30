#ifndef M1_ERROR_CHECKS_H_
#define M1_ERROR_CHECKS_H_

#include "ghl_m1.h"

int cleanup_active_reader_fixture(void);
void fail_test(const char *message);
void require_error_code(
      const ghl_error_codes_t actual,
      const ghl_error_codes_t expected,
      const char *message);
void check_fixture_reader_and_comparator(void);
void check_shared_null_and_state_contracts(void);
void check_shared_numeric_contracts(void);
void check_caller_state_matrix(void);
void check_remaining_range_and_axis_failures(void);
void check_remaining_shared_rejections(void);
void check_comoving_arithmetic_rejections(void);
void check_comoving_lowering_overflow(void);
void check_scalar_boundary_rejections(void);
void check_closure_shift_overflow(void);
void check_comoving_energy_failure(void);
void check_psd_congruence_overflow(void);
void check_private_norm_boundaries(void);
void check_private_scalar_helpers_and_diagnostic_clamp(void);
void check_closure_covariance_boundaries(void);
void check_initialize_implicit_solve_diagnostics(void);
void check_diagnostics_exhausted_and_repair_noop_diagnostics(void);
void check_source_dispatch_failures(void);
void check_jacobi_iteration_contract(void);
void check_upward_rounding_overflows(void);
void check_closure_decomposition_basis(void);
void check_positive_newton_admission(void);
void check_beam_source_limits(void);
#if defined(__linux__)
void check_failed_number_flux_retry(void);
void check_repair_post_ratio_contract(void);
#endif

#endif
