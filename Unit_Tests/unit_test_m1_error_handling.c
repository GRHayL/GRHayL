#define _POSIX_C_SOURCE 200809L
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#elif defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE
#endif
#include "m1_helpers/m1_error_checks.h"
#include "m1_helpers/m1_neutrino_helpers.h"
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

/*
 * Check M1 error codes, diagnostics and rejection of invalid reference
 * files. Verify that failed operations leave the outputs unchanged.
 */

typedef struct {
  ghl_error_codes_t code;
  const char *diagnostic;
} fatal_error_case;

static const fatal_error_case m1_error_cases[] = {
  { ghl_error_u0_singular,
    "Velocity limiting could not produce a finite, subluminal, within-cap result" },
  { ghl_error_m1_null_pointer, "M1 routine received a NULL pointer" },
  { ghl_error_m1_invalid_epsilon_c,
    "M1 epsilon_c must be finite and strictly between zero and one" },
  { ghl_error_m1_invalid_E_floor, "M1 E_floor must be finite and strictly positive" },
  { ghl_error_m1_invalid_zeta_min, "M1 zeta_min must be finite and strictly positive" },
  { ghl_error_m1_invalid_fd_epsilon_rel,
    "M1 relative finite-difference epsilon must be finite and strictly positive" },
  { ghl_error_m1_invalid_fd_epsilon_abs,
    "M1 absolute finite-difference epsilon must be finite and strictly positive" },
  { ghl_error_m1_invalid_newton_max_iterations,
    "M1 Newton maximum iteration count must be strictly positive" },
  { ghl_error_m1_invalid_newton_tolerance,
    "M1 Newton relative tolerance must be finite and strictly positive" },
  { ghl_error_m1_invalid_metric, "M1 operation received an invalid metric" },
  { ghl_error_m1_invalid_implicit_jacobian,
    "M1 implicit solve produced an invalid Jacobian" },
  { ghl_error_m1_invalid_state_admission,
    "Unknown M1 radiation energy admission policy" },
  { ghl_error_m1_dense_scaling_underflow, "M1 dense scaling would lose precision" },
  { ghl_error_m1_invalid_state, "M1 operation received an invalid radiation state" },
  { ghl_error_m1_implicit_admissibility,
    "M1 implicit trial state is outside the admissible domain" },
  { ghl_error_m1_implicit_solve_failure, "M1 implicit Newton solve failed to converge" },
  { ghl_error_m1_implicit_terminal_fallback,
    "M1 implicit solve exhausted its terminal fallback policy" },
  { ghl_error_m1_microphysics_failure,
    "M1 neutrino microphysics rate evaluation failed" },
  { ghl_error_m1_invalid_newton_absolute_tolerance,
    "M1 Newton absolute tolerance must be finite and strictly positive" },
  { ghl_error_m1_invalid_closure_tolerance,
    "M1 closure tolerance must be finite and strictly positive" },
  { ghl_error_m1_invalid_closure_max_iterations,
    "M1 closure maximum iteration count must be strictly positive" },
  { ghl_error_m1_closure_residual_too_large,
    "M1 closure residual exceeded the configured acceptance tolerance" },
  { ghl_error_flux_source_invalid_input,
    "Flux/source operation received invalid input" },
  { ghl_error_m1_source_double_application,
    "M1 source update was applied more than once to the same state" },
  { ghl_error_m1_dense_invalid_dimension,
    "M1 dense solve requires a positive matrix dimension" },
  { ghl_error_m1_dense_singular_pivot,
    "M1 dense solve found no finite pivot larger than DBL_MIN" },
  { ghl_error_m1_dense_nonfinite_factor,
    "M1 dense elimination produced a non-finite factor" },
  { ghl_error_m1_dense_nonfinite_solution,
    "M1 dense solve produced a non-finite solution component" },
  { ghl_error_m1_dense_invalid_pivot,
    "M1 dense factorization contains an out-of-range pivot row" },
  { ghl_error_m1_dense_invalid_scale,
    "M1 dense equilibration requires finite positive scales" },
  { ghl_error_m1_dense_nonfinite_scaled_entry,
    "M1 dense equilibration produced a non-finite matrix or right-hand-side entry" }
};

/* Check the shared error mapper for each public M1 failure. */
static const fatal_error_case shared_error_cases[] = {
  { ghl_error_unknown_eos_type, "Unknown EOS found in struct element" },
  { ghl_error_invalid_c2p_key, "invalid con2prim method key" },
  { ghl_error_neg_rho, "Negative rho returned" },
  { ghl_error_neg_pressure, "Negative pressure returned" },
  { ghl_error_neg_vsq, "Negative v^2 returned" },
  { ghl_error_c2p_max_iter, "Maximum iteration reached" },
  { ghl_error_c2p_singular, "Infinite/singular quantities found" },
  { ghl_error_root_not_bracketed, "does not bracket a root" },
  { ghl_error_table_bisection, "Table bisection failed" },
  { ghl_error_table_max_ye, "Input Y_e is too large" },
  { ghl_error_table_min_ye, "Input Y_e is too small" },
  { ghl_error_table_max_T, "Input temperature is too large" },
  { ghl_error_table_min_T, "Input temperature is too small" },
  { ghl_error_table_max_rho, "Input rho is too large" },
  { ghl_error_table_min_rho, "Input rho is too small" },
  { ghl_error_exceed_table_vars, "greater than the number of table quantities" },
  { ghl_error_table_neg_energy, "eps+energy_shift < 0.0" },
  { ghl_error_invalid_utsq, "found an invalid value" },
  { ghl_error_invalid_Z, "While computing Z" },
  { ghl_error_newman_invalid_discriminant, "negative discriminant inside Newman1D" },
  { ghl_error_used_disabled_hdf5, "HDF5 is disabled" },
  { ghl_error_out_of_memory, "Failed to allocate memory" },
  { ghl_error_eos_struct_is_null, "Provided EOS struct pointer is NULL" },
  { ghl_error_invalid_eos_type, "Invalid EOS type" },
  { ghl_error_invalid_eos_table_type, "Invalid EOS table type" },
  { ghl_error_could_not_open_file, "Could not open file" },
  { ghl_error_hdf5_dataset_could_not_open, "Could not open HDF5 dataset" },
  { ghl_error_hdf5_dataset_could_not_read, "Could not read HDF5 dataset" },
  { ghl_error_hdf5_dataset_invalid_ndims, "invalid number of dimensions" },
  { ghl_error_hdf5_dataset_size_mismatch, "HDF5 dataset size mismatch" },
  { ghl_error_invalid_rho_atm, "rho_atm must be specified" },
  { ghl_error_rho_min_gt_rho_max, "rho_min cannot be greater than rho_max" },
  { ghl_error_invalid_press_atm, "press_atm must be specified" },
  { ghl_error_press_min_gt_press_max, "press_min cannot be greater than press_max" },
  { ghl_error_invalid_Y_e_atm, "Y_e_atm must be specified" },
  { ghl_error_Y_e_min_gt_Y_e_max, "Y_e_min cannot be greater than Y_e_max" },
  { ghl_error_invalid_T_atm, "T_atm must be specified" },
  { ghl_error_T_min_gt_T_max, "T_min cannot be greater than T_max" },
  { ghl_error_invalid_fermi_dirac_integral_key, "Unsupported Fermi-Dirac integral key" },
  { ghl_error_nn_c2p_model_is_null, "Neural-network Con2Prim model pointer is NULL" },
  { ghl_error_nn_c2p_invalid_dimensions, "invalid layer dimensions" },
  { ghl_error_nn_c2p_invalid_input_index, "invalid input index" },
  { ghl_error_nn_c2p_missing_array, "missing one or more arrays" },
  { ghl_error_nn_c2p_invalid_kind, "unsupported transform or output kind" },
  { ghl_error_nn_c2p_invalid_number, "non-finite or invalid numeric data" },
  { ghl_error_nrpyleakage_medium_unavailable,
    "requires additional EOS composition data" },
  { ghl_error_nrpyleakage_medium_invalid,
    "invalid EOS composition data or reaction inputs" },
  { ghl_error_nrpyleakage_pair_invalid, "Invalid NRPyLeakage pair coefficients" },
  { ghl_error_nrpyleakage_pair_number_range,
    "pair number source is outside binary64 range" },
  { ghl_error_nrpyleakage_blocking, "nucleon-blocking evaluator received invalid data" },
  { ghl_error_nrpyleakage_nonfinite_output, "replaced one or more non-finite outputs" },
  { ghl_error_invalid_neos, "Hybrid EOS piece count is outside the supported range" },
  { ghl_error_invalid_eos_parameters, "EOS parameters are invalid" },
  { ghl_error_invalid_eos_table, "EOS table dimensions, grid, or derived data" },
  { ghl_error_invalid_hlle_wavespeeds, "Invalid HLLE wave speeds" }
};

void fail_test(const char *message) {
  (void)cleanup_active_reader_fixture();
  fprintf(stderr, "unit_test_m1_error_handling: %s\n", message);
  exit(EXIT_FAILURE);
}

static size_t
read_child_output(const int output_fd, char *output, const size_t output_size) {
  size_t length = 0;
  while(length + 1 < output_size) {
    const ssize_t count = read(output_fd, output + length, output_size - length - 1);
    if(count > 0) {
      length += (size_t)count;
      continue;
    }
    if(count < 0 && errno == EINTR) {
      continue;
    }
    if(count < 0) {
      fail_test("reading child diagnostic failed");
    }
    break;
  }
  output[length] = '\0';
  return length;
}

/* Return zero in the child, with diagnostics redirected to the pipe. */
static pid_t start_diagnostic_child(int output_pipe[2], const bool capture_stdout) {
  if(pipe(output_pipe) != 0) {
    fail_test("could not create child diagnostic pipe");
  }
  const pid_t child = fork();
  if(child < 0) {
    fail_test("could not fork diagnostic child");
  }
  if(child == 0) {
    close(output_pipe[0]);
    if((capture_stdout && dup2(output_pipe[1], STDOUT_FILENO) < 0)
       || dup2(output_pipe[1], STDERR_FILENO) < 0) {
      _exit(127);
    }
  }
  close(output_pipe[1]);
  return child;
}

static int
collect_diagnostic(const pid_t child, const int fd, char *output, const size_t size) {
  read_child_output(fd, output, size);
  close(fd);
  int status;
  if(waitpid(child, &status, 0) < 0) {
    fail_test("could not wait for diagnostic child");
  }
  return status;
}

static void check_fatal_error_case(const fatal_error_case *restrict error_case) {
  int output_pipe[2];
  const pid_t child = start_diagnostic_child(output_pipe, false);
  if(child == 0) {
    ghl_abort_if_error(error_case->code);
    _exit(0);
  }

  char output[1024];
  const int status = collect_diagnostic(child, output_pipe[0], output, sizeof(output));
  if(!WIFEXITED(status) || WEXITSTATUS(status) != (int)error_case->code) {
    fail_test("fatal-helper child did not exit with its error code");
  }
  if(strstr(output, error_case->diagnostic) == NULL) {
    fail_test("fatal-helper diagnostic did not identify the error");
  }
}

static void check_nonfatal_codes_return(void) {
  ghl_abort_if_error(ghl_success);
  // Unknown codes retain the original switch's no-op behavior. Exercise both
  // sides of the diagnostic table's index range without indexing outside it.
  ghl_abort_if_error((ghl_error_codes_t)-1);
  ghl_abort_if_error((ghl_error_codes_t)INT_MAX);
}

static void check_nearly_equal_rejects_nonfinite(void) {
  if(m1_nearly_equal(INFINITY, 1.0, 1.0e-12, 1.0e-13)
     || m1_nearly_equal(1.0, -INFINITY, 1.0e-12, 1.0e-13)
     || m1_nearly_equal(NAN, 1.0, 1.0e-12, 1.0e-13)) {
    fail_test("near-equality accepted a nonfinite operand");
  }
}

static void check_failed_initializer_stops(void) {
  int output_pipe[2];
  const pid_t child = start_diagnostic_child(output_pipe, true);
  if(child == 0) {
    ghl_m1_parameters params = { 0 };
    const ghl_error_codes_t error = ghl_m1_initialize(
          0.0, 1.0e-12, 1.0e-8, 1.0e-6, 1.0e-8, 20, 1.0e-10, &params);
    if(error != ghl_error_m1_invalid_epsilon_c) {
      _exit(126);
    }
    ghl_abort_if_error(error);

    const char continuation[] = "continued\n";
    if(write(STDOUT_FILENO, continuation, sizeof(continuation) - 1)
       != (ssize_t)(sizeof(continuation) - 1)) {
      _exit(127);
    }
    _exit(0);
  }

  char output[1024];
  const int status = collect_diagnostic(child, output_pipe[0], output, sizeof(output));
  if(!WIFEXITED(status) || WEXITSTATUS(status) != ghl_error_m1_invalid_epsilon_c) {
    fail_test("fatal initializer path did not terminate with its error code");
  }
  if(strstr(output, "continued") != NULL) {
    fail_test("failed initializer reached its continuation");
  }
  if(strstr(output, "M1 epsilon_c must be finite and strictly between zero and one")
     == NULL) {
    fail_test("failed initializer did not emit its diagnostic");
  }
}

static ghl_error_codes_t initialize_parameter_vector(
      const double values[7],
      const int iterations,
      ghl_m1_parameters *params) {
  return ghl_m1_initialize_with_newton_tolerances(
        values[0], values[1], values[2], values[3], values[4], iterations, values[5],
        values[6], params);
}

static void check_parameter_validation(void) {
  const double valid[] = { 0.5, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 };
  const ghl_error_codes_t invalid_codes[]
        = { ghl_error_m1_invalid_epsilon_c,
            ghl_error_m1_invalid_E_floor,
            ghl_error_m1_invalid_zeta_min,
            ghl_error_m1_invalid_fd_epsilon_rel,
            ghl_error_m1_invalid_fd_epsilon_abs,
            ghl_error_m1_invalid_newton_tolerance,
            ghl_error_m1_invalid_newton_absolute_tolerance };
  const double invalid[] = { 0.0, -1.0, NAN, INFINITY };
  ghl_m1_parameters params = { 0 };
  if(initialize_parameter_vector(valid, 1, &params) != ghl_success) {
    fail_test("valid initialization failed");
  }
  unsigned char before[sizeof(params)];
  memcpy(before, &params, sizeof(params));
#define REQUIRE_PARAMETER_ERROR(call, expected)                                    \
  do {                                                                             \
    if((call) != (expected) || memcmp(before, &params, sizeof(params)) != 0)       \
      fail_test("parameter rejection returned wrong status or modified settings"); \
  } while(0)
  for(size_t field = 0; field < sizeof(valid) / sizeof(valid[0]); ++field) {
    for(size_t bad = 0; bad < sizeof(invalid) / sizeof(invalid[0]); ++bad) {
      double values[sizeof(valid) / sizeof(valid[0])];
      memcpy(values, valid, sizeof(values));
      values[field] = invalid[bad];
      REQUIRE_PARAMETER_ERROR(
            initialize_parameter_vector(values, 1, &params), invalid_codes[field]);
    }
  }
  double epsilon_endpoint[sizeof(valid) / sizeof(valid[0])];
  memcpy(epsilon_endpoint, valid, sizeof(valid));
  epsilon_endpoint[0] = 1.0;
  REQUIRE_PARAMETER_ERROR(
        initialize_parameter_vector(epsilon_endpoint, 1, &params),
        ghl_error_m1_invalid_epsilon_c);
  REQUIRE_PARAMETER_ERROR(
        initialize_parameter_vector(valid, 0, &params),
        ghl_error_m1_invalid_newton_max_iterations);
  REQUIRE_PARAMETER_ERROR(
        initialize_parameter_vector(valid, 1, NULL), ghl_error_m1_null_pointer);
  REQUIRE_PARAMETER_ERROR(
        ghl_m1_set_newton_tolerances(1.0, 1.0, NULL), ghl_error_m1_null_pointer);
  REQUIRE_PARAMETER_ERROR(
        ghl_m1_set_closure_solver_controls(1.0, 1, NULL), ghl_error_m1_null_pointer);
  REQUIRE_PARAMETER_ERROR(
        ghl_m1_set_closure_residual_tolerance(1.0, NULL), ghl_error_m1_null_pointer);
  for(size_t bad = 0; bad < sizeof(invalid) / sizeof(invalid[0]); ++bad) {
    REQUIRE_PARAMETER_ERROR(
          ghl_m1_set_newton_tolerances(invalid[bad], 1.0, &params),
          ghl_error_m1_invalid_newton_tolerance);
    REQUIRE_PARAMETER_ERROR(
          ghl_m1_set_newton_tolerances(1.0, invalid[bad], &params),
          ghl_error_m1_invalid_newton_absolute_tolerance);
    REQUIRE_PARAMETER_ERROR(
          ghl_m1_set_closure_solver_controls(invalid[bad], 1, &params),
          ghl_error_m1_invalid_closure_tolerance);
    REQUIRE_PARAMETER_ERROR(
          ghl_m1_set_closure_residual_tolerance(invalid[bad], &params),
          ghl_error_m1_invalid_closure_tolerance);
  }
  REQUIRE_PARAMETER_ERROR(
        ghl_m1_set_closure_solver_controls(nextafter(1.0, INFINITY), 1, &params),
        ghl_error_m1_invalid_closure_tolerance);
  REQUIRE_PARAMETER_ERROR(
        ghl_m1_set_closure_solver_controls(1.0, 0, &params),
        ghl_error_m1_invalid_closure_max_iterations);
#undef REQUIRE_PARAMETER_ERROR
  if(ghl_m1_set_closure_solver_controls(1.0, 1, &params) != ghl_success
     || params.closure_root_tolerance != 1.0 || params.closure_root_max_iterations != 1
     || ghl_m1_set_closure_residual_tolerance(1.0, &params) != ghl_success
     || params.closure_root_residual_tolerance != 1.0
     || ghl_m1_set_newton_tolerances(0.5, 1.0, &params) != ghl_success
     || params.newton_tolerance != 0.5 || params.newton_absolute_tolerance != 1.0) {
    fail_test("valid parameter setters did not publish settings");
  }
}

void require_error_code(
      const ghl_error_codes_t actual,
      const ghl_error_codes_t expected,
      const char *message) {
  if(actual != expected) {
    fail_test(message);
  }
}

/* Exercise each independent rate invariant with and without diagnostic storage. */
static void check_neutrino_rate_boundaries(void) {
  const ghl_m1_neutrino_rates valid = { .species = ghl_m1_neutrino_nue,
                                        .lepton_weight = 1.0,
                                        .eta_N = 2.0,
                                        .eta_E = 6.0,
                                        .kappa_a_N = 2.0,
                                        .kappa_a_E = 2.0,
                                        .kappa_s = 1.0,
                                        .kappa_tr = 3.0,
                                        .n_eq = 1.0,
                                        .J_eq = 3.0,
                                        .mean_energy = 3.0,
                                        .eta_N_cc = 2.0,
                                        .kappa_a_N_cc = 2.0 };
  require_error_code(
        ghl_m1_validate_neutrino_rates(NULL, NULL), ghl_error_m1_null_pointer,
        "null rates accepted");
  ghl_m1_neutrino_rates bad[]
        = { valid, valid, valid, valid, valid, valid, valid, valid,
            valid, valid, valid, valid, valid, valid, valid, valid };
  bad[0].species = (ghl_m1_neutrino_species_t)-1;
  bad[1].kappa_a_N_cc = NAN;
  bad[2].eta_E_pair[0] = NAN;
  bad[3].eta_N_pair[0] = -1.0;
  bad[4].J_eq = 0.0;
  bad[4].eta_E_pair[0] = 1.0;
  bad[5].lepton_weight = 0.0;
  bad[6].species = ghl_m1_neutrino_nux;
  bad[6].lepton_weight = 0.0;
  bad[7].species = ghl_m1_neutrino_nux;
  bad[7].lepton_weight = 0.0;
  bad[7].eta_N_cc = 0.0;
  bad[8].eta_E = 5.0;
  bad[9].eta_N_cc = 1.0;
  bad[10].mean_energy = 4.0;
  bad[11].kappa_tr = 4.0;
  bad[12].eta_N = 3.0;
  bad[13].eta_E_pair[0] = -1.0;
  bad[14].eta_N_pair[0] = 1.0;
  bad[14].n_eq = 0.0;
  bad[15].eta_N_cc = 3.0;
  for(size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); ++i) {
    for(int with_diagnostics = 0; with_diagnostics <= 1; ++with_diagnostics) {
      ghl_m1_neutrino_diagnostics diagnostics = { 0 };
      require_error_code(
            ghl_m1_validate_neutrino_rates(
                  &bad[i], with_diagnostics ? &diagnostics : NULL),
            ghl_error_m1_microphysics_failure, "invalid rate invariant accepted");
      if(diagnostics.provider_validation_failures != (unsigned)with_diagnostics) {
        fail_test("rate failure diagnostic mismatch");
      }
    }
  }
  // Valid rates may still require the paired-species solver.
  ghl_m1_neutrino_rates paired[] = { valid, valid, valid };
  paired[0].eta_N_cc = 0.0;
  paired[0].kappa_a_N_cc = 0.0;
  paired[1].n_eq = 0.0;
  paired[1].J_eq = 0.0;
  paired[1].eta_N = paired[1].eta_E = paired[1].eta_N_cc = 0.0;
  paired[1].kappa_a_N_cc = 1.0;
  paired[2].eta_E_pair[0] = 1.0;
  for(size_t i = 0; i < sizeof(paired) / sizeof(paired[0]); ++i) {
    require_error_code(
          ghl_m1_validate_neutrino_rates(&paired[i], NULL), ghl_success,
          "valid paired bundle rejected");
    require_error_code(
          ghl_m1_neutrino_validate_single_species_rates(&paired[i], NULL),
          ghl_error_m1_microphysics_failure, "missing partner accepted");
  }
}

static void check_neutrino_lepton_boundaries(void) {
  ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nue, .lepton_weight = 1.0 };
  double out = 17.0;
  require_error_code(
        ghl_m1_neutrino_charged_current_lepton_delta(
              NULL, 1.0, 1.0, false, 2.0, 1.0, &out),
        ghl_error_m1_null_pointer, "null charged-current rates accepted");
  require_error_code(
        ghl_m1_neutrino_charged_current_lepton_delta(
              &rates, 1.0, 1.0, false, 2.0, 1.0, NULL),
        ghl_error_m1_null_pointer, "null charged-current output accepted");
  const double invalid[][4]
        = { { NAN, 1, 1, 1 }, { -1, 1, 1, 1 }, { 1, NAN, 1, 1 }, { 1, -1, 1, 1 },
            { 1, 1, NAN, 1 }, { 1, 1, -1, 1 }, { 1, 1, 1, NAN }, { 1, 1, 1, 0 } };
  for(size_t i = 0; i < sizeof(invalid) / sizeof(invalid[0]); ++i) {
    require_error_code(
          ghl_m1_neutrino_charged_current_lepton_delta(
                &rates, invalid[i][1], invalid[i][0], false, invalid[i][2],
                invalid[i][3], &out),
          ghl_error_m1_invalid_state, "invalid charged-current argument accepted");
    if(out != 17.0) {
      fail_test("charged-current failure modified output");
    }
  }
  rates.eta_N_cc = DBL_MAX;
  require_error_code(
        ghl_m1_neutrino_charged_current_lepton_delta(
              &rates, 2.0, 0.0, true, 1.0, 1.0, &out),
        ghl_error_m1_invalid_state, "charged-current overflow accepted");
  require_error_code(
        ghl_m1_compute_neutrino_lepton_increment(&rates, 0, NAN, &out),
        ghl_error_m1_invalid_state, "nonfinite baryon density accepted");
  rates.species = (ghl_m1_neutrino_species_t)-1;
  require_error_code(
        ghl_m1_compute_neutrino_lepton_increment(&rates, 0, 1, &out),
        ghl_error_m1_microphysics_failure, "unknown lepton species accepted");
  ghl_m1_neutrino_state state = { .N = 1, .E = 1 };
  ghl_m1_neutrino_exchange exchange = { .dE_rad = 17 };
  require_error_code(
        ghl_m1_neutrino_assemble_exchange(&state, &state, &rates, 0, NAN, 1, &exchange),
        ghl_error_m1_invalid_state, "nonfinite volume accepted");
  if(exchange.dE_rad != 17 || out != 17) {
    fail_test("invalid exchange modified output");
  }
}

static void check_neutrino_repair_boundaries(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params),
        ghl_success, "repair parameters rejected");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_m1_neutrino_parameters nu = { .N_floor = -1 };
  double out = 17;
  require_error_code(
        ghl_m1_apply_neutrino_number_floor(&nu, 1, &out, NULL),
        ghl_error_m1_invalid_state, "negative number floor accepted");
  ghl_m1_neutrino_state state = { .N = 1, .E = 1 };
  require_error_code(
        ghl_m1_repair_neutrino_state(&params, &nu, &metric, &state, NULL),
        ghl_error_m1_invalid_state, "negative repair floor accepted");
  nu.N_floor = 2;
  require_error_code(
        ghl_m1_repair_neutrino_state(&params, &nu, &metric, &state, NULL), ghl_success,
        "number repair without diagnostics failed");
  if(state.N != 2 || state.E != 1 || out != 17) {
    fail_test("number floor output mismatch");
  }
  nu.N_floor = 0;
  nu.enforce_mean_energy_bounds = true;
  nu.mean_energy_min = 1;
  nu.mean_energy_max = NAN;
  ghl_m1_neutrino_current current = { .J = 1, .Gamma_N = 1 };
  require_error_code(
        ghl_m1_neutrino_check_EN_bounds(&state, &nu, &current),
        ghl_error_m1_invalid_state, "nonfinite upper mean bound accepted");
  nu.mean_energy_max = 0;
  nu.mean_energy_min = 0.1;
  require_error_code(
        ghl_m1_neutrino_check_EN_bounds(&state, &nu, &current), ghl_success,
        "disabled upper mean bound rejected");
  current.Gamma_N = NAN;
  require_error_code(
        ghl_m1_neutrino_check_EN_bounds(&state, &nu, &current),
        ghl_error_m1_invalid_state, "nonfinite number gamma accepted");
  const double V[3] = { 0 };
  ghl_m1_comoving comoving = { .J = 1, .Hn = 0.5 };
  state.N = DBL_MAX;
  require_error_code(
        m1_test_neutrino_build_current_from_moments(
              &metric, &nu, &state, &comoving, V, 1, &current),
        ghl_error_m1_invalid_state, "overflowing comoving number accepted");
  state.N = NAN;
  ghl_primitive_quantities prims = { .u0 = 1 };
  require_error_code(
        ghl_m1_neutrino_derive_current(&params, &nu, &metric, &prims, &state, &current),
        ghl_error_m1_invalid_state, "nonfinite number current accepted");
}

int main(void) {
  check_positive_newton_admission();
  check_beam_source_limits();
  check_closure_decomposition_basis();
  check_closure_covariance_boundaries();
  check_jacobi_iteration_contract();
  check_upward_rounding_overflows();
#if defined(__linux__)
  check_failed_number_flux_retry();
  check_repair_post_ratio_contract();
#endif
  check_psd_congruence_overflow();
  check_source_dispatch_failures();
  check_initialize_implicit_solve_diagnostics();
  check_diagnostics_exhausted_and_repair_noop_diagnostics();
  check_private_norm_boundaries();
  check_neutrino_rate_boundaries();
  check_neutrino_lepton_boundaries();
  check_neutrino_repair_boundaries();
  check_private_scalar_helpers_and_diagnostic_clamp();
  check_nonfatal_codes_return();
  check_nearly_equal_rejects_nonfinite();

  for(size_t index = 0; index < sizeof(m1_error_cases) / sizeof(m1_error_cases[0]);
      ++index) {
    check_fatal_error_case(&m1_error_cases[index]);
  }
  for(size_t index = 0;
      index < sizeof(shared_error_cases) / sizeof(shared_error_cases[0]); ++index) {
    check_fatal_error_case(&shared_error_cases[index]);
  }

  check_failed_initializer_stops();
  check_fixture_reader_and_comparator();
  check_parameter_validation();
  check_shared_null_and_state_contracts();
  check_shared_numeric_contracts();
  check_caller_state_matrix();
  check_remaining_range_and_axis_failures();
  check_remaining_shared_rejections();
  check_comoving_arithmetic_rejections();
  check_comoving_lowering_overflow();
  check_scalar_boundary_rejections();
  check_closure_shift_overflow();
  check_comoving_energy_failure();

  ghl_info(
        "unit_test_m1_error_handling: fatal mappings, fixture rejection, and "
        "shared M1 validation checks passed\n");
  return 0;
}
