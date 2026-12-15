/* Expose Linux RTLD_NEXT and Darwin mkdtemp before any system headers. */
#define _POSIX_C_SOURCE 200809L
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#elif defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE
#endif
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
#include "../GRHayL/Radiation/ghl_m1_rusanov_private.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "ghl_m1.h"
#include "ghl_m1_stress_energy.h"
#include "ghl_m1_transport.h"
#include "m1_helpers/m1_neutrino_helpers.h"
#include "m1_helpers/m1_pressure_helpers.h"
#include "m1_helpers/m1_thcm1_fixture_utils.h"
#include "m1_helpers/m1_thcm1_transport_fixture.h"
#include "m1_test_utils.h"

#include <errno.h>
#include <fcntl.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

/*
 * Error-path coverage for shared M1 validation and fatal diagnostics. The
 * test checks error-code mappings, fixture-parser rejection, and transactional
 * output preservation across shared and neutrino operations.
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

static char *active_reader_fixture_directory = NULL;
static char *active_reader_fixture_path = NULL;

static int cleanup_active_reader_fixture(void) {
  int ok = 1;
  if(active_reader_fixture_path != NULL) {
    if(unlink(active_reader_fixture_path) != 0 && errno != ENOENT) {
      ok = 0;
    }
    else {
      free(active_reader_fixture_path);
      active_reader_fixture_path = NULL;
    }
  }
  if(active_reader_fixture_directory != NULL && active_reader_fixture_path == NULL) {
    if(rmdir(active_reader_fixture_directory) != 0 && errno != ENOENT) {
      ok = 0;
    }
    else {
      free(active_reader_fixture_directory);
      active_reader_fixture_directory = NULL;
    }
  }
  return ok;
}

static void fail_test(const char *message) {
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
  /* Unknown codes retain the original switch's no-op behavior. Exercise both
   * sides of the diagnostic table's index range without indexing outside it. */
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

/* Synthetic records test the reader, not the physical reference data. */
typedef struct {
  const char *baseline_input;
  const char *perturbed_input;
  const char *baseline_output;
  const char *perturbed_output;
  const char *normalization;
  const char *operation;
  const char *end;
  int version;
  int records;
  int available;
  int reference_status;
  const char *const *case_ids;
  const char *const *pair_ids;
} fixture_reader_case;

/* One ID, the message text, and at most one decimal digit per size_t bit. */
#define M1_FIXTURE_ERROR_SIZE                                                 \
  (sizeof("synthetic") + sizeof(size_t) * CHAR_BIT                            \
   + sizeof("invalid fixture record  at index  fixture  component  response " \
            "comparison failed: actual= reference= normalization=")           \
   + 3 * (sizeof("-1.2345678901234567e+") + sizeof(int) * CHAR_BIT))

static int load_synthetic_fixture(
      const fixture_reader_case *test_case,
      m1_thcm1_fixture_collection *collection) {
  const char *temporary_root = getenv("TMPDIR");
  if(temporary_root == NULL || temporary_root[0] == '\0') {
    temporary_root = "/tmp";
  }
  const size_t root_length = strlen(temporary_root);
  const int separator = temporary_root[root_length - 1] == '/' ? 0 : 1;
  static const char directory_suffix[] = "grhayl-m1-reader-XXXXXX";
  if(sizeof(directory_suffix) - 1 > SIZE_MAX - (size_t)separator - 1
     || root_length
              > SIZE_MAX - (sizeof(directory_suffix) - 1) - (size_t)separator - 1) {
    fail_test("temporary fixture directory path is too long");
  }
  const size_t directory_size
        = root_length + (size_t)separator + sizeof(directory_suffix);
  active_reader_fixture_directory = (char *)malloc(directory_size);
  if(active_reader_fixture_directory == NULL) {
    fail_test("could not allocate temporary fixture directory path");
  }
  memcpy(active_reader_fixture_directory, temporary_root, root_length);
  size_t path_offset = root_length;
  if(separator) {
    active_reader_fixture_directory[path_offset++] = '/';
  }
  memcpy(
        active_reader_fixture_directory + path_offset, directory_suffix,
        sizeof(directory_suffix));
  if(mkdtemp(active_reader_fixture_directory) == NULL) {
    free(active_reader_fixture_directory);
    active_reader_fixture_directory = NULL;
    fail_test("could not create temporary fixture directory");
  }

  static const char fixture_basename[] = "fixture.m1";
  const size_t fixture_directory_length = strlen(active_reader_fixture_directory);
  const int fixture_separator
        = active_reader_fixture_directory[fixture_directory_length - 1] == '/' ? 0 : 1;
  if(sizeof(fixture_basename) - 1 > SIZE_MAX - (size_t)fixture_separator - 1
     || fixture_directory_length > SIZE_MAX - (sizeof(fixture_basename) - 1)
                                         - (size_t)fixture_separator - 1) {
    fail_test("temporary fixture path is too long");
  }
  const size_t fixture_path_size = fixture_directory_length + (size_t)fixture_separator
                                   + sizeof(fixture_basename);
  active_reader_fixture_path = (char *)malloc(fixture_path_size);
  if(active_reader_fixture_path == NULL) {
    fail_test("could not allocate temporary fixture path");
  }
  memcpy(
        active_reader_fixture_path, active_reader_fixture_directory,
        fixture_directory_length);
  path_offset = fixture_directory_length;
  if(fixture_separator) {
    active_reader_fixture_path[path_offset++] = '/';
  }
  memcpy(
        active_reader_fixture_path + path_offset, fixture_basename,
        sizeof(fixture_basename));

  const int fd = open(
        active_reader_fixture_path, O_WRONLY | O_CREAT | O_EXCL, S_IRUSR | S_IWUSR);
  if(fd < 0) {
    fail_test("could not reserve temporary fixture file");
  }
  FILE *file = fdopen(fd, "w");
  if(file == NULL) {
    close(fd);
    fail_test("could not open temporary fixture stream");
  }
  int write_ok = fprintf(
                       file,
                       "M1_THCM1_FIXTURE %d\noperation %s\n"
                       "policy A1_A2\nrecord_count %d\n",
                       test_case->version, test_case->operation, test_case->records)
                 >= 0;
  for(int i = 0; write_ok && i < test_case->records; ++i) {
    write_ok = fprintf(
                     file,
                     "record_begin\ncase_id %s\npair_id %s\n"
                     "origin directed\nseed_id none\nfamily radiation\n"
                     "perturbation radiation\nsensitivity_start 0\nsensitivity_count 1\n"
                     "baseline_input %s\nperturbed_input %s\n"
                     "baseline_output %s\nperturbed_output %s\nnormalization %s\n"
                     "baseline_available %d\nperturbed_available 1\n"
                     "baseline_status 0\nperturbed_status 0\n"
                     "baseline_reference_status %d\nperturbed_reference_status 0\n"
                     "record_end\n",
                     test_case->case_ids != NULL ? test_case->case_ids[i] : "synthetic",
                     test_case->pair_ids != NULL ? test_case->pair_ids[i]
                                                 : "synthetic-pair",
                     test_case->baseline_input, test_case->perturbed_input,
                     test_case->baseline_output, test_case->perturbed_output,
                     test_case->normalization, test_case->available,
                     test_case->reference_status)
               >= 0;
  }
  if(write_ok) {
    write_ok = fputs(test_case->end, file) != EOF;
  }
  if(fclose(file) != 0) {
    write_ok = 0;
  }
  if(!write_ok) {
    fail_test("could not write temporary fixture");
  }
  char error[M1_FIXTURE_ERROR_SIZE];
  const int loaded = m1_thcm1_fixture_load(
        active_reader_fixture_path, "synthetic", 1, 1, collection, error, sizeof(error));
  if(!cleanup_active_reader_fixture()) {
    fail_test("could not remove temporary fixture and directory");
  }
  return loaded;
}

static void check_fixture_reader_and_comparator(void) {
  const fixture_reader_case valid = { .baseline_input = "1 1",
                                      .perturbed_input = "1 2",
                                      .baseline_output = "1 3",
                                      .perturbed_output = "1 4",
                                      .normalization = "1 1",
                                      .operation = "synthetic",
                                      .end = "end\n",
                                      .version = 1,
                                      .records = 1,
                                      .available = 1,
                                      .reference_status = 0 };
  m1_thcm1_fixture_collection collection = { 0 };
  if(!load_synthetic_fixture(&valid, &collection)) {
    fail_test("valid synthetic fixture was rejected");
  }
  m1_thcm1_fixture_record *record = &collection.records[0];
  double baseline[] = { 3.0 }, perturbed[] = { 4.0 };
  const double normalization[] = { 1.0 };
  char error[M1_FIXTURE_ERROR_SIZE];
  m1_thcm1_fixture_comparison_report report;
  if(!m1_thcm1_fixture_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("exact synthetic pair was rejected");
  }

  /* The offline replay compares one current baseline result with the
   * trusted/perturbed THC envelope; it must not require a current perturbed
   * endpoint. */
  double current_baseline = 3.0 + 1.0e-13;
  if(!m1_thcm1_fixture_compare_envelope(
           record, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("valid one-endpoint envelope was rejected");
  }
  /* This discrepancy is inside the stored THC response magnitude (1.0), but
   * outside the base A1/A2 tolerance.  The retained response must participate
   * in acceptance. */
  current_baseline = 3.5;
  if(!m1_thcm1_fixture_compare_envelope(
           record, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("baseline discrepancy inside response envelope was rejected");
  }
  current_baseline = 10.0;
  if(m1_thcm1_fixture_compare_envelope(
           record, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("baseline discrepancy beyond response envelope was accepted");
  }
  current_baseline = NAN;
  if(m1_thcm1_fixture_compare_envelope(
           record, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("nonfinite one-endpoint value was accepted");
  }
  current_baseline = 3.0;
  if(m1_thcm1_fixture_compare_envelope(
           record, "unsupported_policy", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("unsupported envelope policy was accepted");
  }

  m1_thcm1_fixture_record comparison = *record;
  double comparison_trusted[] = { 1.0 };
  double comparison_perturbed[] = { 1.1 };
  double comparison_normalization[] = { 1.0e12 };
  double comparison_actual[] = { 3.0 };
  comparison.baseline_output = comparison_trusted;
  comparison.perturbed_output = comparison_perturbed;
  comparison.normalization = comparison_normalization;
  comparison.output_count = 1;
  comparison.normalization_count = 1;
  if(!m1_thcm1_fixture_compare_baseline_response(
           &comparison, "pointwise_a1_a2_v1", comparison_normalization,
           comparison_actual, &report, error, sizeof(error))) {
    fail_test("inclusive absolute-tolerance equality was rejected");
  }
  comparison_actual[0] = nextafter(3.0, INFINITY);
  if(m1_thcm1_fixture_compare_baseline_response(
           &comparison, "pointwise_a1_a2_v1", comparison_normalization,
           comparison_actual, &report, error, sizeof(error))) {
    fail_test("value above the inclusive absolute-tolerance boundary was accepted");
  }

  comparison_trusted[0] = 1.0;
  comparison_perturbed[0] = 1.25;
  comparison_normalization[0] = 1.0;
  comparison_actual[0] = 2.0;
  if(!m1_thcm1_fixture_compare_baseline_response(
           &comparison, "pointwise_a1_a2_v1", comparison_normalization,
           comparison_actual, &report, error, sizeof(error))) {
    fail_test("equality at the retained response-relative bound was rejected");
  }
  comparison_actual[0] = nextafter(2.0, INFINITY);
  if(m1_thcm1_fixture_compare_baseline_response(
           &comparison, "pointwise_a1_a2_v1", comparison_normalization,
           comparison_actual, &report, error, sizeof(error))) {
    fail_test("nextafter above the retained response-relative bound was accepted");
  }
  comparison_trusted[0] = 1.0;
  comparison_perturbed[0] = DBL_MAX / 2.0;
  comparison_normalization[0] = 1.0;
  comparison_actual[0] = 2.0;
  if(m1_thcm1_fixture_compare_baseline_response(
           &comparison, "pointwise_a1_a2_v1", comparison_normalization,
           comparison_actual, &report, error, sizeof(error))) {
    fail_test("overflowing fourfold response bound was accepted");
  }

  comparison_trusted[0] = 0.0;
  comparison_perturbed[0] = 0.5;
  comparison_normalization[0] = 10.0;
  comparison_actual[0] = 1.5;
  if(!m1_thcm1_fixture_compare_baseline_response(
           &comparison, "pointwise_a1_a2_v1", comparison_normalization,
           comparison_actual, &report, error, sizeof(error))) {
    fail_test("zero-trusted normalized response within the envelope was rejected");
  }
  comparison_actual[0] = 2.0;
  if(!m1_thcm1_fixture_compare_baseline_response(
           &comparison, "pointwise_a1_a2_v1", comparison_normalization,
           comparison_actual, &report, error, sizeof(error))) {
    fail_test("equality at the zero-trusted normalized response bound was rejected");
  }
  comparison_actual[0] = nextafter(2.0, INFINITY);
  if(m1_thcm1_fixture_compare_baseline_response(
           &comparison, "pointwise_a1_a2_v1", comparison_normalization,
           comparison_actual, &report, error, sizeof(error))) {
    fail_test("nextafter above the zero-trusted normalized response bound was accepted");
  }

  comparison_trusted[0] = DBL_MAX;
  comparison_perturbed[0] = DBL_MAX;
  comparison_normalization[0] = DBL_MIN;
  comparison_actual[0] = DBL_MAX;
  if(!m1_thcm1_fixture_compare_baseline_response(
           &comparison, "strict_relative_2e-12_propagated_response_v1",
           comparison_normalization, comparison_actual, &report, error, sizeof(error))) {
    fail_test("normalization overflow changed an exact trusted match");
  }
  const double smallest_positive = nextafter(0.0, 1.0);
  comparison_trusted[0] = -smallest_positive;
  comparison_perturbed[0] = -smallest_positive;
  comparison_normalization[0] = 2.0;
  comparison_actual[0] = smallest_positive;
  if(m1_thcm1_fixture_compare_baseline_response(
           &comparison, "strict_relative_2e-12_propagated_response_v1",
           comparison_normalization, comparison_actual, &report, error, sizeof(error))) {
    fail_test("normalization underflow erased a nonzero relative discrepancy");
  }

  double control_baseline_input[] = { 1.0, 1.0 };
  double control_perturbed_input[] = { 1.0, 1.0 };
  double control_perturbed_output[] = { 3.0 };
  const char control_perturbation[] = "input_invariant_control:synthetic";
  m1_thcm1_fixture_record control = *record;
  control.baseline_input = control_baseline_input;
  control.perturbed_input = control_perturbed_input;
  control.perturbed_output = control_perturbed_output;
  control.perturbation = (char *)control_perturbation;
  control.sensitivity_start = 0;
  control.sensitivity_count = 0;
  current_baseline = 3.0 + 1.0e-13;
  if(!m1_thcm1_fixture_compare_envelope(
           &control, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("zero-response control within policy was rejected");
  }
  double control_nonzero_perturbed_output[] = { 3.5 };
  control.perturbed_output = control_nonzero_perturbed_output;
  if(m1_thcm1_fixture_compare_envelope(
           &control, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("nonzero-response control was accepted");
  }
  control.perturbed_output = control_perturbed_output;
  current_baseline = 3.0 + 1.0e-8;
  if(m1_thcm1_fixture_compare_envelope(
           &control, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("zero-response control discrepancy was accepted");
  }

  m1_thcm1_fixture_record missing_pair = *record;
  missing_pair.pair_id = NULL;
  current_baseline = 3.0;
  if(m1_thcm1_fixture_compare_envelope(
           &missing_pair, "pointwise_a1_a2_v1", normalization, &current_baseline,
           &report, error, sizeof(error))) {
    fail_test("missing pair metadata was accepted");
  }
  const char mismatched_pair_id[] = "other-pair";
  m1_thcm1_fixture_record mismatched_pair = *record;
  mismatched_pair.pair_id = (char *)mismatched_pair_id;
  if(m1_thcm1_fixture_compare_envelope(
           &mismatched_pair, "pointwise_a1_a2_v1", normalization, &current_baseline,
           &report, error, sizeof(error))) {
    fail_test("mismatched pair metadata was accepted");
  }

  const double saved_nonfinite_output = record->perturbed_output[0];
  record->perturbed_output[0] = NAN;
  if(m1_thcm1_fixture_compare_envelope(
           record, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("nonfinite response-envelope output was accepted");
  }
  record->perturbed_output[0] = saved_nonfinite_output;

  const double saved_perturbed_output = record->perturbed_output[0];
  record->perturbed_output[0] = record->baseline_output[0];
  current_baseline = 3.5;
  if(m1_thcm1_fixture_compare_envelope(
           record, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("nonzero baseline discrepancy with zero response was accepted");
  }
  current_baseline = 3.0 + 1.0e-13;
  if(!m1_thcm1_fixture_compare_envelope(
           record, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("zero-response envelope within policy was rejected");
  }
  current_baseline = 3.0 + 1.0e-8;
  if(m1_thcm1_fixture_compare_envelope(
           record, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("zero-response envelope discrepancy was accepted");
  }
  record->perturbed_output[0] = saved_perturbed_output;

  /* These offsets exceed the reviewed A1/A2 bounds for this unit-scale pair. */
  const double state_bound = 2.0e-12 + 2.0e-10 * 4.0;
  baseline[0] = 3.0 + 2.0 * state_bound;
  if(m1_thcm1_fixture_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("baseline-only discrepancy was accepted");
  }
  baseline[0] = 3.0;
  perturbed[0] = 4.0 + 2.0 * state_bound;
  if(m1_thcm1_fixture_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("perturbed-only discrepancy was accepted");
  }
  baseline[0] = 3.0 + 2.0 * state_bound;
  if(m1_thcm1_fixture_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("common offset hidden from the response was accepted");
  }

  /* Each state error is within its bound; their difference exceeds the
   * response bound (2e-12 + 2e-10 for a unit response). */
  baseline[0] = 3.0 - state_bound / 2.0;
  perturbed[0] = 4.0 + state_bound / 2.0;
  if(m1_thcm1_fixture_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))
     || strcmp(report.gate, "response") != 0) {
    fail_test("response-specific discrepancy was not detected");
  }
  baseline[0] = NAN;
  perturbed[0] = 4.0;
  if(m1_thcm1_fixture_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("nonfinite computed value was accepted");
  }

  baseline[0] = 3.0;
  perturbed[0] = 4.0;
  if(!m1_thcm1_transport_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("exact transport pair was rejected");
  }
  baseline[0] -= 2.0e-12 * 2.0;
  perturbed[0] += 2.0e-12 * 2.0;
  if(!m1_thcm1_transport_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("transport response rejected propagated endpoint uncertainty");
  }
  perturbed[0] += 4.0 * 2.0e-12 * 4.0;
  if(m1_thcm1_transport_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("transport perturbed-endpoint discrepancy was accepted");
  }
  /* The retained denominator floor is 1e-300: this difference is half its
   * 2e-12 bound, even though the expected states are exactly zero. */
  record->baseline_output[0] = record->perturbed_output[0] = 0.0;
  baseline[0] = perturbed[0] = 1.0e-300 * 2.0e-12 / 2.0;
  if(!m1_thcm1_transport_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("transport denominator-floor case was rejected");
  }
  baseline[0] *= 4.0;
  if(m1_thcm1_transport_compare_paired(
           record, normalization, baseline, perturbed, &report, error, sizeof(error))) {
    fail_test("transport denominator-floor discrepancy was accepted");
  }
  double span_baseline[] = { 1.0, 2.0, 3.0 };
  double span_perturbed[] = { 2.0, 2.0, 99.0 };
  m1_thcm1_fixture_record invalid_span = *record;
  invalid_span.input_count = 3;
  invalid_span.baseline_input = span_baseline;
  invalid_span.perturbed_input = span_perturbed;
  invalid_span.sensitivity_start = 0;
  invalid_span.sensitivity_count = 1;
  if(m1_thcm1_fixture_record_valid(&invalid_span, 3, 1)) {
    fail_test("changes outside the declared sensitivity span were accepted");
  }
  m1_thcm1_fixture_free(&collection);

  /* Sorting for uniqueness must not reorder the caller-visible records. */
  const char *const case_ids[] = { "z-case", "a-case", "m-case" };
  const char *const pair_ids[] = { "a-pair", "z-pair", "m-pair" };
  fixture_reader_case multiple = valid;
  multiple.records = 3;
  multiple.case_ids = case_ids;
  multiple.pair_ids = pair_ids;
  if(!load_synthetic_fixture(&multiple, &collection)) {
    fail_test("shuffled unique fixture IDs were rejected");
  }
  for(size_t i = 0; i < collection.record_count; ++i) {
    if(strcmp(collection.records[i].case_id, case_ids[i]) != 0
       || strcmp(collection.records[i].pair_id, pair_ids[i]) != 0) {
      m1_thcm1_fixture_free(&collection);
      fail_test("fixture ID validation reordered records");
    }
  }
  m1_thcm1_fixture_free(&collection);
  const char *const duplicate_case_ids[] = { "z-case", "a-case", "z-case" };
  multiple.case_ids = duplicate_case_ids;
  if(load_synthetic_fixture(&multiple, &collection)) {
    m1_thcm1_fixture_free(&collection);
    fail_test("nonadjacent duplicate case IDs were accepted");
  }
  const char *const duplicate_pair_ids[] = { "a-pair", "z-pair", "a-pair" };
  multiple.case_ids = case_ids;
  multiple.pair_ids = duplicate_pair_ids;
  if(load_synthetic_fixture(&multiple, &collection)) {
    m1_thcm1_fixture_free(&collection);
    fail_test("nonadjacent duplicate pair IDs were accepted");
  }

  fixture_reader_case invalid = valid;
#define REJECT_FIXTURE(field, value, message)           \
  do {                                                  \
    invalid = valid;                                    \
    invalid.field = value;                              \
    if(load_synthetic_fixture(&invalid, &collection)) { \
      m1_thcm1_fixture_free(&collection);               \
      fail_test(message);                               \
    }                                                   \
  } while(0)
  REJECT_FIXTURE(version, 0, "wrong fixture version was accepted");
  REJECT_FIXTURE(operation, "wrong", "wrong fixture operation was accepted");
  REJECT_FIXTURE(records, 0, "empty fixture was accepted");
  REJECT_FIXTURE(records, 2, "duplicate fixture IDs were accepted");
  REJECT_FIXTURE(end, "", "truncated fixture was accepted");
  REJECT_FIXTURE(end, "end trailing", "trailing fixture data was accepted");
  REJECT_FIXTURE(baseline_input, "2 1 9", "mismatched input lengths were accepted");
  REJECT_FIXTURE(baseline_output, "2 3 9", "mismatched output lengths were accepted");
  REJECT_FIXTURE(baseline_output, "1 nan", "NaN reference was accepted");
  REJECT_FIXTURE(perturbed_output, "1 inf", "infinite reference was accepted");
  REJECT_FIXTURE(perturbed_input, "1 1", "erased sensitivity input was accepted");
  REJECT_FIXTURE(normalization, "1 0", "zero normalization was accepted");
  REJECT_FIXTURE(available, 0, "unavailable reference was accepted");
  REJECT_FIXTURE(reference_status, 1, "failed reference status was accepted");
#undef REJECT_FIXTURE
  if(m1_thcm1_fixture_load(NULL, "synthetic", 1, 1, &collection, error, sizeof(error))) {
    fail_test("null fixture path was accepted");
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

static void require_error_code(
      const ghl_error_codes_t actual,
      const ghl_error_codes_t expected,
      const char *message) {
  if(actual != expected) {
    fail_test(message);
  }
}

static void check_shared_null_and_state_contracts(void) {
  ghl_m1_parameters params;
  if(ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params)
     != ghl_success) {
    fail_test("shared-contract parameter initialization failed");
  }

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims = { 0 };
  prims.u0 = 1.0;
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.1, 0.0, 0.0 } };
  ghl_m1_closure closure = { 0 };
  if(ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure)
     != ghl_success) {
    fail_test("shared-contract reference closure failed");
  }

  ghl_m1_comoving comoving = { 0 };
  ghl_m1_sources sources = { 0 };
  ghl_m1_sources interaction = { .S_E = 1.0, .S = { 2.0, 3.0, 4.0 } };
  ghl_stress_energy stress = { 0 };
  ghl_m1_diagnostics diagnostics = { 0 };
  ghl_m1_closure_decomposition_diagnostic decomposition = { 0 };
  ghl_metric_quantities derivatives[3] = { { 0 } };
  ghl_extrinsic_curvature curv = { 0 };
  double E_out = -1.0;
  bool floor_applied = false;

  double norm = -1.0;
  for(int missing = 0; missing < 3; ++missing) {
    require_error_code(
          ghl_m1_compute_covariant_flux_norm(
                missing == 0 ? NULL : &metric, missing == 1 ? NULL : rad.F,
                missing == 2 ? NULL : &norm),
          ghl_error_m1_null_pointer, "flux norm accepted a missing argument");
    if(norm != -1.0) {
      fail_test("invalid flux norm call changed its output");
    }
  }

  require_error_code(
        ghl_m1_apply_energy_floor(NULL, 1.0, &E_out, &floor_applied),
        ghl_error_m1_null_pointer, "energy-floor NULL parameter was accepted");
  require_error_code(
        ghl_m1_apply_energy_floor(&params, 1.0, NULL, &floor_applied),
        ghl_error_m1_null_pointer, "energy-floor NULL output was accepted");
  if(ghl_m1_apply_energy_floor(&params, 1.0, &E_out, NULL) != ghl_success
     || E_out != 1.0) {
    fail_test("energy-floor optional diagnostics NULL path failed");
  }
  require_error_code(
        ghl_m1_apply_energy_floor(&params, NAN, &E_out, &floor_applied),
        ghl_error_m1_invalid_state, "nonfinite energy-floor input was accepted");

  ghl_m1_rad_state repair_state = rad;
  require_error_code(
        ghl_m1_realizability_repair(NULL, &metric, &repair_state),
        ghl_error_m1_null_pointer, "repair NULL parameters were accepted");
  require_error_code(
        ghl_m1_realizability_repair(&params, NULL, &repair_state),
        ghl_error_m1_null_pointer, "repair NULL metric was accepted");
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, NULL), ghl_error_m1_null_pointer,
        "repair NULL state was accepted");
  repair_state.E = NAN;
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, &repair_state),
        ghl_error_m1_invalid_state, "repair nonfinite energy was accepted");

  require_error_code(
        ghl_m1_compute_closure_with_primitives(NULL, &metric, &prims, &rad, &closure),
        ghl_error_m1_null_pointer, "closure NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, NULL, &prims, &rad, &closure),
        ghl_error_m1_null_pointer, "closure NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, NULL, &rad, &closure),
        ghl_error_m1_null_pointer, "closure NULL primitives were accepted");
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, NULL, &closure),
        ghl_error_m1_null_pointer, "closure NULL state was accepted");
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, NULL),
        ghl_error_m1_null_pointer, "closure NULL output was accepted");

  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              NULL, &metric, &prims, &rad, &decomposition),
        ghl_error_m1_null_pointer, "decomposition NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, NULL, &prims, &rad, &decomposition),
        ghl_error_m1_null_pointer, "decomposition NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, NULL, &rad, &decomposition),
        ghl_error_m1_null_pointer, "decomposition NULL primitives were accepted");
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &prims, NULL, &decomposition),
        ghl_error_m1_null_pointer, "decomposition NULL state was accepted");
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &prims, &rad, NULL),
        ghl_error_m1_null_pointer, "decomposition NULL output was accepted");

  require_error_code(
        ghl_m1_compute_comoving_moments(
              NULL, &metric, &prims, &rad, &closure, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(
              &params, NULL, &prims, &rad, &closure, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(
              &params, &metric, NULL, &rad, &closure, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL primitives were accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(
              &params, &metric, &prims, NULL, &closure, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL state was accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(&params, &metric, &prims, &rad, NULL, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL closure was accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(&params, &metric, &prims, &rad, &closure, NULL),
        ghl_error_m1_null_pointer, "comoving NULL output was accepted");

  require_error_code(
        ghl_m1_compute_geometry_sources(
              NULL, &metric, derivatives, derivatives + 1, derivatives + 2, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, NULL, derivatives, derivatives + 1, derivatives + 2, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, NULL, derivatives + 1, derivatives + 2, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL x derivatives were accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, NULL, derivatives + 2, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL y derivatives were accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, NULL, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL z derivatives were accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, NULL,
              &rad, &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL curvature was accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, &curv,
              NULL, &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL state was accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, &curv,
              &rad, NULL, &sources),
        ghl_error_m1_null_pointer, "geometry NULL closure was accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, &curv,
              &rad, &closure, NULL),
        ghl_error_m1_null_pointer, "geometry NULL output was accepted");

  double source_tilde_tau = -1.0;
  double source_tilde_S[3] = { -2.0, -3.0, -4.0 };
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              NULL, &interaction, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_null_pointer, "matter-coupling NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, NULL, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_null_pointer, "matter-coupling NULL input was accepted");
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &interaction, NULL, source_tilde_S),
        ghl_error_m1_null_pointer, "matter-coupling NULL energy output was accepted");
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &interaction, &source_tilde_tau, NULL),
        ghl_error_m1_null_pointer, "matter-coupling NULL momentum output was accepted");
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &interaction, &source_tilde_tau, source_tilde_S),
        ghl_success, "valid matter coupling failed");
  if(source_tilde_tau != -1.0 || source_tilde_S[0] != -2.0 || source_tilde_S[1] != -3.0
     || source_tilde_S[2] != -4.0) {
    fail_test("valid matter coupling changed its numerical result");
  }

  ghl_metric_quantities bad_matter_metric = metric;
  bad_matter_metric.lapse = NAN;
  source_tilde_tau = 15.0;
  source_tilde_S[0] = 16.0;
  source_tilde_S[1] = 17.0;
  source_tilde_S[2] = 18.0;
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &bad_matter_metric, &interaction, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_invalid_metric, "matter coupling accepted an invalid metric");
  if(source_tilde_tau != 15.0 || source_tilde_S[0] != 16.0 || source_tilde_S[1] != 17.0
     || source_tilde_S[2] != 18.0) {
    fail_test("invalid metric changed matter-coupling outputs");
  }
  /* Each remaining lapse/volume reject arm is a separate condition. */
  const double invalid_matter_metric_values[] = { 0.0, -1.0, INFINITY };
  for(size_t variant = 0; variant < sizeof(invalid_matter_metric_values)
                                          / sizeof(invalid_matter_metric_values[0]);
      ++variant) {
    bad_matter_metric = metric;
    bad_matter_metric.lapse = invalid_matter_metric_values[variant];
    source_tilde_tau = 15.0;
    source_tilde_S[0] = 16.0;
    source_tilde_S[1] = 17.0;
    source_tilde_S[2] = 18.0;
    require_error_code(
          ghl_m1_compute_matter_coupling_sources(
                &bad_matter_metric, &interaction, &source_tilde_tau, source_tilde_S),
          ghl_error_m1_invalid_metric, "matter coupling accepted an invalid lapse");
    bad_matter_metric = metric;
    bad_matter_metric.sqrt_detgamma = invalid_matter_metric_values[variant];
    require_error_code(
          ghl_m1_compute_matter_coupling_sources(
                &bad_matter_metric, &interaction, &source_tilde_tau, source_tilde_S),
          ghl_error_m1_invalid_metric, "matter coupling accepted an invalid volume");
  }
  ghl_m1_sources bad_interaction = interaction;
  bad_interaction.S_E = NAN;
  source_tilde_tau = 19.0;
  source_tilde_S[0] = 20.0;
  source_tilde_S[1] = 21.0;
  source_tilde_S[2] = 22.0;
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &bad_interaction, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_invalid_state,
        "matter coupling accepted a nonfinite energy source");
  if(source_tilde_tau != 19.0 || source_tilde_S[0] != 20.0 || source_tilde_S[1] != 21.0
     || source_tilde_S[2] != 22.0) {
    fail_test("nonfinite energy source changed matter-coupling outputs");
  }
  for(int component = 0; component < 3; ++component) {
    bad_interaction = interaction;
    bad_interaction.S[component] = NAN;
    source_tilde_tau = 11.0;
    source_tilde_S[0] = 12.0;
    source_tilde_S[1] = 13.0;
    source_tilde_S[2] = 14.0;
    require_error_code(
          ghl_m1_compute_matter_coupling_sources(
                &metric, &bad_interaction, &source_tilde_tau, source_tilde_S),
          ghl_error_m1_invalid_state,
          "matter coupling accepted a nonfinite momentum source");
    if(source_tilde_tau != 11.0 || source_tilde_S[0] != 12.0 || source_tilde_S[1] != 13.0
       || source_tilde_S[2] != 14.0) {
      fail_test("nonfinite momentum source changed matter-coupling outputs");
    }
  }

  require_error_code(
        ghl_m1_compute_stress_energy(NULL, &metric, &rad, &closure, &stress),
        ghl_error_m1_null_pointer, "stress NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_stress_energy(&params, NULL, &rad, &closure, &stress),
        ghl_error_m1_null_pointer, "stress NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, NULL, &closure, &stress),
        ghl_error_m1_null_pointer, "stress NULL state was accepted");
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, NULL, &stress),
        ghl_error_m1_null_pointer, "stress NULL closure was accepted");
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &closure, NULL),
        ghl_error_m1_null_pointer, "stress NULL output was accepted");
  /* The stress-energy helper validates the lapse products itself; each
   * invalid-lapse arm is a separate condition. Use an independently
   * constructed admissible state/closure so only the lapse arm fires. */
  {
    const ghl_m1_rad_state admissible_rad = { .E = 1.0, .F = { 0.0, 0.0, 0.0 } };
    ghl_m1_closure isotropic_closure = { 0 };
    isotropic_closure.P[0][0] = isotropic_closure.P[1][1] = isotropic_closure.P[2][2]
          = 1.0 / 3.0;
    isotropic_closure.chi = 1.0 / 3.0;
    const double invalid_stress_lapses[] = { 0.0, -1.0, NAN };
    for(size_t variant = 0;
        variant < sizeof(invalid_stress_lapses) / sizeof(invalid_stress_lapses[0]);
        ++variant) {
      ghl_metric_quantities bad_stress_metric;
      m1_setup_flat_metric(&bad_stress_metric);
      bad_stress_metric.lapse = invalid_stress_lapses[variant];
      ghl_stress_energy bad_stress = { 0 };
      bad_stress.T4[0][0] = 7.0;
      require_error_code(
            ghl_m1_compute_stress_energy(
                  &params, &bad_stress_metric, &admissible_rad, &isotropic_closure,
                  &bad_stress),
            ghl_error_m1_invalid_metric, "stress accepted an invalid lapse");
      if(bad_stress.T4[0][0] != 7.0) {
        fail_test("invalid stress lapse changed outputs");
      }
    }
  }

  require_error_code(
        ghl_m1_compute_diagnostics(NULL, &metric, &rad, &closure, &diagnostics),
        ghl_error_m1_null_pointer, "diagnostics NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_diagnostics(&params, NULL, &rad, &closure, &diagnostics),
        ghl_error_m1_null_pointer, "diagnostics NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, NULL, &closure, &diagnostics),
        ghl_error_m1_null_pointer, "diagnostics NULL state was accepted");
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, NULL, &diagnostics),
        ghl_error_m1_null_pointer, "diagnostics NULL closure was accepted");
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &closure, NULL),
        ghl_error_m1_null_pointer, "diagnostics NULL output was accepted");

  double delta_l = -1.0;
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(NULL, ghl_m1_dirn0, 1.0, &delta_l),
        ghl_error_m1_null_pointer, "face-normal NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, 1.0, NULL),
        ghl_error_m1_null_pointer, "face-normal NULL output was accepted");
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(
              &metric, (ghl_m1_direction_t)99, 1.0, &delta_l),
        ghl_error_m1_invalid_state, "face-normal invalid direction was accepted");
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, 0.0, &delta_l),
        ghl_error_m1_invalid_state, "face-normal nonpositive spacing was accepted");

  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(1.0, 1.0, NULL),
        ghl_error_m1_null_pointer, "harmonic NULL output was accepted");
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(NAN, 1.0, &delta_l),
        ghl_error_m1_invalid_state, "harmonic nonfinite left opacity was accepted");
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(1.0, 0.0, &delta_l),
        ghl_error_m1_invalid_state, "harmonic nonpositive right opacity was accepted");

  /* The neutrino wrappers validate the state before dereferencing any local
   * projection or forwarding the call.  One state-NULL call covers every
   * wrapper instance without inventing a private test seam. */
  require_error_code(
        ghl_m1_compute_neutrino_Jthick(
              &params, &metric, &prims, NULL, &E_out, &floor_applied),
        ghl_error_m1_null_pointer, "neutrino Jthick NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_closure(&params, &metric, &prims, NULL, &closure),
        ghl_error_m1_null_pointer, "neutrino closure NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_comoving_moments(
              &params, &metric, &prims, NULL, &closure, &comoving),
        ghl_error_m1_null_pointer, "neutrino moments NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_stress_energy(&params, &metric, NULL, &closure, &stress),
        ghl_error_m1_null_pointer, "neutrino stress NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, &curv,
              NULL, &closure, &sources),
        ghl_error_m1_null_pointer, "neutrino geometry NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_diagnostics(
              &params, &metric, NULL, &closure, &diagnostics),
        ghl_error_m1_null_pointer, "neutrino diagnostics NULL state was accepted");
}

static void check_shared_numeric_contracts(void) {
  ghl_m1_parameters params;
  if(ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params)
     != ghl_success) {
    fail_test("numeric-contract parameter initialization failed");
  }

  /* The legacy initializer clamps a product that underflows to zero to the
   * documented DBL_MIN absolute tolerance.  All supplied inputs remain
   * finite and strictly positive, so this exercises the public boundary. */
  const double true_min = nextafter(0.0, 1.0);
  ghl_m1_parameters tiny_params;
  if(ghl_m1_initialize(
           true_min, true_min, true_min, true_min, true_min, 1, true_min, &tiny_params)
           != ghl_success
     || tiny_params.newton_absolute_tolerance != DBL_MIN) {
    fail_test("initializer did not clamp an underflowed tolerance product");
  }

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims = { 0 };
  prims.u0 = 1.0;
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.1, 0.0, 0.0 } };
  ghl_m1_closure closure = { 0 };
  if(ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure)
     != ghl_success) {
    fail_test("numeric-contract reference closure failed");
  }

  ghl_m1_rad_state repair_state;
  ghl_m1_parameters bad_params = params;
  bad_params.E_floor = NAN;
  repair_state = rad;
  require_error_code(
        ghl_m1_realizability_repair(&bad_params, &metric, &repair_state),
        ghl_error_m1_invalid_E_floor, "repair accepted a nonfinite E_floor");

  ghl_m1_rad_state bad_rad = rad;
  bad_rad.E = NAN;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &prims, &bad_rad, &closure),
        ghl_error_m1_invalid_state, "closure accepted nonfinite energy");
  bad_rad = rad;
  bad_rad.F[0] = NAN;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &prims, &bad_rad, &closure),
        ghl_error_m1_invalid_state, "closure accepted nonfinite flux");
  bad_rad = rad;
  bad_rad.F[0] = 0.9;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &prims, &bad_rad, &closure),
        ghl_error_m1_invalid_state, "closure accepted a flux outside its cone");

  ghl_primitive_quantities bad_prims = prims;
  bad_prims.vU[0] = NAN;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &bad_prims, &rad, &closure),
        ghl_error_m1_invalid_state, "closure accepted nonfinite velocity");
  bad_prims = prims;
  bad_prims.vU[0] = 2.0;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &bad_prims, &rad, &closure),
        ghl_error_u0_singular, "closure accepted a superluminal velocity");

  /* Supplied-closure validation is shared by stress and diagnostics. */
  ghl_stress_energy stress = { 0 };
  ghl_m1_diagnostics diagnostics = { 0 };
  ghl_m1_closure bad_closure = closure;
  bad_closure.P[0][0] = NAN;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &bad_closure, &stress),
        ghl_error_m1_invalid_state, "stress accepted a nonfinite pressure tensor");
  bad_closure = closure;
  bad_closure.P[0][0] += 0.1;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &bad_closure, &stress),
        ghl_error_m1_invalid_state, "stress accepted a trace-inconsistent tensor");
  bad_closure = closure;
  bad_closure.P[0][1] += 0.1;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &bad_closure, &stress),
        ghl_error_m1_invalid_state, "stress accepted an asymmetric tensor");
  bad_closure = closure;
  bad_closure.xi = NAN;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &bad_closure, &diagnostics),
        ghl_error_m1_invalid_state, "diagnostics accepted nonfinite closure xi");
  bad_closure = closure;
  bad_closure.solve_status = ghl_m1_closure_solve_invalid;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &bad_closure, &diagnostics),
        ghl_error_m1_invalid_state, "diagnostics accepted an invalid solve status");

  /* Finite source inputs may still overflow the densitized publication. */
  ghl_metric_quantities large_volume = metric;
  for(int i = 0; i < 3; ++i) {
    large_volume.gammaDD[i][i] = 4.0;
    large_volume.gammaUU[i][i] = 0.25;
  }
  large_volume.detgamma = 64.0;
  large_volume.sqrt_detgamma = 8.0;
  ghl_m1_sources interaction = { .S_E = DBL_MAX, .S = { 0.0, 0.0, 0.0 } };
  double source_tilde_tau = 21.0;
  double source_tilde_S[3] = { 22.0, 23.0, 24.0 };
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &large_volume, &interaction, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_invalid_state,
        "matter coupling published an infinite energy source");
  if(source_tilde_tau != 21.0 || source_tilde_S[0] != 22.0 || source_tilde_S[1] != 23.0
     || source_tilde_S[2] != 24.0) {
    fail_test("energy overflow changed matter-coupling outputs");
  }

  ghl_metric_quantities derivatives[3] = { { 0 } };
  ghl_extrinsic_curvature curv = { 0 };
  ghl_m1_sources geometry_sources = { 0 };
  ghl_m1_closure large_volume_closure = { 0 };
  if(ghl_m1_compute_closure_with_primitives(
           &params, &large_volume, &prims, &rad, &large_volume_closure)
     != ghl_success) {
    fail_test("large-volume reference closure failed");
  }
  derivatives[1].lapse = DBL_MAX;
  geometry_sources.S_E = 71.0;
  geometry_sources.S[0] = 72.0;
  geometry_sources.S[1] = 73.0;
  geometry_sources.S[2] = 74.0;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_state, "geometry published an infinite momentum source");
  if(geometry_sources.S_E != 71.0 || geometry_sources.S[0] != 72.0
     || geometry_sources.S[1] != 73.0 || geometry_sources.S[2] != 74.0) {
    fail_test("geometry published output after an overflow rejection");
  }

  derivatives[0].lapse = NAN;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_metric, "geometry accepted a nonfinite lapse derivative");
  derivatives[0].lapse = 0.0;
  derivatives[0].betaU[0] = NAN;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_metric, "geometry accepted a nonfinite shift derivative");
  derivatives[0].betaU[0] = 0.0;
  derivatives[0].gammaDD[0][0] = NAN;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_metric, "geometry accepted a nonfinite metric derivative");
  derivatives[0].gammaDD[0][0] = 0.0;
  curv.K[0][0] = NAN;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_metric, "geometry accepted nonfinite curvature");

  ghl_metric_quantities large_shift = metric;
  large_shift.betaU[0] = DBL_MAX;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &large_shift, &rad, &closure, &stress),
        ghl_error_m1_invalid_state, "stress published an infinite tensor entry");

  ghl_metric_quantities tiny_lapse = metric;
  tiny_lapse.lapse = true_min;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &tiny_lapse, &rad, &closure, &stress),
        ghl_error_m1_invalid_metric, "stress accepted an overflowing lapse inverse");

  /* A finite state may have a flux norm above one before canonical repair.
   * The narrow but coherent metric makes original_flux_factor * E overflow,
   * exercising the diagnostic saturation without changing the state contract. */
  ghl_metric_quantities narrow_metric = metric;
  for(int i = 0; i < 3; ++i) {
    narrow_metric.gammaDD[i][i] = 0.25;
    narrow_metric.gammaUU[i][i] = 4.0;
  }
  narrow_metric.detgamma = 0.015625;
  narrow_metric.sqrt_detgamma = 0.125;
  ghl_m1_rad_state extreme_repair = { .E = DBL_MAX, .F = { DBL_MAX, 0.0, 0.0 } };
  require_error_code(
        ghl_m1_realizability_repair(&params, &narrow_metric, &extreme_repair),
        ghl_success, "extreme finite state was not repaired");
  if(extreme_repair.E != DBL_MAX || !isfinite(extreme_repair.F[0])) {
    fail_test("extreme repair did not publish a finite repaired state");
  }

  /* An overflowing individual reciprocal can still give a finite harmonic
   * face coefficient when the other opacity is ordinary. */
  double diffusion = 23.0;
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(true_min, 1.0, &diffusion),
        ghl_success, "harmonic coefficient rejected a finite endpoint");
  if(!m1_nearly_equal(diffusion, 2.0 / 3.0, 2.0e-15, 0.0)) {
    fail_test("harmonic coefficient finite endpoint mismatch");
  }
  diffusion = 23.0;
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(true_min, true_min, &diffusion),
        ghl_error_m1_invalid_state,
        "harmonic coefficient accepted a nonrepresentable endpoint");
  if(diffusion != 23.0) {
    fail_test("harmonic coefficient changed output after nonrepresentable endpoint");
  }
}

static void check_state_contract_at_callers(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_m1_rad_state *rad,
      const ghl_m1_closure *closure,
      const bool test_closure_generation,
      const ghl_error_codes_t expected) {
  const ghl_primitive_quantities prims = { .u0 = 1.0 };
  ghl_m1_closure closure_out = { 0 };
  ghl_m1_comoving comoving;
  ghl_m1_closure_decomposition_diagnostic decomposition;
  ghl_m1_diagnostics diagnostics;
  ghl_stress_energy stress;
  ghl_m1_sources sources;
  const ghl_metric_quantities derivative = { 0 };
  const ghl_extrinsic_curvature curvature = { 0 };
  double J;
  bool J_valid;
#define CHECK_STATE(call) require_error_code((call), expected, #call)
  if(test_closure_generation) {
    CHECK_STATE(ghl_m1_compute_closure_with_primitives(
          params, metric, &prims, rad, &closure_out));
    CHECK_STATE(ghl_m1_compute_closure_decomposition_diagnostic(
          params, metric, &prims, rad, &decomposition));
    CHECK_STATE(ghl_m1_compute_Jthick(params, metric, &prims, rad, &J, &J_valid));
  }
  CHECK_STATE(ghl_m1_compute_comoving_moments(
        params, metric, &prims, rad, closure, &comoving));
  CHECK_STATE(ghl_m1_compute_diagnostics(params, metric, rad, closure, &diagnostics));
  CHECK_STATE(ghl_m1_compute_stress_energy(params, metric, rad, closure, &stress));
  CHECK_STATE(ghl_m1_compute_geometry_sources(
        params, metric, &derivative, &derivative, &derivative, &curvature, rad, closure,
        &sources));
#undef CHECK_STATE
}

static void check_caller_state_matrix(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "state matrix initialize");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_m1_rad_state rad = { .E = 1.0 };
  const ghl_m1_closure closure = {
    .P = { { 1.0 / 3.0, 0.0, 0.0 }, { 0.0, 1.0 / 3.0, 0.0 }, { 0.0, 0.0, 1.0 / 3.0 } },
    .chi = 1.0 / 3.0
  };
  check_state_contract_at_callers(&params, &metric, &rad, &closure, true, ghl_success);
  ghl_m1_rad_state bad = rad;
  bad.E = NAN;
  check_state_contract_at_callers(
        &params, &metric, &bad, &closure, true, ghl_error_m1_invalid_state);
  bad.E = 0.0;
  check_state_contract_at_callers(
        &params, &metric, &bad, &closure, true, ghl_error_m1_invalid_state);
  for(int axis = 0; axis < 3; ++axis) {
    bad = rad;
    bad.F[axis] = NAN;
    check_state_contract_at_callers(
          &params, &metric, &bad, &closure, true, ghl_error_m1_invalid_state);
    bad.F[axis] = 2.0;
    check_state_contract_at_callers(
          &params, &metric, &bad, &closure, true, ghl_error_m1_invalid_state);
    ghl_m1_closure pressure = closure;
    pressure.P[axis][axis] = NAN;
    check_state_contract_at_callers(
          &params, &metric, &rad, &pressure, false, ghl_error_m1_invalid_state);
  }
  ghl_m1_closure pressure = closure;
  pressure.P[0][1] = 0.1;
  check_state_contract_at_callers(
        &params, &metric, &rad, &pressure, false, ghl_error_m1_invalid_state);
}

static void check_remaining_range_and_axis_failures(void) {
  const double tiny = nextafter(0.0, 1.0);
  /* These finite endpoints formerly failed because an intermediate
   * reciprocal, opacity sum, or product exceeded range. */
  const double opacity_pairs[][2] = { { 1.0, tiny },
                                      { 0.5 / DBL_MAX, 0.5 / DBL_MAX },
                                      { DBL_MAX, DBL_MAX },
                                      { 1.0e-200, 1.0e-200 },
                                      { 1.0e200, 1.0e200 } };
  double value;
  for(size_t i = 0; i < sizeof(opacity_pairs) / sizeof(opacity_pairs[0]); ++i) {
    require_error_code(
          ghl_m1_compute_harmonic_diffusion_coefficient(
                opacity_pairs[i][0], opacity_pairs[i][1], &value),
          ghl_success, "harmonic finite endpoint rejected");
    if(!isfinite(value) || value <= 0.0) {
      fail_test("harmonic finite endpoint is invalid");
    }
  }
  value = 29.0;
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(tiny, tiny, &value),
        ghl_error_m1_invalid_state, "harmonic nonrepresentable endpoint accepted");
  if(value != 29.0) {
    fail_test("harmonic nonrepresentable endpoint changed output");
  }
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(1.0, NAN, &value),
        ghl_error_m1_invalid_state, "nonfinite right opacity");

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, NAN, &value),
        ghl_error_m1_invalid_state, "nonfinite coordinate extent");
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, 0.0, &value),
        ghl_error_m1_invalid_state, "zero coordinate extent");
  /* Unit determinant, mutually inverse diagonal tensors. Coordinate extent
   * overflow/underflow is independent of metric admissibility. */
  for(int case_index = 0; case_index < 2; ++case_index) {
    const double factor = case_index == 0 ? 1.0e200 : 1.0e-200;
    metric.gammaDD[0][0] = factor;
    metric.gammaUU[0][0] = 1.0 / factor;
    metric.gammaDD[1][1] = metric.gammaDD[2][2] = 1.0 / sqrt(factor);
    metric.gammaUU[1][1] = metric.gammaUU[2][2] = sqrt(factor);
    require_error_code(
          ghl_m1_compute_face_normal_delta_l(
                &metric, ghl_m1_dirn0, case_index == 0 ? DBL_MAX : tiny, &value),
          ghl_error_m1_invalid_state, "unrepresentable proper extent accepted");
  }

  m1_setup_flat_metric(&metric);
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "axis checks initialize");
  /* Isolate each momentum component in the downstream-repair predicate. */
  for(int axis = 0; axis < 3; ++axis) {
    ghl_m1_rad_state repaired = { .E = 1.0 };
    repaired.F[axis] = 2.0;
    require_error_code(
          ghl_m1_realizability_repair(&params, &metric, &repaired), ghl_success,
          "single-axis super-cone repair failed");
    if(repaired.E != 1.0 || repaired.F[axis] != 0.25) {
      ghl_error("Single-axis repair violated the squared-ratio rule\n");
    }
    for(int other = 0; other < 3; ++other) {
      if(other != axis && repaired.F[other] != 0.0) {
        ghl_error("Single-axis repair changed a zero component\n");
      }
    }
  }
  const ghl_m1_rad_state rad = { .E = 1.0 };
  const ghl_m1_closure closure = {
    .P = { { 1.0 / 3.0, 0.0, 0.0 }, { 0.0, 1.0 / 3.0, 0.0 }, { 0.0, 0.0, 1.0 / 3.0 } },
    .chi = 1.0 / 3.0
  };
  const ghl_extrinsic_curvature curvature = { 0 };
  const ghl_m1_sources original = { .S_E = -3.0, .S = { -2.0, -1.0, 1.0 } };
  for(int axis = 0; axis < 3; ++axis) {
    ghl_metric_quantities derivatives[3] = { { 0 } };
    derivatives[axis].lapse = NAN;
    ghl_m1_sources sources = original;
    require_error_code(
          ghl_m1_compute_geometry_sources(
                &params, &metric, &derivatives[0], &derivatives[1], &derivatives[2],
                &curvature, &rad, &closure, &sources),
          ghl_error_m1_invalid_metric, "nonfinite derivative axis accepted");
    if(memcmp(&sources, &original, sizeof(sources)) != 0) {
      fail_test("derivative rejection changed sources");
    }
  }
  metric.lapse = 2.0;
  metric.lapseinv = 0.5;
  metric.lapseinv2 = 0.25;
  ghl_m1_sources interaction = { .S_E = 1.0, .S = { DBL_MAX, 0.0, 0.0 } };
  double matter_energy = 31.0;
  double momentum[3] = { 32.0, 33.0, 34.0 };
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &interaction, &matter_energy, momentum),
        ghl_error_m1_invalid_state, "unrepresentable matter momentum accepted");
  if(matter_energy != 31.0 || momentum[0] != 32.0 || momentum[1] != 33.0
     || momentum[2] != 34.0) {
    fail_test("momentum overflow changed matter-coupling outputs");
  }
}

static void check_remaining_shared_rejections(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "shared rejection initializer failed");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims = { .u0 = 1.0 };
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.25, 0.0, 0.0 } };
  ghl_m1_closure closure = { 0 };
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "shared rejection reference closure failed");

  /* Change just the scalar metadata: the pressure remains admissible, so
   * these calls reach the documented diagnostics metadata checks. Each
   * rejected call must leave the caller's diagnostic packet untouched. */
  const ghl_m1_diagnostics sentinel = { .closure_xi = -17.0, .r = -19.0 };
  ghl_m1_diagnostics diagnostics;
#define REJECT_CLOSURE_METADATA(field, value)                                     \
  do {                                                                            \
    ghl_m1_closure bad = closure;                                                 \
    bad.field = (value);                                                          \
    diagnostics = sentinel;                                                       \
    require_error_code(                                                           \
          ghl_m1_compute_diagnostics(&params, &metric, &rad, &bad, &diagnostics), \
          ghl_error_m1_invalid_state, "invalid closure " #field " accepted");     \
    if(memcmp(&diagnostics, &sentinel, sizeof(diagnostics)) != 0)                 \
      fail_test("invalid closure metadata changed diagnostics");                  \
  } while(0)
  REJECT_CLOSURE_METADATA(xi, nextafter(0.0, -INFINITY));
  REJECT_CLOSURE_METADATA(xi, nextafter(1.0, INFINITY));
  REJECT_CLOSURE_METADATA(chi, NAN);
  REJECT_CLOSURE_METADATA(chi, nextafter(1.0 / 3.0, -INFINITY));
  REJECT_CLOSURE_METADATA(chi, nextafter(1.0, INFINITY));
  REJECT_CLOSURE_METADATA(root_residual, NAN);
  REJECT_CLOSURE_METADATA(root_residual, nextafter(0.0, -INFINITY));
  REJECT_CLOSURE_METADATA(root_iterations, -1);
#undef REJECT_CLOSURE_METADATA

  ghl_m1_rad_state bad_state = rad;
  bad_state.E = 0.0;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &bad_state, &closure, &diagnostics),
        ghl_error_m1_invalid_state, "diagnostics accepted subfloor state");
  ghl_m1_closure bad_pressure = closure;
  bad_pressure.P[0][0] += 1.0;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &bad_pressure, &diagnostics),
        ghl_error_m1_invalid_state, "diagnostics accepted incorrect pressure trace");

  for(int component = 0; component < 3; ++component) {
    bad_state = rad;
    bad_state.F[component] = NAN;
    const ghl_m1_rad_state original = bad_state;
    require_error_code(
          ghl_m1_realizability_repair(&params, &metric, &bad_state),
          ghl_error_m1_invalid_state, "repair accepted nonfinite flux component");
    if(memcmp(&bad_state, &original, sizeof(bad_state)) != 0) {
      fail_test("failed repair changed state");
    }
  }

  /* Finite curvature with alpha=2 produces an unrepresentable energy source:
   * P:K=E*DBL_MAX by the pressure trace identity, before lapse multiplication.
   * This checks energy rejection separately from existing momentum cases. */
  metric.lapse = 2.0;
  metric.lapseinv = 0.5;
  metric.lapseinv2 = 0.25;
  prims.u0 = 0.5;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "energy overflow reference closure failed");
  ghl_extrinsic_curvature curvature = { 0 };
  for(int i = 0; i < 3; ++i) {
    curvature.K[i][i] = DBL_MAX;
  }
  ghl_metric_quantities derivative = { 0 };
  const ghl_m1_sources sources_before = { .S_E = -17.0, .S = { -1.0, -2.0, -3.0 } };
  ghl_m1_sources sources = sources_before;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, &derivative, &derivative, &derivative, &curvature, &rad,
              &closure, &sources),
        ghl_error_m1_invalid_state, "geometry accepted overflowing energy source");
  if(memcmp(&sources, &sources_before, sizeof(sources)) != 0) {
    fail_test("energy source rejection changed outputs");
  }
}

static void check_comoving_arithmetic_rejections(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "comoving range initializer failed");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_m1_comoving sentinel = {
    .J = -17.0, .HU = { -1.0, -2.0, -3.0 }, .HD = { -4.0, -5.0, -6.0 }, .Hn = -19.0
  };

  /* At v=4/5, W=5/3. For isotropic P and F=0, J=91E/27
   * and H^x=-400E/81. E=DBL_MAX/2 overflows J; E=DBL_MAX/4
   * keeps J finite but overflows H^x. The third case has finite negative
   * J: transverse pressure and F^x=0.9 give J=(25/9)(1-1.44).
   * All input tensors pass the public pressure/realizability validation. */
  const double energies[] = { DBL_MAX / 2.0, DBL_MAX / 4.0, 1.0 };
  for(size_t k = 0; k < sizeof(energies) / sizeof(energies[0]); ++k) {
    ghl_m1_rad_state rad = { .E = energies[k] };
    ghl_m1_closure closure = { .chi = 1.0 / 3.0 };
    if(k == 2) {
      rad.F[0] = 0.9;
      closure.P[1][1] = rad.E;
    }
    else {
      for(int i = 0; i < 3; ++i) {
        closure.P[i][i] = rad.E / 3.0;
      }
    }
    ghl_m1_diagnostics diagnostics;
    require_error_code(
          ghl_m1_compute_diagnostics(&params, &metric, &rad, &closure, &diagnostics),
          ghl_success, "comoving range case did not pass public tensor validation");
    ghl_primitive_quantities prims = { .u0 = 1.0 };
    ghl_m1_comoving result = sentinel;
    require_error_code(
          ghl_m1_compute_comoving_moments(
                &params, &metric, &prims, &rad, &closure, &result),
          ghl_success, "stationary comoving range control failed");
    if(result.J != rad.E || result.Hn != 0.0) {
      fail_test("stationary comoving range control changed energy");
    }
    for(int i = 0; i < 3; ++i) {
      if(result.HU[i] != rad.F[i] || result.HD[i] != rad.F[i]) {
        fail_test("stationary comoving range control changed flux");
      }
    }
    prims.vU[0] = 0.8;
    result = sentinel;
    require_error_code(
          ghl_m1_compute_comoving_moments(
                &params, &metric, &prims, &rad, &closure, &result),
          ghl_error_m1_invalid_state, "invalid comoving arithmetic accepted");
    if(memcmp(&result, &sentinel, sizeof(result)) != 0) {
      fail_test("comoving arithmetic failure published partial moments");
    }

    if(k == 2) {
      prims.vU[0] = 1.0;
      require_error_code(
            ghl_m1_compute_comoving_moments(
                  &params, &metric, &prims, &rad, &closure, &result),
            ghl_error_u0_singular, "luminal comoving velocity accepted");
      if(memcmp(&result, &sentinel, sizeof(result)) != 0) {
        fail_test("comoving velocity failure published moments");
      }
    }
  }
}

static void check_comoving_lowering_overflow(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "comoving lowering parameters rejected");
  const ghl_m1_comoving sentinel = {
    .J = -17.0, .HU = { -1.0, -2.0, -3.0 }, .HD = { -4.0, -5.0, -6.0 }, .Hn = -19.0
  };
  for(int scenario = 0; scenario < 2; ++scenario) {
    /* The anisotropic case keeps J and H^i finite, but lowering H^x
     * multiplies it by 1e8 and overflows. In the flat case, v=0.8 along
     * (1,1,1)/sqrt(3) keeps each component finite while their contraction
     * overflows: J=91E/27 and |H_n|=320E/81 > DBL_MAX. */
    const double gxx = scenario == 0 ? 1.0e8 : 1.0;
    ghl_metric_quantities metric;
    ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, gxx, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
    const ghl_m1_rad_state rad = { .E = scenario == 0 ? 1.0e282 : 0.26 * DBL_MAX };
    ghl_m1_closure closure = { .chi = 1.0 / 3.0 };
    closure.P[0][0] = rad.E / (3.0 * gxx);
    closure.P[1][1] = closure.P[2][2] = rad.E / 3.0;
    ghl_primitive_quantities prims = { .u0 = 1.0 };
    ghl_m1_comoving result = sentinel;
    require_error_code(
          ghl_m1_compute_comoving_moments(
                &params, &metric, &prims, &rad, &closure, &result),
          ghl_success, "stationary lowering-overflow control rejected");
    if(result.J != rad.E || result.Hn != 0.0) {
      fail_test("stationary lowering-overflow control changed the moments");
    }
    if(scenario == 0) {
      prims.vU[0] = nextafter(1.0e-4, 0.0);
    }
    else {
      for(int i = 0; i < 3; ++i) {
        prims.vU[i] = 0.8 / sqrt(3.0);
      }
    }
    result = sentinel;
    require_error_code(
          ghl_m1_compute_comoving_moments(
                &params, &metric, &prims, &rad, &closure, &result),
          ghl_error_m1_invalid_state, "overflow in lowered comoving moments accepted");
    if(memcmp(&result, &sentinel, sizeof(result)) != 0) {
      fail_test("lowered comoving overflow published partial moments");
    }
  }
}

static void check_scalar_boundary_rejections(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "scalar boundary initializer failed");
  const double invalid_floors[] = { NAN, 0.0 };
  for(size_t k = 0; k < sizeof(invalid_floors) / sizeof(invalid_floors[0]); ++k) {
    params.E_floor = invalid_floors[k];
    double energy = -17.0;
    bool applied = true;
    require_error_code(
          ghl_m1_apply_energy_floor(&params, 1.0, &energy, &applied),
          ghl_error_m1_invalid_E_floor, "invalid direct energy floor accepted");
    if(energy != -17.0 || !applied) {
      fail_test("invalid direct energy floor published outputs");
    }
  }
  double flux = -17.0;
  require_error_code(
        ghl_m1_compute_number_rusanov_flux(1.0, NAN, 0.0, 0.0, 1.0, &flux),
        ghl_error_m1_invalid_state, "nonfinite right number state accepted");
  if(flux != -17.0) {
    fail_test("invalid number Rusanov state published flux");
  }

  ghl_metric_quantities metric;
  ghl_initialize_metric(
        nextafter(0.0, 1.0), 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  /* The raw-speed API validates lapse and spatial geometry; its expression
   * reads no cached inverse lapse. Half the smallest positive double rounds
   * to zero, although the input lapse and spatial metric are admissible. */
  double delta;
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, 1.0, &delta),
        ghl_success, "speed underflow metric rejected before arithmetic");
  if(delta != 2.0) {
    fail_test("speed underflow metric control mismatch");
  }
  double minus = -17.0, plus = -19.0;
  require_error_code(
        ghl_m1_compute_raw_lightcone_speeds(&metric, ghl_m1_dirn0, &minus, &plus),
        ghl_error_m1_invalid_metric, "underflowed lightcone scale accepted");
  if(minus != -17.0 || plus != -19.0) {
    fail_test("underflowed lightcone scale published speeds");
  }
  metric.betaU[0] = 0.25;
  require_error_code(
        ghl_m1_compute_raw_lightcone_speeds(&metric, ghl_m1_dirn0, &minus, &plus),
        ghl_success, "finite shift-dominated speeds rejected");
  if(minus != -0.25 || plus != -0.25) {
    fail_test("shift lost when the lightcone scale rounded to zero");
  }
}

static void check_closure_shift_overflow(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "closure shift initializer failed");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.betaU[0] = 4.0;
  /* Coordinate velocity -beta leaves Eulerian velocity exactly zero. */
  ghl_primitive_quantities prims = { .u0 = 1.0, .vU = { -4.0, 0.0, 0.0 } };
  ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.5, 0.0, 0.0 } };
  ghl_m1_closure closure = { 0 };
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "finite closure shift control failed");
  const ghl_m1_closure sentinel = closure;
  rad.E = DBL_MAX;
  rad.F[0] = DBL_MAX / 2.0;
  /* F_mu n^mu=0 requires F_0=beta^i F_i=2*DBL_MAX. The
   * admissible spatial state therefore fails in workspace construction. */
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_error_m1_invalid_state, "overflowing temporal flux accepted");
  if(!m1_closure_identical(&closure, &sentinel)) {
    fail_test("workspace failure published closure");
  }
}

static void check_comoving_energy_failure(void) {
  ghl_m1_parameters params;
  /* DBL_MIN is accepted by the public epsilon_c contract, but
   * 1 - epsilon_c rounds to one.  Thus the unit-flux state remains accepted
   * by the realizability check and can reach the comoving-energy guard. */
  require_error_code(
        ghl_m1_initialize(
              DBL_MIN, DBL_MIN, 1.0e-8, 1.0e-6, 1.0e-12, 20, 1.0e-10, &params),
        ghl_success, "comoving-energy boundary initializer failed");

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims
        = { .u0 = 1.0, .vU = { nextafter(1.0, 0.0), 0.0, 0.0 } };
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 1.0, 0.0, 0.0 } };
  ghl_m1_closure closure = { .xi = -17.0, .chi = -19.0 };

  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_error_m1_invalid_state, "comoving-energy boundary was accepted");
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
  /* Valid bundles may still need the paired-species solver. */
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

/* The canonical repair evaluates its scaled flux norm via the interposable
 * ghl_m1_finish_scaled_norm_ratio. To exercise its guarded post-repair
 * rejections without changing accepted-input behavior, this interposer
 * scripts selected ratio evaluations. Everything else delegates to
 * the library under RTLD_NEXT. Linux-only per the ELF interposition
 * requirement; macOS builds omit these cases and still run the ordinary
 * repair boundary tests. */
#if defined(__linux__)
#include <dlfcn.h>

typedef struct {
  int calls;
  int fail_on_call;
  double return_value;
  ghl_error_codes_t return_code;
} scripted_finish_context;

static scripted_finish_context m1_finish_script = { 0, -1, 0.0, ghl_success };

static ghl_error_codes_t (*ghl_m1_real_finish_scaled_norm_ratio)(
      const double,
      const double,
      const double,
      const double,
      double *) = NULL;

ghl_error_codes_t ghl_m1_finish_scaled_norm_ratio(
      const double x_scale,
      const double A_scale,
      const double denom,
      const double scaled_norm,
      double *restrict ratio) {
  if(ghl_m1_real_finish_scaled_norm_ratio == NULL) {
    typedef ghl_error_codes_t (*real_fn)(
          const double, const double, const double, const double, double *);
    ghl_m1_real_finish_scaled_norm_ratio
          = (real_fn)dlsym(RTLD_NEXT, "ghl_m1_finish_scaled_norm_ratio");
    if(ghl_m1_real_finish_scaled_norm_ratio == NULL) {
      fail_test("RTLD_NEXT could not resolve ghl_m1_finish_scaled_norm_ratio");
    }
  }
  const int call = m1_finish_script.calls++;
  /* Simulate a rescale landing one ulp outside the strict cone. */
  if(call == 1 && m1_finish_script.fail_on_call == 2) {
    *ratio = m1_finish_script.return_value;
    return ghl_success;
  }
  if(call == m1_finish_script.fail_on_call) {
    *ratio = m1_finish_script.return_value;
    return m1_finish_script.return_code;
  }
  return ghl_m1_real_finish_scaled_norm_ratio(
        x_scale, A_scale, denom, scaled_norm, ratio);
}
#endif /* __linux__ */

#if defined(__linux__)
/* A nonfinite scalar retry must not replace the finite original flux
 * or apply the retry's reduced volume to it. Interpose only on the
 * requested scaled number jump and delegate every other component. */
static double failing_retry_speed;
static bool retry_failed;

double ghl_rusanov_candidate_finite(
      double left,
      double right,
      double fL,
      double fR,
      double speed) {
  if(failing_retry_speed > 0 && speed == failing_retry_speed && left == 0
     && right == DBL_MIN && fL == 0 && fR == 0) {
    retry_failed = true;
    return INFINITY;
  }
  typedef double (*candidate_fn)(double, double, double, double, double);
  candidate_fn candidate
        = (candidate_fn)dlsym(RTLD_NEXT, "ghl_rusanov_candidate_finite");
  if(candidate == NULL) {
    fail_test("could not resolve scalar Rusanov kernel");
  }
  return candidate(left, right, fL, fR, speed);
}

static void check_failed_number_flux_retry(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(0.5, 1.e-12, 1, 1.e-6, 1.e-10, 100, 1.e-10, &params));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 16, 0, 0, 1, 0, 1, &metric);
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_state left = { .E = 1 }, right = { .E = 1, .N = DBL_MIN };
  const ghl_m1_closure closure = { .chi = 1, .P = { { 0.0625 } } };
  const double zero[3] = { 0 };
  double N, E, F[3];
  /* Speed 1/2 gives -DBL_MIN/4 before multiplication by volume four. */
  failing_retry_speed = 2;
  const ghl_error_codes_t error = ghl_m1_compute_neutrino_rusanov_flux(
        &params, &nu, &metric, ghl_m1_dirn0, &left, &right, &closure, &closure, zero,
        zero, zero, zero, 0.5, &N, &E, F);
  failing_retry_speed = 0;
  if(error != ghl_success || !retry_failed || N != -DBL_MIN || E != 0 || F[0] != 4) {
    fail_test("failed scalar retry corrupted densitized flux");
  }
}

static void check_repair_post_ratio_contract(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "post-ratio parameters rejected");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const double permitted_flux_factor = sqrt(1.0 - params.epsilon_c);
  const double focus = nextafter(permitted_flux_factor, DBL_MAX);

  /* The first norm evaluation places the flux factor strictly above the
   * permitted boundary, so the repair rescales and evaluates the norm
   * again. Scripting the second evaluation to reject exercises the
   * guarded error return the library publishes in that case. */
  m1_finish_script
        = (scripted_finish_context){ .calls = 0,
                                     .fail_on_call = 1,
                                     .return_value = NAN,
                                     .return_code = ghl_error_m1_invalid_state };
  ghl_m1_rad_state state = { .E = 1.0, .F = { focus, 0.0, 0.0 } };
  const ghl_m1_rad_state original = state;
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, &state),
        ghl_error_m1_invalid_state, "repair did not propagate a post-ratio rejection");
  if(memcmp(&state, &original, sizeof(state)) != 0) {
    fail_test("post-ratio rejection changed the published state");
  }
  if(m1_finish_script.calls != 2) {
    fail_test("repair skipped a scaled-norm evaluation");
  }

  /* A finite post-repair ratio strictly above the rounding allowance
   * publishes an invalid state and leaves the caller state untouched. */
  m1_finish_script
        = (scripted_finish_context){ .calls = 0,
                                     .fail_on_call = 1,
                                     .return_value = 2.0 * permitted_flux_factor,
                                     .return_code = ghl_success };
  state = original;
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, &state),
        ghl_error_m1_invalid_state, "repair accepted a post-ratio above the allowance");
  if(memcmp(&state, &original, sizeof(state)) != 0) {
    fail_test("post-ratio cone rejection changed the published state");
  }
  if(m1_finish_script.calls != 2) {
    fail_test("cone rejection did not reach the second norm evaluation");
  }
  for(int i = 0; i < 2; ++i) {
    m1_finish_script
          = (scripted_finish_context){ .fail_on_call = 2,
                                       .return_value = focus,
                                       .return_code
                                       = i ? ghl_success : ghl_error_m1_invalid_state };
    state = original;
    require_error_code(
          ghl_m1_realizability_repair(&params, &metric, &state),
          ghl_error_m1_invalid_state,
          "repair published an unverified inward adjustment");
    if(m1_finish_script.calls != 3 || memcmp(&state, &original, sizeof state)) {
      fail_test("failed inward adjustment changed state or skipped verification");
    }
  }
  /* At the rounded cone boundary the direct hypot comparison passes.
   * Failure of the strict ratio check must still reject the anchor. */
  const double flux[3] = { permitted_flux_factor };
  m1_finish_script
        = (scripted_finish_context){ .fail_on_call = 0,
                                     .return_code = ghl_error_m1_invalid_state };
  double theta = -1;
  require_error_code(
        ghl_m1_transport_cone_blend_factor(&params, NULL, 0, 1, flux, 1, flux, &theta),
        ghl_error_m1_implicit_admissibility, "limiter admitted an unverified anchor");
  if(theta != -1 || m1_finish_script.calls != 1) {
    fail_test("invalid cone evaluation");
  }
  /* A zero norm cannot define a pencil direction. */
  m1_finish_script = (scripted_finish_context){ .fail_on_call = 0 };
  double speed;
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        &metric, &original, ghl_m1_dirn1, &speed));
  if(speed != 1) {
    fail_test("degenerate norm did not retain light speed");
  }
  m1_finish_script = (scripted_finish_context){ .calls = 0, .fail_on_call = -1 };
}
#endif /* __linux__ */

static void check_psd_congruence_overflow(void) {
  /* The private PSD boundary uses gammaDD and P. Its Cholesky pivots are
   * positive and every lowered entry is finite, but rounded subnormal
   * multiplication magnifies A00 before the inverse congruence. The first
   * B01 term then exceeds DBL_MAX before cancellation with later terms. */
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.gammaDD[0][0] = ldexp(1.0, -1074);
  metric.gammaDD[0][1] = metric.gammaDD[1][0] = 0.75 * ldexp(1.0, -537);
  const double L00 = sqrt(metric.gammaDD[0][0]);
  const double L10 = metric.gammaDD[1][0] / L00;
  if(L00 <= 0.0 || L10 != 0.75 || 1.0 - L10 * L10 != 7.0 / 16.0) {
    fail_test("PSD range case did not retain positive Cholesky pivots");
  }
  const ghl_m1_closure pressure
        = { .P = { { 0.0, 0.0, 0.0 }, { 0.0, DBL_MAX, 0.0 }, { 0.0, 0.0, 0.0 } } };
  double lowered[3][3];
  ghl_m1_lower_spatial_tensor(&metric, pressure.P, lowered);
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      if(!isfinite(lowered[i][j])) {
        fail_test("PSD range case failed before inverse congruence");
      }
    }
  }
  if(lowered[0][0] <= 0.0 || lowered[1][1] != DBL_MAX) {
    fail_test("PSD range case lost its finite lowered pressure");
  }
  require_error_code(
        ghl_m1_validate_closure_tensor_psd(&metric, &pressure),
        ghl_error_m1_invalid_state, "nonfinite inverse congruence was accepted");
}

static void check_private_norm_boundaries(void) {
  const double invalid_norms[] = { NAN, INFINITY, -1.0, 0.0 };
  for(size_t i = 0; i < sizeof(invalid_norms) / sizeof(invalid_norms[0]); ++i) {
    double ratio = 17.0;
    require_error_code(
          ghl_m1_finish_scaled_norm_ratio(1.0, 1.0, 1.0, invalid_norms[i], &ratio),
          ghl_error_m1_invalid_state, "invalid computed norm was published");
    if(ratio != 17.0) {
      fail_test("norm finalization failure changed output");
    }
  }
  double restored_norm;
  require_error_code(
        ghl_m1_finish_scaled_norm_ratio(2.0, 9.0, 3.0, 0.5, &restored_norm), ghl_success,
        "finite norm scale restoration failed");
  if(restored_norm != 1.0) {
    fail_test("finite norm scale restoration mismatch");
  }
  double A[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, x[3] = { 1, 0, 0 },
         out = 17;
  const double denominators[] = { NAN, 0, -1 };
  for(size_t i = 0; i < sizeof(denominators) / sizeof(denominators[0]); ++i) {
    require_error_code(
          ghl_m1_scaled_norm_ratio(A, x, denominators[i], &out),
          ghl_error_m1_invalid_state, "invalid norm denominator accepted");
  }
  /* Keep the pointer selection at runtime so the checked helper is tested,
   * including its output contract, rather than a constant-folded NULL call. */
  double *volatile outputs[] = { NULL, &out };
  for(size_t i = 0; i < sizeof(outputs) / sizeof(outputs[0]); ++i) {
    require_error_code(
          ghl_m1_scaled_norm_ratio(A, x, 1, outputs[i]),
          i == 0 ? ghl_error_m1_invalid_state : ghl_success,
          "norm output-pointer contract mismatch");
    if(out != (i == 0 ? 17.0 : 1.0)) {
      fail_test("norm output-pointer publication mismatch");
    }
  }
  out = 17;
  x[0] = NAN;
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1, &out), ghl_error_m1_invalid_state,
        "nonfinite norm vector accepted");
  x[0] = 1;
  A[0][0] = NAN;
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1, &out), ghl_error_m1_invalid_metric,
        "nonfinite norm matrix accepted");
  memset(A, 0, sizeof(A));
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1, &out), ghl_error_m1_invalid_metric,
        "zero norm matrix accepted");
  A[0][0] = -1;
  A[1][1] = A[2][2] = 1;
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1, &out), ghl_error_m1_invalid_metric,
        "indefinite norm matrix accepted");
  /* Finite entries can still produce a nonfinite Cholesky pivot: the
   * off-diagonal factor 1/sqrt(DBL_TRUE_MIN) overflows when squared. */
  A[0][0] = nextafter(0.0, 1.0);
  A[0][1] = A[1][0] = 1.0;
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1.0, &out), ghl_error_m1_invalid_metric,
        "overflowing norm factorization accepted");
  if(out != 17) {
    fail_test("invalid norm modified output");
  }
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.gammaDD[0][0] = nextafter(0.0, 1.0);
  metric.gammaDD[0][1] = metric.gammaDD[1][0] = 1.0;
  const ghl_m1_closure pressure
        = { .P = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } } };
  require_error_code(
        ghl_m1_validate_closure_tensor_psd(&metric, &pressure),
        ghl_error_m1_invalid_state, "overflowing PSD factorization accepted");
  /* An all-zero pressure tensor lowers to an all-zero matrix, so the scale
   * gate must reject it before the eigen walk. */
  m1_setup_flat_metric(&metric);
  const ghl_m1_closure zero_pressure = { 0 };
  require_error_code(
        ghl_m1_validate_closure_tensor_psd(&metric, &zero_pressure),
        ghl_error_m1_invalid_state, "zero PSD tensor accepted");
  /* A metric at the top of double range keeps every lowered entry finite but
   * overflows the Cholesky-transformed eigen matrix. */
  metric.gammaDD[0][0] = metric.gammaDD[1][1] = metric.gammaDD[2][2] = 1.0e300;
  const ghl_m1_closure unit_pressure
        = { .P = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } } };
  require_error_code(
        ghl_m1_validate_closure_tensor_psd(&metric, &unit_pressure),
        ghl_error_m1_invalid_state, "huge-scale PSD factorization accepted");
  m1_setup_flat_metric(&metric);
  metric.gammaDD[0][0] = -1;
  require_error_code(
        ghl_m1_validate_transport_velocity(&metric, x), ghl_error_m1_invalid_metric,
        "indefinite velocity norm accepted");
  ghl_primitive_quantities prims = { .vU = { 1, 0, 0 } };
  double V[3], W;
  require_error_code(
        ghl_m1_compute_eulerian_velocity(&metric, &prims, V, NULL, &W),
        ghl_error_u0_singular, "invalid velocity metric accepted");
  /* The Eulerian-velocity guard rejects a nonpositive or nonfinite lapse
   * before touching the metric walk. */
  {
    ghl_metric_quantities lapse_metric;
    const double invalid_lapses[] = { 0.0, -1.0, NAN, INFINITY };
    for(size_t i = 0; i < sizeof(invalid_lapses) / sizeof(invalid_lapses[0]); ++i) {
      m1_setup_flat_metric(&lapse_metric);
      lapse_metric.lapse = invalid_lapses[i];
      require_error_code(
            ghl_m1_compute_eulerian_velocity(&lapse_metric, &prims, V, NULL, &W),
            ghl_error_m1_invalid_metric, "invalid velocity lapse accepted");
    }
  }
  /* Each nonfinite operand independently bypasses compensated finite arithmetic. */
  for(int position = 0; position < 4; ++position) {
    double v[4] = { 1, 1, 1, 1 };
    v[position] = INFINITY;
    if(!isinf(ghl_m1_difference_of_products(v[0], v[1], v[2], v[3]))) {
      fail_test("infinite product difference lost infinity");
    }
  }
  /* Public production-kernel regression: both rounded products overflow, but
   * the physical flux difference is finite and representable. */
  {
    const double big = ldexp(1.0, 512);
    const double below_big = nextafter(big, 0.0);
    const double above_big = nextafter(big, INFINITY);
    const volatile double direct_a = big;
    const volatile double direct_b = big;
    const volatile double direct_c = below_big;
    const volatile double direct_d = above_big;
    const double overflow_ab = direct_a * direct_b;
    const double overflow_cd = direct_c * direct_d;
    if(!isinf(overflow_ab) || !isinf(overflow_cd)) {
      fail_test("finite operand products unexpectedly stayed finite");
    }
    if(isfinite(overflow_ab - overflow_cd)) {
      fail_test("guard input unexpectedly canceled in binary64");
    }
    m1_setup_flat_metric(&metric);
    metric.lapse = big;
    metric.betaU[0] = below_big;
    const ghl_m1_rad_state overflow_state = { .E = above_big, .F = { big, 0.0, 0.0 } };
    const ghl_m1_closure overflow_closure
          = { .P = { { above_big, 0.0, 0.0 }, { 0.0, 0.0, 0.0 }, { 0.0, 0.0, 0.0 } } };
    double flux_E = NAN;
    double flux_F[3] = { NAN, NAN, NAN };
    require_error_code(
          ghl_m1_compute_physical_flux(
                &metric, ghl_m1_dirn0, &overflow_state, &overflow_closure, &flux_E,
                flux_F),
          ghl_success, "finite overflow-cancellation flux rejected");
    const double expected_E = (big - below_big) * big - below_big * (above_big - big);
    const double expected_F = big * (above_big - big) + (big - below_big) * big;
    if(!isfinite(expected_E) || !isfinite(expected_F) || flux_E != expected_E
       || flux_F[0] != expected_F || flux_F[1] != 0.0 || flux_F[2] != 0.0) {
      fail_test("physical flux lost finite overflow cancellation");
    }
  }
  m1_setup_flat_metric(&metric);
  metric.gammaUU[0][0] = -1;
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params),
        ghl_success, "private norm parameters rejected");
  const ghl_m1_rad_state rad = { .E = 1, .F = { 0.5, 0, 0 } };
  require_error_code(
        ghl_m1_validate_realizability_state(&params, &metric, &rad, 0, NULL),
        ghl_error_m1_invalid_metric, "state-only norm error swallowed");
  m1_setup_flat_metric(&metric);
  params.E_floor = 2;
  params.fd_epsilon_rel = 0.5;
  params.fd_epsilon_abs = 0.25;
  const double values[][5] = { { 0, 0, 0, 0, 1.5 },
                               { 4, 0, 0, 0, 2.5 },
                               { 0, 6, 0, 0, 3.5 },
                               { 0, 0, 8, 0, 4.5 },
                               { 0, 0, 0, 10, 5.5 } };
  for(size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
    double delta = ghl_m1_compute_fd_delta(
          &params, &metric, values[i][0], values[i][1], values[i][2], values[i][3]);
    if(delta != values[i][4]) {
      fail_test("finite-difference dominant-scale mismatch");
    }
  }
}

static void check_private_scalar_helpers_and_diagnostic_clamp(void) {
  /* Keep all cases at one runtime call site to check every retry decision. */
  volatile ghl_error_codes_t retry_errors[]
        = { ghl_error_m1_implicit_admissibility, ghl_error_m1_invalid_implicit_jacobian,
            ghl_error_m1_implicit_solve_failure, ghl_error_m1_invalid_state };
  const bool expected_retry[] = { true, true, true, false };
  volatile bool actual_retry[sizeof(retry_errors) / sizeof(retry_errors[0])];
  for(size_t i = 0; i < sizeof(retry_errors) / sizeof(retry_errors[0]); ++i) {
    actual_retry[i] = ghl_m1_schedule_error_allows_retry(retry_errors[i]);
  }
  for(size_t i = 0; i < sizeof(retry_errors) / sizeof(retry_errors[0]); ++i) {
    if(actual_retry[i] != expected_retry[i]) {
      fail_test("private implicit error retry policy misclassified an error");
    }
  }

  double identity[3][3] = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } };
  const double zero[3] = { 0.0, 0.0, 0.0 };
  double norm = 17.0;
  require_error_code(
        ghl_m1_scaled_norm_ratio(identity, zero, 1.0, &norm), ghl_success,
        "zero vector norm failed");
  if(norm != 0.0) {
    fail_test("zero vector norm was not zero");
  }

  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0e-8, 1.0e-6, 1.0e-12, 20, 1.0e-10, &params),
        ghl_success, "diagnostic-clamp parameters were rejected");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const double permitted = sqrt(1.0 - params.epsilon_c);
  ghl_m1_rad_state rad
        = { .E = 1.0, .F = { permitted * (1.0 + 32.0 * DBL_EPSILON), 0.0, 0.0 } };
  require_error_code(
        ghl_m1_validate_realizability_state(&params, &metric, &rad, 64.0, NULL),
        ghl_success, "roundoff-tolerated realizability state was rejected");
  ghl_primitive_quantities prims = { .u0 = 1.0 };
  ghl_m1_closure closure = { 0 };
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "roundoff-tolerated closure state failed");
  ghl_m1_diagnostics diagnostics;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &closure, &diagnostics),
        ghl_success, "roundoff-tolerated diagnostics failed");
  if(diagnostics.r != 1.0 - params.epsilon_c) {
    fail_test("diagnostics did not clamp the tolerated reduced-flux overshoot");
  }

  rad.F[0] = permitted * (1.0 + 256.0 * DBL_EPSILON);
  require_error_code(
        ghl_m1_validate_realizability_state(&params, &metric, &rad, 64.0, NULL),
        ghl_error_m1_invalid_state, "materially unrealizable flux was accepted");
}

static void check_closure_covariance_boundaries(void) {
  /* Public entry points reject these malformed inputs before covariance
   * validation. Exercise the private validator directly, including finite
   * inputs whose normalized moments exceed the binary64 range. */
  for(int test_case = 0; test_case < 9; ++test_case) {
    ghl_metric_quantities metric;
    m1_setup_flat_metric(&metric);
    ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.0, 0.0, 0.0 } };
    ghl_m1_closure closure
          = { .P = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } } };
    switch(test_case) {
      case 0:
        break;
      case 1:
        rad.E = NAN;
        break;
      case 2:
        rad.E = 0.0;
        break;
      case 3:
        metric.gammaDD[0][0] = NAN;
        break;
      case 4:
        memset(metric.gammaDD, 0, sizeof(metric.gammaDD));
        break;
      case 5:
        rad.F[0] = NAN;
        break;
      case 6:
        rad.E = DBL_MIN;
        rad.F[0] = DBL_MAX;
        break;
      case 7:
        closure.P[0][0] = NAN;
        break;
      case 8:
        rad.E = DBL_MIN;
        closure.P[0][0] = DBL_MAX;
        break;
    }
    const ghl_metric_quantities metric_before = metric;
    const ghl_m1_rad_state rad_before = rad;
    const ghl_m1_closure closure_before = closure;
    require_error_code(
          ghl_m1_validate_closure_covariance_psd(&metric, &rad, &closure),
          test_case == 0 ? ghl_success : ghl_error_m1_invalid_state,
          "covariance validator violated its range contract");
    if(memcmp(&metric, &metric_before, sizeof(metric)) != 0
       || memcmp(&rad, &rad_before, sizeof(rad)) != 0
       || memcmp(&closure, &closure_before, sizeof(closure)) != 0) {
      fail_test("covariance validation modified its inputs");
    }
  }
}

/* Exercise the private implicit-solve diagnostics initializer: its NULL
 * early return must leave nothing to write, and a non-NULL call must reset a
 * dirty payload to its published defaults. */
static void check_initialize_implicit_solve_diagnostics(void) {
  ghl_m1_implicit_solve_diagnostics diagnostics = { .newton_iterations = -17,
                                                    .line_search_backtracks = 19,
                                                    .fallback_substeps = -23,
                                                    .used_fallback_substepping = true,
                                                    .residual_max_norm = -29.0,
                                                    .residual_scaled_norm = -31.0,
                                                    .solution_path_flags = 0xdeadbeefu };

  ghl_m1_initialize_implicit_solve_diagnostics(&diagnostics);

  if(diagnostics.fallback_substeps != 1 || diagnostics.residual_max_norm != INFINITY
     || diagnostics.residual_scaled_norm != INFINITY) {
    fail_test("implicit-solve initializer did not reset the documented fields");
  }
  if(diagnostics.newton_iterations != 0 || diagnostics.line_search_backtracks != 0
     || diagnostics.used_fallback_substepping != false
     || diagnostics.solution_path_flags != 0u) {
    fail_test("implicit-solve initializer did not zero the remaining fields");
  }
}

/* Exercise diagnostics that accept an iteration-exhausted closure and the
 * neutrino repair that publishes no diagnostics payload. */
static void check_diagnostics_exhausted_and_repair_noop_diagnostics(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params),
        ghl_success, "diagnostics-exhausted parameters rejected");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.4, 0.0, 0.0 } };
  ghl_primitive_quantities prims = { .u0 = 1.0 };
  ghl_m1_closure closure = { 0 };
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "diagnostics-exhausted closure failed");
  closure.solve_status = ghl_m1_closure_solve_iteration_exhausted;

  ghl_m1_diagnostics diagnostics = { .r = -1.0,
                                     .closure_xi = -2.0,
                                     .closure_root_residual = -3.0,
                                     .closure_root_iterations = -4,
                                     .closure_solve_status = -5,
                                     .chi_eddington = -6.0,
                                     .realizability_repaired = true,
                                     .Jthick = -7.0,
                                     .Jthick_is_valid = true };
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &closure, &diagnostics),
        ghl_success, "diagnostics rejected an iteration-exhausted closure");
  if(diagnostics.closure_solve_status != ghl_m1_closure_solve_iteration_exhausted
     || !isfinite(diagnostics.r) || diagnostics.r < 0.0 || diagnostics.r > 1.0
     || !isfinite(diagnostics.closure_root_residual)
     || diagnostics.closure_root_iterations < 0) {
    fail_test("diagnostics for an iteration-exhausted closure were malformed");
  }

  const ghl_m1_neutrino_parameters nu = { .N_floor = 0.1, .Gamma_N_floor = 0.5 };
  const ghl_m1_neutrino_state input_state
        = { .N = 5.0, .E = 0.5, .F = { 1.0, 0.0, 0.0 } };
  ghl_m1_neutrino_state state = input_state;
  require_error_code(
        ghl_m1_repair_neutrino_state(&params, &nu, &metric, &state, NULL), ghl_success,
        "neutrino repair rejected a valid state without diagnostics");
  if(state.N != input_state.N) {
    fail_test("neutrino repair modified N on the no-diagnostics path");
  }

  /* Mirror the energy-floor + flux-rescale path of ghl_m1_realizability_repair
   * on the same rad state and require the two paths to agree exactly. */
  ghl_m1_rad_state rad_expected
        = { .E = input_state.E,
            .F = { input_state.F[0], input_state.F[1], input_state.F[2] } };
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, &rad_expected), ghl_success,
        "baseline realizability repair rejected a valid rad state");
  if(state.E != rad_expected.E || state.F[0] != rad_expected.F[0]
     || state.F[1] != rad_expected.F[1] || state.F[2] != rad_expected.F[2]) {
    fail_test("no-diagnostics neutrino repair published a different rad state");
  }
  if(state.E == input_state.E && state.F[0] == input_state.F[0]
     && state.F[1] == input_state.F[1] && state.F[2] == input_state.F[2]) {
    fail_test("neutrino repair did not mutate E/F on a repairable state");
  }
}

static void check_source_dispatch_failures(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params),
        ghl_success, "dispatcher parameters rejected");
  /* Run failures through both explicit-thin and stiff-predictor dispatch. */
  for(int stiff = 0; stiff < 2; ++stiff) {
    for(int scenario = 0; scenario < 7; ++scenario) {
      ghl_metric_quantities metric;
      m1_setup_flat_metric(&metric);
      ghl_primitive_quantities prims = { .u0 = 1 };
      ghl_m1_neutrino_parameters nu = { .N_floor = 0 };
      ghl_m1_neutrino_source_options options
            = { .policy = ghl_m1_neutrino_source_branched_compatibility,
                .thick_equilibrium_threshold = 0.5,
                .thermalized_number_threshold = -1,
                .allow_closure_fallback = true };
      ghl_m1_neutrino_state state = { .N = 1, .E = 1 }, out = { 0 };
      const double opacity = stiff ? 2 : 0.1;
      ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nue,
                                      .lepton_weight = 1,
                                      .eta_N = 2 * opacity,
                                      .eta_E = 2 * opacity,
                                      .kappa_a_N = opacity,
                                      .kappa_a_E = opacity,
                                      .kappa_tr = opacity,
                                      .eta_N_cc = 2 * opacity,
                                      .kappa_a_N_cc = opacity,
                                      .n_eq = 2,
                                      .J_eq = 2,
                                      .mean_energy = 1 };
      double dt = 1, nb = 1;
      switch(scenario) {
        case 0:
          dt = -1;
          break;
        case 1:
          nb = NAN;
          break;
        case 2:
          prims.vU[0] = NAN;
          break;
        case 3:
          nu.J_floor = 10;
          break;
        case 4:
          nu.enforce_mean_energy_bounds = true;
          nu.mean_energy_min = 100;
          break;
        case 5:
          nb = nextafter(0, 1);
          break;
        case 6:
          nu.Gamma_N_floor = 2;
          break;
      }
      ghl_m1_neutrino_exchange exchange = { .dE_rad = 17 };
      ghl_m1_neutrino_source_diagnostics diagnostics;
      ghl_m1_neutrino_diagnostics nud = { 0 };
      ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
            &options, &params, &nu, &metric, &prims, &rates, &state, &state, dt, nb,
            &out, &exchange, &diagnostics, &nud);
      if(error == ghl_success
         || diagnostics.path != ghl_m1_neutrino_source_path_hard_failure
         || out.N != state.N || out.E != state.E || out.F[0] != state.F[0]
         || exchange.dN_rad_total != 0 || exchange.dE_rad != 0
         || exchange.dYe_matter != 0 || nud.source_failures != 1) {
        fprintf(
              stderr, "dispatcher failure scenario %d stiff %d code %d\n", scenario,
              stiff, error);
        fail_test("source dispatcher did not roll back a failed candidate");
      }
    }
  }
}

typedef struct {
  int calls;
  int convergence_call;
} jacobi_iteration_context;

static bool scripted_jacobi_sweep(void *workspace) {
  jacobi_iteration_context *context = workspace;
  ++context->calls;
  return context->calls == context->convergence_call;
}

static void check_jacobi_iteration_contract(void) {
  /* The production policy is 32 sweeps. A nonconverging sweep must exhaust
   * that bound; convergence must stop before another sweep is requested. */
  jacobi_iteration_context exhausted = { 0, 0 };
  ghl_m1_jacobi_iteration_driver(&exhausted, scripted_jacobi_sweep);
  if(exhausted.calls != 32) {
    fail_test("Jacobi iteration changed the production sweep bound");
  }
  jacobi_iteration_context converged = { 0, 3 };
  ghl_m1_jacobi_iteration_driver(&converged, scripted_jacobi_sweep);
  if(converged.calls != 3) {
    fail_test("Jacobi iteration continued after convergence");
  }
  double matrix[3][3] = { { 1.0, 0.5, 0.0 }, { 0.5, 1.0, 0.0 }, { 0.0, 0.0, 0.0 } };
  ghl_m1_jacobi_eigenvalues(matrix);
  if(fabs(matrix[0][0] - 0.5) > 64.0 * DBL_EPSILON
     || fabs(matrix[1][1] - 1.5) > 64.0 * DBL_EPSILON || matrix[2][2] != 0.0
     || matrix[0][1] != 0.0 || matrix[1][0] != 0.0) {
    fail_test("Jacobi rotation changed known eigenvalues");
  }
}

static void check_upward_rounding_overflows(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params),
        ghl_success, "rounding boundary parameters rejected");
  const int saved_rounding = fegetround();
  if(saved_rounding == -1 || fesetround(FE_UPWARD) != 0) {
    fail_test("could not select upward rounding for range checks");
  }
  for(int axis = 0; axis < 3; ++axis) {
    ghl_metric_quantities metric = { 0 };
    metric.lapse = metric.lapseinv = metric.lapseinv2 = 1.0;
    metric.detgamma = 2.0;
    metric.sqrt_detgamma = sqrt(2.0);
    metric.gammaDD[axis][axis] = 1e100;
    metric.gammaDD[(axis + 1) % 3][(axis + 1) % 3] = 1e-100;
    metric.gammaDD[(axis + 2) % 3][(axis + 2) % 3] = 2.0;
    for(int i = 0; i < 3; ++i) {
      metric.gammaUU[i][i] = 1.0 / metric.gammaDD[i][i];
    }
    double conserved[4] = { 1e300, 0.0, 0.0, 0.0 };
    conserved[axis + 1] = DBL_MAX;
    double before[4];
    memcpy(before, conserved, sizeof(before));
    /* E and F remain finite and inside the cone after division. With upward
     * rounding the reciprocal/multiply round trip overflows on publication. */
    require_error_code(
          ghl_m1_newton_project_admissible(&params, &metric, conserved),
          ghl_error_m1_implicit_admissibility,
          "upward-rounded momentum projection overflow accepted");
    if(memcmp(before, conserved, sizeof(before)) != 0) {
      fail_test("overflowing momentum projection modified conserved state");
    }
  }

  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, -1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  const double zero[3] = { 0.0, 0.0, 0.0 };
  double corrected = -7.0, blend = -1.0;
  /* Both finite endpoints equal DBL_MAX. Upward-rounded weighted products
   * and their sum exceed DBL_MAX although the exact convex blend would not. */
  const ghl_error_codes_t error = ghl_m1_compute_diffusion_flux(
        &params, &metric, ghl_m1_dirn0, DBL_MAX, DBL_MAX, 1.0, true, 1.0, true, zero,
        1.0, zero, 2.0, 1.0, 1.0, &corrected, &blend);
  if(fesetround(saved_rounding) != 0) {
    fail_test("could not restore rounding after range checks");
  }
  require_error_code(
        error, ghl_error_m1_invalid_state,
        "upward-rounded diffusion blend overflow accepted");
  if(corrected != -7.0 || blend != -1.0) {
    fail_test("overflowing diffusion blend modified outputs");
  }
}

static void check_closure_decomposition_basis(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(
              1.0e-12, 1.0e-15, 1.0e-12, 1.0e-6, 1.0e-8, 100, 1.0e-10, &params),
        ghl_success, "decomposition initialize");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const ghl_m1_rad_state beam = { .E = 1.0, .F = { 0.3, 0.4, 0.0 } };
  const double direction[3] = { 0.6, 0.8, 0.0 };
  double thin[3][3], thick[3][3];
  require_error_code(
        m1_test_compute_minerbo_decomposition(
              &params, &metric, &rest, &beam, thin, thick),
        ghl_success, "flat-space pressure decomposition");
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      if(!m1_nearly_equal(thin[i][j], direction[i] * direction[j], 1.0e-13, 0.0)
         || !m1_nearly_equal(thick[i][j], i == j ? 1.0 / 3.0 : 0.0, 1.0e-13, 0.0)) {
        fail_test("flat-space pressure decomposition returned an incorrect basis");
      }
    }
  }
  const ghl_primitive_quantities moving = { .vU = { 0.3, 0.1, -0.2 } };
  const ghl_m1_rad_state isotropic = { .E = 1.0 };
  ghl_m1_closure_decomposition_diagnostic diagnostic;
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &moving, &isotropic, &diagnostic),
        ghl_success, "moving zero-flux decomposition");
  const double pressure_xx = diagnostic.dthin_scalar * diagnostic.Pthin_DD[0][0]
                             + diagnostic.dthick_scalar * diagnostic.Pthick_DD[0][0];
  if(!m1_nearly_equal(pressure_xx, 1.0 / 3.0, 1.0e-13, 0.0)) {
    fail_test("decomposition did not reconstruct Eulerian fallback pressure");
  }

  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0e-155, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  const ghl_m1_rad_state streaming = { .E = 1.0, .F = { 0.5 / sqrt(1.0e155) } };
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &rest, &streaming, &diagnostic),
        ghl_success, "extreme metric decomposition");
  if(!m1_nearly_equal(diagnostic.Pthin_DD[0][0], 1.0e-155, 1.0e-13, 0.0)
     || !m1_nearly_equal(diagnostic.Pthick_trace_over_3, 1.0 / 3.0, 1.0e-13, 0.0)) {
    fail_test("decomposition lost the native covariant basis at extreme metric scale");
  }

  /* Both covariant bases fit at E=2^1022, but their xx difference does
   * not. Use pressure homogeneity to check the range at unit energy. */
  ghl_initialize_metric(1, 0, 0, 0, 4, 0, 0, 1, 0, 1, &metric);
  const ghl_primitive_quantities boosted
        = { .vU = { 0.475 }, .u0 = 1.0 / sqrt(1.0 - 0.95 * 0.95) };
  ghl_m1_rad_state angled = { .E = 1.0, .F = { 0.2, 0.075 } };
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &boosted, &angled, &diagnostic),
        ghl_success, "oblique unit-energy pressure decomposition");
  const double limit = DBL_MAX / 0x1p1022;
  if(fabs(diagnostic.Pthick_xx) > limit || fabs(diagnostic.Pthin_DD[0][0]) > limit
     || fabs(diagnostic.Pthick_minus_Pthin_DD[0]) <= limit) {
    fail_test("unit-energy bases did not isolate overflow in their difference");
  }
  unsigned char saved[sizeof diagnostic];
  memcpy(saved, &diagnostic, sizeof diagnostic);
  angled.E = 0x1p1022;
  angled.F[0] *= angled.E;
  angled.F[1] *= angled.E;
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &boosted, &angled, &diagnostic),
        ghl_error_m1_invalid_state, "unrepresentable pressure difference");
  if(memcmp(saved, &diagnostic, sizeof diagnostic) != 0) {
    fail_test("unrepresentable pressure difference changed the diagnostic");
  }

  /* The Eulerian fallback can publish finite contravariant pressure while
   * its covariant isotropic basis E*gamma_xx/3 exceeds double range. */
  const ghl_primitive_quantities slow
        = { .vU = { 0., .05 }, .u0 = 1. / sqrt(1. - .05 * .05) };
  const double energy = .8 * DBL_MAX;
  const ghl_m1_rad_state streaming_fallback = { .E = energy, .F = { 0., .75 * energy } };
  ghl_m1_closure closure;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &slow, &streaming_fallback, &closure),
        ghl_success, "finite contravariant fallback pressure");
  if(closure.four_point_compatibility) {
    fail_test(
          "unrepresentable isotropic basis case did not enter the Eulerian fallback");
  }
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &slow, &streaming_fallback, &diagnostic),
        ghl_error_m1_invalid_state, "unrepresentable fallback pressure basis");
  if(memcmp(saved, &diagnostic, sizeof diagnostic) != 0) {
    fail_test("unrepresentable fallback pressure basis changed the diagnostic");
  }
}

static ghl_error_codes_t
identity_residual(const void *context, const double U[4], double residual[4]) {
  const double *target = context;
  for(int i = 0; i < 4; ++i) {
    residual[i] = U[i] - target[i];
  }
  return ghl_success;
}

static ghl_error_codes_t identity_jacobian(
      const void *context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)context;
  (void)U;
  (void)residual;
  for(int i = 0; i < 4; ++i) {
    for(int j = 0; j < 4; ++j) {
      jacobian[i][j] = i == j;
    }
  }
  return ghl_success;
}

static void check_positive_newton_admission(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(0.5, 1.e-12, 1, 1.e-6, 1.e-10, 100, 1.e-10, &params));
  params.state_admission = ghl_m1_state_admission_positive;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.sqrt_detgamma = 4;
  const ghl_m1_newton_callbacks callbacks
        = { .residual = identity_residual, .jacobian = identity_jacobian };
  /* Each initial guess is an exact root. Undensitizing by four hides
   * the smallest nonzero input, so admission must inspect U itself. */
  const double tiny = nextafter(0.0, 1.0);
  const double roots[][4] = { { 0 },       { 1 },          { -1 },           { tiny },
                              { 0, tiny }, { 0, 0, tiny }, { 0, 0, 0, tiny } };
  for(int i = 0; i < 7; ++i) {
    double out[4] = { -2 };
    require_error_code(
          ghl_m1_newton_solve_4d(
                &params, &metric, &callbacks, roots[i], roots[i], out, NULL),
          i < 2 ? ghl_success : ghl_error_m1_implicit_admissibility,
          "incorrect positive Newton admission");
    if(i < 2 ? memcmp(out, roots[i], sizeof out) != 0 : out[0] != -2) {
      fail_test("Newton published incorrect root");
    }
  }
}

static void check_beam_source_limits(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(DBL_EPSILON, 1.e-12, 1, 1.e-6, 1.e-10, 100, 1.e-10, &params));
  ghl_metric_quantities metric, d[3] = { 0 };
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities prims = { .u0 = 1 };
  ghl_stress_energy stress;
  for(int i = 1; i < 3; ++i) {
    ghl_m1_neutrino_state states[3] = { { .E = 1, .F = { 0.25 } },
                                        { .E = 1, .F = { 0.25 } },
                                        { .E = 1, .F = { 0.25 } } };
    states[i].F[0] = -0.25;
    ghl_abort_if_error(ghl_m1_compute_neutrino_species_tmunu_lowered(
          &params, &metric, &prims, states, &stress));
    if(stress.T4[0][1] != -0.25) {
      fail_test("species momentum cancellation failed");
    }
  }
  ghl_m1_rad_state rad = { .E = 2, .F = { 2 } };
  ghl_m1_closure closure = { .chi = 1, .P = { { 2 } } };
  ghl_extrinsic_curvature curv = { 0 };
  ghl_m1_sources sources;
  curv.K[0][0] = DBL_MIN / 4;
  for(int i = 0; i < 2; ++i) {
    metric.sqrt_detgamma = i ? 4 : 1;
    ghl_abort_if_error(ghl_m1_compute_geometry_sources(
          &params, &metric, d, d + 1, d + 2, &curv, &rad, &closure, &sources));
    if(sources.S_E != metric.sqrt_detgamma * (DBL_MIN / 2)) {
      fail_test("lost beam pressure source");
    }
  }
  m1_setup_flat_metric(&metric);
  /* Within closure roundoff, retain supplied transverse pressure. */
  closure.P[1][1] = DBL_EPSILON;
  curv.K[1][1] = 1;
  ghl_abort_if_error(ghl_m1_compute_geometry_sources(
        &params, &metric, d, d + 1, d + 2, &curv, &rad, &closure, &sources));
  ghl_abort_if_error(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &closure, &stress));
  if(sources.S_E != DBL_EPSILON || stress.T4[2][2] != DBL_EPSILON) {
    fail_test("discarded transverse pressure");
  }
  closure.P[1][1] = 0;
  metric.betaU[1] = DBL_MAX;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &closure, &stress),
        ghl_error_m1_invalid_state, "accepted overflowing shifted beam");

  /* The norm is 2 F_x < E, but raising the index gives 4 F_x. */
  ghl_initialize_metric(1, 0, 0, 0, 0.25, 0, 0, 1, 0, 1, &metric);
  rad.E = 0.75 * DBL_MAX;
  rad.F[0] = 0.3125 * DBL_MAX;
  closure.P[0][0] = 0;
  closure.P[1][1] = rad.E;
  sources.S_E = 7;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, d, d + 1, d + 2, &curv, &rad, &closure, &sources),
        ghl_error_m1_invalid_state, "accepted overflowing raised flux");
  if(sources.S_E != 7) {
    fail_test("published invalid geometry source");
  }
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
