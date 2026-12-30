#define _POSIX_C_SOURCE 200809L
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#elif defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE
#endif
#include "m1_error_checks.h"
#include "m1_thcm1_transport_fixture.h"
#include <errno.h>
#include <fcntl.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static char *active_reader_fixture_directory = NULL;
static char *active_reader_fixture_path = NULL;

int cleanup_active_reader_fixture(void) {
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

void check_fixture_reader_and_comparator(void) {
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

  // Compare the unperturbed result with the
  // trusted/perturbed THC envelope; it must not require a current perturbed
  // endpoint.
  double current_baseline = 3.0 + 1.0e-13;
  if(!m1_thcm1_fixture_compare_envelope(
           record, "pointwise_a1_a2_v1", normalization, &current_baseline, &report,
           error, sizeof(error))) {
    fail_test("valid one-endpoint envelope was rejected");
  }
  // This discrepancy is inside the stored THC response magnitude (1.0), but
  // outside the base A1/A2 tolerance.  The retained response must participate
  // in acceptance.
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

  // These offsets exceed the reviewed A1/A2 bounds for this unit-scale pair.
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

  // Each state error is within its bound; their difference exceeds the
  // response bound (2e-12 + 2e-10 for a unit response).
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
  // The retained denominator floor is 1e-300: this difference is half its
  // 2e-12 bound, even though the expected states are exactly zero.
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

  // Sorting for uniqueness must not reorder the caller-visible records.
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
