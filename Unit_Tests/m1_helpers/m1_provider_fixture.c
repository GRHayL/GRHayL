#ifndef _XOPEN_SOURCE
#define _XOPEN_SOURCE 700
#endif
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE
#endif

#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "m1_provider_checks.h"
#ifndef GHL_DISABLE_HDF5
#include <hdf5.h>
#endif

static char *owned_provider_fixture_directory;
static char *owned_provider_fixture_path;
#ifndef GHL_DISABLE_HDF5
static ghl_eos_parameters *active_provider_fixture_eos;
#endif

void cleanup_provider_fixture(void) {
#ifndef GHL_DISABLE_HDF5
  if(active_provider_fixture_eos != NULL) {
    ghl_tabulated_free_memory(active_provider_fixture_eos);
    active_provider_fixture_eos = NULL;
  }
#endif
  if(owned_provider_fixture_path != NULL) {
    if(remove(owned_provider_fixture_path) == 0 || errno == ENOENT) {
      free(owned_provider_fixture_path);
      owned_provider_fixture_path = NULL;
    }
    else {
      fprintf(
            stderr, "Could not remove provider fixture file %s: %s\n",
            owned_provider_fixture_path, strerror(errno));
    }
  }
  if(owned_provider_fixture_directory != NULL) {
    if(rmdir(owned_provider_fixture_directory) == 0 || errno == ENOENT) {
      free(owned_provider_fixture_directory);
      owned_provider_fixture_directory = NULL;
    }
    else {
      fprintf(
            stderr, "Could not remove provider fixture directory %s: %s\n",
            owned_provider_fixture_directory, strerror(errno));
    }
  }
}

void provider_test_error(const char *restrict message) {
  cleanup_provider_fixture();
  ghl_error("%s\n", message);
}

void require_condition(
      const bool condition,
      const char *restrict message,
      const int case_index) {
  if(!condition) {
    cleanup_provider_fixture();
    ghl_error("M1 rate-provider case %d: %s\n", case_index, message);
  }
}

void require_error(
      const ghl_error_codes_t actual,
      const ghl_error_codes_t expected,
      const char *restrict operation,
      const int case_index) {
  if(actual != expected) {
    cleanup_provider_fixture();
    ghl_error(
          "M1 rate-provider case %d: %s returned %d, expected %d\n", case_index,
          operation, (int)actual, (int)expected);
  }
}

static bool same_rates(
      const ghl_m1_neutrino_rates *restrict lhs,
      const ghl_m1_neutrino_rates *restrict rhs) {
  if(lhs->species != rhs->species) {
    return false;
  }
  const double lhs_scalars[]
        = { lhs->eta_N,       lhs->eta_E,         lhs->kappa_a_N, lhs->kappa_a_E,
            lhs->kappa_s,     lhs->kappa_tr,      lhs->n_eq,      lhs->J_eq,
            lhs->mean_energy, lhs->lepton_weight, lhs->eta_N_cc,  lhs->kappa_a_N_cc };
  const double rhs_scalars[]
        = { rhs->eta_N,       rhs->eta_E,         rhs->kappa_a_N, rhs->kappa_a_E,
            rhs->kappa_s,     rhs->kappa_tr,      rhs->n_eq,      rhs->J_eq,
            rhs->mean_energy, rhs->lepton_weight, rhs->eta_N_cc,  rhs->kappa_a_N_cc };
  for(size_t i = 0; i < sizeof(lhs_scalars) / sizeof(lhs_scalars[0]); ++i) {
    if(lhs_scalars[i] != rhs_scalars[i]) {
      return false;
    }
  }
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    if(lhs->eta_N_pair[process] != rhs->eta_N_pair[process]
       || lhs->eta_E_pair[process] != rhs->eta_E_pair[process]) {
      return false;
    }
  }
  return true;
}

bool same_rate_bundle(
      const ghl_m1_neutrino_rates lhs[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rhs[ghl_m1_neutrino_species_count]) {
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    if(!same_rates(&lhs[species], &rhs[species])) {
      return false;
    }
  }
  return true;
}

#ifndef GHL_DISABLE_HDF5
bool provider_values_close(const double lhs, const double rhs) {
  return fabs(lhs - rhs) <= 4096.0 * DBL_EPSILON * fmax(fabs(lhs), fabs(rhs));
}

void require_value_close(
      const double actual,
      const double expected,
      const char *restrict label,
      const int case_index) {
  require_condition(provider_values_close(actual, expected), label, case_index);
}

enum {
  PROVIDER_FIXTURE_NRHO = 3,
  PROVIDER_FIXTURE_NTEMP = 3,
  PROVIDER_FIXTURE_NYE = 3,
  PROVIDER_FIXTURE_CELL_COUNT = PROVIDER_FIXTURE_NRHO * PROVIDER_FIXTURE_NTEMP
        * PROVIDER_FIXTURE_NYE
};

static bool write_provider_dataset(
      const hid_t file,
      const char *restrict name,
      const hid_t type,
      const int rank,
      const hsize_t *restrict dimensions,
      const void *restrict values) {
  const hid_t space = H5Screate_simple(rank, dimensions, NULL);
  if(space < 0) {
    return false;
  }
  const hid_t dataset
        = H5Dcreate2(file, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  const bool ok = dataset >= 0
                  && H5Dwrite(dataset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) >= 0;
  if(dataset >= 0) {
    H5Dclose(dataset);
  }
  H5Sclose(space);
  return ok;
}

/* Construct a small StellarCollapse table without an external EOS file. */
const char *create_provider_fixture(
      const bool cold_degenerate_fixture,
      const bool high_temperature_fixture) {
  const char *const tmpdir = getenv("TMPDIR");
  const char *const base = (tmpdir == NULL || tmpdir[0] == '\0') ? "/tmp" : tmpdir;
  const size_t base_length = strlen(base);
  const bool needs_separator = base_length != 0 && base[base_length - 1] != '/';
  static const char directory_suffix[] = "ghl_m1_rate_provider_fixture.XXXXXX";
  const size_t separator_length = needs_separator ? 1 : 0;
  if(base_length > SIZE_MAX - separator_length
     || base_length + separator_length > SIZE_MAX - sizeof(directory_suffix)) {
    return NULL;
  }
  const size_t directory_size
        = base_length + separator_length + sizeof(directory_suffix);
  owned_provider_fixture_directory = malloc(directory_size);
  if(owned_provider_fixture_directory == NULL) {
    return NULL;
  }
  const int directory_characters = snprintf(
        owned_provider_fixture_directory, directory_size, "%s%s%s", base,
        needs_separator ? "/" : "", directory_suffix);
  if(directory_characters < 0 || (size_t)directory_characters >= directory_size
     || mkdtemp(owned_provider_fixture_directory) == NULL) {
    free(owned_provider_fixture_directory);
    owned_provider_fixture_directory = NULL;
    cleanup_provider_fixture();
    return NULL;
  }
  const size_t directory_length = strlen(owned_provider_fixture_directory);
  static const char file_suffix[] = "/table.h5";
  if(directory_length > SIZE_MAX - sizeof(file_suffix)) {
    cleanup_provider_fixture();
    return NULL;
  }
  const size_t path_size = directory_length + sizeof(file_suffix);
  owned_provider_fixture_path = malloc(path_size);
  if(owned_provider_fixture_path == NULL) {
    cleanup_provider_fixture();
    return NULL;
  }
  const int path_characters = snprintf(
        owned_provider_fixture_path, path_size, "%s%s", owned_provider_fixture_directory,
        file_suffix);
  if(path_characters < 0 || (size_t)path_characters >= path_size) {
    cleanup_provider_fixture();
    return NULL;
  }

  const double logrho[PROVIDER_FIXTURE_NRHO] = { 10.0, 11.0, 12.0 };
  const double logtemp[PROVIDER_FIXTURE_NTEMP] = {
    high_temperature_fixture ? 39.0 : (cold_degenerate_fixture ? log10(0.05) : 0.0),
    high_temperature_fixture ? 39.5 : (cold_degenerate_fixture ? log10(0.1) : 0.5),
    high_temperature_fixture ? 40.0 : (cold_degenerate_fixture ? log10(0.2) : 1.0)
  };
  const double ye[PROVIDER_FIXTURE_NYE] = { 0.1, 0.5, 0.9 };
  double abar[PROVIDER_FIXTURE_CELL_COUNT], xa[PROVIDER_FIXTURE_CELL_COUNT];
  double xh[PROVIDER_FIXTURE_CELL_COUNT], xn[PROVIDER_FIXTURE_CELL_COUNT];
  double xp[PROVIDER_FIXTURE_CELL_COUNT], zbar[PROVIDER_FIXTURE_CELL_COUNT];
  double cs2[PROVIDER_FIXTURE_CELL_COUNT], dedt[PROVIDER_FIXTURE_CELL_COUNT];
  double dpderho[PROVIDER_FIXTURE_CELL_COUNT];
  double dpdrhoe[PROVIDER_FIXTURE_CELL_COUNT];
  double entropy[PROVIDER_FIXTURE_CELL_COUNT], gamma[PROVIDER_FIXTURE_CELL_COUNT];
  double logenergy[PROVIDER_FIXTURE_CELL_COUNT];
  double logpress[PROVIDER_FIXTURE_CELL_COUNT];
  double mu_e[PROVIDER_FIXTURE_CELL_COUNT], mu_n[PROVIDER_FIXTURE_CELL_COUNT];
  double mu_p[PROVIDER_FIXTURE_CELL_COUNT], muhat[PROVIDER_FIXTURE_CELL_COUNT];
  double munu[PROVIDER_FIXTURE_CELL_COUNT];
  for(int iy = 0; iy < PROVIDER_FIXTURE_NYE; ++iy) {
    for(int it = 0; it < PROVIDER_FIXTURE_NTEMP; ++it) {
      for(int ir = 0; ir < PROVIDER_FIXTURE_NRHO; ++ir) {
        const int index
              = ir + PROVIDER_FIXTURE_NRHO * (it + PROVIDER_FIXTURE_NTEMP * iy);
        const double variation = 0.11 * ir + 0.23 * it + 0.37 * iy;
        abar[index] = 56.0 + variation;
        xa[index] = 0.1 + 0.01 * variation;
        xh[index] = 0.2 + 0.01 * variation;
        xn[index] = 1.0 - ye[iy];
        xp[index] = ye[iy];
        zbar[index] = 26.0 + 0.1 * variation;
        cs2[index] = 1.0e20 + 1.0e18 * variation;
        dedt[index] = 1.0e18 + 1.0e16 * variation;
        dpderho[index] = 1.0e15 + 1.0e13 * variation;
        dpdrhoe[index] = 1.0e10 + 1.0e8 * variation;
        entropy[index] = 1.0 + variation;
        gamma[index] = 1.5 + 0.01 * variation;
        logenergy[index] = 18.0 + 0.01 * variation;
        logpress[index] = 25.0 + 0.01 * variation;
        mu_e[index]
              = cold_degenerate_fixture ? 40.0 : 3.0 + 0.20 * ir + 0.30 * it + 0.40 * iy;
        mu_n[index]
              = cold_degenerate_fixture ? 40.0 : 1.0 + 0.10 * ir + 0.12 * it + 0.15 * iy;
        mu_p[index]
              = cold_degenerate_fixture ? 0.0 : 0.2 + 0.05 * ir + 0.06 * it + 0.08 * iy;
        muhat[index] = mu_n[index] - mu_p[index];
        munu[index] = 0.1 + 0.02 * ir + 0.03 * it + 0.04 * iy;
      }
    }
  }

  const hid_t file = H5Fcreate(
        owned_provider_fixture_path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if(file < 0) {
    cleanup_provider_fixture();
    return NULL;
  }
  const hsize_t one[] = { 1 };
  const hsize_t shape[]
        = { PROVIDER_FIXTURE_NYE, PROVIDER_FIXTURE_NTEMP, PROVIDER_FIXTURE_NRHO };
  const struct {
    const char *name;
    int value;
  } metadata[] = { { "have_rel_cs2", 1 },
                   { "pointsrho", PROVIDER_FIXTURE_NRHO },
                   { "pointstemp", PROVIDER_FIXTURE_NTEMP },
                   { "pointsye", PROVIDER_FIXTURE_NYE } };
  const struct {
    const char *name;
    const double *values;
  } fields[] = {
    { "Abar", abar },
    { "Xa", xa },
    { "Xh", xh },
    { "Xn", xn },
    { "Xp", xp },
    { "Zbar", zbar },
    { "cs2", cs2 },
    { "dedt", dedt },
    { "dpderho", dpderho },
    { "dpdrhoe", dpdrhoe },
    { "entropy", entropy },
    { "gamma", gamma },
    { "logenergy", logenergy },
    { "logpress", logpress },
    { "mu_e", mu_e },
    { "mu_n", mu_n },
    { "mu_p", mu_p },
    { "muhat", muhat },
    { "munu", munu },
  };
  bool ok = true;
  for(size_t i = 0; ok && i < sizeof(metadata) / sizeof(metadata[0]); ++i) {
    ok = write_provider_dataset(
          file, metadata[i].name, H5T_NATIVE_INT, 1, one, &metadata[i].value);
  }
  const double shift = 0.0;
  ok = ok
       && write_provider_dataset(file, "energy_shift", H5T_NATIVE_DOUBLE, 1, one, &shift)
       && write_provider_dataset(file, "logrho", H5T_NATIVE_DOUBLE, 1, &shape[2], logrho)
       && write_provider_dataset(
             file, "logtemp", H5T_NATIVE_DOUBLE, 1, &shape[1], logtemp)
       && write_provider_dataset(file, "ye", H5T_NATIVE_DOUBLE, 1, &shape[0], ye);
  for(size_t i = 0; ok && i < sizeof(fields) / sizeof(fields[0]); ++i) {
    ok = write_provider_dataset(
          file, fields[i].name, H5T_NATIVE_DOUBLE, 3, shape, fields[i].values);
  }
  if(H5Fclose(file) < 0) {
    ok = false;
  }
  if(!ok) {
    cleanup_provider_fixture();
    return NULL;
  }
  return owned_provider_fixture_path;
}

ghl_error_codes_t initialize_provider_eos(
      const char *table_path,
      const double T_atm,
      ghl_eos_parameters *eos) {
  // Keep the table alive until cleanup, including failed comparisons.
  active_provider_fixture_eos = eos;
  return ghl_initialize_tabulated_eos_functions_and_params(
        table_path, 1.0e-7, -1.0, -1.0, 0.5, -1.0, -1.0, T_atm, -1.0, -1.0, eos);
}
#endif
