#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_decay.h"
#include "ghl_pair_number_blocking.h"
#include "ghl_unit_tests.h"
#include "neutrino_fixture_io.h"
#include <stddef.h>
#include <stdio.h>
#if defined(__linux__) && !defined(GHL_DISABLE_HDF5)
#include <dlfcn.h>
#endif

/* A per-process synthetic EOS keeps these public-API tests table-independent. */
#ifndef GHL_DISABLE_HDF5
static double test_muhat = 5.0;
static double test_mue = 2.0;
static bool fail_eos = false;
static ghl_error_codes_t chemistry(
      const ghl_eos_parameters *restrict eos,
      double rho,
      double ye,
      double T,
      double *restrict h,
      double *restrict e,
      double *restrict p,
      double *restrict n,
      double *restrict xn,
      double *restrict xp) {
  (void)eos;
  (void)rho;
  (void)ye;
  (void)T;
  if(fail_eos) {
    return ghl_error_invalid_eos_table;
  }
  *h = test_muhat;
  *e = test_mue;
  *p = 1.0;
  *n = 1.0 + *h;
  *xn = 0.7;
  *xp = 0.2;
  return ghl_success;
}
#endif

static void require(bool condition, const char *message) {
  if(!condition) {
    ghl_error("Runtime interaction check: %s\n", message);
  }
}

static void close_value(double actual, double expected, const char *message) {
  const double scale = fmax(fabs(actual), fabs(expected));
  require(
        robust_isfinite(actual) && robust_isfinite(expected)
              && fabs(actual - expected) <= 4096.0 * DBL_EPSILON * scale,
        message);
}

#ifndef GHL_DISABLE_HDF5
typedef struct {
  ghl_neutrino_opacities standalone, combined;
  ghl_neutrino_luminosities lum;
  double R, Q;
} result;

static void flatten(const result *r, double v[17]) {
  for(int j = 0; j < 2; ++j) {
    v[j] = r->standalone.nue[j];
    v[2 + j] = r->standalone.anue[j];
    v[4 + j] = r->standalone.nux[j];
    v[6 + j] = r->combined.nue[j];
    v[8 + j] = r->combined.anue[j];
    v[10 + j] = r->combined.nux[j];
  }
  v[12] = r->lum.nue;
  v[13] = r->lum.anue;
  v[14] = r->lum.nux;
  v[15] = r->R;
  v[16] = r->Q;
}

/* Isolate overflow of C_h T^2 in all three public drivers. The EOS callback
 * supplies finite free fractions and the unweighted C_h remains finite. */
static void check_coherent_overflow(void) {
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau = { 0 };
  const ghl_nrpyleakage_config config = { .coherent_scattering = true };
  const ghl_nrpyleakage_medium medium = { .use_coherent_scattering = true,
                                          .has_X_h = true,
                                          .has_Abar = true,
                                          .has_Zbar = true,
                                          .X_h = 0.05,
                                          .Abar = 1.e300,
                                          .Zbar = 0.0 };
  const double T = 1.e10;
  const ghl_neutrino_opacities sentinel = { { 1, 2 }, { 3, 4 }, { 5, 6 } };
  const ghl_neutrino_luminosities initial = { 7, 8, 9 };
  ghl_neutrino_opacities opacity = sentinel;
  ghl_neutrino_luminosities lum = initial;
  double R = 11.0, Q = 13.0;
  require(
        NRPyLeakage_compute_neutrino_opacities_with_config(
              &config, &medium, &eos, 1.e-5, 0.1, T, &tau, &opacity)
              == ghl_error_nrpyleakage_medium_invalid,
        "nonfinite coherent opacity");
  require(!memcmp(&opacity, &sentinel, sizeof opacity), "partial coherent opacity");
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
              &config, &medium, &eos, 1.e-5, 0.1, T, &tau, &opacity, &R, &Q)
              == ghl_error_nrpyleakage_medium_invalid,
        "nonfinite coherent source opacity");
  require(
        !memcmp(&opacity, &sentinel, sizeof opacity) && R == 11.0 && Q == 13.0,
        "partial coherent source output");
  require(
        NRPyLeakage_compute_neutrino_luminosities_with_config(
              &config, &medium, &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, 0.1, T, 1.,
              &tau, &lum)
              == ghl_error_nrpyleakage_medium_invalid,
        "nonfinite coherent luminosity opacity");
  require(!memcmp(&lum, &initial, sizeof lum), "partial coherent luminosity");
}

static result evaluate(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      bool thick) {
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau
        = thick ? (ghl_neutrino_optical_depths){ { 0.7, 1.1 },
                                                 { 0.9, 1.4 },
                                                 { 1.3, 1.6 } }
                : (ghl_neutrino_optical_depths){ 0 };
  result r = { 0 };
  require(
        NRPyLeakage_compute_neutrino_opacities_with_config(
              config, medium, &eos, 1.e-5, .1, 3., &tau, &r.standalone)
              == ghl_success,
        "standalone opacity status");
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
              config, medium, &eos, 1.e-5, .1, 3., &tau, &r.combined, &r.R, &r.Q)
              == ghl_success,
        "combined status");
  require(
        NRPyLeakage_compute_neutrino_luminosities_with_config(
              config, medium, &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, 3., 1., &tau,
              &r.lum)
              == ghl_success,
        "luminosity status");
  double v[17];
  flatten(&r, v);
  for(int j = 0; j < 6; ++j) {
    close_value(v[j], v[j + 6], "opacity public paths disagree");
  }
  close_value(
        r.Q, -(r.lum.nue + r.lum.anue + 4.0 * r.lum.nux),
        "matter energy and luminosities disagree");
  for(int j = 0; j < 17; ++j) {
    require(robust_isfinite(v[j]), "nonfinite output");
  }
  return r;
}

/* Offsets address actual bool members; no assumptions about struct padding. */
#define CHANNEL(field) { #field, offsetof(ghl_nrpyleakage_config, field) }
static const struct {
  const char *name;
  size_t offset;
} channels[] = { CHANNEL(beta_nue),         CHANNEL(beta_anue),
                 CHANNEL(pair_nue_anue),    CHANNEL(pair_nux_anux),
                 CHANNEL(plasmon_nue_anue), CHANNEL(plasmon_nux_anux),
                 CHANNEL(brems_nui_anui),   CHANNEL(scatter_neutrons),
                 CHANNEL(scatter_protons),  CHANNEL(coherent_scattering),
                 CHANNEL(nucleon_decay) };
#undef CHANNEL
static void select_channel(ghl_nrpyleakage_config *config, size_t i, bool enabled) {
  *(bool *)((char *)config + channels[i].offset) = enabled;
}

static void read_default_reference(const char *path, double reference[17]) {
  /* Values captured from the library before adding runtime switches. */
  FILE *fixture = fopen(path, "rb");
  if(fixture == NULL) {
    ghl_error("Could not open leakage fixture %s\n", path);
  }
  if(!neutrino_fixture_read_header(fixture, "GHLNRI01", 1)) {
    ghl_error("Invalid leakage fixture header in %s\n", path);
  }
  for(size_t i = 0; i < 17; ++i) {
    if(!neutrino_fixture_read_double(fixture, &reference[i])
       || !isfinite(reference[i])) {
      ghl_error("Invalid leakage fixture value %zu in %s\n", i + 1, path);
    }
  }
  if(fgetc(fixture) != EOF || ferror(fixture)) {
    ghl_error("Unexpected data after the leakage reference row in %s\n", path);
  }
  fclose(fixture);
}

static void check_defaults(const double *reference) {
  const ghl_nrpyleakage_config config = NRPyLeakage_default_config();
  const ghl_eos_parameters eos = { 0 };
  for(int thick = 0; thick < 2; ++thick) {
    const result r = evaluate(&config, NULL, thick),
                 null_config = evaluate(NULL, NULL, thick);
    const ghl_neutrino_optical_depths tau
          = thick ? (ghl_neutrino_optical_depths){ { .7, 1.1 },
                                                   { .9, 1.4 },
                                                   { 1.3, 1.6 } }
                  : (ghl_neutrino_optical_depths){ 0 };
    result old = { 0 };
    require(
          NRPyLeakage_compute_neutrino_opacities(
                &eos, 1.e-5, .1, 3., &tau, &old.standalone)
                == ghl_success,
          "historical opacity status");
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms(
                &eos, 1.e-5, .1, 3., &tau, &old.combined, &old.R, &old.Q)
                == ghl_success,
          "historical source status");
    require(
          NRPyLeakage_compute_neutrino_luminosities(
                &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, 3., 1., &tau, &old.lum)
                == ghl_success,
          "historical luminosity status");
    double a[17], b[17], c[17];
    flatten(&r, a);
    flatten(&old, b);
    flatten(&null_config, c);
    for(int j = 0; j < 17; ++j) {
      require(a[j] == b[j] && a[j] == c[j], "default wrapper changed results");
    }
    if(!thick && reference != NULL) {
      for(size_t j = 0; j < sizeof a / sizeof a[0]; ++j) {
        close_value(a[j], reference[j], "pre-change default golden");
      }
    }
  }
}

static void check_selections(void) {
  const ghl_nrpyleakage_config all = NRPyLeakage_default_config(), none = { 0 };
  ghl_nrpyleakage_medium medium = { 0 };
  medium.use_decay = true;
  medium.use_coherent_scattering = medium.has_X_h = medium.has_Abar = medium.has_Zbar
        = true;
  medium.X_h = .05;
  medium.Abar = 56.;
  medium.Zbar = 26.;
  ghl_nrpyleakage_medium original_medium;
  memcpy(&original_medium, &medium, sizeof(medium));
  // Both reaction-shift signs give a nonzero decay channel in the sweep.
  for(int state = 0; state < 2; ++state) {
    test_muhat = state ? -20. : 20.;
    double base[17], sum[17] = { 0 };
    result r = evaluate(&all, &medium, false);
    flatten(&r, base);
    for(int thick = 0; thick < 2; ++thick) {
      r = evaluate(&none, &medium, thick);
      double zero[17];
      flatten(&r, zero);
      for(int j = 0; j < 17; ++j) {
        require(zero[j] == 0., "all-disabled output is not zero");
      }
    }
    for(size_t i = 0; i < sizeof(channels) / sizeof(channels[0]); ++i) {
      ghl_nrpyleakage_config one = { 0 }, without = all;
      select_channel(&one, i, true);
      select_channel(&without, i, false);
      double single[17], remainder[17];
      r = evaluate(&one, &medium, false);
      flatten(&r, single);
      r = evaluate(&without, &medium, false);
      flatten(&r, remainder);
      bool contributes = false;
      for(int j = 0; j < 17; ++j) {
        sum[j] += single[j];
        contributes |= single[j] != 0.;
        close_value(single[j] + remainder[j], base[j], channels[i].name);
      }
      require(contributes, channels[i].name);
      if(i >= 2 && i <= 6) {
        for(int j = 0; j < 12; ++j) {
          require(single[j] == 0., "emission-only channel added opacity");
        }
      }
      if(i >= 7 && i <= 9) {
        for(int j = 0; j < 6; ++j) {
          require(single[j] > 0., "scattering species/moment missing");
        }
        for(int j = 12; j < 17; ++j) {
          require(single[j] == 0., "scattering added direct emission");
        }
      }
      if(i == 0 || i == 1) {
        const int own = i == 0 ? 0 : 2, other = i == 0 ? 2 : 0;
        require(single[own] > 0. && single[own + 1] > 0., "capture absorption missing");
        require(single[12 + i] > 0., "capture emission missing");
        require(
              single[other] == 0. && single[other + 1] == 0. && single[4] == 0.
                    && single[5] == 0. && single[13 - i] == 0. && single[14] == 0.,
              "capture changed another species");
        require(
              i == 0 ? single[15] < 0. : single[15] > 0., "capture number-source sign");
      }
      if(i == 2 || i == 4) {
        require(
              single[12] > 0. && single[13] > 0. && single[14] == 0.,
              "electron pair/plasmon species selection");
      }
      if(i == 3 || i == 5) {
        require(
              single[12] == 0. && single[13] == 0. && single[14] > 0.,
              "heavy pair/plasmon species selection");
      }
      if(i == 6) {
        require(
              single[12] > 0. && single[13] > 0. && single[14] > 0.,
              "bremsstrahlung species selection");
      }
      if(i == 10) {
        require(
              single[4] == 0. && single[5] == 0. && single[14] == 0.,
              "decay changed heavy species");
      }
      // Each selection must use the same opacity in luminosity suppression and
      // the combined source update, including channels with zero own opacity.
      (void)evaluate(&one, &medium, true);
      (void)evaluate(&without, &medium, true);
    }
    for(int j = 0; j < 17; ++j) {
      close_value(sum[j], base[j], "singleton sum differs from all enabled");
    }
  }
  require(
        memcmp(&medium, &original_medium, sizeof(medium)) == 0,
        "caller medium was modified");
  test_muhat = 5.;
  // Disabled coherent scattering must not inspect unavailable nuclear fields.
  ghl_nrpyleakage_medium unavailable = { 0 };
  unavailable.use_coherent_scattering = true;
  ghl_nrpyleakage_config config = all;
  config.coherent_scattering = false;
  const result off = evaluate(&config, &unavailable, false),
               legacy = evaluate(&all, NULL, false);
  double a[17], b[17];
  flatten(&off, a);
  flatten(&legacy, b);
  for(int j = 0; j < 17; ++j) {
    require(a[j] == b[j], "disabled coherent inputs were consumed");
  }
}

static void check_eos_errors(void) {
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau = { 0 };
  const ghl_nrpyleakage_config off = { 0 };
  result r = evaluate(NULL, NULL, false), before;
  memcpy(&before, &r, sizeof(r));
  fail_eos = true;
  require(
        NRPyLeakage_compute_neutrino_opacities_with_config(
              &off, NULL, &eos, 1.e-5, .1, 3., &tau, &r.standalone)
              == ghl_error_invalid_eos_table,
        "all-off EOS opacity error");
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
              &off, NULL, &eos, 1.e-5, .1, 3., &tau, &r.combined, &r.R, &r.Q)
              == ghl_error_invalid_eos_table,
        "all-off EOS source error");
  require(
        NRPyLeakage_compute_neutrino_luminosities_with_config(
              &off, NULL, &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, 3., 1., &tau,
              &r.lum)
              == ghl_error_invalid_eos_table,
        "all-off EOS luminosity error");
  require(memcmp(&r, &before, sizeof(r)) == 0, "EOS failure published output");
  fail_eos = false;
}

#endif

#ifndef GHL_DISABLE_HDF5
static void check_legacy_recoil_domain(void) {
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau
        = { .nue = { 1., 1. }, .anue = { 1., 1. }, .nux = { 1., 1. } };
  const double rho = 1.e14 * NRPyLeakage_units_cgs_to_geom_D;
  const double T = .6, Ye = .065;
  ghl_neutrino_opacities kappa;
  ghl_neutrino_luminosities lum;
  double R, Q;
  /* At these optical depths the synthetic chemistry puts eta_nue above 40. */
  const double saved_mue = test_mue, saved_muhat = test_muhat;
  test_mue = 50.;
  test_muhat = 0.;
  require(
        NRPyLeakage_compute_neutrino_opacities(&eos, rho, Ye, T, &tau, &kappa)
              == ghl_success,
        "legacy opacity outside the recoil domain");
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms(
              &eos, rho, Ye, T, &tau, &kappa, &R, &Q)
              == ghl_success,
        "legacy matter sources outside the recoil domain");
  require(
        NRPyLeakage_compute_neutrino_luminosities(
              &eos, 1., 1., 0., 0., 1., 0., 1., rho, Ye, T, 1., &tau, &lum)
              == ghl_success,
        "legacy luminosities outside the recoil domain");
  test_mue = saved_mue;
  test_muhat = saved_muhat;
}
#endif

#ifndef GHL_DISABLE_HDF5
static void check_nc_channel_gating(void) {
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau = { 0 };
  /* Requesting recoil with active targets fails outside the table, or
   * when the build has no table. Disabled targets bypass either check. */
  const double T = NRPyLeakage_enable_nc_recoil_form_factors ? 60. : 3.;
  for(int enabled = 0; enabled < 2; ++enabled) {
    ghl_nrpyleakage_config config = NRPyLeakage_default_config();
    config.nc_recoil = true;
    config.scatter_neutrons = config.scatter_protons = enabled;
    const ghl_error_codes_t expected
          = enabled ? ghl_error_nrpyleakage_blocking : ghl_success;
    ghl_neutrino_opacities k = { { 1., 2. }, { 3., 4. }, { 5., 6. } }, before_k;
    ghl_neutrino_luminosities l = { 7., 8., 9. }, before_l;
    memcpy(&before_k, &k, sizeof(k));
    memcpy(&before_l, &l, sizeof(l));
    double R = 10., Q = 11.;
    require(
          NRPyLeakage_compute_neutrino_opacities_with_config(
                &config, NULL, &eos, 1.e-5, .1, T, &tau, &k)
                == expected,
          "NC opacity channel gating");
    if(enabled) {
      require(
            memcmp(&k, &before_k, sizeof(k)) == 0, "NC opacity error published output");
    }
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
                &config, NULL, &eos, 1.e-5, .1, T, &tau, &k, &R, &Q)
                == expected,
          "NC combined channel gating");
    if(enabled) {
      require(
            memcmp(&k, &before_k, sizeof(k)) == 0 && R == 10. && Q == 11.,
            "NC combined error published output");
    }
    ghl_nrpyleakage_pair_coefficients pair = { .n_eq = { 13., 14. } };
    const ghl_nrpyleakage_pair_coefficients before_pair = pair;
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                &config, NULL, &eos, 1.e-5, .1, T, &tau, &k, &R, &Q, &pair)
                == expected,
          "NC pair coefficient channel gating");
    if(enabled) {
      require(
            memcmp(&k, &before_k, sizeof k) == 0 && R == 10. && Q == 11.
                  && memcmp(&pair, &before_pair, sizeof pair) == 0,
            "NC pair coefficient error published output");
    }
    require(
          NRPyLeakage_compute_neutrino_luminosities_with_config(
                &config, NULL, &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, T, 1., &tau,
                &l)
                == expected,
          "NC luminosity channel gating");
    if(enabled) {
      require(
            memcmp(&l, &before_l, sizeof(l)) == 0,
            "NC luminosity error published output");
    }
  }
#if NRPyLeakage_enable_nc_recoil_form_factors
  ghl_nrpyleakage_config config = NRPyLeakage_default_config();
  require(!config.nc_recoil, "default leakage leaves recoil off");
  const result legacy = evaluate(&config, NULL, true);
  config.nc_recoil = true;
  const result corrected = evaluate(&config, NULL, true);
  require(
        corrected.standalone.nux[1] != legacy.standalone.nux[1],
        "in-domain recoil did not change free-nucleon opacity");
  require(
        corrected.lum.nux != legacy.lum.nux && corrected.Q != legacy.Q,
        "in-domain recoil did not change diffusion suppression");
  const ghl_nrpyleakage_medium veto = { .disable_nc_recoil = true };
  const result disabled = evaluate(&config, &veto, true);
  double expected[17], actual[17];
  flatten(&legacy, expected);
  flatten(&disabled, actual);
  require(
        memcmp(expected, actual, sizeof expected) == 0,
        "medium recoil veto changed legacy rates");
#endif
}
#endif

#ifndef GHL_DISABLE_HDF5
#if defined(__linux__)
/* The external FD evaluator accepts all fixed orders that leakage requests.
 * Interpose the shared-library symbol to exercise each caller's error path. */
static bool trace_fd_calls, corrupt_positron_moment;
static unsigned fd_call, failed_fd_call;

ghl_error_codes_t
NRPyLeakage_Fermi_Dirac_integrals(int order, double eta, double *restrict moment) {
  if(trace_fd_calls && ++fd_call == failed_fd_call) {
    return ghl_error_invalid_fermi_dirac_integral_key;
  }
  typedef ghl_error_codes_t (*evaluator)(int, double, double *);
  static evaluator evaluate_fd;
  if(evaluate_fd == NULL) {
    evaluate_fd = (evaluator)dlsym(RTLD_NEXT, "NRPyLeakage_Fermi_Dirac_integrals");
    require(evaluate_fd != NULL, "resolve shared Fermi integral");
  }
  const ghl_error_codes_t error = evaluate_fd(order, eta, moment);
  if(error == ghl_success && corrupt_positron_moment && order == 3 && eta < 0.) {
    *moment = -(*moment);
  }
  return error;
}

static ghl_error_codes_t evaluate_pair_material(int evaluation) {
  const ghl_nrpyleakage_config pair_only = { .pair_nue_anue = true };
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau = { 0 };
  ghl_neutrino_opacities opacities = { .nux = { 1., 2. } };
  const ghl_neutrino_opacities before = opacities;
  ghl_neutrino_luminosities luminosities;
  if(evaluation == 0) {
    return NRPyLeakage_compute_neutrino_opacities_with_config(
          &pair_only, NULL, &eos, 1.e-5, .1, 3., &tau, &opacities);
  }
  if(evaluation == 1) {
    return NRPyLeakage_compute_neutrino_luminosities_with_config(
          &pair_only, NULL, &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, 3., 1., &tau,
          &luminosities);
  }
  double R = 3., Q = 4.;
  ghl_nrpyleakage_pair_coefficients packet = { .eta_N = { 5. } };
  const ghl_nrpyleakage_pair_coefficients initial = packet;
  const ghl_error_codes_t error
        = NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &pair_only, NULL, &eos, 1.e-5, .1, 3., &tau, &opacities, &R, &Q, &packet);
  if(error != ghl_success) {
    require(
          R == 3. && Q == 4. && !memcmp(&packet, &initial, sizeof packet)
                && !memcmp(&opacities, &before, sizeof before),
          "partially published pair material");
  }
  return error;
}

static void check_material_fd_failures(void) {
  for(int evaluation = 0; evaluation < 3; ++evaluation) {
    trace_fd_calls = true;
    failed_fd_call = fd_call = 0;
    ghl_abort_if_error(evaluate_pair_material(evaluation));
    const unsigned count = fd_call;
    require(count > 0, "material call did not evaluate Fermi integrals");
    for(failed_fd_call = 1; failed_fd_call <= count; ++failed_fd_call) {
      fd_call = 0;
      require(
            evaluate_pair_material(evaluation)
                  == ghl_error_invalid_fermi_dirac_integral_key,
            "material call lost a Fermi integral failure");
    }
    trace_fd_calls = false;
  }
  corrupt_positron_moment = true;
  require(
        evaluate_pair_material(2) == ghl_error_nrpyleakage_pair_invalid,
        "negative pair emission accepted");
  corrupt_positron_moment = false;
}
#endif

static void check_pair_vacuum(void) {
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau = { { 100., 100. }, { 100., 100. }, { 0., 0. } };
  const ghl_nrpyleakage_config config = { .pair_nue_anue = true };
  ghl_nrpyleakage_pair_coefficients coefficients;
  ghl_neutrino_opacities opacities, transport;
  ghl_nrpyleakage_pair_sources source;
  double R, Q;
  test_mue = 129.02038288015768;
  test_muhat = 90.01707842225255;
  const ghl_error_codes_t status
        = NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, 1.e-5, .1, 10., &tau, &opacities, &R, &Q,
              &coefficients);
  test_mue = 2.0;
  test_muhat = 5.0;
  require(status == ghl_success, "dense pair packet");
  ghl_nrpyleakage_pair_radiation radiation = { 0 };
  require(
        NRPyLeakage_compute_energy_weighted_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
              == ghl_success,
        "dense pair vacuum");
  /* Matched NuRates vacuum, with no final-state neutrino blocking. */
  require(
        fabs(source.number_source / 2.6547647821891775e35 - 1.) < .01
              && fabs(source.energy_source[0] / 2.392424250768521e37 - 1.) < .01
              && fabs(source.energy_source[1] / 1.6190544739621104e37 - 1.) < .01,
        "unblocked dense vacuum pair rates");
  require(
        source.extinction[0] == 0. && source.extinction[1] == 0.,
        "vacuum pair extinction");
  const double vacuum = source.number_source;
  radiation.n[0] = coefficients.n_eq[0];
  radiation.J[0] = coefficients.J_eq[0];
  require(
        NRPyLeakage_compute_energy_weighted_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
                    == ghl_success
              && source.number_source < vacuum
              && source.number_source > coefficients.eta_N[0],
        "single occupied member retains its own blocking");
  radiation.n[1] = coefficients.n_eq[1];
  radiation.J[1] = coefficients.J_eq[1];
  require(
        NRPyLeakage_compute_energy_weighted_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
                    == ghl_success
              && source.number_source == 0. && source.energy_source[0] == 0.
              && source.energy_source[1] == 0.,
        "vacuum correction preserves pair LTE");
}
#endif

static void check_decay_moment_dispatch(void) {
  /* An open phase-space window admits blocked emission, inverse absorption,
   * and unblocked emission. Large signed lepton chemical potentials exercise
   * the logarithmic occupation tails on opposite sides of detailed balance. */
  const struct {
    double T, mu_e, eta, q;
    int sign;
  } cases[] = {
    { 1.0, 0.0, 0.0, -4.0, 1 },   { 1.0, 0.0, -45.0, 4.0, -1 },
    { 1.0, 700.0, 0.0, -4.0, 1 }, { 1.0, -700.0, -45.0, -4.0, 1 },
    { 0.05, 0.0, 0.0, -1.0, 1 },  { 51.0, 0.0, 0.0, -60.0, 1 },
  };
  const nrpyl_cc_decay_mode modes[] = {
    nrpyl_cc_decay_blocked_emission,
    nrpyl_cc_decay_inverse_absorption,
    nrpyl_cc_decay_material_emission,
  };
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    const double T = cases[i].T, mu_e = cases[i].mu_e, eta = cases[i].eta,
                 q = cases[i].q;
    const int sign = cases[i].sign;
    double moments[3][2], dispatch_emission[2], dispatch_inverse[2], inverse_only[2];
    require(
          nrpyl_cc_decay_joint_moments(
                T, mu_e, eta, sign, q, moments[0], moments[1], moments[2])
                == ghl_success,
          "decay moment packet with unblocked emission");
    for(size_t m = 0; m < sizeof modes / sizeof modes[0]; ++m) {
      double number, energy;
      require(
            nrpyl_cc_decay_moments(T, mu_e, eta, sign, q, modes[m], &number, &energy)
                  == ghl_success,
            "individual decay moment");
      close_value(
            moments[m][0], number, "joint decay number versus single-mode quadrature");
      close_value(
            moments[m][1], energy, "joint decay energy versus single-mode quadrature");
      require(
            number > 0.0 && energy > 0.0
                  && energy <= ((fabs(q) - NRPyLeakage_m_e_c2) / T) * number,
            "decay moment exceeds its phase-space energy support");
    }
    require(
          nrpyl_cc_decay_joint_moments(
                T, mu_e, eta, sign, q, dispatch_emission, dispatch_inverse, NULL)
                == ghl_success,
          "decay dispatch without material emission");
    require(
          nrpyl_cc_decay_joint_moments(T, mu_e, eta, sign, q, NULL, inverse_only, NULL)
                == ghl_success,
          "inverse-only decay dispatch");
    for(int moment = 0; moment < 2; ++moment) {
      require(
            dispatch_inverse[moment] == inverse_only[moment],
            "requesting decay emission changed inverse absorption");
      /* Eight- and sixteen-node quadratures need not round to the same
       * value. This test uses the model's existing regression envelope. */
      require(
            fabs(dispatch_emission[moment] / moments[0][moment] - 1.0) < 7.0e-6
                  && fabs(dispatch_inverse[moment] / moments[1][moment] - 1.0) < 7.0e-6,
            "accelerated decay packet versus scalar quadrature");
    }
  }

  double emission[2] = { 1.0, 2.0 }, inverse[2] = { 3.0, 4.0 },
         material[2] = { 5.0, 6.0 };
  require(
        nrpyl_cc_decay_joint_moments(0.0, 0.0, 0.0, 1, -4.0, emission, inverse, material)
              == ghl_error_nrpyleakage_medium_invalid,
        "invalid temperature accepted in decay");
  require(
        emission[0] == 1.0 && emission[1] == 2.0 && inverse[0] == 3.0
              && inverse[1] == 4.0 && material[0] == 5.0 && material[1] == 6.0,
        "invalid decay input changed output moments");
  require(
        nrpyl_cc_decay_moments(
              1.0, 0.0, 0.0, 1, -4.0, (nrpyl_cc_decay_mode)3, &emission[0], &emission[1])
              == ghl_error_nrpyleakage_medium_invalid,
        "invalid decay moment selection accepted");
  require(
        emission[0] == 1.0 && emission[1] == 2.0,
        "invalid decay moment selection changed outputs");
  require(
        nrpyl_cc_decay_joint_moments(
              1.0, 0.0, 0.0, 1, -NRPyLeakage_m_e_c2, emission, inverse, material)
              == ghl_success,
        "closed decay phase-space window");
  require(
        emission[0] == 0.0 && emission[1] == 0.0 && inverse[0] == 0.0
              && inverse[1] == 0.0 && material[0] == 0.0 && material[1] == 0.0,
        "closed window gave nonzero decay");
  require(
        nrpyl_cc_decay_moments(
              1.0, 0.0, 0.0, 1, 0.0, nrpyl_cc_decay_blocked_emission, &emission[0],
              &emission[1])
                    == ghl_success
              && emission[0] == 0.0 && emission[1] == 0.0,
        "single-mode decay below threshold");
  emission[0] = inverse[0] = material[0] = -1.0;
  require(
        nrpyl_cc_decay_joint_scalar(1.0, 0.0, 0.0, 1, 0.0, emission, inverse, material)
                    == ghl_success
              && emission[0] == 0.0 && emission[1] == 0.0 && inverse[0] == 0.0
              && inverse[1] == 0.0 && material[0] == 0.0 && material[1] == 0.0,
        "scalar decay below threshold");
  require(
        nrpyl_cc_decay_joint_scalar(1.0, 0.0, 0.0, 1, 0.0, NULL, inverse, NULL)
                    == ghl_success
              && inverse[0] == 0.0 && inverse[1] == 0.0,
        "inverse-only scalar decay below threshold");

  require(
        nrpyl_cc_decay_joint_moments(1.0, 0.0, 0.0, 1, -4.0, emission, inverse, material)
              == ghl_success,
        "decay contributions to capture");
  nrpyl_beta_moments forward = { 1.0, 2.0 }, absorption = { 3.0, 4.0 },
                     unblocked = { 5.0, 6.0 };
  require(
        nrpyl_add_decay_pair(1.0, 0.0, 0.0, 1, -4.0, &forward, &absorption, &unblocked)
              == ghl_success,
        "add decay to capture moments");
  close_value(forward.number, 1.0 + emission[0], "sum of decay and capture number");
  close_value(forward.energy, 2.0 + emission[1], "sum of decay and capture energy");
  close_value(
        absorption.number, 3.0 + inverse[0], "sum of decay and capture inverse number");
  close_value(
        absorption.energy, 4.0 + inverse[1], "sum of decay and capture inverse energy");
  close_value(
        unblocked.number, 5.0 + material[0], "sum of decay and capture material number");
  close_value(
        unblocked.energy, 6.0 + material[1], "sum of decay and capture material energy");
}

#ifndef GHL_DISABLE_HDF5
static void check_cold_pair_width(const char *reference_path) {
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau = { 0 };
  const ghl_nrpyleakage_config config = { .pair_nue_anue = true };
  double number = 1.0e31, energy = 7.0e32, width = 1.25, expected_loss = 0.0;
  if(reference_path != NULL) {
    FILE *fixture = fopen(reference_path, "rb");
    if(fixture == NULL) {
      ghl_error("Could not open cold pair reference %s\n", reference_path);
    }
    if(!neutrino_fixture_read_header(fixture, "GHLGPR01", 1)
       || !neutrino_fixture_read_double(fixture, &number)
       || !neutrino_fixture_read_double(fixture, &energy)
       || !neutrino_fixture_read_double(fixture, &width)
       || !neutrino_fixture_read_double(fixture, &expected_loss)
       || !(isfinite(number) && number > 0.0 && isfinite(energy) && energy > 0.0
            && isfinite(width) && width >= 1.0 && isfinite(expected_loss)
            && expected_loss > 0.0)
       || fgetc(fixture) != EOF || ferror(fixture)) {
      ghl_error("Invalid cold pair reference %s\n", reference_path);
    }
    fclose(fixture);
  }
  const ghl_nrpyleakage_pair_radiation radiation = {
    .n = { number, number }, .J = { energy, energy }, .spectral_width = { width, width }
  };
  ghl_nrpyleakage_pair_coefficients coefficients;
  ghl_neutrino_opacities opacities, transport;
  ghl_nrpyleakage_pair_sources source;
  double R, Q;
  test_mue = test_muhat = 0.0;
  const ghl_error_codes_t status
        = NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, 1.e-5, .1, 2., &tau, &opacities, &R, &Q,
              &coefficients);
  test_mue = 2.0;
  test_muhat = 5.0;
  require(status == ghl_success, "cold pair packet");
  /* At mu_e=0, the thermal moment F3(0) is exact. Check the coefficient
   * produced by the leakage material call in its native cm and MeV units. */
  const double C = 4. * M_PI / NRPyLeakage_hc3;
  const double F3 = 7. * pow(M_PI, 4) / 120.;
  close_value(
        pow(coefficients.annihilation_number_blocking_scale, 4),
        3. * pow(2., 4) * F3 * C * cbrt(3. / C), "leakage inverse blocking coefficient");
  require(
        NRPyLeakage_compute_energy_weighted_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
              == ghl_success,
        "cold pair supplied-width source");
  double losses[2];
  for(int s = 0; s < 2; ++s) {
    losses[s] = source.extinction[s] * radiation.J[s];
    require(isfinite(losses[s]) && losses[s] > 0.0, "positive cold pair inverse loss");
    if(reference_path != NULL) {
      require(
            fabs(losses[s] / expected_loss - 1.0) < .01,
            "weak-blocking inverse energy loss against matched NuRates");
    }
  }
  close_value(losses[0], losses[1], "charge-symmetric cold pair inverse loss");

  /* At this material state the LTE anchor reaches the unblocked kernel. */
  const ghl_neutrino_optical_depths trapped
        = { { 100., 100. }, { 100., 100. }, { 0., 0. } };
  test_mue = -2.;
  test_muhat = 4.;
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, 1.e-5, .1, 2., &trapped, &opacities, &R, &Q,
              &coefficients)
              == ghl_success,
        "cold pair packet with no unblocking increment");
  test_mue = 2.;
  test_muhat = 5.;
  require(
        coefficients.eta_N[0] > 0.
              && coefficients.annihilation_number_unblocking_excess == 0.
              && coefficients.annihilation_number_blocking_scale == 0.,
        "zero inverse number unblocking needs no material scale");
}

static void check_supplied_pair_width(void) {
  const ghl_nrpyleakage_pair_coefficients coefficients
        = { .eta_N = { 2. },
            .eta_E = { { 6. }, { 8. } },
            .n_eq = { 1., 1. },
            .J_eq = { 3., 4. },
            .annihilation_equilibrium_width = { 1.25, 1.25 } };
  const ghl_neutrino_opacities opacities = { 0 };
  ghl_neutrino_opacities transport;
  ghl_nrpyleakage_pair_sources source;
  ghl_nrpyleakage_pair_radiation radiation
        = { .n = { 1., 1. }, .J = { 3., 4. }, .spectral_width = { 1.5, 0. } };
  require(
        NRPyLeakage_compute_energy_weighted_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
              == ghl_success,
        "supplied inverse pair width");
  close_value(source.extinction[0], 2.4, "nu_e inverse energy width");
  close_value(source.extinction[1], 2.0, "omitted antineutrino width");
  require(
        source.number_source == 0. && source.energy_source[1] == 0.,
        "width affects inverse energy only");
  radiation.spectral_width[0] = .5;
  require(
        NRPyLeakage_compute_energy_weighted_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
              == ghl_error_nrpyleakage_pair_invalid,
        "reject unrealizable width");
}

#endif

static void check_forward_occupation_bound(void) {
  const ghl_nrpyleakage_pair_coefficients coefficients
        = { .eta_N = { 1. },
            .eta_E = { { 1. }, { 1. } },
            .n_eq = { 1., 1. },
            .J_eq = { 1., 1. },
            .annihilation_vacuum = { .unblocking = { .25, .5 } } };
  ghl_nrpyleakage_pair_radiation rad
        = { .n = { .25, 1. }, .J = { 1., 1. }, .max_occupation = { .01, 1. } };
  const ghl_neutrino_opacities base = { 0 };
  ghl_nrpyleakage_pair_sources source;
  ghl_neutrino_opacities transport;
  require(
        NRPyLeakage_compute_pair_sources(&coefficients, &rad, &base, &source, &transport)
              == ghl_success,
        "bounded forward blocking");
  const double gain = .99 * 1.25;
  close_value(source.number_source, gain - 1., "forward number vacancy");
  for(int s = 0; s < 2; ++s) {
    close_value(
          source.energy_source[s] + source.extinction[s] * rad.J[s], gain,
          "forward energy vacancy");
  }
  rad.max_occupation[0] = NAN;
  require(
        NRPyLeakage_compute_pair_sources(&coefficients, &rad, &base, &source, &transport)
              == ghl_error_nrpyleakage_pair_invalid,
        "invalid maximum occupation");
}

static void check_pair_number_unblocking(void) {
  ghl_nrpyleakage_pair_coefficients coefficients
        = { .eta_N = { 1. },
            .n_eq = { 1., 1. },
            .J_eq = { 1., 1. },
            .annihilation_number_unblocking_excess = .5,
            .annihilation_number_blocking_scale = 2. };
  const ghl_neutrino_opacities base = { 0 };
  ghl_nrpyleakage_pair_sources source;
  ghl_neutrino_opacities transport;
  ghl_nrpyleakage_pair_radiation radiation = { .n = { 1., 1. }, .J = { 2., 2. } };
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &base, &source, &transport)
              == ghl_success,
        "hard pair number loss");
  /* Mean-energy product four times LTE, inverse blocking weight (3/4)^2. */
  require(
        source.number_source == 1. - 4. * (1. + .5 * 9. / 16.),
        "hard pair number interpolation");
  radiation.n[0] = radiation.n[1] = 0x1p-600;
  radiation.J[0] = radiation.J[1] = 1.;
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &base, &source, &transport)
                    == ghl_success
              && source.number_source == -.5,
        "scaled unblocked number limit");
  radiation.n[0] = radiation.n[1] = 1.;
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &base, &source, &transport)
                    == ghl_success
              && source.number_source == 0.,
        "blocked number LTE anchor");
  coefficients.annihilation_number_unblocking_excess = NAN;
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &base, &source, &transport)
              == ghl_error_nrpyleakage_pair_invalid,
        "invalid inverse number coefficient");
}

static void check_inverse_number_blocking_bound(void) {
  const double phase = 4. * M_PI / NRPyLeakage_hc3;
  const double fermi_energy = 7. * pow(M_PI, 4) / 120.;
  /* At zero electron degeneracy the energy moment is known exactly. */
  const double scale = ghl_pair_number_blocking_scale_cgs(2., 0.);
  close_value(
        pow(scale, 4), 48. * fermi_energy * phase * cbrt(3. / phase),
        "unblocked number scale at zero degeneracy");
  ghl_nrpyleakage_pair_coefficients coefficients
        = { .eta_N = { .5 },
            .annihilation_number_unblocking_excess = .5,
            .annihilation_number_blocking_scale = 1. };
  ghl_nrpyleakage_pair_radiation rad = { .max_occupation = { .125, .125 } };
  const ghl_neutrino_opacities base = { 0 };
  ghl_neutrino_opacities transport;
  ghl_nrpyleakage_pair_sources source;
  /* n=(1,8), J=(4,8) give B=(1/2+8/4)/32. Rescaling n by 2^(3k)
   * and J by 2^(2k) preserves B while taking J_e J_a outside binary64. */
  const int powers[] = { -260, 260, 0 };
  for(size_t i = 0; i < sizeof powers / sizeof powers[0]; ++i) {
    const double n = scalbn(1., 3 * powers[i]), J = scalbn(1., 2 * powers[i]);
    coefficients.n_eq[0] = coefficients.n_eq[1] = n;
    coefficients.J_eq[0] = coefficients.J_eq[1] = J;
    rad.n[0] = n;
    rad.n[1] = 8. * n;
    rad.J[0] = 4. * J;
    rad.J[1] = 8. * J;
    require(
          NRPyLeakage_compute_pair_sources(
                &coefficients, &rad, &base, &source, &transport)
                == ghl_success,
          "inverse pair blocking bound across binary exponents");
    close_value(
          source.number_source, .5 - 24. * (1. - 2.5 / 32.), "bounded pair number loss");
  }
  /* The first individual number ratio now overflows. The physical
   * bound still exceeds the interpolation on the scaled source path. */
  coefficients.n_eq[0] = 0x1p-1024;
  coefficients.n_eq[1] = 0x1p1023;
  require(
        NRPyLeakage_compute_pair_sources(&coefficients, &rad, &base, &source, &transport)
              == ghl_success,
        "inverse blocking on scaled pair source");
  close_value(
        source.number_source, -21.625, "scaled source uses physical inverse bound");
  rad.n[0] = rad.J[0] = 0.;
  require(
        NRPyLeakage_compute_pair_sources(&coefficients, &rad, &base, &source, &transport)
                    == ghl_success
              && source.number_source == .5,
        "vacuum inverse loss vanishes");
  rad.n[0] = 1.;
  rad.J[0] = 4.;
  const double invalid[] = { 0., -1., NAN };
  for(size_t i = 0; i < sizeof invalid / sizeof invalid[0]; ++i) {
    coefficients.annihilation_number_blocking_scale = invalid[i];
    require(
          NRPyLeakage_compute_pair_sources(
                &coefficients, &rad, &base, &source, &transport)
                == ghl_error_nrpyleakage_pair_invalid,
          "invalid inverse blocking scale");
  }

  /* Only plasmon decay changes number, even when a density ratio overflows. */
  coefficients.eta_N[0] = 0.;
  coefficients.eta_N[ghl_nrpyleakage_pair_plasmon] = 1.;
  coefficients.eta_E[0][0] = 1.;
  coefficients.annihilation_number_blocking_scale = 0.;
  require(
        NRPyLeakage_compute_pair_sources(&coefficients, &rad, &base, &source, &transport)
              == ghl_success,
        "energy-only annihilation alongside plasmon number");
  close_value(source.number_source, 1. - 16., "only the plasmon changes number");
}

static void check_pair_forward_ratios(void) {
  const ghl_nrpyleakage_pair_vacuum vac
        = { .unblocking = { 1., 3. }, .energy_asymmetry = 0.25 };
  double ratios[3];
  const double occupied[] = { 1., 2. };
  NRPyLeakage_pair_vacuum_forward_ratios(&vac, occupied, ratios);
  require(
        ratios[0] == 1. && ratios[1] == 1. && ratios[2] == 1.,
        "occupied forward ratios");
  const double empty[] = { 0., 0. };
  NRPyLeakage_pair_vacuum_forward_ratios(&vac, empty, ratios);
  require(
        ratios[0] == 8. && ratios[1] == 10. && ratios[2] == 6., "empty forward ratios");
  const double half_empty[] = { 0., 1. };
  NRPyLeakage_pair_vacuum_forward_ratios(&vac, half_empty, ratios);
  require(ratios[0] == 2. && ratios[1] == 2. && ratios[2] == 2., "single empty flavor");
}

static void check_pair_input_domains(void) {
  ghl_nrpyleakage_pair_coefficients c = { .n_eq = { 1., 1. }, .J_eq = { 1., 1. } };
  ghl_nrpyleakage_pair_radiation r = { .n = { 1., 1. }, .J = { 1., 1. } };
  ghl_neutrino_opacities base = { 0 }, opacity = { .nux = { 11., 13. } };
  ghl_nrpyleakage_pair_sources sources = { .number_source = 17. };
  const ghl_neutrino_opacities initial_opacity = opacity;
  const ghl_nrpyleakage_pair_sources initial_sources = sources;
  for(int missing = 0; missing < 5; ++missing) {
    require(
          NRPyLeakage_compute_pair_sources(
                missing == 0 ? NULL : &c, missing == 1 ? NULL : &r,
                missing == 2 ? NULL : &base, missing == 3 ? NULL : &sources,
                missing == 4 ? NULL : &opacity)
                == ghl_error_nrpyleakage_pair_invalid,
          "missing pair input or output");
  }
  double *fields[]
        = { &c.eta_N[0],   &c.eta_E[0][0], &c.eta_E[1][0], &c.n_eq[0],   &c.J_eq[0],
            &r.n[0],       &r.J[0],        &base.nue[0],   &base.nue[1], &base.anue[0],
            &base.anue[1], &base.nux[0],   &base.nux[1] };
  const double invalid[] = { -1., NAN };
  for(size_t i = 0; i < sizeof fields / sizeof fields[0]; ++i) {
    const double saved = *fields[i];
    for(size_t j = 0; j < sizeof invalid / sizeof invalid[0]; ++j) {
      *fields[i] = invalid[j];
      require(
            NRPyLeakage_compute_pair_sources(&c, &r, &base, &sources, &opacity)
                  == ghl_error_nrpyleakage_pair_invalid,
            "invalid pair scalar accepted");
    }
    *fields[i] = saved;
  }
  /* Number emission needs both equilibrium densities. Energy extinction
   * needs the emitting species' equilibrium energy and its partner density. */
  const int plasmon = ghl_nrpyleakage_pair_plasmon;
  const int ann = ghl_nrpyleakage_pair_annihilation;
  r.spectral_width[1] = c.annihilation_equilibrium_width[1] = 1.;
  const struct {
    double *emissivity, *field;
    double invalid;
  } active[] = { { &c.eta_N[plasmon], &c.n_eq[0], 0. },
                 { &c.eta_N[plasmon], &c.n_eq[1], 0. },
                 { &c.eta_E[0][plasmon], &c.J_eq[0], 0. },
                 { &c.eta_E[0][plasmon], &c.n_eq[1], 0. },
                 { &c.eta_N[ann], &r.max_occupation[1], 1.5 },
                 { &c.eta_N[ann], &r.n[1], 0. },
                 { &c.eta_N[ann], &c.annihilation_number_unblocking_excess, -1. },
                 { &c.eta_N[ann], &c.annihilation_number_blocking_scale, NAN },
                 { &c.eta_N[ann], &c.annihilation_number_unblocking_excess, 1. },
                 { &c.eta_E[0][ann], &c.n_eq[0], 0. },
                 { &c.eta_E[0][ann], &c.J_eq[1], 0. },
                 { &c.eta_N[ann], &r.spectral_width[1], INFINITY },
                 { &c.eta_N[ann], &c.annihilation_equilibrium_width[1], NAN },
                 { &c.eta_N[ann], &c.annihilation_equilibrium_width[1], .5 } };
  for(size_t i = 0; i < sizeof active / sizeof active[0]; ++i) {
    const double saved = *active[i].field;
    *active[i].emissivity = 1.;
    *active[i].field = active[i].invalid;
    require(
          NRPyLeakage_compute_pair_sources(&c, &r, &base, &sources, &opacity)
                == ghl_error_nrpyleakage_pair_invalid,
          "invalid active pair channel accepted");
    *active[i].field = saved;
    *active[i].emissivity = 0.;
  }
  r.spectral_width[1] = 0.;
  require(
        !memcmp(&sources, &initial_sources, sizeof sources)
              && !memcmp(&opacity, &initial_opacity, sizeof opacity),
        "partial invalid pair output");

  for(int process = 0; process < ghl_nrpyleakage_pair_process_count; ++process) {
    double *emission[]
          = { &c.eta_N[process], &c.eta_E[0][process], &c.eta_E[1][process] };
    for(int moment = 0; moment < 3; ++moment) {
      *emission[moment] = 1.0;
      ghl_abort_if_error(
            NRPyLeakage_compute_pair_sources(&c, &r, &base, &sources, &opacity));
      require(
            sources.number_source == 0. && sources.energy_source[0] == 0.
                  && sources.energy_source[1] == 0.,
            "isolated pair moment violated LTE balance");
      for(int species = 0; species < 2; ++species) {
        require(
              (sources.extinction[species] > 0.) == (moment == species + 1),
              "isolated energy emissivity changed the other species' extinction");
      }
      *emission[moment] = 0.0;
    }
  }
}

/* Rescaling both actual and equilibrium number densities leaves each
 * occupancy and the ratio of the two mean-energy sums invariant. */
static void check_pair_width_range(void) {
  ghl_nrpyleakage_pair_coefficients coefficients
        = { .eta_N = { 2. },
            .eta_E = { { 5. }, { 7. } },
            .n_eq = { 1., 1. },
            .J_eq = { 8., 8. },
            .annihilation_vacuum
            = { .unblocking = { .5, .25 }, .energy_asymmetry = .125 },
            .annihilation_equilibrium_width = { 1.25, 1.5 },
            .annihilation_unblocked_energy_ratio = { 2., 3. } };
  const ghl_neutrino_opacities base = { 0 };
  ghl_neutrino_opacities transport;
  for(int configuration = 0; configuration < 3; ++configuration) {
    coefficients.eta_N[0] = configuration == 1 ? 0. : 2.;
    coefficients.n_eq[0] = coefficients.n_eq[1] = 1.;
    ghl_nrpyleakage_pair_radiation radiation
          = { .n = { .5, .25 }, .J = { 8., 4. }, .spectral_width = { 1.5, 2. } };
    if(configuration == 2) {
      radiation.n[0] = radiation.J[0] = 0.;
    }
    ghl_nrpyleakage_pair_sources ordinary, scaled;
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
          &coefficients, &radiation, &base, &ordinary, &transport));
    for(int s = 0; s < 2; ++s) {
      coefficients.n_eq[s] *= DBL_MIN;
      radiation.n[s] *= DBL_MIN;
    }
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
          &coefficients, &radiation, &base, &scaled, &transport));
    close_value(scaled.number_source, ordinary.number_source, "scaled pair number gain");
    for(int s = 0; s < 2; ++s) {
      close_value(
            scaled.extinction[s], ordinary.extinction[s],
            "scaled supplied-width extinction");
      close_value(
            scaled.energy_source[s], ordinary.energy_source[s],
            "scaled pair energy gain");
    }
  }

  /* At equilibrium the number and energy sources vanish even when the
   * separate annihilation and plasmon contributions are subnormal. */
  const double weak_rate = 0.5 * DBL_MIN;
  coefficients = (ghl_nrpyleakage_pair_coefficients){ .eta_E = { { weak_rate, 1. },
                                                                 { 1., weak_rate } },
                                                      .n_eq = { 1., 1. },
                                                      .J_eq = { 1., 1. } };
  const ghl_nrpyleakage_pair_radiation equilibrium
        = { .n = { 1., 1. }, .J = { 1., 1. } };
  ghl_nrpyleakage_pair_sources balanced;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &coefficients, &equilibrium, &base, &balanced, &transport));
  for(int s = 0; s < 2; ++s) {
    require(
          balanced.energy_source[s] == 0. && balanced.extinction[s] == 1.,
          "subnormal pair contribution changed LTE balance or extinction");
  }

  /* The coefficient and extinction are representable separately, while
   * multiplying extinction by the radiation energy overflows. */
  coefficients = (ghl_nrpyleakage_pair_coefficients){ .eta_E = { { 0., DBL_MAX / 2. } },
                                                      .n_eq = { 1., 1. },
                                                      .J_eq = { 1., 1. } };
  const ghl_nrpyleakage_pair_radiation radiation = { .n = { 1., 2. }, .J = { 4., 1. } };
  ghl_nrpyleakage_pair_sources source = { .number_source = -1. };
  const ghl_nrpyleakage_pair_sources before = source;
  const ghl_neutrino_opacities before_transport = transport;
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &base, &source, &transport)
              == ghl_error_nrpyleakage_nonfinite_output,
        "unrepresentable absorbed pair energy");
  require(
        !memcmp(&source, &before, sizeof source)
              && !memcmp(&transport, &before_transport, sizeof transport),
        "absorbed-energy overflow published partial rates");
}

static void check_pair_sources(void) {
  const ghl_nrpyleakage_pair_coefficients coefficients
        = { .eta_N = { 2., 3., 5. },
            .eta_E = { { 1., 2., 3. }, { 2., 3., 7. } },
            .n_eq = { 2., 4. },
            .J_eq = { 4., 8. } };
  const ghl_nrpyleakage_pair_radiation radiation = { .n = { 1., 4. }, .J = { 2., 12. } };
  const ghl_neutrino_opacities base = { { 1., 2. }, { 3., 4. }, { 5., 6. } };
  const double kappa_per_rate = NRPyLeakage_units_geom_to_cgs_L / NRPyLeakage_c_light;
  ghl_nrpyleakage_pair_sources source;
  ghl_neutrino_opacities transport;

  require(
        NRPyLeakage_compute_energy_weighted_pair_sources(
              &coefficients, &radiation, &base, &source, &transport)
              == ghl_success,
        "default pair from mixed process coefficients");
  require(
        source.number_source == 4.5 && source.extinction[0] == 1.625
              && source.extinction[1] == .8125 && source.energy_source[0] == 2.75
              && source.energy_source[1] == 2.25,
        "default pair sources and extinction");
  require(
        transport.nue[0] == base.nue[0] && transport.anue[0] == base.anue[0]
              && transport.nux[0] == base.nux[0] && transport.nux[1] == base.nux[1]
              && transport.nue[1] == base.nue[1] + 1.625 * kappa_per_rate
              && transport.anue[1] == base.anue[1] + .8125 * kappa_per_rate,
        "pair extinction changes only electron-flavor energy opacities");

  ghl_nrpyleakage_pair_coefficients scaled = coefficients;
  scaled.n_eq[0] = scaled.J_eq[0] = 0x1p-600;
  scaled.n_eq[1] = scaled.J_eq[1] = 0x1p600;
  ghl_nrpyleakage_pair_radiation dilute
        = { .n = { 0x1p600, 0x1p-601 }, .J = { 0x1p600, 0x1p-601 } };
  /* The occupancies are 2^1200 and 2^-1201, so their product is exactly
   * one half even though the individual ratios overflow and underflow. */
  ghl_nrpyleakage_pair_coefficients thermal = scaled;
  thermal.eta_N[1] += thermal.eta_N[0];
  thermal.eta_N[0] = 0.;
  for(int s = 0; s < 2; ++s) {
    thermal.eta_E[s][1] += thermal.eta_E[s][0];
    thermal.eta_E[s][0] = 0.;
  }
  require(
        NRPyLeakage_compute_pair_sources(&thermal, &dilute, &base, &source, &transport)
              == ghl_success,
        "plasmon and bremsstrahlung with unrepresentable intermediate occupancies");
  require(
        source.number_source == 5. && source.energy_source[0] == 3.
              && source.energy_source[1] == 6. && source.extinction[0] == 0x1.8p-599
              && source.extinction[1] == 0x1.8p603,
        "scaled plasmon and bremsstrahlung sources");
  require(
        NRPyLeakage_compute_pair_sources(&scaled, &dilute, &base, &source, &transport)
              == ghl_success,
        "weighted pair with unrepresentable intermediate occupancies");
  require(
        source.number_source == 5. && source.energy_source[0] == 3.
              && source.energy_source[1] == 6. && source.extinction[0] == 0x1.8p-599
              && source.extinction[1] == 0x1.8p603,
        "scaled weighted pair sources");

  const ghl_nrpyleakage_pair_sources before_source = source;
  const ghl_neutrino_opacities before_transport = transport;
  dilute.n[1] = dilute.J[1] = 0x1p600;
  require(
        NRPyLeakage_compute_pair_sources(&scaled, &dilute, &base, &source, &transport)
              == ghl_error_nrpyleakage_nonfinite_output,
        "unrepresentable pair number source");
  require(
        memcmp(&source, &before_source, sizeof source) == 0
              && memcmp(&transport, &before_transport, sizeof transport) == 0,
        "unrepresentable pair source leaves both outputs unchanged");
}

int main(int argc, char **argv) {
#ifdef GHL_DISABLE_HDF5
  if(argc != 1) {
    fprintf(stderr, "%s: fixture replays require HDF5\n", argv[0]);
    return 2;
  }
#else
  const char *cold_pair_reference = NULL;
  const char *default_reference_path = NULL;
  if(argc == 3 && strcmp(argv[1], "--cold-pair-reference") == 0) {
    cold_pair_reference = argv[2];
  }
  else if(argc == 2) {
    default_reference_path = argv[1];
  }
  else if(argc != 1) {
    fprintf(
          stderr,
          "Usage: %s [DEFAULT_FIXTURE.bin | --cold-pair-reference FIXTURE.bin]\n",
          argv[0]);
    return 2;
  }
#endif
  check_pair_forward_ratios();
  check_pair_input_domains();
  check_pair_sources();
  check_pair_width_range();
  check_pair_number_unblocking();
  check_inverse_number_blocking_bound();
  check_forward_occupation_bound();
  check_decay_moment_dispatch();
#ifdef GHL_DISABLE_HDF5
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau = { 0 };
  const ghl_nrpyleakage_config all = NRPyLeakage_default_config(), off = { 0 };
  const ghl_nrpyleakage_config *configs[] = { NULL, &all, &off };
  for(size_t i = 0; i < sizeof(configs) / sizeof(configs[0]); ++i) {
    ghl_neutrino_opacities k = { { 1., 2. }, { 3., 4. }, { 5., 6. } }, before = k;
    ghl_neutrino_luminosities l = { 7., 8., 9. }, before_l = l;
    double R = 10., Q = 11.;
    require(
          NRPyLeakage_compute_neutrino_opacities_with_config(
                configs[i], NULL, NULL, 1.e-5, .1, 3., NULL, &k)
                == ghl_error_used_disabled_hdf5,
          "no-HDF5 opacity error");
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
                configs[i], NULL, NULL, 1.e-5, .1, 3., NULL, &k, &R, &Q)
                == ghl_error_used_disabled_hdf5,
          "no-HDF5 source error");
    require(
          NRPyLeakage_compute_neutrino_luminosities_with_config(
                configs[i], NULL, NULL, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, 3., 1.,
                NULL, &l)
                == ghl_error_used_disabled_hdf5,
          "no-HDF5 luminosity error");
    require(
          memcmp(&k, &before, sizeof(k)) == 0 && memcmp(&l, &before_l, sizeof(l)) == 0
                && R == 10. && Q == 11.,
          "no-HDF5 failure published output");
    ghl_nrpyleakage_pair_coefficients pair = { .n_eq = { 13., 14. } };
    const ghl_nrpyleakage_pair_coefficients pair_before = pair;
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                configs[i], NULL, &eos, 1.e-5, .1, 3., &tau, &k, &R, &Q, &pair)
                == ghl_error_used_disabled_hdf5,
          "no-HDF5 pair coefficient error");
    require(
          !memcmp(&k, &before, sizeof k) && !memcmp(&pair, &pair_before, sizeof pair)
                && R == 10. && Q == 11.,
          "no-HDF5 pair failure published output");
  }
#else
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = chemistry;
#if defined(__linux__)
  check_material_fd_failures();
#endif
  check_legacy_recoil_domain();
  check_coherent_overflow();
  check_supplied_pair_width();
  check_cold_pair_width(cold_pair_reference);
  check_pair_vacuum();
  const double *reference = NULL;
  double default_reference[17];
  if(default_reference_path != NULL) {
    read_default_reference(default_reference_path, default_reference);
    reference = default_reference;
  }
  check_defaults(reference);
  check_selections();
  check_eos_errors();
  check_nc_channel_gating();
#endif
  ghl_info("NRPyLeakage runtime interaction checks passed\n");
  return 0;
}
