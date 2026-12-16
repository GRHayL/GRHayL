#if defined(__linux__) && !defined(GHL_DISABLE_HDF5) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#endif

#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_pair_range.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/ghl_pair_forward_blocking.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/ghl_pair_number_source.h"
#include "ghl_nrpyleakage_legacy_rates.h"
#include "ghl_nrpyleakage_material.h"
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
static double test_xn = .7, test_xp = .2;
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
  *xn = test_xn;
  *xp = test_xp;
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
  const double tolerance = 4096.0 * DBL_EPSILON * scale;
  if(!(robust_isfinite(actual) && robust_isfinite(expected)
       && fabs(actual - expected) <= tolerance)) {
    ghl_error(
          "%s: expected %.17g, got %.17g (absolute tolerance %.17g)\n", message,
          expected, actual, tolerance);
  }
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

/*
 * Check that missing composition and an overflowing weighted coefficient
 * leave the outputs unchanged in all three public interfaces.
 */
static void check_coherent_failure(bool has_abundance) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths tau = { 0 };
  const ghl_nrpyleakage_config config = { .coherent_scattering = true };
  const ghl_nrpyleakage_medium medium = { .use_coherent_scattering = true,
                                          .has_X_h = has_abundance,
                                          .has_Abar = true,
                                          .has_Zbar = true,
                                          .X_h = 0.05,
                                          .Abar = 1.e300,
                                          .Zbar = 0.0 };
  const double T = has_abundance ? 1.e10 : 3.;
  const ghl_error_codes_t expected = has_abundance
                                           ? ghl_error_nrpyleakage_medium_invalid
                                           : ghl_error_nrpyleakage_medium_unavailable;
  const ghl_neutrino_opacities sentinel = { { 1, 2 }, { 3, 4 }, { 5, 6 } };
  const ghl_neutrino_luminosities initial = { 7, 8, 9 };
  ghl_neutrino_opacities opacity = sentinel;
  ghl_neutrino_luminosities lum = initial;
  double R = 11.0, Q = 13.0;
  require(
        NRPyLeakage_compute_neutrino_opacities_with_config(
              &config, &medium, &eos, 1.e-5, 0.1, T, &tau, &opacity)
              == expected,
        "invalid coherent opacity");
  require(!memcmp(&opacity, &sentinel, sizeof opacity), "partial coherent opacity");
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
              &config, &medium, &eos, 1.e-5, 0.1, T, &tau, &opacity, &R, &Q)
              == expected,
        "invalid coherent source opacity");
  require(
        !memcmp(&opacity, &sentinel, sizeof opacity) && R == 11.0 && Q == 13.0,
        "partial coherent source output");
  require(
        NRPyLeakage_compute_neutrino_luminosities_with_config(
              &config, &medium, &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, 0.1, T, 1.,
              &tau, &lum)
              == expected,
        "invalid coherent luminosity opacity");
  require(!memcmp(&lum, &initial, sizeof lum), "partial coherent luminosity");
}

static void check_coherent_energy_overflow(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths tau = { 0 };
  const ghl_nrpyleakage_config config = { .coherent_scattering = true };
  const ghl_nrpyleakage_medium medium = { .use_coherent_scattering = true,
                                          .has_X_h = true,
                                          .has_Abar = true,
                                          .has_Zbar = true,
                                          .X_h = .05,
                                          .Abar = 1.e300,
                                          .Zbar = 0. };
  const double rho = 1.e-5;
  const double nh = rho * NRPyLeakage_units_geom_to_cgs_D / NRPyLeakage_amu * medium.X_h
                    / medium.Abar;
  const double coefficient = nh * NRPyLeakage_sigma_0 * medium.Abar * medium.Abar
                             / (24. * NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2);
  /*
   * At eta=0 the number ratio is below 17 and the energy ratio is above
   * 17. First overflow only during conversion, then during the energy
   * moment multiplication itself.
   */
  const double T = sqrt((DBL_MAX / 17. / NRPyLeakage_units_geom_to_cgs_L) / coefficient);
  const ghl_neutrino_opacities sentinel = { .nux = { 1., 2. } };
  const double floor = NRPyLeakage_units_geom_to_cgs_L * 1.e-15;
  ghl_neutrino_opacities opacity = sentinel;
  double R, Q;
  require(
        NRPyLeakage_compute_neutrino_opacities_with_config(
              &config, &medium, &eos, rho, .1, T, &tau, &opacity)
                    == ghl_error_nrpyleakage_nonfinite_output
              && opacity.nue[0] > 1. && opacity.nue[1] == floor,
        "geometrized coherent energy overflow was not floored");
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
              &config, &medium, &eos, rho, .1, T, &tau, &opacity, &R, &Q)
                    == ghl_error_nrpyleakage_nonfinite_output
              && opacity.nue[0] > 1. && opacity.nue[1] == floor && R == 0. && Q == 0.,
        "coherent opacity overflow affected matter sources");
  /*
   * F4/F2 and F5/F3 are about 12.94 and 20.81 at eta = 0.
   * At eta = 12 they are about 100 and 116. Use those separations
   * to test each flavor group with only energy overflowing, then both.
   */
  const double scales[] = { 17., 8., 108., 80. };
  const double saved_mue = test_mue;
  for(size_t i = 0; i < sizeof scales / sizeof scales[0]; ++i) {
    const double condition_T = sqrt((DBL_MAX / scales[i]) / coefficient);
    ghl_neutrino_optical_depths depth = { 0 };
    if(i >= 2) {
      depth.nue[0] = depth.anue[0] = 100.;
      test_mue = test_muhat + 12. * condition_T;
    }
    opacity = sentinel;
    require(
          NRPyLeakage_compute_neutrino_opacities_with_config(
                &config, &medium, &eos, rho, .1, condition_T, &depth, &opacity)
                      == ghl_error_nrpyleakage_medium_invalid
                && !memcmp(&opacity, &sentinel, sizeof opacity),
          "unrepresentable coherent moment published opacity");
  }
  test_mue = saved_mue;
}

static result evaluate(
      const ghl_nrpyleakage_config *config,
      const ghl_nrpyleakage_medium *medium,
      bool thick,
      double T) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths tau
        = thick ? (ghl_neutrino_optical_depths){ { 0.7, 1.1 },
                                                 { 0.9, 1.4 },
                                                 { 1.3, 1.6 } }
                : (ghl_neutrino_optical_depths){ 0 };
  result r = { 0 };
  require(
        NRPyLeakage_compute_neutrino_opacities_with_config(
              config, medium, &eos, 1.e-5, .1, T, &tau, &r.standalone)
              == ghl_success,
        "standalone opacity status");
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
              config, medium, &eos, 1.e-5, .1, T, &tau, &r.combined, &r.R, &r.Q)
              == ghl_success,
        "combined status");
  require(
        NRPyLeakage_compute_neutrino_luminosities_with_config(
              config, medium, &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, T, 1., &tau,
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
                 CHANNEL(scatter_protons),  CHANNEL(coherent_scattering) };
#undef CHANNEL
static void select_channel(ghl_nrpyleakage_config *config, size_t i, bool enabled) {
  *(bool *)((char *)config + channels[i].offset) = enabled;
}

static void check_defaults(double T, const double *reference) {
  const ghl_nrpyleakage_config config = NRPyLeakage_default_config();
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  for(int thick = 0; thick < 2; ++thick) {
    const result r = evaluate(&config, NULL, thick, T),
                 null_config = evaluate(NULL, NULL, thick, T);
    const ghl_neutrino_optical_depths tau
          = thick ? (ghl_neutrino_optical_depths){ { .7, 1.1 },
                                                   { .9, 1.4 },
                                                   { 1.3, 1.6 } }
                  : (ghl_neutrino_optical_depths){ 0 };
    result old = { 0 };
    require(
          NRPyLeakage_compute_neutrino_opacities(
                &eos, 1.e-5, .1, T, &tau, &old.standalone)
                == ghl_success,
          "historical opacity status");
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms(
                &eos, 1.e-5, .1, T, &tau, &old.combined, &old.R, &old.Q)
                == ghl_success,
          "historical source status");
    require(
          NRPyLeakage_compute_neutrino_luminosities(
                &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, T, 1., &tau, &old.lum)
                == ghl_success,
          "historical luminosity status");
    double a[17], b[17], c[17];
    flatten(&r, a);
    flatten(&old, b);
    flatten(&null_config, c);
    for(int j = 0; j < 17; ++j) {
      if(!(a[j] == b[j] && a[j] == c[j])) {
        ghl_error(
              "Default leakage output %d at T=%.17g MeV, thick=%d: "
              "explicit %.17g, legacy %.17g, null config %.17g\n",
              j, T, thick, a[j], b[j], c[j]);
      }
    }
    if(!thick && reference != NULL) {
      for(size_t j = 0; j < sizeof a / sizeof a[0]; ++j) {
        char quantity[96];
        snprintf(
              quantity, sizeof quantity, "Pre-switch leakage output %zu at T=%.17g MeV",
              j, T);
        close_value(a[j], reference[j], quantity);
      }
    }
  }
}

static void replay_defaults(const char *path) {
  if(path == NULL) {
    check_defaults(3., NULL);
    return;
  }
  FILE *file = fopen_with_check(path, "rb");
  const unsigned int endpoints = neutrino_fixture_endpoints(file, "GHLNRI01", 1);
  if(!endpoints) {
    ghl_error("Invalid leakage reference header in %s\n", path);
  }
  double T = 3., baseline_T = 0.;
  for(unsigned int i = 0; i < endpoints; ++i) {
    if((endpoints == 2 && !neutrino_fixture_read_double(file, &T)) || !isfinite(T)
       || T <= 0. || T == baseline_T) {
      ghl_error("Invalid leakage temperature in %s\n", path);
    }
    double reference[17];
    for(size_t j = 0; j < 17; ++j) {
      if(!neutrino_fixture_read_double(file, &reference[j]) || !isfinite(reference[j])) {
        ghl_error("Invalid leakage reference value %zu in %s\n", j + 1, path);
      }
    }
    check_defaults(T, reference);
    baseline_T = T;
  }
  if(fgetc(file) != EOF || ferror(file)) {
    ghl_error("Trailing data in %s\n", path);
  }
  fclose(file);
}

static void check_blocking_and_capture_controls(void) {
  const ghl_nrpyleakage_config scattering = { .scatter_neutrons = true };
  const ghl_nrpyleakage_config capture = { .beta_nue = true, .beta_anue = true };
  ghl_nrpyleakage_medium medium = { .disable_nucleon_blocking = true };
  const result free = evaluate(&scattering, &medium, false, 1.);
  const result blocked = evaluate(&scattering, NULL, false, 1.);
  require(
        free.standalone.nue[0] > blocked.standalone.nue[0],
        "free neutron target opacity");

  /* With q=0 and no blocking, opacity scales linearly in target fraction. */
  medium.disable_reaction_shift = true;
  const result full = evaluate(&capture, &medium, false, 1.);
  test_xn *= .5;
  const result half = evaluate(&capture, &medium, false, 1.);
  const result half_scattering = evaluate(&scattering, &medium, false, 1.);
  for(int k = 0; k < 2; ++k) {
    close_value(
          half.standalone.nue[k], .5 * full.standalone.nue[k], "free capture target");
    close_value(half.standalone.anue[k], full.standalone.anue[k], "fixed proton target");
    close_value(
          half_scattering.standalone.nue[k], .5 * free.standalone.nue[k],
          "free scattering target");
  }
  test_xp = 0.;
  const result endpoint = evaluate(&capture, &medium, false, 1.);
  require(
        endpoint.standalone.nue[0] > 0. && endpoint.standalone.anue[0] == 0.
              && endpoint.lum.anue > 0. && endpoint.lum.nue == 0.,
        "unshifted neutron endpoint");
  medium.disable_reaction_shift = false;
  const result shifted = evaluate(&capture, &medium, false, 1.);
  require(
        shifted.standalone.nue[0] == 0. && shifted.lum.anue == 0.,
        "shifted neutron endpoint");

  test_xn = 0.;
  test_xp = .2;
  medium.disable_reaction_shift = true;
  const result proton = evaluate(&capture, &medium, false, 1.);
  require(
        proton.standalone.anue[0] > 0. && proton.standalone.nue[0] == 0.
              && proton.lum.nue > 0. && proton.lum.anue == 0.,
        "unshifted proton endpoint");
  test_xp = 0.;
  const result empty = evaluate(&capture, &medium, false, 1.);
  require(empty.Q == 0. && empty.R == 0., "empty beta targets emit");
  test_xn = .7;
  test_xp = .2;
  test_muhat = 5.;
}

static void check_selections(void) {
  const ghl_nrpyleakage_config all = NRPyLeakage_default_config(), none = { 0 };
  const ghl_nrpyleakage_config electron = { .brems_nue_anue = true };
  const ghl_nrpyleakage_config heavy = { .brems_nux_anux = true };
  const result e = evaluate(&electron, NULL, false, 3.);
  const result h = evaluate(&heavy, NULL, false, 3.);
  require(
        e.lum.nue > 0. && e.lum.anue > 0. && e.lum.nux == 0. && h.lum.nue == 0.
              && h.lum.anue == 0. && h.lum.nux > 0.,
        "bremsstrahlung flavor selection");
  ghl_nrpyleakage_medium medium = { 0 };
  medium.use_coherent_scattering = medium.has_X_h = medium.has_Abar = medium.has_Zbar
        = true;
  medium.X_h = .05;
  medium.Abar = 56.;
  medium.Zbar = 26.;
  ghl_nrpyleakage_medium original_medium;
  memcpy(&original_medium, &medium, sizeof(medium));
  for(int state = 0; state < 2; ++state) {
    test_muhat = state ? -20. : 20.;
    double base[17], sum[17] = { 0 };
    result r = evaluate(&all, &medium, false, 3.);
    flatten(&r, base);
    for(int thick = 0; thick < 2; ++thick) {
      r = evaluate(&none, &medium, thick, 3.);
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
      r = evaluate(&one, &medium, false, 3.);
      flatten(&r, single);
      r = evaluate(&without, &medium, false, 3.);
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
      // Each selection must use the same opacity in luminosity suppression and
      // the combined source update, including channels with zero own opacity.
      (void)evaluate(&one, &medium, true, 3.);
      (void)evaluate(&without, &medium, true, 3.);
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
  const result off = evaluate(&config, &unavailable, false, 3.),
               legacy = evaluate(&all, NULL, false, 3.);
  double a[17], b[17];
  flatten(&off, a);
  flatten(&legacy, b);
  for(int j = 0; j < 17; ++j) {
    require(a[j] == b[j], "disabled coherent inputs were consumed");
  }
}

static void check_eos_errors(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths tau = { 0 };
  const ghl_nrpyleakage_config off = { 0 };
  result r = evaluate(NULL, NULL, false, 3.), before;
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
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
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
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths tau = { 0 };
  /*
   * Requesting recoil with active targets fails outside the table, or
   * when the build has no table. Disabled targets bypass either check.
   */
  const double T = NRPyLeakage_enable_nc_recoil_form_factors ? 60. : 3.;
  ghl_nrpyleakage_config recoil = NRPyLeakage_default_config();
  recoil.nc_recoil = true;
  const ghl_nrpyleakage_medium veto = { .disable_nc_recoil = true };
  const result vetoed = evaluate(&recoil, &veto, false, T);
  recoil.nc_recoil = false;
  const result off = evaluate(&recoil, &veto, false, T);
  double a[17], b[17];
  flatten(&vetoed, a);
  flatten(&off, b);
  require(!memcmp(a, b, sizeof a), "medium veto changed recoil-disabled leakage");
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
  const result legacy = evaluate(&config, NULL, true, 3.);
  config.nc_recoil = true;
  const result corrected = evaluate(&config, &(ghl_nrpyleakage_medium){ 0 }, true, 3.);
  require(
        corrected.standalone.nux[1] != legacy.standalone.nux[1],
        "in-domain recoil did not change free-nucleon opacity");
  require(
        corrected.lum.nux != legacy.lum.nux && corrected.Q != legacy.Q,
        "in-domain recoil did not change diffusion suppression");
  const result disabled = evaluate(&config, &veto, true, 3.);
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
/*
 * Interpose the scalar and grouped FD calls to inject failures and invalid
 * individual moments through the same downstream leakage paths.
 */
static bool trace_fd_calls, corrupt_positron_moment;
static unsigned fd_call, failed_fd_call;
static const double *fd_overrides;
static size_t fd_override_count;

static bool fd_override(double *moment) {
  if(fd_call <= fd_override_count && fd_overrides[fd_call - 1] != -INFINITY) {
    *moment = fd_overrides[fd_call - 1];
    return true;
  }
  return false;
}

ghl_error_codes_t
NRPyLeakage_Fermi_Dirac_integrals(int order, double eta, double *restrict moment) {
  if(trace_fd_calls) {
    if(++fd_call == failed_fd_call) {
      return ghl_error_invalid_fermi_dirac_integral_key;
    }
    if(fd_override(moment)) {
      return ghl_success;
    }
  }
  typedef ghl_error_codes_t (*evaluator)(int, double, double *);
  static evaluator evaluate_fd;
  if(evaluate_fd == NULL) {
    void *symbol = dlsym(RTLD_NEXT, "NRPyLeakage_Fermi_Dirac_integrals");
    memcpy(&evaluate_fd, &symbol, sizeof evaluate_fd);
    require(evaluate_fd != NULL, "resolve shared Fermi integral");
  }
  const ghl_error_codes_t error = evaluate_fd(order, eta, moment);
  if(error == ghl_success && corrupt_positron_moment && order == 3 && eta < 0.) {
    *moment = -(*moment);
  }
  return error;
}

ghl_error_codes_t
nrpyl_fermi_moments(double eta, nrpyl_fermi_integrals *restrict moments) {
  typedef ghl_error_codes_t (*evaluator)(double, nrpyl_fermi_integrals *);
  static evaluator evaluate_fd;
  if(evaluate_fd == NULL) {
    void *symbol = dlsym(RTLD_NEXT, "nrpyl_fermi_moments");
    memcpy(&evaluate_fd, &symbol, sizeof evaluate_fd);
    require(evaluate_fd != NULL, "resolve grouped Fermi integrals");
  }
  const ghl_error_codes_t error = evaluate_fd(eta, moments);
  if(error != ghl_success || !trace_fd_calls) {
    return error;
  }
  double *const values[] = { &moments->F2, &moments->F3, &moments->F4, &moments->F5 };
  for(size_t i = 0; i < sizeof values / sizeof values[0]; ++i) {
    if(++fd_call == failed_fd_call) {
      return ghl_error_invalid_fermi_dirac_integral_key;
    }
    fd_override(values[i]);
  }
  return ghl_success;
}

static ghl_error_codes_t
evaluate_configured_leakage(int evaluation, ghl_nrpyleakage_config selection, double T) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths tau = { 0 };
  ghl_neutrino_opacities opacities = { .nux = { 1., 2. } };
  const ghl_neutrino_opacities before = opacities;
  if(evaluation == 0) {
    const ghl_error_codes_t error = NRPyLeakage_compute_neutrino_opacities_with_config(
          &selection, NULL, &eos, 1.e-5, .1, T, &tau, &opacities);
    if(error != ghl_success) {
      require(
            !memcmp(&opacities, &before, sizeof before), "partially published opacity");
    }
    return error;
  }
  if(evaluation == 1) {
    ghl_neutrino_luminosities luminosities = { .nux = 3. };
    const ghl_neutrino_luminosities initial = luminosities;
    const ghl_error_codes_t error
          = NRPyLeakage_compute_neutrino_luminosities_with_config(
                &selection, NULL, &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, T, 1.,
                &tau, &luminosities);
    if(error != ghl_success) {
      require(
            !memcmp(&luminosities, &initial, sizeof initial),
            "partially published luminosity");
    }
    return error;
  }
  double R = 3., Q = 4.;
  ghl_nrpyleakage_pair_coefficients packet = { .eta_N = { 5. } };
  const ghl_nrpyleakage_pair_coefficients initial = packet;
  const ghl_error_codes_t error
        = NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &selection, NULL, &eos, 1.e-5, .1, T, &tau, &opacities, &R, &Q, &packet);
  if(error != ghl_success) {
    require(
          R == 3. && Q == 4. && !memcmp(&packet, &initial, sizeof packet)
                && !memcmp(&opacities, &before, sizeof before),
          "partially published pair material");
  }
  return error;
}

static void check_material_fd_failures(void) {
  /* Fail the first shifted moment after the four electron integrals and
   * three groups of four neutrino integrals. The full evaluator retries. */
  const ghl_nrpyleakage_composition state = { 2., 4., .6, .3 };
  const ghl_nrpyleakage_config capture = { .beta_nue = true };
  ghl_nrpyleakage_material_rates_v1 full, recovered;
  ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
        &capture, NULL, &state, 1.e-6, .3, 1., &full, NULL));
  fd_call = 0;
  failed_fd_call = 17;
  trace_fd_calls = true;
  ghl_abort_if_error(NRPyLeakage_compute_prepared_relaxation_rates_v1(
        &capture, NULL, &state, 1.e-6, .3, 1., &recovered, NULL));
  trace_fd_calls = false;
  require(
        fd_call > failed_fd_call
              && !memcmp(full.capture, recovered.capture, sizeof full.capture),
        "failed capture shortcut did not recover ordinary rates");

  const ghl_nrpyleakage_config pair_only = { .pair_nue_anue = true };
  const ghl_nrpyleakage_config selections[]
        = { pair_only, { .beta_nue = true, .beta_anue = true } };
  for(size_t i = 0; i < sizeof selections / sizeof selections[0]; ++i) {
    for(int evaluation = 0; evaluation < 3; ++evaluation) {
      trace_fd_calls = true;
      failed_fd_call = fd_call = 0;
      ghl_abort_if_error(evaluate_configured_leakage(evaluation, selections[i], 3.));
      const unsigned count = fd_call;
      require(count > 0, "material call did not evaluate Fermi integrals");
      for(failed_fd_call = 1; failed_fd_call <= count; ++failed_fd_call) {
        fd_call = 0;
        require(
              evaluate_configured_leakage(evaluation, selections[i], 3.)
                    == ghl_error_invalid_fermi_dirac_integral_key,
              "material call lost a Fermi integral failure");
      }
      trace_fd_calls = false;
    }
  }
  /* Legacy absorption and scattering share the grouped moments. */
  const ghl_nrpyleakage_legacy_thermo_state legacy_state
        = { .rho = 1.e-5, .T = 1., .Ye = .1, .X_n = .7, .X_p = .2 };
  const double eta[3] = { 0 };
  ghl_nrpyleakage_legacy_raw_rates raw;
  failed_fd_call = 1;
  fd_call = 0;
  trace_fd_calls = true;
  require(
        NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
              &legacy_state, eta, ghl_nrpyleakage_legacy_channel_nucleon_scattering,
              &raw)
              == ghl_error_nrpyleakage_nonfinite_output,
        "legacy grouped Fermi error");
  trace_fd_calls = false;
  failed_fd_call = 0;
  corrupt_positron_moment = true;
  require(
        evaluate_configured_leakage(2, pair_only, 3.)
              == ghl_error_nrpyleakage_pair_invalid,
        "negative pair emission accepted");
  corrupt_positron_moment = false;
}
static void check_extracted_fd_domains(void) {
  const ghl_nrpyleakage_config annihilation = { .pair_nue_anue = true };
  const ghl_nrpyleakage_config brems = { .brems_nue_anue = true };
  /*
   * Four scalar charged-lepton moments precede the grouped F2 through F5
   * for each electron neutrino flavor. Inject faults into the nue F2/F3.
   */
  const struct {
    unsigned call;
    double value;
  } faults[] = { { 5, -1. }, { 5, INFINITY }, { 6, -1. }, { 6, INFINITY }, { 6, 0. } };
  double overrides[6];
  for(size_t i = 0; i < sizeof overrides / sizeof overrides[0]; ++i) {
    overrides[i] = -INFINITY;
  }
  fd_overrides = overrides;
  fd_override_count = sizeof overrides / sizeof overrides[0];
  trace_fd_calls = true;
  failed_fd_call = 0;
  for(size_t i = 0; i < sizeof faults / sizeof faults[0]; ++i) {
    overrides[faults[i].call - 1] = faults[i].value;
    fd_call = 0;
    require(
          evaluate_configured_leakage(2, brems, 3.)
                == ghl_error_nrpyleakage_pair_invalid,
          "invalid unshifted Fermi moment accepted in pair packet");
    overrides[faults[i].call - 1] = -INFINITY;
  }
  /*
   * A malformed F4 sum can make pair energy negative with positive F3
   * number emission. The equilibrium-target checks cannot catch it.
   */
  overrides[0] = overrides[2] = -1.;
  fd_call = 0;
  require(
        evaluate_configured_leakage(2, annihilation, 3.)
              == ghl_error_nrpyleakage_pair_invalid,
        "negative pair energy accepted with positive pair number");
  overrides[0] = overrides[2] = -INFINITY;
  /*
   * The cold range path still rejects invalid moments from the FD
   * dependency. T^9 is subnormal here, regardless of those moments.
   */
  test_mue = test_muhat = 0.;
  const struct {
    unsigned call;
    double value;
  } cold_faults[]
        = { { 1, INFINITY }, { 1, 0. }, { 2, INFINITY }, { 2, 0. }, { 2, DBL_MIN } };
  for(size_t i = 0; i < sizeof cold_faults / sizeof cold_faults[0]; ++i) {
    const unsigned j = cold_faults[i].call - 1;
    overrides[j] = cold_faults[i].value;
    if(i == 4) {
      overrides[0] = DBL_MAX;
    }
    fd_call = 0;
    require(
          evaluate_configured_leakage(2, annihilation, 1.e-37)
                == ghl_error_nrpyleakage_pair_invalid,
          "cold pair extraction accepted an invalid FD mean");
    overrides[j] = -INFINITY;
  }
  trace_fd_calls = false;
  fd_override_count = 0;
  for(double T = 1.e32; T <= 1.e36; T *= 1.e4) {
    require(
          evaluate_configured_leakage(2, annihilation, T)
                == ghl_error_nrpyleakage_nonfinite_output,
          "unrepresentable LTE pair moment published material output");
  }
  test_mue = 2.;
  test_muhat = 5.;
}

static void check_pair_asymmetry_recovery(void) {
  const ghl_nrpyleakage_config config = { .pair_nue_anue = true };
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const double saved_mue = test_mue, saved_muhat = test_muhat;
  test_mue = test_muhat = 0.;

  /*
   * A loss of dynamic range in the positron F4/F3 diagnostic need not
   * invalidate the dimensional pair gain, which includes powers of T.
   */
  const double overrides[] = { -INFINITY, -INFINITY, 1.e154, 1.e-155 };
  trace_fd_calls = true;
  failed_fd_call = fd_call = 0;
  fd_overrides = overrides;
  fd_override_count = sizeof overrides / sizeof overrides[0];
  const double T = 1.e-6;
  ghl_nrpyleakage_material_rates_v1 rates;
  ghl_nrpyleakage_pair_coefficients packet;
  ghl_abort_if_error(NRPyLeakage_compute_material_rates_v1(
        &config, NULL, &eos, 1.e-5, .1, T, &rates, &packet));
  trace_fd_calls = false;
  fd_overrides = NULL;
  fd_override_count = 0;
  test_mue = saved_mue;
  test_muhat = saved_muhat;

  const int channel = ghl_nrpyleakage_pair_annihilation;
  require(
        !packet.has_log_annihilation && isnormal(packet.eta_N[channel])
              && packet.eta_N[channel] > 0. && isnormal(packet.eta_E[0][channel])
              && packet.eta_E[0][channel] > 0.,
        "unrepresentable energy asymmetry discarded the finite ordinary pair gain");
  require(
        packet.annihilation_vacuum.energy_asymmetry == 0.
              && packet.annihilation_vacuum.unblocking[0] == 0.
              && packet.annihilation_vacuum.unblocking[1] == 0.
              && packet.eta_E[0][channel] == packet.eta_E[1][channel],
        "unrepresentable energy asymmetry was published");
}

static void check_capture_energy_recovery(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_nrpyleakage_config capture = { .beta_nue = true };
  const ghl_nrpyleakage_medium medium = { .disable_reaction_shift = true };
  ghl_nrpyleakage_material_rates_v1 ordinary;
  ghl_abort_if_error(NRPyLeakage_compute_material_rates_v1(
        &capture, &medium, &eos, 1.e-5, .1, 3., &ordinary, NULL));
  require(
        ordinary.capture[0].eta_blocked.energy > 0.
              && ordinary.capture[0].kappa_absorption.energy > 0.,
        "Expected positive blocked energy emissivity and energy absorption opacity");

  /*
   * Inject rounding loss in the energy integral alone. The unshifted F5
   * supplies absorption; the F5 of the fourth group supplies emission.
   * The logarithmic path recomputes each from the EOS degeneracies.
   */
  const unsigned energy_moments[] = { 7, 19 };
  double overrides[21];
  for(size_t i = 0; i < sizeof overrides / sizeof overrides[0]; ++i) {
    overrides[i] = -INFINITY;
  }
  trace_fd_calls = true;
  failed_fd_call = 0;
  fd_overrides = overrides;
  fd_override_count = sizeof overrides / sizeof overrides[0];
  for(size_t i = 0; i < sizeof energy_moments / sizeof energy_moments[0]; ++i) {
    const unsigned index = energy_moments[i];
    overrides[index] = nextafter(0., 1.);
    fd_call = 0;
    ghl_nrpyleakage_material_rates_v1 recovered;
    ghl_abort_if_error(NRPyLeakage_compute_material_rates_v1(
          &capture, &medium, &eos, 1.e-5, .1, 3., &recovered, NULL));
    require(fd_call > index, "capture recovery did not evaluate its energy moment");
    close_value(
          recovered.capture[0].eta_blocked.energy,
          ordinary.capture[0].eta_blocked.energy, "recovered capture energy emissivity");
    close_value(
          recovered.capture[0].kappa_absorption.energy,
          ordinary.capture[0].kappa_absorption.energy,
          "recovered capture energy absorption");
    close_value(
          recovered.capture[0].eta_blocked.number,
          ordinary.capture[0].eta_blocked.number,
          "capture number emissivity after energy recovery");
    close_value(
          recovered.capture[0].kappa_absorption.number,
          ordinary.capture[0].kappa_absorption.number,
          "capture number absorption after energy recovery");
    overrides[index] = -INFINITY;
  }
  /*
   * If both evaluations lose the moment, check the range error and verify
   * that both outputs are unchanged.
   */
  overrides[19] = nextafter(0., 1.);
  overrides[20] = INFINITY;
  fd_call = 0;
  ghl_nrpyleakage_material_rates_v1 staged = ordinary;
  ghl_nrpyleakage_pair_coefficients packet = { .eta_N = { 7. } };
  const ghl_nrpyleakage_pair_coefficients initial_packet = packet;
  require(
        NRPyLeakage_compute_material_rates_v1(
              &capture, &medium, &eos, 1.e-5, .1, 3., &staged, &packet)
                    == ghl_error_nrpyleakage_nonfinite_output
              && !memcmp(&staged, &ordinary, sizeof staged)
              && !memcmp(&packet, &initial_packet, sizeof packet),
        "failed capture energy recovery published material outputs");
  require(fd_call > 20, "capture recovery did not evaluate the scalar Fermi integral");
  trace_fd_calls = false;
  fd_overrides = NULL;
  fd_override_count = 0;
}

static void check_invalid_material_moments(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_nrpyleakage_config scattering = { .scatter_neutrons = true };
  const ghl_nrpyleakage_config pairs = { .pair_nux_anux = true };
  const ghl_nrpyleakage_material_rates_v1 initial
        = { .heavy_thermal_emission = { 2., 3. } };
  const ghl_nrpyleakage_pair_coefficients initial_packet = { .eta_N = { 5. } };
  const struct {
    const ghl_nrpyleakage_config *config;
    unsigned moment;
    const char *failure;
  } cases[] = {
    { &scattering, 6, "negative neutrino F4 produced elastic opacity" },
    { &pairs, 3, "negative positron F3 produced heavy pair number emission" },
    { &pairs, 0, "negative electron F4 produced heavy pair energy emission" },
  };
  double overrides[7];
  for(size_t j = 0; j < sizeof overrides / sizeof overrides[0]; ++j) {
    overrides[j] = -INFINITY;
  }

  trace_fd_calls = true;
  failed_fd_call = 0;
  fd_overrides = overrides;
  fd_override_count = sizeof overrides / sizeof overrides[0];
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    const unsigned moment = cases[i].moment;
    overrides[moment] = -1000.;
    fd_call = 0;
    ghl_nrpyleakage_material_rates_v1 rates = initial;
    ghl_nrpyleakage_pair_coefficients packet = initial_packet;
    const ghl_error_codes_t error = NRPyLeakage_compute_material_rates_v1(
          cases[i].config, NULL, &eos, 1.e-5, .1, 3., &rates, &packet);
    if(error != ghl_error_nrpyleakage_nonfinite_output) {
      ghl_error(
            "%s, expected status %d, got %d\n", cases[i].failure,
            ghl_error_nrpyleakage_nonfinite_output, error);
    }
    require(
          !memcmp(&rates, &initial, sizeof rates)
                && !memcmp(&packet, &initial_packet, sizeof packet),
          "invalid material moments published partial outputs");
    overrides[moment] = -INFINITY;
  }
  trace_fd_calls = false;
  fd_overrides = NULL;
  fd_override_count = 0;
}

static void check_absorption_failure_public(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths thin = { 0 };
  const ghl_nrpyleakage_config config = { .beta_nue = true, .beta_anue = true };
  const ghl_nrpyleakage_medium medium = { .disable_reaction_shift = true };
  const ghl_neutrino_opacities sentinel = { .nux = { 1., 2. } };
  const double saved_xn = test_xn, saved_xp = test_xp;
  test_xn = test_xp = .2;
  test_mue = 0.;
  for(int sign = -1; sign <= 1; sign += 2) {
    test_muhat = -sign * 6.;
    double overrides[8] = { -INFINITY, -INFINITY, -INFINITY, -INFINITY,
                            -INFINITY, -INFINITY, -INFINITY, -INFINITY };
    const unsigned start = sign > 0 ? 0 : 4;
    fd_overrides = overrides;
    fd_override_count = sizeof overrides / sizeof overrides[0];
    trace_fd_calls = true;
    failed_fd_call = 0;
    ghl_neutrino_opacities opacity = sentinel;
    overrides[start + 2] = -1.; /* F4 in this flavor's group */
    fd_call = 0;
    require(
          NRPyLeakage_compute_neutrino_opacities_with_config(
                &config, &medium, &eos, 1.e-5, .1, 1., &thin, &opacity)
                      == ghl_error_nrpyleakage_blocking
                && !memcmp(&opacity, &sentinel, sizeof opacity),
          "capture failure published public opacity");
    trace_fd_calls = false;
    fd_override_count = 0;
  }
  test_xn = saved_xn;
  test_xp = saved_xp;
  test_mue = 2.;
  test_muhat = 5.;
}

#endif

static void check_leakage_input_domains(void) {
  const ghl_eos_parameters tabulated = { .eos_type = ghl_eos_tabulated };
  const ghl_eos_parameters hybrid = { .eos_type = ghl_eos_hybrid };
  const ghl_eos_parameters *const invalid_eos[] = { NULL, &hybrid, &tabulated };
  const ghl_neutrino_optical_depths thin = { 0 };
  const ghl_neutrino_opacities initial_opacity = { .nux = { 1., 2. } };
  const ghl_neutrino_luminosities initial_luminosity = { 3., 4., 5. };
  const ghl_nrpyleakage_pair_coefficients initial_pair = { .n_eq = { 6., 7. } };
  for(size_t i = 0; i < sizeof invalid_eos / sizeof *invalid_eos; ++i) {
    const ghl_eos_parameters *eos = invalid_eos[i];
    ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T
          = eos == &tabulated ? NULL : chemistry;
    ghl_neutrino_opacities opacity = initial_opacity;
    ghl_neutrino_luminosities luminosity = initial_luminosity;
    ghl_nrpyleakage_pair_coefficients pair;
    memcpy(&pair, &initial_pair, sizeof pair);
    double R = 8., Q = 9.;
    require(
          NRPyLeakage_compute_neutrino_opacities_with_config(
                NULL, NULL, eos, 1.e-5, .1, 3., &thin, &opacity)
                      == ghl_error_invalid_eos_type
                && NRPyLeakage_compute_neutrino_luminosities_with_config(
                         NULL, NULL, eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, 3., 1.,
                         &thin, &luminosity)
                         == ghl_error_invalid_eos_type
                && NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
                         NULL, NULL, eos, 1.e-5, .1, 3., &thin, &opacity, &R, &Q)
                         == ghl_error_invalid_eos_type,
          "configurable leakage accepted an invalid EOS");
    if(eos != NULL) {
      require(
            NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                  NULL, NULL, eos, 1.e-5, .1, 3., &thin, &opacity, &R, &Q, &pair)
                  == ghl_error_invalid_eos_type,
            "pair extraction accepted an invalid EOS");
    }
    require(
          R == 8. && Q == 9. && !memcmp(&opacity, &initial_opacity, sizeof opacity)
                && !memcmp(&luminosity, &initial_luminosity, sizeof luminosity)
                && !memcmp(&pair, &initial_pair, sizeof pair),
          "an invalid EOS changed a leakage output");
  }
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = chemistry;

  const double invalid_depths[] = { -.5, -INFINITY, INFINITY, NAN };
  for(size_t i = 0; i < sizeof invalid_depths / sizeof *invalid_depths; ++i) {
    ghl_neutrino_optical_depths tau = thin;
    double *moments[] = { tau.nue, tau.anue, tau.nux };
    for(int species = 0; species < 3; ++species) {
      for(int moment = 0; moment < 2; ++moment) {
        moments[species][moment] = invalid_depths[i];
        ghl_neutrino_opacities opacity = initial_opacity;
        ghl_nrpyleakage_pair_coefficients pair;
        memcpy(&pair, &initial_pair, sizeof pair);
        double R = 8., Q = 9.;
        require(
              NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                    NULL, NULL, &tabulated, 1.e-5, .1, 3., &tau, &opacity, &R, &Q, &pair)
                          == ghl_error_nrpyleakage_pair_invalid
                    && R == 8. && Q == 9.
                    && !memcmp(&opacity, &initial_opacity, sizeof opacity)
                    && !memcmp(&pair, &initial_pair, sizeof pair),
              "invalid optical depth changed a pair extraction output");
        moments[species][moment] = 0.;
      }
    }
  }
}

static void check_dilute_leakage(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths thick
        = { { 100., 100. }, { 100., 100. }, { 100., 100. } },
        thin = { 0 };
  const ghl_nrpyleakage_config scatter = { .scatter_neutrons = true },
                               pair = { .pair_nue_anue = true };
  const double rho = 4.44e6 / NRPyLeakage_units_geom_to_cgs_D, T = .01;
  const double scale = nrpyl_free_neutron_strength(test_xn)
                       * nrpyl_nucleon_opacity_scale(T, 4.44e6)
                       * NRPyLeakage_units_geom_to_cgs_L;
  const double saved_mue = test_mue, saved_muhat = test_muhat;
  test_muhat = 0.;
  for(int sign = -1; sign <= 1; sign += 2) {
    ghl_neutrino_opacities single, combined;
    double R, Q;
    for(int i = 0; i < 2; ++i) {
      test_mue = sign * T * (i ? 760. : 715.);
      ghl_abort_if_error(NRPyLeakage_compute_neutrino_opacities_with_config(
            &scatter, NULL, &eos, rho, .4, T, &thick, &single));
      ghl_abort_if_error(
            NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
                  &scatter, NULL, &eos, rho, .4, T, &thick, &combined, &R, &Q));
      for(int m = 0; m < 2; ++m) {
        const double expected = scale * (m ? 20. : 12.);
        close_value(
              sign > 0 ? single.anue[m] : single.nue[m], expected, "dilute opacity");
        close_value(
              sign > 0 ? combined.anue[m] : combined.nue[m], expected,
              "combined dilute opacity");
      }
    }
    ghl_nrpyleakage_pair_coefficients packet;
    test_mue = sign * 7100.;
    ghl_abort_if_error(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                &pair, NULL, &eos, rho, .4, 10., &thin, &combined, &R, &Q, &packet));
    require(Q < 0., "lost dilute pair cooling");
    close_value(
          Q,
          -2. * NRPyLeakage_units_cgs_to_geom_Q
                * packet.eta_E[0][ghl_nrpyleakage_pair_annihilation],
          "dilute pair cooling");
  }
  test_mue = saved_mue;
  test_muhat = saved_muhat;
}

static void check_pair_extraction_selection(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths thin = { 0 };
  const ghl_nrpyleakage_medium medium = { 0 };
  const int ann = ghl_nrpyleakage_pair_annihilation;
  const int plasmon = ghl_nrpyleakage_pair_plasmon;
  const int brems = ghl_nrpyleakage_pair_bremsstrahlung;
  const ghl_nrpyleakage_config selections[]
        = { { 0 },
            { .pair_nue_anue = true },
            { .plasmon_nue_anue = true },
            { .brems_nue_anue = true },
            { .plasmon_nue_anue = true, .brems_nue_anue = true } };
  for(size_t i = 0; i < sizeof selections / sizeof selections[0]; ++i) {
    const ghl_nrpyleakage_config *config = &selections[i];
    ghl_nrpyleakage_pair_coefficients packet;
    ghl_neutrino_opacities opacity, ordinary, transport;
    double R, Q, ordinary_R, ordinary_Q;
    ghl_abort_if_error(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                config, &medium, &eos, 1.e-5, .1, 3., &thin, &opacity, &R, &Q, &packet));
    ghl_abort_if_error(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
                config, &medium, &eos, 1.e-5, .1, 3., &thin, &ordinary, &ordinary_R,
                &ordinary_Q));
    require(
          !memcmp(&opacity, &ordinary, sizeof opacity) && R == ordinary_R
                && Q == ordinary_Q,
          "pair extraction changed the legacy contribution");
    const bool enabled[]
          = { config->pair_nue_anue, config->plasmon_nue_anue, config->brems_nue_anue };
    for(int c = 0; c < ghl_nrpyleakage_pair_process_count; ++c) {
      require(
            enabled[c] ? packet.eta_N[c] > 0. && packet.eta_E[0][c] > 0.
                               && packet.eta_E[1][c] > 0.
                       : packet.eta_N[c] == 0. && packet.eta_E[0][c] == 0.
                               && packet.eta_E[1][c] == 0.,
            "extracted pair process selection");
    }
    ghl_nrpyleakage_pair_sources source;
    const ghl_nrpyleakage_pair_radiation lte
          = { .n = { packet.n_eq[0], packet.n_eq[1] },
              .J = { packet.J_eq[0], packet.J_eq[1] } };
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
          &packet, &lte, &opacity, &source, &transport));
    require(
          source.number_source == packet.eta_N[ann], "reciprocal number balance at LTE");
    for(int j = 0; j < 2; ++j) {
      require(
            source.energy_source[j] == packet.eta_E[j][ann],
            "reciprocal energy balance at LTE");
      close_value(
            source.extinction[j],
            (packet.eta_E[j][plasmon] + packet.eta_E[j][brems]) / packet.J_eq[j],
            "extracted pair partner extinction");
    }
  }

  /*
   * Strong degeneracy drives one equilibrium population below binary64
   * range. Free bremsstrahlung remains positive at either gap sign.
   */
  const ghl_nrpyleakage_config brems_only = { .brems_nue_anue = true };
  const ghl_neutrino_optical_depths thick
        = { { 100., 100. }, { 100., 100. }, { 0., 0. } };
  const ghl_neutrino_opacities sentinel = { .nux = { 1., 2. } };
  const ghl_nrpyleakage_pair_coefficients initial = { .n_eq = { 5., 6. } };
  for(int sign = -1; sign <= 1; sign += 2) {
    /* A rounded fugacity need not imply an empty dimensional population. */
    const double gaps[] = { 745., 760., 795. };
    for(size_t i = 0; i < sizeof gaps / sizeof gaps[0]; ++i) {
      test_mue = test_muhat + sign * gaps[i];
      ghl_neutrino_opacities kappa;
      ghl_nrpyleakage_pair_coefficients recovered;
      double R, Q;
      ghl_abort_if_error(
            NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                  &brems_only, NULL, &eos, 1.e-5, .1, 1., &thick, &kappa, &R, &Q,
                  &recovered));
      const int dilute = sign > 0;
      const double n = exp(log(8. * M_PI / NRPyLeakage_hc3) - gaps[i]);
      const double J = exp(log(24. * M_PI / NRPyLeakage_hc3) - gaps[i]);
      close_value(recovered.n_eq[dilute], n, "dilute pair number density");
      close_value(recovered.J_eq[dilute], J, "dilute pair energy density");
    }
    /* With T=.01 MeV the energy density rounds to zero first. */
    test_mue = test_muhat + sign * 8.;
    ghl_neutrino_opacities k;
    ghl_nrpyleakage_pair_coefficients empty;
    double r, q;
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                &brems_only, NULL, &eos, 1.e-5, .1, .01, &thick, &k, &r, &q, &empty)
                == ghl_error_nrpyleakage_pair_invalid,
          "empty pair energy accepted");
    test_mue = sign * 850.;
    ghl_neutrino_opacities opacity = sentinel;
    ghl_nrpyleakage_pair_coefficients packet = initial;
    double R = 3., Q = 4.;
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                &brems_only, NULL, &eos, 1.e-5, .1, 1., &thick, &opacity, &R, &Q,
                &packet)
                      == ghl_error_nrpyleakage_pair_invalid
                && R == 3. && Q == 4. && !memcmp(&opacity, &sentinel, sizeof opacity)
                && !memcmp(&packet, &initial, sizeof packet),
          "underflowed equilibrium target published pair outputs");
  }
  /* An inactive packet can carry the same zero equilibrium targets. */
  ghl_neutrino_opacities opacity;
  ghl_nrpyleakage_pair_coefficients packet;
  double R, Q;
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &selections[0], NULL, &eos, 1.e-5, .1, 1., &thick, &opacity, &R, &Q,
              &packet));
  require(
        packet.n_eq[1] == 0. && packet.J_eq[1] == 0. && R == 0. && Q == 0.,
        "inactive extraction rejected empty equilibrium flavor");

  /*
   * Only the electron neutrino is thermalized here. Its vacancy odds can
   * overflow even though both packet equilibrium densities are finite.
   */
  const ghl_neutrino_optical_depths one_thick
        = { { 100., 100. }, { 0., 0. }, { 0., 0. } };
  test_mue = 5.;
  test_muhat = -800.;
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &selections[1], NULL, &eos, 1.e-5, .1, 1., &one_thick, &opacity, &R, &Q,
              &packet));
  require(
        packet.n_eq[0] > 0. && packet.n_eq[1] > 0. && packet.eta_N[ann] < DBL_MIN
              && packet.annihilation_vacuum.unblocking[0] == 0.
              && packet.annihilation_vacuum.unblocking[1] == 0.
              && packet.has_log_annihilation
              && packet.log_annihilation_odds[0] > log(DBL_MAX)
              && packet.annihilation_vacuum.energy_asymmetry > 0.,
        "large equilibrium odds lost the logarithmic vacancy or split");

  /*
   * T^8 underflows before T^3 and T^4. The explicit packet must carry
   * genuine zero rates rather than the legacy cgs energy floor.
   */
  test_mue = test_muhat = 0.;
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &selections[1], NULL, &eos, 1.e-5, .1, 1.e-50, &thin, &opacity, &R, &Q,
              &packet));
  require(
        packet.eta_N[ann] == 0. && packet.eta_E[0][ann] == 0.
              && packet.eta_E[1][ann] == 0. && packet.n_eq[0] > 0. && packet.J_eq[0] > 0.
              && Q < 0.,
        "explicit underflow changed the legacy cooling floor");
  test_muhat = 5.;
  test_mue = 2.;
}

static void check_extreme_pair_extraction(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_nrpyleakage_config config = { .pair_nue_anue = true };
  const ghl_nrpyleakage_pair_radiation empty = { 0 };
  const int ann = ghl_nrpyleakage_pair_annihilation;
  /*
   * Independent complete FD integrals at T=0.01 MeV. Expected energy is
   * the mean per member before the opposite vacuum energy shifts.
   */
  const struct {
    double eta, number, energy, equilibrium_eta;
  } cases[] = {
    { 5., 2.68897966425577e13, 1.311909523098346e12, 805. },
    { 5., 2.68897966425577e13, 1.311909523098346e12, 714.5 },
    { 700., 8.121672679155898e-281, 2.29037276731451e-280, 0. },
    { 750., 2.064296261215506e-302, 6.234319587612038e-302, 0. },
    { -750., 2.064296261215506e-302, 6.234319587612038e-302, 0. },
    { 786., 0x0.000000011d691p-1022, 0x0.00000003870ecp-1022, 0. },
  };
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    test_mue = .01 * cases[i].eta;
    test_muhat = test_mue - .01 * cases[i].equilibrium_eta;
    const ghl_neutrino_optical_depths tau
          = { .nue = { cases[i].equilibrium_eta > 0. ? 100. : 0.,
                       cases[i].equilibrium_eta > 0. ? 100. : 0. } };
    ghl_nrpyleakage_pair_coefficients packet;
    ghl_neutrino_opacities opacity, transport;
    ghl_nrpyleakage_pair_sources source;
    double R, Q;
    ghl_abort_if_error(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                &config, NULL, &eos, 1.e-12, .1, .01, &tau, &opacity, &R, &Q, &packet));
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
          &packet, &empty, &opacity, &source, &transport));
    /*
     * The inherited FD fits have finite error at eta=5, independently
     * of the roundoff in the representation.
     */
    const double tol = cases[i].equilibrium_eta > 0. ? 3.e-4 : 1.e-6;
    const double ulp = nextafter(0., 1.);
    const double mean_energy = .5 * (source.energy_source[0] + source.energy_source[1]);
    if(!(fabs(source.number_source - cases[i].number) <= fmax(tol * cases[i].number, ulp)
         && fabs(mean_energy - cases[i].energy) <= fmax(tol * cases[i].energy, ulp))) {
      ghl_error(
            "Extreme pair case %zu: N=%.17g, Q_nue=%.17g, Q_anue=%.17g\n", i,
            source.number_source, source.energy_source[0], source.energy_source[1]);
    }
    require(
          (source.energy_source[0] > source.energy_source[1]) == (cases[i].eta > 0.)
                && source.extinction[0] == 0. && source.extinction[1] == 0.
                && !memcmp(&opacity, &transport, sizeof opacity),
          "extreme vacuum split or extinction");
    if(cases[i].equilibrium_eta > 0.) {
      const double exact_split = .073728995140989666;
      require(
            fabs(source.energy_source[0] / cases[i].energy - (1. + exact_split)) < tol
                  && fabs(source.energy_source[1] / cases[i].energy - (1. - exact_split))
                           < tol,
            "extreme vacuum member energies disagree with the independent FD split");
    }
    const ghl_nrpyleakage_pair_radiation lte
          = { .n = { packet.n_eq[0], packet.n_eq[1] },
              .J = { packet.J_eq[0], packet.J_eq[1] } };
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
          &packet, &lte, &opacity, &source, &transport));
    close_value(source.number_source, packet.eta_N[ann], "extreme pair number at LTE");
    close_value(
          source.energy_source[0], packet.eta_E[0][ann], "extreme pair energy at LTE");
    close_value(
          source.energy_source[1], packet.eta_E[1][ann],
          "extreme partner energy at LTE");
  }
  /*
   * Above the dilute charged-lepton cutoff the complete source is zero
   * even in vacuum. The raw legacy spectral intermediates are invalid.
   */
  test_mue = 200.;
  const ghl_neutrino_optical_depths thin = { 0 };
  ghl_nrpyleakage_pair_coefficients packet;
  ghl_neutrino_opacities opacity, transport;
  ghl_nrpyleakage_pair_sources source;
  double R, Q;
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, 1.e-12, .1, .01, &thin, &opacity, &R, &Q, &packet));
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &empty, &opacity, &source, &transport));
  require(
        source.number_source == 0. && source.energy_source[0] == 0.
              && source.energy_source[1] == 0.,
        "genuinely unrepresentable vacuum pair source");

  /*
   * The rounded number vanishes first. The member energies remain two
   * and one binary64 subnormal units, respectively.
   */
  test_mue = 8.01;
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, 1.e-12, .1, .01, &thin, &opacity, &R, &Q, &packet));
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &empty, &opacity, &source, &transport));
  require(
        source.number_source == 0. && source.energy_source[0] == 2. * nextafter(0., 1.)
              && source.energy_source[1] == nextafter(0., 1.),
        "energy-only subnormal pair emission");

  test_mue = test_muhat = 0.;
  const ghl_nrpyleakage_medium defaults = { 0 };
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, &defaults, &eos, 1.e-12, .1, 1.e-37, &thin, &opacity, &R, &Q,
              &packet));
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &empty, &opacity, &source, &transport));
  require(
        packet.has_log_annihilation
              && fabs(source.number_source / 7.384801425432e-267 - 1.) < 1.e-11
              && fabs(source.energy_source[0] / 3.032025595456e-303 - 1.) < 1.e-11
              && source.energy_source[0] == source.energy_source[1],
        "cold temperature power recovery");

  test_mue = .05;
  test_muhat = -8.;
  const ghl_neutrino_optical_depths one_thick = { .nue = { 100., 100. } };
  const ghl_nrpyleakage_medium veto
        = { .disable_pair_vacancy = true, .disable_pair_energy_asymmetry = true };
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, &veto, &eos, 1.e-12, .1, .01, &one_thick, &opacity, &R, &Q,
              &packet));
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &empty, &opacity, &source, &transport));
  require(
        source.number_source == packet.eta_N[ann]
              && source.energy_source[0] == packet.eta_E[0][ann]
              && source.energy_source[0] == source.energy_source[1],
        "extreme forward correction vetoes");

  /*
   * Independent extended-precision plasmon rate at T=3 MeV, eta_e=750
   * and eta_nue=805. Both moments are representable binary64 subnormals.
   */
  const ghl_nrpyleakage_config plasmon = { .plasmon_nue_anue = true };
  test_mue = 2250.;
  test_muhat = -165.;
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &plasmon, NULL, &eos, 1.e-12, .1, 3., &one_thick, &opacity, &R, &Q,
              &packet));
  require(
        fabs(packet.eta_N[ghl_nrpyleakage_pair_plasmon] - 0x0.00001cecf9c13p-1022)
                    <= nextafter(0., 1.)
              && fabs(packet.eta_E[0][ghl_nrpyleakage_pair_plasmon]
                      - 0x0.00073f5678d2p-1022)
                       <= nextafter(0., 1.),
        "representable plasmon coefficients lost at large equilibrium degeneracy");
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &empty, &opacity, &source, &transport));
  require(
        source.number_source == packet.eta_N[ghl_nrpyleakage_pair_plasmon]
              && source.energy_source[0] == packet.eta_E[0][ghl_nrpyleakage_pair_plasmon]
              && source.energy_source[0] == source.energy_source[1]
              && source.extinction[0] == 0. && source.extinction[1] == 0.,
        "subnormal plasmon vacuum source");
  const ghl_nrpyleakage_pair_radiation plasmon_lte
        = { .n = { packet.n_eq[0], packet.n_eq[1] },
            .J = { packet.J_eq[0], packet.J_eq[1] } };
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &plasmon_lte, &opacity, &source, &transport));
  require(
        source.number_source == 0. && source.energy_source[0] == 0.
              && source.energy_source[1] == 0.,
        "subnormal plasmon source fails LTE cancellation");

  /*
   * The plasma Boltzmann factor alone can be subnormal while both
   * final coefficients are normal. At still higher degeneracy both
   * complete rates round to zero.
   */
  const struct {
    double T, mue, eta_nue, number, energy;
  } plasmon_range[] = {
    { 1., 12760., 0., 0x1.09696b648222bp-859, 0x1.709e8e16390ccp-851 },
    { 1., 400000., 0., 0., 0. },
    { 1.e-38, 0., 0., 0x1.7c9182192b2edp-932, 0x0.000000001454p-1022 },
    /* T^8 is subnormal, but the final number rate is normal. */
    { 1.e-39, 0., 0., 0x1.feca4db853acdp-959, 0. },
    /* A cold numerator can underflow after just half the blocking. */
    { 1.e-37, 0., 805., 0., 0. },
    /* A subnormal square-root vacancy leaves a representable energy rate. */
    { 1.e34, 0., 1450., 0., 0x1.ed5e3102cd13bp-996 },
  };
  const int plasma = ghl_nrpyleakage_pair_plasmon;
  for(size_t i = 0; i < sizeof plasmon_range / sizeof plasmon_range[0]; ++i) {
    test_mue = plasmon_range[i].mue;
    test_muhat = test_mue - plasmon_range[i].T * plasmon_range[i].eta_nue;
    const ghl_neutrino_optical_depths *tau
          = plasmon_range[i].eta_nue > 0. ? &one_thick : &thin;
    ghl_abort_if_error(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                &plasmon, NULL, &eos, 1.e-12, .1, plasmon_range[i].T, tau, &opacity, &R,
                &Q, &packet));
    const double number = plasmon_range[i].number, energy = plasmon_range[i].energy;
    require(
          fabs(packet.eta_N[plasma] - number) <= fmax(nextafter(0., 1.), 1.e-11 * number)
                && fabs(packet.eta_E[0][plasma] - energy)
                         <= fmax(nextafter(0., 1.), 1.e-11 * energy),
          "plasmon range fallback disagrees with its independent moments");
  }

  /*
   * Check output preservation when the energy emissivity overflows, first
   * with a finite number emissivity and then with both moments overflowing.
   */
  test_muhat = 0.;
  const ghl_neutrino_opacities saved_opacity = opacity;
  const ghl_nrpyleakage_pair_coefficients saved_packet = packet;
  const double saved_R = R, saved_Q = Q;
  for(double T = 1.e33; T <= 1.e37; T *= 1.e4) {
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                &plasmon, NULL, &eos, 1.e-12, .1, T, &thin, &opacity, &R, &Q, &packet)
                      == ghl_error_nrpyleakage_nonfinite_output
                && !memcmp(&packet, &saved_packet, sizeof packet)
                && !memcmp(&opacity, &saved_opacity, sizeof opacity) && R == saved_R
                && Q == saved_Q,
          "overflowing plasmon coefficient published material outputs");
  }

  const ghl_nrpyleakage_config brems = { .brems_nue_anue = true };
  test_mue = test_muhat = 0.;
  const ghl_neutrino_optical_depths vacuum = { 0 };
  ghl_neutrino_opacities legacy_opacity;
  double legacy_R, legacy_Q;
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
              &brems, NULL, &eos, 5.e104, .2, 1.e10, &vacuum, &legacy_opacity, &legacy_R,
              &legacy_Q));
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &brems, NULL, &eos, 5.e104, .2, 1.e10, &vacuum, &opacity, &R, &Q,
              &packet));
  require(
        packet.eta_E[0][ghl_nrpyleakage_pair_bremsstrahlung] > 5.e307 && R == legacy_R
              && Q == legacy_Q && !memcmp(&opacity, &legacy_opacity, sizeof opacity),
        "bremsstrahlung packet recovery changed legacy outputs");
  const ghl_nrpyleakage_pair_coefficients recovered_packet = packet;
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &brems, NULL, &eos, 1.e140, .2, 1.e10, &vacuum, &opacity, &R, &Q, &packet)
                    == ghl_error_nrpyleakage_nonfinite_output
              && !memcmp(&packet, &recovered_packet, sizeof packet)
              && !memcmp(&opacity, &legacy_opacity, sizeof opacity) && R == legacy_R
              && Q == legacy_Q,
        "overflowing bremsstrahlung packet published outputs");

  test_muhat = 5.;
  test_mue = 2.;
}

static void check_pair_vacuum(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths tau = { { 100., 100. }, { 100., 100. }, { 0., 0. } };
  const ghl_nrpyleakage_config config = { .pair_nue_anue = true };
  ghl_nrpyleakage_pair_coefficients coefficients;
  ghl_neutrino_opacities opacities, transport;
  ghl_nrpyleakage_pair_sources source;
  double R, Q;
  test_mue = 129.02038288015768;
  test_muhat = 90.01707842225255;
  for(int missing = 0; missing < 6; ++missing) {
    require(
          NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
                &config, NULL, missing == 0 ? NULL : &eos, 1.e-5, .1, 10.,
                missing == 1 ? NULL : &tau, missing == 2 ? NULL : &opacities,
                missing == 3 ? NULL : &R, missing == 4 ? NULL : &Q,
                missing == 5 ? NULL : &coefficients)
                == ghl_error_nrpyleakage_pair_invalid,
          "coefficient extraction accepted missing input or output");
  }
  ghl_nrpyleakage_medium selected
        = { .disable_pair_vacancy = true, .disable_pair_energy_asymmetry = true };
  ghl_abort_if_error(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, &selected, &eos, 1.e-5, .1, 10., &tau, &opacities, &R, &Q,
              &coefficients));
  require(
        coefficients.annihilation_vacuum.unblocking[0] == 0.
              && coefficients.annihilation_vacuum.unblocking[1] == 0.
              && coefficients.annihilation_vacuum.energy_asymmetry == 0.,
        "forward pair vetoes");
  const ghl_error_codes_t status
        = NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, 1.e-5, .1, 10., &tau, &opacities, &R, &Q,
              &coefficients);
  const ghl_nrpyleakage_pair_coefficients saved = coefficients;
  selected = (ghl_nrpyleakage_medium){ .pair_inverse = ~0u };
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, &selected, &eos, 1.e-5, .1, 10., &tau, &opacities, &R, &Q,
              &coefficients)
                    == ghl_error_nrpyleakage_pair_invalid
              && !memcmp(&coefficients, &saved, sizeof saved),
        "invalid extracted inverse mask");
  test_mue = 2.0;
  test_muhat = 5.0;
  require(status == ghl_success, "dense pair packet");
  ghl_nrpyleakage_pair_radiation radiation = { 0 };
  require(
        NRPyLeakage_compute_pair_sources(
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
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
                    == ghl_success
              && source.number_source < vacuum
              && source.number_source > coefficients.eta_N[0],
        "single occupied member retains its own blocking");
  radiation.n[1] = coefficients.n_eq[1];
  radiation.J[1] = coefficients.J_eq[1];
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
                    == ghl_success
              && source.number_source == coefficients.eta_N[0]
              && source.energy_source[0] == coefficients.eta_E[0][0]
              && source.energy_source[1] == coefficients.eta_E[1][0],
        "annihilation emits forward number and energy at LTE");
}
#endif

#ifndef GHL_DISABLE_HDF5
static double check_cold_pair_state(double T, double number, double energy) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  const ghl_neutrino_optical_depths tau = { 0 };
  const ghl_nrpyleakage_config config = { .pair_nue_anue = true };
  const ghl_nrpyleakage_pair_radiation radiation
        = { .n = { number, number }, .J = { energy, energy } };
  ghl_nrpyleakage_pair_coefficients coefficients;
  ghl_neutrino_opacities opacities, transport;
  ghl_nrpyleakage_pair_sources source;
  double R, Q;
  test_mue = test_muhat = 0.0;
  const ghl_error_codes_t status
        = NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, 1.e-5, .1, T, &tau, &opacities, &R, &Q,
              &coefficients);
  test_mue = 2.0;
  test_muhat = 5.0;
  require(status == ghl_success, "cold pair packet");
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
              == ghl_success,
        "cold pair source");
  for(int s = 0; s < 2; ++s) {
    require(
          source.extinction[s] == 0.0 && source.energy_source[s] > 0.0,
          "cold annihilation emits energy with zero inverse extinction");
  }

  /* The trapped state still yields forward annihilation emissivity. */
  const ghl_neutrino_optical_depths trapped
        = { { 100., 100. }, { 100., 100. }, { 0., 0. } };
  test_mue = -2.;
  test_muhat = 4.;
  require(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
              &config, NULL, &eos, 1.e-5, .1, T, &trapped, &opacities, &R, &Q,
              &coefficients)
              == ghl_success,
        "trapped cold pair packet");
  test_mue = 2.;
  test_muhat = 5.;
  require(coefficients.eta_N[0] > 0., "trapped cold pair has forward number emissivity");
  return source.number_source;
}

static void check_cold_pair_reference(const char *path) {
  if(path == NULL) {
    (void)check_cold_pair_state(2., 1.e31, 7.e32);
    return;
  }
  FILE *file = fopen_with_check(path, "rb");
  const unsigned int endpoints = neutrino_fixture_endpoints(file, "GHLGPR01", 1);
  if(!endpoints) {
    ghl_error("Invalid cold pair reference %s\n", path);
  }
  double T = 2., baseline_T = 0., baseline_number = 0., baseline_loss = 0.;
  for(unsigned int i = 0; i < endpoints; ++i) {
    double number, energy, width, loss;
    if((endpoints == 2 && !neutrino_fixture_read_double(file, &T))
       || !neutrino_fixture_read_double(file, &number)
       || !neutrino_fixture_read_double(file, &energy)
       || !neutrino_fixture_read_double(file, &width)
       || !neutrino_fixture_read_double(file, &loss)
       || !(isfinite(T) && T > 0. && isfinite(number) && number > 0. && isfinite(energy)
            && energy > 0. && isfinite(width) && width >= 1. && isfinite(loss)
            && loss > 0.)) {
      ghl_error("Invalid cold pair endpoint in %s\n", path);
      return;
    }
    const double net_number = check_cold_pair_state(T, number, energy);
    if(i == 0) {
      baseline_T = T;
      baseline_number = net_number;
      baseline_loss = loss;
    }
    else {
      require(
            T != baseline_T && baseline_number != 0.,
            "cold pair temperature perturbation");
      const double ratio = T / baseline_T;
      close_value(
            net_number, baseline_number * pow(ratio, 8), "cold pair number response");
      close_value(
            loss, baseline_loss * pow(ratio, 9), "microscopic energy loss scaling");
    }
  }
  if(fgetc(file) != EOF || ferror(file)) {
    ghl_error("Trailing data in %s\n", path);
  }
  fclose(file);
}

static void check_forward_pair_at_equilibrium(void) {
  const ghl_nrpyleakage_pair_coefficients coefficients = {
    .eta_N = { 2. }, .eta_E = { { 6. }, { 8. } }, .n_eq = { 1., 1. }, .J_eq = { 3., 4. }
  };
  const ghl_neutrino_opacities opacities = { 0 };
  ghl_neutrino_opacities transport;
  ghl_nrpyleakage_pair_sources source;
  ghl_nrpyleakage_pair_radiation radiation = { .n = { 1., 1. }, .J = { 3., 4. } };
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &opacities, &source, &transport)
              == ghl_success,
        "forward-only annihilation source at equilibrium");
  close_value(source.extinction[0], 0.0, "zero nu_e annihilation opacity");
  close_value(source.extinction[1], 0.0, "zero antineutrino annihilation opacity");
  require(
        source.number_source == 2. && source.energy_source[0] == 6.
              && source.energy_source[1] == 8.,
        "annihilation emits both number and energy at equilibrium");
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
  close_value(source.number_source, gain, "forward number vacancy");
  for(int s = 0; s < 2; ++s) {
    close_value(
          source.energy_source[s] + source.extinction[s] * rad.J[s], gain,
          "forward energy vacancy");
  }
  ghl_nrpyleakage_pair_coefficients one_sided = coefficients;
  one_sided.annihilation_vacuum.unblocking[0] = 0.;
  ghl_abort_if_error(
        NRPyLeakage_compute_pair_sources(&one_sided, &rad, &base, &source, &transport));
  close_value(source.number_source, 1., "occupation bound with zero blocking odds");
  // The largest binary64 occupation below unity leaves a vacancy of 2^-53.
  one_sided.annihilation_vacuum.unblocking[0] = 1.e16;
  rad.n[0] = 1.;
  rad.max_occupation[0] = nextafter(1., 0.);
  ghl_abort_if_error(
        NRPyLeakage_compute_pair_sources(&one_sided, &rad, &base, &source, &transport));
  const double bounded = 1.e16 * 0x1p-53;
  close_value(source.number_source, bounded, "nearly saturated forward number vacancy");
  for(int s = 0; s < 2; ++s) {
    close_value(
          source.energy_source[s], bounded, "nearly saturated forward energy vacancy");
  }

  rad.max_occupation[0] = NAN;
  require(
        NRPyLeakage_compute_pair_sources(&coefficients, &rad, &base, &source, &transport)
              == ghl_error_nrpyleakage_pair_invalid,
        "invalid maximum occupation");
}

static void check_forward_pair_number_range(void) {
  ghl_nrpyleakage_pair_coefficients coefficients = { .eta_N = { .5 } };
  const ghl_neutrino_opacities base = { 0 };
  ghl_nrpyleakage_pair_sources source;
  ghl_neutrino_opacities transport;
  ghl_nrpyleakage_pair_radiation rad = { .max_occupation = { .125, .125 } };
  /* The emitted number is independent of the energy-density product. */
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
          "forward pair number across binary exponents");
    close_value(source.number_source, .5, "forward pair number gain");
  }
  /* Only the partner's occupation ratio is subnormal here. */
  const ghl_nrpyleakage_pair_coefficients reciprocal
        = { .eta_N = { 0., 1. }, .n_eq = { 1., 4. } };
  const ghl_nrpyleakage_pair_radiation dilute = { .n = { 0x1p1000, 0x1p-1028 } };
  require(
        NRPyLeakage_compute_pair_sources(
              &reciprocal, &dilute, &base, &source, &transport)
                    == ghl_success
              && source.number_source == 1. - 0x1p-30,
        "number source with a subnormal partner ratio");
  coefficients.n_eq[0] = 0x1p-1024;
  coefficients.n_eq[1] = 0x1p1023;
  /* Only plasmon decay changes number, even when a density ratio overflows. */
  coefficients.eta_N[0] = 0.;
  coefficients.eta_N[ghl_nrpyleakage_pair_plasmon] = 1.;
  coefficients.eta_E[0][0] = 1.;
  require(
        NRPyLeakage_compute_pair_sources(&coefficients, &rad, &base, &source, &transport)
              == ghl_success,
        "energy-only annihilation alongside plasmon number");
  close_value(source.number_source, 1. - 16., "only the plasmon changes number");
}

static void check_pair_forward_ratios(void) {
  /* A rounded zero LTE density still distinguishes vacuum from occupation. */
  const double empty_limit = ghl_pair_dilution(0., 0.);
  const double occupied_limit = ghl_pair_dilution(DBL_MIN, 0.);
  require(empty_limit == 1. && occupied_limit == 0., "zero LTE density dilution");
  close_value(
        ghl_pair_log_vacancy(log(3.), occupied_limit, 1.), log(.25),
        "unit occupation bound preserves the equilibrium vacancy");
  require(
        !nrpyl_pair_inverse_enabled(
              ghl_pair_inverse_default, ghl_nrpyleakage_pair_annihilation),
        "annihilation has no inverse number source");

  const ghl_nrpyleakage_pair_vacuum vac
        = { .unblocking = { 1., 3. }, .energy_asymmetry = 0.25 };
  double ratios[3];
  const double ordinary = NRPyLeakage_pair_vacuum_energy_asymmetry(4., 1.);
  close_value(
        NRPyLeakage_pair_vacuum_energy_asymmetry(DBL_MAX, DBL_MAX / 4.), ordinary,
        "vacuum energy unit invariance");
  close_value(
        NRPyLeakage_pair_vacuum_energy_asymmetry(DBL_MAX / 4., DBL_MAX), -ordinary,
        "exchanged vacuum energies");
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

/*
 * Any single nonzero vacuum field must route to the forward ratios:
 * partner-only unblocking and pure energy asymmetry on an empty packet.
 */
static void check_pair_vacuum_trigger_fields(void) {
  const ghl_neutrino_opacities base = { 0 };
  const ghl_nrpyleakage_pair_radiation empty = { 0 };
  ghl_nrpyleakage_pair_sources source;
  ghl_neutrino_opacities transport;
  ghl_nrpyleakage_pair_coefficients coefficients = {
    .eta_N = { 2. }, .eta_E = { { 4. }, { 8. } }, .n_eq = { 1., 1. }, .J_eq = { 1., 1. }
  };
  coefficients.annihilation_vacuum.unblocking[1] = .5;
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &empty, &base, &source, &transport)
                    == ghl_success
              && source.number_source == 3. && source.energy_source[0] == 6.
              && source.energy_source[1] == 12.,
        "partner-only vacuum unblocking");
  coefficients.annihilation_vacuum.unblocking[1] = 0.;
  coefficients.annihilation_vacuum.energy_asymmetry = .25;
  require(
        NRPyLeakage_compute_pair_sources(
              &coefficients, &empty, &base, &source, &transport)
                    == ghl_success
              && source.number_source == 2. && source.energy_source[0] == 5.
              && source.energy_source[1] == 6.,
        "asymmetry-only vacuum trigger");
}

static void check_pair_sources_near_equilibrium(void) {
  const ghl_neutrino_opacities base = { 0 };
  ghl_neutrino_opacities opacity;
  ghl_nrpyleakage_pair_sources sources;
  ghl_nrpyleakage_pair_coefficients packet = {
    .eta_N = { 1. },
    .eta_E = { { 1. }, { 1. } },
    .n_eq = { 1.5, 1.5 },
    .J_eq = { 1.5, 1.5 },
    .annihilation_vacuum = { .unblocking = { 0x1p53, 0. } },
  };
  ghl_nrpyleakage_pair_radiation rad = {
    .n = { nextafter(1.5, 0.), 1.5 },
    .J = { 1.5, 1.5 },
  };
  require(
        NRPyLeakage_compute_pair_sources(&packet, &rad, &base, &sources, &opacity)
                    == ghl_success
              && fabs(sources.number_source - 7. / 3.) <= 2. * DBL_EPSILON,
        "forward pair vacancy at adjacent equilibrium populations");

  packet = (ghl_nrpyleakage_pair_coefficients){
    .eta_N = { 0., 1. },
    .eta_E = { { 0., 1. }, { 0., 1. } },
    .n_eq = { 1., 1. },
    .J_eq = { 1., 1. },
    .log_annihilation_number = -INFINITY,
    .log_annihilation_energy = -INFINITY,
  };
  rad = (ghl_nrpyleakage_pair_radiation){
    .n = { 1. + 0x1p-52, 1. - 0x1p-52 },
    .J = { 1. + 0x1p-52, 1. - 0x1p-52 },
  };
  for(int logarithmic = 0; logarithmic <= 1; ++logarithmic) {
    packet.has_log_annihilation = logarithmic != 0;
    require(
          NRPyLeakage_compute_pair_sources(&packet, &rad, &base, &sources, &opacity)
                      == ghl_success
                && sources.number_source == 0x1p-104
                && sources.energy_source[0] == 0x1p-104
                && sources.energy_source[1] == 0x1p-104,
          "reciprocal pair residual near equilibrium");
  }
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
  c.pair_inverse = ~0u;
  require(
        NRPyLeakage_compute_pair_sources(&c, &r, &base, &sources, &opacity)
              == ghl_error_nrpyleakage_pair_invalid,
        "invalid inverse process mask");
  c.pair_inverse = ghl_pair_inverse_default;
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
  /*
   * Number emission needs both equilibrium densities. Energy extinction
   * needs the emitting species' equilibrium energy and its partner density.
   */
  const int plasmon = ghl_nrpyleakage_pair_plasmon;
  const int ann = ghl_nrpyleakage_pair_annihilation;
  const struct {
    double *emissivity, *field;
    double invalid;
  } active[] = { { &c.eta_N[plasmon], &c.n_eq[0], 0. },
                 { &c.eta_N[plasmon], &c.n_eq[1], 0. },
                 { &c.eta_E[0][plasmon], &c.J_eq[0], 0. },
                 { &c.eta_E[0][plasmon], &c.n_eq[1], 0. },
                 { &c.eta_N[ann], &r.max_occupation[1], 1.5 },
                 { &c.eta_N[ann], &r.n[1], 0. },
                 { &c.eta_E[0][ann], &c.n_eq[0], 0. },
                 { &c.eta_N[ann], &c.J_eq[0], 0. },
                 { &c.eta_E[0][ann], &c.J_eq[1], 0. },
                 { &c.eta_N[ann], &c.annihilation_vacuum.unblocking[0], NAN },
                 { &c.eta_N[ann], &c.annihilation_vacuum.unblocking[0], -1. },
                 { &c.eta_N[ann], &c.annihilation_vacuum.unblocking[1], -1. },
                 { &c.eta_N[ann], &c.annihilation_vacuum.unblocking[1], INFINITY },
                 { &c.eta_N[ann], &c.annihilation_vacuum.energy_asymmetry, 1. },
                 { &c.eta_N[ann], &c.annihilation_vacuum.energy_asymmetry, -1. },
                 { &c.eta_N[ann], &c.annihilation_vacuum.energy_asymmetry, NAN } };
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
  const ghl_nrpyleakage_pair_radiation vacuum = { 0 };
  c.eta_N[ann] = 1.;
  c.annihilation_vacuum.unblocking[0] = c.annihilation_vacuum.unblocking[1] = DBL_MAX;
  require(
        NRPyLeakage_compute_pair_sources(&c, &vacuum, &base, &sources, &opacity)
              == ghl_error_nrpyleakage_nonfinite_output,
        "unrepresentable vacuum gain");
  c.annihilation_vacuum = (ghl_nrpyleakage_pair_vacuum){ 0 };
  c.eta_N[ann] = 0.;
  require(
        !memcmp(&sources, &initial_sources, sizeof sources)
              && !memcmp(&opacity, &initial_opacity, sizeof opacity),
        "partial invalid pair output");

  /*
   * The vacancy product is 10^310 in vacuum, but the physical gains
   * remain finite. Unequal energy coefficients also check the leg order.
   */
  c.annihilation_vacuum = (ghl_nrpyleakage_pair_vacuum){ .unblocking = { 1e155, 1e155 },
                                                         .energy_asymmetry = 0.25 };
  /* With an empty partner the entire reciprocal emissivity survives.
   * The other leg has no energy channels. */
  c.eta_N[ann] = 1e-310;
  c.eta_E[1][plasmon] = 1.;
  ghl_abort_if_error(
        NRPyLeakage_compute_pair_sources(&c, &vacuum, &base, &sources, &opacity));
  require(
        sources.energy_source[0] == 0. && sources.energy_source[1] == 1.
              && sources.extinction[0] == 0. && sources.extinction[1] == 0.,
        "scaled pair balance with an inactive leg");

  /* The energy gain stays finite at J=0 even if extinction overflows.
   * Neither output may change on failure. */
  const ghl_nrpyleakage_pair_radiation one_leg = { .n = { .5, 0. }, .J = { .5, 0. } };
  c.J_eq[1] = 0x1p-1030;
  sources = initial_sources;
  opacity = initial_opacity;
  require(
        NRPyLeakage_compute_pair_sources(&c, &one_leg, &base, &sources, &opacity)
                    == ghl_error_nrpyleakage_nonfinite_output
              && !memcmp(&sources, &initial_sources, sizeof sources)
              && !memcmp(&opacity, &initial_opacity, sizeof opacity),
        "scaled extinction overflow published partial output");
  c.J_eq[1] = 1.;
  c.eta_E[1][plasmon] = 0.;
  c.eta_N[ann] = c.eta_E[0][ann] = 1e-310;
  c.eta_E[1][ann] = 2e-310;
  ghl_abort_if_error(
        NRPyLeakage_compute_pair_sources(&c, &vacuum, &base, &sources, &opacity));
  close_value(sources.number_source, 1., "overflowing vacancy product: number gain");
  close_value(sources.energy_source[0], 1.25, "overflowing vacancy product: nue gain");
  close_value(sources.energy_source[1], 1.5, "overflowing vacancy product: anue gain");
  require(
        sources.extinction[0] == 0. && sources.extinction[1] == 0.
              && !memcmp(&opacity, &base, sizeof opacity),
        "overflowing vacancy product changed transport opacity");
  c.eta_N[ann] = 1.;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources_with_number_scale(
        &c, &vacuum, &base, 1e-310, &sources, &opacity));
  close_value(
        sources.number_source, 1., "overflowing vacancy product: scaled number gain");

  c.eta_N[ann] = 1.e-10;
  const ghl_nrpyleakage_pair_sources saved_sources = sources;
  const ghl_neutrino_opacities saved_opacity = opacity;
  require(
        NRPyLeakage_compute_pair_sources_with_number_scale(
              &c, &vacuum, &base, 1.e20, &sources, &opacity)
                    == ghl_error_nrpyleakage_pair_number_range
              && !memcmp(&sources, &saved_sources, sizeof sources)
              && !memcmp(&opacity, &saved_opacity, sizeof opacity),
        "overflowing converted number gain published pair outputs");

  /* A finite vacancy product can still overflow after the energy split. */
  c.annihilation_vacuum.unblocking[0] = 0x1p1023;
  c.annihilation_vacuum.unblocking[1] = 0.5;
  c.eta_N[ann] = c.eta_E[0][ann] = c.eta_E[1][ann] = 0x1p-1023;
  for(int sign = -1; sign <= 1; sign += 2) {
    c.annihilation_vacuum.energy_asymmetry = sign * 0.5;
    ghl_abort_if_error(
          NRPyLeakage_compute_pair_sources(&c, &vacuum, &base, &sources, &opacity));
    close_value(sources.number_source, 1.5, "overflowing energy factor: number gain");
    close_value(
          sources.energy_source[0], 1.5 * (1. + sign * 0.5),
          "overflowing energy factor: nue gain");
    close_value(
          sources.energy_source[1], 1.5 * (1. - sign * 0.5),
          "overflowing energy factor: anue gain");
  }
  c.eta_E[0][ann] = 2.;
  const ghl_nrpyleakage_pair_sources finite_sources = sources;
  const ghl_neutrino_opacities finite_opacity = opacity;
  require(
        NRPyLeakage_compute_pair_sources(&c, &vacuum, &base, &sources, &opacity)
              == ghl_error_nrpyleakage_nonfinite_output,
        "unrepresentable energy gain accepted");
  require(
        !memcmp(&sources, &finite_sources, sizeof sources)
              && !memcmp(&opacity, &finite_opacity, sizeof opacity),
        "unrepresentable energy gain published partial outputs");
  c.annihilation_vacuum = (ghl_nrpyleakage_pair_vacuum){ 0 };
  c.eta_N[ann] = c.eta_E[0][ann] = c.eta_E[1][ann] = 0.;

  for(int process = 0; process < ghl_nrpyleakage_pair_process_count; ++process) {
    double *emission[]
          = { &c.eta_N[process], &c.eta_E[0][process], &c.eta_E[1][process] };
    for(int moment = 0; moment < 3; ++moment) {
      *emission[moment] = 1.0;
      ghl_abort_if_error(
            NRPyLeakage_compute_pair_sources(&c, &r, &base, &sources, &opacity));
      require(
            sources.number_source == c.eta_N[ann]
                  && sources.energy_source[0] == c.eta_E[0][ann]
                  && sources.energy_source[1] == c.eta_E[1][ann],
            "isolated pair moment gives incorrect LTE source");
      for(int species = 0; species < 2; ++species) {
        require(
              (sources.extinction[species] > 0.)
                    == (process != ann && moment == species + 1),
              "isolated energy emissivity changed the other species' extinction");
      }
      *emission[moment] = 0.0;
    }
  }
}

static void check_log_pair_packets(void) {
  const ghl_nrpyleakage_pair_coefficients initial
        = { .has_log_annihilation = true,
            .log_annihilation_odds = { 800., -INFINITY },
            .n_eq = { 1., 1. },
            .J_eq = { 1., 1. },
            .eta_N = { 0., 2., 2. },
            .eta_E = { { 0., 4., 4. }, { 0., 6., 6. } } };
  const ghl_neutrino_opacities base = { 0 };
  const ghl_nrpyleakage_pair_radiation mixed
        = { .n = { 1., .5 }, .J = { 1., .5 }, .max_occupation = { .25, 0. } };
  ghl_nrpyleakage_pair_sources source;
  ghl_neutrino_opacities transport;
  ghl_abort_if_error(
        NRPyLeakage_compute_pair_sources(&initial, &mixed, &base, &source, &transport));
  close_value(source.number_source, 2.75, "mixed log pair number and inverse loss");
  close_value(
        source.energy_source[0], 4.75, "mixed log electron energy and inverse loss");
  close_value(
        source.energy_source[1], 6.75, "mixed log partner energy and inverse loss");
  require(
        source.extinction[0] == 4. && source.extinction[1] == 12.,
        "mixed log pair partner extinction");

  /*
   * At finite positive log odds the exact vacancy still includes the
   * equilibrium tail. With odds 3 and 1, the antineutrino vacancy is 3/4
   * and the electron-neutrino vacancy is 1/4 or 5/8.
   */
  const ghl_nrpyleakage_pair_coefficients moderate
        = { .has_log_annihilation = true,
            .log_annihilation_odds = { log(3.), 0. },
            .n_eq = { 1., 1. },
            .J_eq = { 1., 1. } };
  ghl_nrpyleakage_pair_radiation population = { .n = { 1., .5 }, .J = { 1., .5 } };
  for(int i = 0; i < 2; ++i) {
    const double expected = i == 0 ? 3. / 16. : 15. / 32.;
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
          &moderate, &population, &base, &source, &transport));
    close_value(source.number_source, expected, "moderate log odds number vacancy");
    close_value(
          source.energy_source[0], expected,
          "moderate log odds electron energy vacancy");
    close_value(
          source.energy_source[1], expected, "moderate log odds partner energy vacancy");
    population.n[0] = population.J[0] = .5;
  }

  /*
   * The private extraction boundary checks each degeneracy independently.
   * Public material preparation derives both neutrino values from the same
   * chemical-potential difference and cannot inject just one broken flavor.
   */
  const double lepton_F3[2] = { 6., 6. }, lepton_F4[2] = { 24., 24. };
  const double invalid_degeneracies[][3]
        = { { NAN, 0., 0. }, { 0., INFINITY, 0. }, { 0., 0., -INFINITY } };
  for(size_t i = 0; i < sizeof invalid_degeneracies / sizeof invalid_degeneracies[0];
      ++i) {
    const double *eta = invalid_degeneracies[i];
    ghl_nrpyleakage_pair_coefficients extracted = initial;
    double energy = 42.;
    require(
          nrpyl_pair_extract_log_annihilation_weighted(
                .01, eta[0], eta + 1, lepton_F3, lepton_F4, NRPyLeakage_C1pC2_nue_anue,
                NULL, &extracted, &energy)
                      == ghl_error_nrpyleakage_pair_invalid
                && !memcmp(&extracted, &initial, sizeof extracted) && energy == 42.,
          "nonfinite degeneracy changed the logarithmic packet");
  }

  ghl_nrpyleakage_pair_coefficients packet = initial;
  const ghl_nrpyleakage_pair_radiation empty = { 0 };
  ghl_abort_if_error(
        NRPyLeakage_compute_pair_sources(&packet, &empty, &base, &source, &transport));
  require(
        source.number_source == 5. && source.extinction[0] == 0.
              && source.extinction[1] == 0.,
        "log pair number with an empty partner");
  const ghl_nrpyleakage_pair_sources before = source;
  const ghl_neutrino_opacities before_transport = transport;
  double *fields[]
        = { &packet.log_annihilation_number, &packet.log_annihilation_energy,
            &packet.log_annihilation_odds[0], &packet.log_annihilation_odds[1] };
  for(size_t i = 0; i < sizeof fields / sizeof fields[0]; ++i) {
    const double saved = *fields[i];
    *fields[i] = NAN;
    require(
          NRPyLeakage_compute_pair_sources(&packet, &mixed, &base, &source, &transport)
                      == ghl_error_nrpyleakage_pair_invalid
                && !memcmp(&source, &before, sizeof source)
                && !memcmp(&transport, &before_transport, sizeof transport),
          "malformed logarithmic pair packet published outputs");
    *fields[i] = saved;
  }
  const ghl_nrpyleakage_pair_coefficients cancel
        = { .has_log_annihilation = true,
            .log_annihilation_number = nextafter(1024. * log(2.), INFINITY),
            .log_annihilation_energy = nextafter(1024. * log(2.), INFINITY),
            .log_annihilation_odds = { -INFINITY, -INFINITY },
            .eta_N = { 0., 0x1p1023 },
            .eta_E = { { 0., 0x1p1023 }, { 0., 0x1p1023 } },
            .n_eq = { 1., 1. },
            .J_eq = { 2., 2. } };
  const ghl_nrpyleakage_pair_radiation excess = { .n = { 1., 2.5 }, .J = { 2., 5. } };
  ghl_nrpyleakage_pair_sources canceled;
  ghl_neutrino_opacities canceled_opacity;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &cancel, &excess, &base, &canceled, &canceled_opacity));
  close_value(canceled.number_source, 0x1p1022, "extended number cancellation");
  close_value(
        canceled.energy_source[0], 0x1p1022, "extended electron energy cancellation");
  close_value(
        canceled.energy_source[1], 0x1p1022, "extended partner energy cancellation");

  ghl_nrpyleakage_pair_coefficients edge
        = { .has_log_annihilation = true,
            .log_annihilation_energy = log(DBL_MIN),
            .log_annihilation_odds = { -INFINITY, -INFINITY },
            .n_eq = { 1., 1. },
            .J_eq = { 1., 1. } };
  /*
   * Either member's energy can be subnormal while the number and
   * partner energy are normal.
   */
  for(int sign = -1; sign <= 1; sign += 2) {
    edge.annihilation_vacuum.energy_asymmetry = sign * .5;
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
          &edge, &empty, &base, &canceled, &canceled_opacity));
    require(canceled.number_source == 1., "energy range changed pair number");
    close_value(
          canceled.energy_source[0] / DBL_MIN, 1. + sign * .5,
          "subnormal electron energy");
    close_value(
          canceled.energy_source[1] / DBL_MIN, 1. - sign * .5,
          "subnormal partner energy");
  }

  /*
   * Zero forward gain still allows reciprocal gains when one partner is
   * missing. Separately exercise the two zero-partner short circuits.
   */
  packet.log_annihilation_number = packet.log_annihilation_energy = -INFINITY;
  ghl_nrpyleakage_pair_radiation one_partner = { 0 };
  for(int s = 0; s < 2; ++s) {
    one_partner.n[s] = one_partner.J[s] = .5;
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
          &packet, &one_partner, &base, &canceled, &canceled_opacity));
    require(
          canceled.number_source == 4. && canceled.energy_source[0] == 8.
                && canceled.energy_source[1] == 12. && canceled.extinction[s] == 0.
                && canceled.extinction[1 - s] == (s == 0 ? 6. : 4.),
          "zero logarithmic forward gain lost reciprocal rates");
    one_partner.n[s] = one_partner.J[s] = 0.;
  }

  const struct {
    double number, energy, asymmetry;
  } overflow[] = {
    { 4000., 0., 0. }, /* Number exceeds the scaled range. */
    { 0., 4000., 0. }, /* First energy exceeds the scaled range. */
    { 0., (3 * DBL_MAX_EXP - 2 * (DBL_MIN_EXP - DBL_MANT_DIG) + 2) * log(2.), -.5 },
    { 720., 0., 0. }, /* Unrepresentable net number. */
    { 0., 720., 0. }  /* Unrepresentable net energy. */
  };
  for(size_t i = 0; i < sizeof overflow / sizeof overflow[0]; ++i) {
    edge.log_annihilation_number = overflow[i].number;
    edge.log_annihilation_energy = overflow[i].energy;
    edge.annihilation_vacuum.energy_asymmetry = overflow[i].asymmetry;
    require(
          NRPyLeakage_compute_pair_sources(&edge, &empty, &base, &source, &transport)
                      == ghl_error_nrpyleakage_nonfinite_output
                && !memcmp(&source, &before, sizeof source)
                && !memcmp(&transport, &before_transport, sizeof transport),
          "unrepresentable logarithmic forward gain published outputs");
  }
}

/*
 * Rescaling both actual and equilibrium number densities leaves each
 * occupancy and the ratio of the two mean-energy sums invariant.
 */
static void check_pair_density_scaling(void) {
  ghl_nrpyleakage_pair_coefficients coefficients
        = { .eta_N = { 2. },
            .eta_E = { { 5. }, { 7. } },
            .n_eq = { 1., 1. },
            .J_eq = { 8., 8. },
            .annihilation_vacuum
            = { .unblocking = { .5, .25 }, .energy_asymmetry = .125 } };
  const ghl_neutrino_opacities base = { 0 };
  ghl_neutrino_opacities transport;
  for(int configuration = 0; configuration < 3; ++configuration) {
    coefficients.eta_N[0] = configuration == 1 ? 0. : 2.;
    coefficients.n_eq[0] = coefficients.n_eq[1] = 1.;
    ghl_nrpyleakage_pair_radiation radiation = { .n = { .5, .25 }, .J = { 8., 4. } };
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
            scaled.extinction[s], ordinary.extinction[s], "scaled pair extinction");
      close_value(
            scaled.energy_source[s], ordinary.energy_source[s],
            "scaled pair energy gain");
    }
  }

  /*
   * At equilibrium only the forward annihilation energy remains, even across
   * a large separation of scales between the two processes.
   */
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
          balanced.energy_source[s] == coefficients.eta_E[s][0]
                && balanced.extinction[s] == coefficients.eta_E[s][1],
          "subnormal pair contribution changed LTE balance or extinction");
  }

  /*
   * The split forward gain is about 0.33 binary64 subnormal quanta, and
   * the net reciprocal gain is exactly half a quantum. Round their sum.
   */
  const double quantum = nextafter(0., 1.);
  coefficients = (ghl_nrpyleakage_pair_coefficients){
    .eta_E = { { quantum, DBL_MIN } },
    .n_eq = { 1., 1. },
    .J_eq = { DBL_MIN, 1. },
    .annihilation_vacuum = { .energy_asymmetry = -.875 },
  };
  const ghl_nrpyleakage_pair_radiation almost_balanced = {
    .n = { .125, nextafter(.125, 0.) },
    .J = { 8. * DBL_MIN, 1. },
  };
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &coefficients, &almost_balanced, &base, &balanced, &transport));
  require(
        balanced.energy_source[0] == quantum,
        "rounded away a representable pair energy gain");

  /*
   * The coefficient and extinction are representable separately, while
   * multiplying extinction by the radiation energy overflows.
   */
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
  for(int species = 0; species < 2; ++species) {
    ghl_neutrino_opacities large_base
          = { .nue = { 0., DBL_MAX }, .anue = { 0., DBL_MAX } };
    coefficients.eta_E[0][1] = coefficients.eta_E[1][1] = 0.;
    coefficients.eta_E[species][1] = DBL_MAX;
    require(
          NRPyLeakage_compute_pair_sources(
                &coefficients, &equilibrium, &large_base, &source, &transport)
                == ghl_error_nrpyleakage_nonfinite_output,
          "overflow adding extinction to base opacity");
  }
  require(
        !memcmp(&source, &before, sizeof source)
              && !memcmp(&transport, &before_transport, sizeof transport),
        "absorbed-energy overflow published partial rates");
}

/*
 * Plasmon supplies the reciprocal term; the vetoed bremsstrahlung
 * coefficient contributes one unit of forward emission. Exact powers of
 * two give finite answers even when the population product overflows.
 */
static void check_reciprocal_range(void) {
  const struct {
    double rate, n, partner, J, number, energy, extinction;
  } cases[] = { { 0x1p-1000, 0x1p550, 0x1p550, 0x1p550, -0x1p100, -0x1p100, 0x1p-450 },
                { DBL_MIN / 2., 1., 1., 0., 1., 1., DBL_MIN / 2. },
                { 2., 0., 1., 0., 3., 3., 2. },
                { 2., 1., 0., 1., 3., 3., 0. } };
  const ghl_neutrino_opacities base = { 0 };
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    const ghl_nrpyleakage_pair_coefficients c
          = { .eta_N = { 0., cases[i].rate, 1. },
              .eta_E = { { 0., cases[i].rate, 1. } },
              .n_eq = { 1., 1. },
              .J_eq = { 1., 1. },
              .pair_inverse = ghl_pair_inverse_disable_bremsstrahlung };
    const ghl_nrpyleakage_pair_radiation r
          = { .n = { cases[i].n, cases[i].partner }, .J = { cases[i].J, 0. } };
    ghl_nrpyleakage_pair_sources source;
    ghl_neutrino_opacities transport;
    ghl_abort_if_error(
          NRPyLeakage_compute_pair_sources(&c, &r, &base, &source, &transport));
    if(source.number_source != cases[i].number
       || source.energy_source[0] != cases[i].energy
       || source.extinction[0] != cases[i].extinction || source.energy_source[1] != 0.
       || source.extinction[1] != 0.) {
      ghl_error(
            "Reciprocal plasmon range case %zu: N=%a, E=%a, K=%a\n", i,
            source.number_source, source.energy_source[0], source.extinction[0]);
    }
  }
}

static void check_pair_extinction_range(void) {
  /*
   * One leg forces scaled arithmetic while the empty partner leaves the
   * other leg with pure forward emission and no extinction.
   */
  ghl_nrpyleakage_pair_coefficients packet = { .eta_E = { { 0., 2. }, { 0., DBL_MIN } },
                                               .n_eq = { 1., 1. },
                                               .J_eq = { 1., 1. } };
  ghl_nrpyleakage_pair_radiation radiation = { .n = { .25, 0. } };
  const ghl_neutrino_opacities base = { .nue = { 1., 2. }, .anue = { 3., 4. } };
  ghl_neutrino_opacities transport;
  ghl_nrpyleakage_pair_sources source;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &radiation, &base, &source, &transport));
  require(
        source.number_source == 0. && source.energy_source[0] == 2.
              && source.energy_source[1] == DBL_MIN && source.extinction[0] == 0.
              && source.extinction[1] == DBL_MIN / 4. && transport.nue[1] == base.nue[1],
        "scaled extinction with an empty partner");

  /* A forward-only channel also has zero extinction in the scaled path. */
  packet.eta_E[0][1] = 0.;
  packet.eta_E[0][2] = 2.;
  packet.pair_inverse = ghl_pair_inverse_disable_bremsstrahlung;
  radiation.n[1] = 1.;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &radiation, &base, &source, &transport));
  require(
        source.energy_source[0] == 2. && source.extinction[0] == 0.,
        "scaled forward-only bremsstrahlung");

  packet.pair_inverse = ghl_pair_inverse_default;
  packet.eta_E[0][2] = 0.;
  packet.eta_E[1][1] = packet.eta_E[1][2] = DBL_MAX;
  packet.J_eq[1] = 2.;
  radiation = (ghl_nrpyleakage_pair_radiation){ .n = { 1., 1. }, .J = { 1., 2. } };
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &radiation, &base, &source, &transport));
  require(
        source.number_source == 0. && source.energy_source[1] == 0.
              && source.extinction[1] == DBL_MAX,
        "scaled reciprocal balance at overflow");

  packet.pair_inverse = ghl_pair_inverse_disable_bremsstrahlung;
  packet.eta_E[1][2] = 0.;
  packet.J_eq[1] = 1.;
  radiation.J[0] = radiation.J[1] = 0.;
  /*
   * The reciprocal rate is subnormal, but the partner density
   * restores a normal extinction.
   */
  packet.eta_E[1][1] = DBL_MIN;
  packet.J_eq[1] = 4.;
  radiation.n[0] = 4.;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &packet, &radiation, &base, &source, &transport));
  require(
        source.extinction[1] == DBL_MIN && source.energy_source[1] == DBL_MIN,
        "subnormal reciprocal rate lost finite extinction");
  packet.J_eq[1] = 1.;
  const ghl_nrpyleakage_pair_sources saved = source;
  const ghl_neutrino_opacities saved_transport = transport;
  for(int leg = 0; leg < 2; ++leg) {
    packet.eta_E[0][1] = packet.eta_E[1][1] = 0.;
    packet.eta_E[leg][1] = DBL_MAX;
    radiation.n[0] = radiation.n[1] = 2.;
    require(
          NRPyLeakage_compute_pair_sources(
                &packet, &radiation, &base, &source, &transport)
                      == ghl_error_nrpyleakage_nonfinite_output
                && !memcmp(&source, &saved, sizeof source)
                && !memcmp(&transport, &saved_transport, sizeof transport),
          "unrepresentable extinction published pair outputs");
  }

  /* Finite density ratios alone do not ensure a representable number loss. */
  packet.eta_N[1] = DBL_MAX;
  require(
        NRPyLeakage_compute_pair_sources(&packet, &radiation, &base, &source, &transport)
                    == ghl_error_nrpyleakage_nonfinite_output
              && !memcmp(&source, &saved, sizeof source)
              && !memcmp(&transport, &saved_transport, sizeof transport),
        "unrepresentable reciprocal number loss published pair outputs");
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
        NRPyLeakage_compute_pair_sources(
              &coefficients, &radiation, &base, &source, &transport)
              == ghl_success,
        "default pair from mixed process coefficients");
  require(
        source.number_source == 6. && source.extinction[0] == 1.25
              && source.extinction[1] == .625 && source.energy_source[0] == 3.5
              && source.energy_source[1] == 4.5,
        "default pair sources and extinction");
  require(
        transport.nue[0] == base.nue[0] && transport.anue[0] == base.anue[0]
              && transport.nux[0] == base.nux[0] && transport.nux[1] == base.nux[1]
              && transport.nue[1] == base.nue[1] + 1.25 * kappa_per_rate
              && transport.anue[1] == base.anue[1] + .625 * kappa_per_rate,
        "pair extinction changes only electron-flavor energy opacities");

  /*
   * A veto preserves that channel's forward gain. Both ordinary and
   * range-safe calculations have the same LTE number and energy balance.
   */
  for(int veto = 1; veto <= 2; ++veto) {
    ghl_nrpyleakage_pair_coefficients selected = coefficients;
    selected.pair_inverse = 1u << veto;
    const int reciprocal = 3 - veto;
    for(int extreme = 0; extreme < 2; ++extreme) {
      if(extreme) {
        selected.eta_E[1][0] = DBL_MIN / 2.;
      }
      const ghl_nrpyleakage_pair_radiation lte = { .n = { 2., 4. }, .J = { 4., 8. } };
      ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
            &selected, &lte, &base, &source, &transport));
      require(
            source.number_source == selected.eta_N[0] + selected.eta_N[veto],
            "inverse veto removed forward number emission");
      for(int s = 0; s < 2; ++s) {
        require(
              source.energy_source[s] == selected.eta_E[s][0] + selected.eta_E[s][veto]
                    && source.extinction[s]
                             == selected.eta_E[s][reciprocal] / selected.J_eq[s],
              "inverse veto changed forward energy or the other channel's extinction");
      }
    }
  }
  ghl_nrpyleakage_pair_coefficients scaled = coefficients;
  scaled.n_eq[0] = scaled.J_eq[0] = 0x1p-600;
  scaled.n_eq[1] = scaled.J_eq[1] = 0x1p600;
  ghl_nrpyleakage_pair_radiation dilute
        = { .n = { 0x1p600, 0x1p-601 }, .J = { 0x1p600, 0x1p-601 } };
  /*
   * The occupancies are 2^1200 and 2^-1201, so their product is exactly
   * one half even though the individual ratios overflow and underflow.
   */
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
        source.number_source == 6. && source.energy_source[0] == 3.5
              && source.energy_source[1] == 7. && source.extinction[0] == 0x1.4p-599
              && source.extinction[1] == 0x1.4p603,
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

static void check_mixed_pair_cancellation(void) {
  // The two population ratios multiply to two, so the unit plasmon rate
  // contributes -1. Either forward emission can cancel it exactly.
  const struct {
    double annihilation, brems, expected;
  } cases[] = { { 1., 1.e-20, 1.e-20 }, { 1.e-20, 1., 1.e-20 }, { .5, .5, 0. },
                { .5, .75, .25 },       { .75, .5, .25 },       { .25, .25, -.5 },
                { 2., 1., 2. } };
  const ghl_neutrino_opacities base = { 0 };
  for(int scaled = 0; scaled < 2; ++scaled) {
    // In the scaled case the individual ratios overflow and underflow.
    const double x = scaled ? 0x1p600 : 1.;
    const double y = 1. / x;
    const ghl_nrpyleakage_pair_radiation radiation
          = { .n = { 2. * x, y }, .J = { 2. * x, y } };
    for(size_t i = 0; i < sizeof cases / sizeof *cases; ++i) {
      const double a = cases[i].annihilation, b = cases[i].brems;
      const ghl_nrpyleakage_pair_coefficients packet
            = { .eta_N = { a, 1., b },
                .eta_E = { { a, 1., b }, { a, 1., b } },
                .n_eq = { y, x },
                .J_eq = { y, x },
                .pair_inverse = ghl_pair_inverse_disable_bremsstrahlung };
      ghl_nrpyleakage_pair_sources source;
      ghl_neutrino_opacities transport;
      const double scale = 1.e20;
      ghl_abort_if_error(NRPyLeakage_compute_pair_sources_with_number_scale(
            &packet, &radiation, &base, scale, &source, &transport));
      close_value(source.number_source, scale * cases[i].expected, "mixed pair number");
      for(int s = 0; s < 2; ++s) {
        close_value(source.energy_source[s], cases[i].expected, "mixed pair energy");
      }
    }

    // With both inverses enabled each channel contributes minus its emissivity.
    // Cancel the larger loss against annihilation before adding the smaller loss.
    const ghl_nrpyleakage_pair_coefficients both
          = { .eta_N = { 1., 1., 1.e-20 },
              .eta_E = { { 1.e20, 1.e20, 1. }, { 1.e20, 1., 1.e20 } },
              .n_eq = { y, x },
              .J_eq = { y, x } };
    ghl_nrpyleakage_pair_sources source;
    ghl_neutrino_opacities transport;
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources_with_number_scale(
          &both, &radiation, &base, 1.e20, &source, &transport));
    close_value(source.number_source, -1., "net inverse pair number after cancellation");
    for(int s = 0; s < 2; ++s) {
      close_value(
            source.energy_source[s], -1., "net inverse pair energy after cancellation");
    }
  }

  // At a population product of 2^54, annihilation cancels the plasmon loss
  // and plasmon emission cancels the bremsstrahlung loss. Only the smaller
  // bremsstrahlung emissivity remains.
  const ghl_nrpyleakage_pair_radiation excess
        = { .n = { 0x1p27, 0x1p27 }, .J = { 0x1p27, 0x1p27 } };
  const ghl_nrpyleakage_pair_coefficients reciprocal
        = { .eta_N = { 0x1p54, 1., 0x1p-54 },
            .eta_E = { { 0x1p54, 1., 0x1p-54 }, { 0x1p54, 0x1p-54, 1. } },
            .n_eq = { 1., 1. },
            .J_eq = { 1., 1. } };
  ghl_nrpyleakage_pair_sources residual;
  ghl_neutrino_opacities opacity;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
        &reciprocal, &excess, &base, &residual, &opacity));
  require(
        residual.number_source == 0x1p-54 && residual.energy_source[0] == 0x1p-54
              && residual.energy_source[1] == 0x1p-54,
        "Bremsstrahlung emission lost after both inverse losses canceled");

  // Forward gains exactly cancel the loss. The plasmon gain survives even
  // when the population product overflows or loses the unit in 1 - weight.
  const struct {
    double n, partner, plasmon, loss;
  } large[] = { { 0x1p27, 0x1.0000000000001p26, 0x1p-53, 0x1.0000000000001p0 },
                { 0x1p27, 0x1p27, 0x1p-54, 1. },
                { 0x1p525, 0x1p525, 0x1p-1050, 1. } };
  for(size_t i = 0; i < sizeof large / sizeof *large; ++i) {
    const double tiny = large[i].plasmon, loss = large[i].loss;
    const ghl_nrpyleakage_pair_radiation radiation
          = { .n = { large[i].n, large[i].partner },
              .J = { large[i].n, large[i].partner } };
    const ghl_nrpyleakage_pair_coefficients packet
          = { .eta_N = { 0., tiny, loss },
              .eta_E = { { loss, tiny, 0. }, { .5 * loss, tiny, .5 * loss } },
              .n_eq = { 1., 1. },
              .J_eq = { 1., 1. },
              .pair_inverse = ghl_pair_inverse_disable_bremsstrahlung };
    ghl_nrpyleakage_pair_sources source;
    ghl_neutrino_opacities transport;
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources(
          &packet, &radiation, &base, &source, &transport));
    require(
          source.number_source == tiny && source.energy_source[0] == tiny
                && source.energy_source[1] == tiny,
          "plasmon emission after cancellation of large inverse loss");
  }
}

static void check_scaled_pair_number(void) {
  const ghl_neutrino_opacities base = { 0 };
  const ghl_nrpyleakage_pair_radiation radiation = { .n = { 1., 1. }, .J = { 1., 1. } };
  ghl_nrpyleakage_pair_coefficients packet
        = { .has_log_annihilation = true,
            .log_annihilation_odds = { -INFINITY, -INFINITY },
            .log_annihilation_number = -750.,
            .log_annihilation_energy = -750.,
            .n_eq = { 1., 1. },
            .J_eq = { 1., 1. } };
  const double length = NRPyLeakage_units_geom_to_cgs_L;
  const double scale = length * length * length * NRPyLeakage_units_geom_to_cgs_T;
  ghl_nrpyleakage_pair_sources sources;
  ghl_neutrino_opacities transport;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources_with_number_scale(
        &packet, &radiation, &base, scale, &sources, &transport));
  /* Independent high-precision exp(-750) times the code volume and time. */
  const double expected = 3.0157739354473522e-316;
  require(
        fabs(sources.number_source - expected) <= nextafter(0., 1.)
              && sources.energy_source[0] == 0. && sources.energy_source[1] == 0.,
        "dimensional number survives while energy genuinely underflows");
  packet.log_annihilation_number = -800.;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources_with_number_scale(
        &packet, &radiation, &base, scale, &sources, &transport));
  require(sources.number_source == 0., "genuine final number underflow");
  packet.log_annihilation_number = log(4.);
  packet.log_annihilation_energy = log(8.);
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources_with_number_scale(
        &packet, &radiation, &base, 2., &sources, &transport));
  close_value(sources.number_source, 8., "ordinary scaled number");
  close_value(sources.energy_source[0], 8., "ordinary energy retains units");
  close_value(sources.energy_source[1], 8., "ordinary partner energy retains units");

  packet.log_annihilation_energy = -750.;
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources_with_number_scale(
        &packet, &radiation, &base, 2., &sources, &transport));
  close_value(
        sources.number_source, 8., "normal number with underflowing log-packet energy");
  require(
        sources.energy_source[0] == 0. && sources.energy_source[1] == 0.,
        "number scaling rescued underflowing energy");

  const ghl_nrpyleakage_pair_sources saved_sources = sources;
  const ghl_neutrino_opacities saved_transport = transport;
  require(
        NRPyLeakage_compute_pair_sources_with_number_scale(
              &packet, &radiation, &base, 0., &sources, &transport)
              == ghl_error_nrpyleakage_pair_invalid,
        "invalid number scale");
  require(
        NRPyLeakage_compute_pair_sources_with_number_scale(
              &packet, &radiation, &base, NAN, &sources, &transport)
              == ghl_error_nrpyleakage_pair_invalid,
        "nonfinite number scale");
  require(
        NRPyLeakage_compute_pair_sources_with_number_scale(
              &packet, &radiation, &base, DBL_MAX, &sources, &transport)
              == ghl_error_nrpyleakage_pair_number_range,
        "unrepresentable scaled number");
  require(
        memcmp(&sources, &saved_sources, sizeof sources) == 0
              && memcmp(&transport, &saved_transport, sizeof transport) == 0,
        "invalid scale or final range preserves both outputs");

  const double quantum = nextafter(0., 1.);
  const ghl_nrpyleakage_pair_radiation vacuum = { 0 };
  packet = (ghl_nrpyleakage_pair_coefficients){ .n_eq = { 1., 1. }, .J_eq = { 1., 1. } };
  ghl_abort_if_error(NRPyLeakage_compute_pair_sources_with_number_scale(
        &packet, &vacuum, &base, 2., &sources, &transport));
  require(sources.number_source == 0., "number conversion created an inactive source");
  for(int c = 0; c < ghl_nrpyleakage_pair_process_count; ++c) {
    packet.eta_N[c] = quantum;
    ghl_abort_if_error(NRPyLeakage_compute_pair_sources_with_number_scale(
          &packet, &vacuum, &base, 2., &sources, &transport));
    require(
          sources.number_source == 2. * quantum && sources.energy_source[0] == 0.
                && sources.energy_source[1] == 0.,
          "number scaling lost an isolated subnormal gain in vacuum");
    packet.eta_N[c] = 0.;
  }
}

int main(int argc, char **argv) {
#ifdef GHL_DISABLE_HDF5
  if(argc != 1) {
    fprintf(stderr, "%s: reference data replays require HDF5\n", argv[0]);
    return 2;
  }
#else
  const char *cold_pair_reference = NULL;
  const char *default_reference_path = NULL;
  if(argc == 3 && strcmp(argv[1], "--cold-pair-reference") == 0) {
    cold_pair_reference = argv[2];
  }
  else if(argc == 2 || argc == 3) {
    default_reference_path = argv[1];
    if(argc == 3) {
      cold_pair_reference = argv[2];
    }
  }
  else if(argc != 1) {
    fprintf(
          stderr,
          "Usage: %s [DEFAULT_FIXTURE.bin [COLD_PAIR_FIXTURE.bin] | "
          "--cold-pair-reference REFERENCE.bin]\n",
          argv[0]);
    return 2;
  }
#endif
  check_pair_forward_ratios();
  check_pair_vacuum_trigger_fields();
  check_pair_input_domains();
  check_pair_sources_near_equilibrium();
  check_pair_sources();
  check_pair_density_scaling();
  check_log_pair_packets();
  check_mixed_pair_cancellation();
  check_scaled_pair_number();
  check_reciprocal_range();
  check_pair_extinction_range();
  check_forward_pair_number_range();
  check_forward_occupation_bound();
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
  check_leakage_input_domains();
#if defined(__linux__)
  check_material_fd_failures();
  check_extracted_fd_domains();
  check_absorption_failure_public();
  check_invalid_material_moments();
  check_capture_energy_recovery();
  check_pair_asymmetry_recovery();
#endif
  check_legacy_recoil_domain();
  check_coherent_failure(true);
  check_coherent_failure(false);
  check_coherent_energy_overflow();
  check_forward_pair_at_equilibrium();
  if(default_reference_path != NULL && cold_pair_reference != NULL) {
    /* Check manufactured states before replaying both reference files. */
    check_cold_pair_reference(NULL);
    replay_defaults(NULL);
  }
  check_cold_pair_reference(cold_pair_reference);
  check_pair_vacuum();
  check_extreme_pair_extraction();
  check_dilute_leakage();
  check_pair_extraction_selection();
  replay_defaults(default_reference_path);
  check_blocking_and_capture_controls();
  check_selections();
  check_eos_errors();
  check_nc_channel_gating();
#endif
  ghl_info("NRPyLeakage runtime interaction checks passed\n");
  return 0;
}
