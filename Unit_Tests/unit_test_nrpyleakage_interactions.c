#include "ghl_nrpyleakage_mean_field.h"
#include "ghl_unit_tests.h"
#include <stddef.h>

/* A per-process synthetic EOS keeps these public-API tests table-independent. */
#ifndef GHL_DISABLE_HDF5
static double test_muhat = 5.0;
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
  *e = 2.0;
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

#ifndef GHL_DISABLE_HDF5
static void close_value(double actual, double expected, const char *message) {
  const double scale = fmax(fabs(actual), fabs(expected));
  require(
        robust_isfinite(actual) && robust_isfinite(expected)
              && fabs(actual - expected) <= 4096.0 * DBL_EPSILON * scale,
        message);
}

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

static void check_defaults(void) {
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
#if !NRPyLeakage_enable_weak_magnetism_ab && !NRPyLeakage_enable_weak_magnetism_sc \
      && !NRPyLeakage_enable_charged_lepton_mass
    /* Captured from the pre-change library, independently of new wrappers.
     * These freeze existing behavior; kernel physics references live in the
     * separate physics test. */
    if(!thick) {
      const double golden[17]
            = { 0x1.54fc2e9e2a451p+2,  0x1.0f44f63347c1ep+3,  0x1.f215b7b34903bp+0,
                0x1.92f6db1070b5dp+1,  0x1.258bc3cbf0021p+0,  0x1.d828de1e5b136p+0,
                0x1.54fc2e9e2a451p+2,  0x1.0f44f63347c1ep+3,  0x1.f215b7b34903bp+0,
                0x1.92f6db1070b5dp+1,  0x1.258bc3cbf0021p+0,  0x1.d828de1e5b136p+0,
                0x1.76a389f5507ffp-36, 0x1.11f6ce8ecd742p-35, 0x1.f4591515f6241p-47,
                0x1.3dc31c1dc96a6p-31, -0x1.cdc5a9cebb31bp-35 };
      for(int j = 0; j < 17; ++j) {
        close_value(a[j], golden[j], "pre-change default golden");
      }
    }
#endif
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
/* Manufacture EOS fractions from the existing QP occupations, then test
 * selection/additivity rather than asserting a new physics model. */
static double Xn, Xp, mu_hat = 14.;
static ghl_error_codes_t qp_chemistry(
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
  *h = mu_hat;
  *e = 2.;
  *p = 0.;
  *n = *h;
  *xn = Xn;
  *xp = Xp;
  return ghl_success;
}
static int check_qp_selection(void) {
  ghl_nrpyleakage_medium m = { 0 };
  m.use_dU = m.has_dU = m.has_quasiparticles = m.use_decay = true;
  m.dU_MeV = 12. - NRPYL_CC_VACUUM_GAP;
  m.m_n_eff_MeV = m.m_p_eff_MeV = 900.;
  m.mu_n_kin_MeV = -10.;
  m.mu_p_kin_MeV = -12.;
  m.nb_fm3 = .01;
  nrpyl_qp_state state;
  double density[2];
  if(nrpyl_qp_init(&m, 3., 12., &state, density)) {
    return 1;
  }
  Xn = density[0];
  Xp = density[1];
  const double rho
        = m.nb_fm3 / (NRPyLeakage_N_A * 1.e-39) * NRPyLeakage_units_cgs_to_geom_D;
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = qp_chemistry;
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau = { 0 };
  ghl_nrpyleakage_config both = { 0 };
  both.beta_nue = both.beta_anue = both.nucleon_decay = true;
  ghl_nrpyleakage_config capture = both, decay = both;
  capture.nucleon_decay = false;
  decay.beta_nue = decay.beta_anue = false;
  double values[3][8];
  const ghl_nrpyleakage_config *cfg[3] = { &both, &capture, &decay };
  for(int i = 0; i < 3; i++) {
    ghl_neutrino_opacities k;
    ghl_neutrino_luminosities l;
    if(NRPyLeakage_compute_neutrino_opacities_with_config(
             cfg[i], &m, &eos, rho, .1, 3., &tau, &k)) {
      return 2;
    }
    if(NRPyLeakage_compute_neutrino_luminosities_with_config(
             cfg[i], &m, &eos, 1., 1., 0., 0., 1., 0., 1., rho, .1, 3., 1., &tau, &l)) {
      return 3;
    }
    values[i][0] = k.nue[0];
    values[i][1] = k.nue[1];
    values[i][2] = k.anue[0];
    values[i][3] = k.anue[1];
    values[i][4] = l.nue;
    values[i][5] = l.anue;
    values[i][6] = k.nux[0];
    values[i][7] = l.nux;
  }
  for(int j = 0; j < 8; j++) {
    double total = values[0][j], sum = values[1][j] + values[2][j];
    if(fabs(total - sum) > 2.e-12 * fmax(fabs(total), fabs(sum))) {
      printf("component %d mismatch %g %g\n", j, total, sum);
      return 4;
    }
  }
  if(!(values[2][2] > 0. && values[2][5] > 0.)) {
    return 5;
  }
  mu_hat += 1.;
  ghl_neutrino_opacities k = { 0 };
  if(NRPyLeakage_compute_neutrino_opacities_with_config(
           &decay, &m, &eos, rho, .1, 3., &tau, &k)
     != ghl_error_nrpyleakage_medium_invalid) {
    return 6;
  }
  ghl_info(
        "QP capture/decay independent decomposition and invalid-state rejection "
        "passed\n");
  return 0;
}

#endif

int main(void) {
#ifdef GHL_DISABLE_HDF5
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
  }
#else
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = chemistry;
  check_defaults();
  check_selections();
  check_eos_errors();
  require(check_qp_selection() == 0, "quasiparticle capture/decay selection");
#endif
  ghl_info("NRPyLeakage runtime interaction checks passed\n");
  return 0;
}
