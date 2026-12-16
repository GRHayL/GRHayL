#include "ghl_nrpyeos_tabulated.h"
#include "ghl_nrpyleakage_material.h"
#include <float.h>

#define REQUIRE(condition)           \
  do {                               \
    if(!(condition))                 \
      ghl_error("%s\n", #condition); \
  } while(0)

#ifndef GHL_DISABLE_HDF5
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_material_rates_private.h"

static void check_shifted_degeneracy_overflow(void) {
  const ghl_nrpyleakage_config capture = { .beta_nue = true };
  const double eta = -.75 * DBL_MAX;
  const nrpyl_material_state state = { .rho_cgs = 1.e12,
                                       .X_n = .5,
                                       .X_p = .5,
                                       .Y_np = .5,
                                       .Y_pn = .5,
                                       .log_targets = { log(.5), log(.5) },
                                       .reaction_gap = -.75 * DBL_MAX };
  const nrpyl_fermi_integrals fermi = { 0 };
  ghl_nrpyleakage_material_rates_v1 rates
        = { .capture = { { .eta_blocked = { 5., 7. } } } };
  const ghl_nrpyleakage_material_rates_v1 initial = rates;

  /*
   * The public evaluator screens the LTE population before capture.
   * Check the private evaluator's error when two finite degeneracy terms
   * would make the shifted absorption integral nonfinite.
   */
  double population = -1.;
  REQUIRE(
        nrpyl_material_equilibrium(1., eta, fermi.F3, 1., 3, &population)
        && population == 0.);
  REQUIRE(eta + state.reaction_gap == -INFINITY);
  REQUIRE(
        nrpyl_material_fill_cc(
              &capture, NULL, &state, 1., eta, &fermi, 0, 1., 1., &rates)
        == ghl_error_nrpyleakage_blocking);
  REQUIRE(!memcmp(&rates, &initial, sizeof rates));
}

static double mu_e, muhat, X_n = .51, X_p = .21;
static unsigned calls;
static bool allow_large_rho;

static ghl_error_codes_t chemistry(
      const ghl_eos_parameters *restrict eos,
      double rho,
      double Ye,
      double T,
      double *restrict gap,
      double *restrict mue,
      double *restrict mup,
      double *restrict mun,
      double *restrict xn,
      double *restrict xp) {
  (void)eos;
  (void)Ye;
  (void)T;
  ++calls;
  if(rho > 1.0 && !allow_large_rho) {
    return ghl_error_table_max_rho;
  }
  *mue = mu_e;
  *gap = *mun = muhat;
  *mup = 0.;
  *xn = X_n;
  *xp = X_p;
  return ghl_success;
}

static bool close_relative(double x, double y, double tolerance) {
  return isfinite(x) && isfinite(y) && fabs(x - y) <= tolerance * fmax(fabs(x), fabs(y));
}

static void check_prepared_rates(void) {
  const ghl_nrpyleakage_composition valid = { 2., 4., .6, .3 };
  ghl_nrpyleakage_material_rates_v1 rates = { 0 };
  ghl_nrpyleakage_log_lte logs = { 0 };
  const ghl_nrpyleakage_composition invalid[] = {
    { NAN, 4., .6, .3 }, { 2., NAN, .6, .3 }, { 2., 4., NAN, .3 }, { 2., 4., .6, NAN }
  };
  for(int i = -1; i < 4; ++i) {
    const ghl_nrpyleakage_composition *c = i < 0 ? NULL : &invalid[i];
    REQUIRE(
          NRPyLeakage_compute_prepared_material_rates_v1(
                NULL, NULL, c, 1.e-6, .3, 1., &rates, NULL)
          == ghl_error_nrpyleakage_medium_invalid);
    REQUIRE(
          NRPyLeakage_compute_prepared_material_rates_log_lte(
                NULL, NULL, c, 1.e-6, .3, 1., &rates, NULL, &logs)
          == ghl_error_nrpyleakage_medium_invalid);
  }
  REQUIRE(
        NRPyLeakage_compute_prepared_material_rates_log_lte(
              NULL, NULL, &valid, 1.e-6, .3, 1., &rates, NULL, NULL)
        == ghl_error_nrpyleakage_medium_invalid);

  const ghl_nrpyleakage_config plasmon = { .plasmon_nue_anue = true };
  ghl_nrpyleakage_pair_coefficients pair;
  ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_log_lte(
        &plasmon, NULL, &valid, 1.e-6, .3, 1., &rates, &pair, &logs));
  REQUIRE(close_relative(
        exp(logs.plasmon.number), pair.eta_N[ghl_nrpyleakage_pair_plasmon], 1.e-12));

  /* At mu_e = muhat both neutrino degeneracies vanish. These logarithms
   * follow from the plasmon spectrum on either side of g = 16384, where
   * the linear rates have already rounded to zero. */
  const ghl_nrpyleakage_composition cold = { 300., 300., .6, .3 };
  const double reference[][3] = { { .00102, -16286.071690420478, -16283.949667229620 },
                                  { .001, -16613.444435416040, -16611.322413423220 } };
  for(size_t i = 0; i < sizeof reference / sizeof *reference; ++i) {
    ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_log_lte(
          &plasmon, NULL, &cold, 1.e-6, .3, reference[i][0], &rates, &pair, &logs));
    REQUIRE(pair.eta_N[ghl_nrpyleakage_pair_plasmon] == 0.);
    REQUIRE(pair.eta_E[0][ghl_nrpyleakage_pair_plasmon] == 0.);
    REQUIRE(close_relative(logs.plasmon.number, reference[i][1], 1.e-14));
    REQUIRE(close_relative(logs.plasmon.energy, reference[i][2], 1.e-14));
  }

  /* Decay alone can satisfy detailed balance even with capture shifts off. */
  ghl_nrpyleakage_medium medium = { .use_decay = true, .disable_reaction_shift = true };
  for(int mask = 0; mask < 4; ++mask) {
    const ghl_nrpyleakage_config config
          = { .nucleon_decay = true, .beta_nue = mask & 1, .beta_anue = mask & 2 };
    ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_log_lte(
          &config, &medium, &valid, 1.e-6, .3, 1., &rates, NULL, &logs));
    REQUIRE(rates.capture_relaxation_eligible == (mask == 0));
    for(int s = 0; s < 2; ++s) {
      REQUIRE(close_relative(
            exp(logs.equilibrium[s].number), rates.species[s].equilibrium.number,
            1.e-13));
      REQUIRE(close_relative(
            exp(logs.equilibrium[s].energy), rates.species[s].equilibrium.energy,
            1.e-13));
    }
  }
#if NRPyLeakage_enable_nc_recoil_form_factors
  ghl_nrpyleakage_config scattering = { .nc_recoil = true, .scatter_protons = true };
  ghl_nrpyleakage_composition protons = valid;
  protons.X_n = 0.;
  scattering.scatter_neutrons = true;
  ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_log_lte(
        &scattering, NULL, &protons, 1.e-6, .3, 1., &rates, NULL, &logs));
  scattering.scatter_neutrons = false;
  for(int i = 0; i < 4; ++i) {
    ghl_nrpyleakage_composition c = valid;
    medium.disable_nc_recoil = i == 1;
    if(i == 2) {
      c.X_p = 0.;
    }
    ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_log_lte(
          &scattering, i == 0 ? NULL : &medium, &c, 1.e-6, .3, 1., &rates, NULL, &logs));
    REQUIRE(rates.scatter_recoil_applied == (i == 0 || i == 3));
  }
#endif
}

/* Compare the slope-only path to the full evaluator, including all cases
 * where ordinary absorption and blocked emission must also be returned. */
static void check_prepared_relaxation(void) {
  const ghl_nrpyleakage_config capture = { .beta_nue = true, .beta_anue = true };
  const ghl_nrpyleakage_composition state = { 2., 4., .6, .3 };
  const struct {
    ghl_nrpyleakage_medium medium;
    double mu_e, X_p;
    bool fast;
  } cases[] = { { { 0 }, 4., .3, true },
                { { .disable_reaction_shift = true }, 4., .3, false },
                { { .disable_nucleon_blocking = true }, 4., .3, false },
                { { .use_decay = true }, 4., .3, false },
                { { 0 }, 110., .3, false },
                { { 0 }, 4., 0., false } };
  ghl_nrpyleakage_material_rates_v1 rates = { .heavy_thermal_emission = { 3., 5. } };
  ghl_nrpyleakage_pair_coefficients pair = { .eta_N = { 7. } };
  REQUIRE(
        NRPyLeakage_compute_prepared_relaxation_rates_v1(
              &capture, NULL, NULL, 1.e-6, .3, 1., &rates, &pair)
        == ghl_error_nrpyleakage_medium_invalid);
  REQUIRE(rates.heavy_thermal_emission.energy == 5. && pair.eta_N[0] == 7.);
  for(size_t i = 0; i < sizeof cases / sizeof *cases; ++i) {
    ghl_nrpyleakage_config config = capture;
    config.nucleon_decay = cases[i].medium.use_decay;
    config.plasmon_nue_anue = true;
    config.scatter_neutrons = true;
    ghl_nrpyleakage_composition c = state;
    c.mu_e = cases[i].mu_e;
    c.X_p = cases[i].X_p;
    ghl_nrpyleakage_material_rates_v1 full;
    ghl_nrpyleakage_pair_coefficients expected;
    ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
          &config, &cases[i].medium, &c, 1.e-6, .3, 1., &full, &expected));
    ghl_abort_if_error(NRPyLeakage_compute_prepared_relaxation_rates_v1(
          &config, &cases[i].medium, &c, 1.e-6, .3, 1., &rates, &pair));
    REQUIRE(rates.capture_relaxation_eligible == full.capture_relaxation_eligible);
    REQUIRE(!memcmp(rates.species, full.species, sizeof rates.species));
    REQUIRE(!memcmp(pair.eta_N, expected.eta_N, sizeof pair.eta_N));
    REQUIRE(!memcmp(pair.eta_E, expected.eta_E, sizeof pair.eta_E));
    for(int s = 0; s < 2; ++s) {
      const ghl_nrpyleakage_cc_rates_v1 *a = &rates.capture[s], *b = &full.capture[s];
      REQUIRE(close_relative(a->eta_unblocked.number, b->eta_unblocked.number, 1.e-13));
      REQUIRE(close_relative(a->eta_unblocked.energy, b->eta_unblocked.energy, 1.e-13));
      REQUIRE(close_relative(
            a->kappa_relaxation.number, b->kappa_relaxation.number, 1.e-13));
      REQUIRE(close_relative(
            a->kappa_relaxation.energy, b->kappa_relaxation.energy, 1.e-13));
      if(cases[i].fast) {
        REQUIRE(a->eta_blocked.number == 0. && a->eta_blocked.energy == 0.);
        REQUIRE(a->kappa_absorption.number == 0. && a->kappa_absorption.energy == 0.);
        REQUIRE(b->kappa_absorption.number > 0. && b->eta_blocked.energy > 0.);
      }
      else {
        REQUIRE(!memcmp(a, b, sizeof *a));
      }
    }
  }
  const ghl_nrpyleakage_config none = { 0 };
  ghl_abort_if_error(NRPyLeakage_compute_prepared_relaxation_rates_v1(
        &none, NULL, &state, 1.e-6, .3, 1., &rates, NULL));
  REQUIRE(!rates.capture_selected[0] && !rates.capture_selected[1]);
}

/* Probe range guards independently of the EOS. Rejected shortcuts must
 * leave the destination untouched for the logarithmic evaluator. */
static void check_capture_slope_guards(void) {
  for(int i = 0; i < 10; ++i) {
    nrpyl_material_state state = { .Y_np = .5, .Y_pn = .5 };
    ghl_nrpyleakage_material_rates_v1 rates
          = { .capture = { { .eta_unblocked = { 3., 4. } } } };
    ghl_nrpyleakage_moment_pair_v1 *lte = &rates.species[0].equilibrium;
    lte->number = lte->energy = 1.;
    double scale = 1.;
    switch(i) {
      case 0:
        state.mu_e = 101.;
        break;
      case 1:
        state.reaction_gap = -101.;
        break;
      case 2:
        lte->number = 0.;
        break;
      case 3:
        lte->energy = 0.;
        break;
      case 4:
        state.Y_pn = 0.;
        break;
      case 5:
        state.Y_np = 0.;
        break;
      case 6:
        scale = 0x1p-499;
        break;
      case 7:
        scale = 0x1p501;
        break;
      case 8:
        lte->number = DBL_MAX;
        break;
      case 9:
        lte->energy = DBL_MAX;
        break;
    }
    const ghl_nrpyleakage_cc_rates_v1 saved = rates.capture[0];
    REQUIRE(!nrpyl_material_capture_slopes(&state, 1., 0., 0, scale, 1., &rates));
    REQUIRE(!memcmp(&saved, &rates.capture[0], sizeof saved));
  }
}

/* Vary mu_e across underflow of exp(eta-a) and exp(eta). Changing muhat
 * also tests a normal denominator and a vanishing reaction threshold. */
static void check_dilute_absorption(void) {
  const ghl_nrpyleakage_config capture = { .beta_nue = true };
  const double potentials[][2]
        = { { 7.5, .47 }, { 7.5, .46 }, { 7.5, .11 },  { 7.5, .05 },
            { 7.5, 0. },  { 7., .11 },  { 7.555, .11 } };
  const double T = .01;
  for(size_t i = 0; i < sizeof potentials / sizeof *potentials; ++i) {
    const ghl_nrpyleakage_composition state
          = { potentials[i][0], potentials[i][1], .7, .1 };
    /* Independent inversion of the half-order Fermi integrals gives
     * eta_n - eta_p. Integrate the shifted Boltzmann spectrum and apply
     * the electron vacancy at its mean outgoing lepton energy. */
    const double shift = state.muhat / T - 754.9202312144553;
    const double a = fmax(-shift, 0.), b = fmax(shift, 0.);
    const double number = 12. + 6. * (a + b) + a * a + b * b;
    const double energy = 20. + 12. * a + 8. * b + 3. * a * a + b * b + a * a * a / 3.;
    const double vacancy
          = 1. / (1. + exp(state.mu_e / T - (3. * energy / number + shift)));
    /* n_b sigma_0 (T/m_e)^2 (1 + 3 g_A^2) Y_np / 4 in inverse centimeters. */
    const double scale = 9.837602739914227e-11 * exp(-a) * vacancy;
    ghl_nrpyleakage_material_rates_v1 rates[2];
    ghl_nrpyleakage_log_lte logs;
    ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
          &capture, NULL, &state, 4.6e-5, .1, T, &rates[0], NULL));
    ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_log_lte(
          &capture, NULL, &state, 4.6e-5, .1, T, &rates[1], NULL, &logs));
    for(int j = 0; j < 2; ++j) {
      const ghl_nrpyleakage_moment_pair_v1 kappa = rates[j].capture[0].kappa_absorption;
      REQUIRE(close_relative(kappa.number, scale * number, 1.e-10));
      REQUIRE(close_relative(kappa.energy, scale * energy, 1.e-10));
    }
  }
}

static void check_prepared_lte_limits(void) {
  const ghl_nrpyleakage_config capture = { .beta_nue = true };
  ghl_nrpyleakage_composition composition = { .mu_e = -1000., .X_n = .6, .X_p = .3 };
  ghl_nrpyleakage_material_rates_v1 rates;
  ghl_nrpyleakage_pair_coefficients pair;
  ghl_nrpyleakage_log_lte logs;

  /* At T = 1 MeV the dilute F2 and F3 limits are 2 exp(eta) and
   * 6 exp(eta). Both populations round to zero, but the slope is finite. */
  ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_log_lte(
        &capture, NULL, &composition, 1.e-6, .3, 1., &rates, &pair, &logs));
  REQUIRE(pair.n_eq[0] == 0. && pair.J_eq[0] == 0.);
  const double log_density = log(8. * M_PI / NRPyLeakage_hc3) + composition.mu_e;
  REQUIRE(fabs(logs.equilibrium[0].number - log_density) < 1.e-12);
  REQUIRE(fabs(logs.equilibrium[0].energy - (log_density + log(3.))) < 1.e-12);
  REQUIRE(logs.plasmon.number == -INFINITY && logs.plasmon.energy == -INFINITY);
  REQUIRE(rates.capture_relaxation_eligible);
  REQUIRE(
        isfinite(rates.capture[0].kappa_relaxation.number)
        && rates.capture[0].kappa_relaxation.number > 0.);

  /* The ordinary interface requires positive populations. A rejected call
   * must leave both previously computed outputs intact. */
  const ghl_nrpyleakage_material_rates_v1 saved = rates;
  const ghl_nrpyleakage_pair_coefficients saved_pair = pair;
  REQUIRE(
        NRPyLeakage_compute_prepared_material_rates_v1(
              &capture, NULL, &composition, 1.e-6, .3, 1., &rates, &pair)
        == ghl_error_nrpyleakage_nonfinite_output);
  REQUIRE(!memcmp(&rates, &saved, sizeof rates));
  REQUIRE(!memcmp(&pair, &saved_pair, sizeof pair));

  composition.mu_e = 2.;
  ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
        &capture, NULL, &composition, 1.e-6, .3, 1., &rates, &pair));
  REQUIRE(pair.n_eq[0] > 0. && pair.n_eq[0] == rates.species[0].equilibrium.number);
  REQUIRE(pair.J_eq[0] > 0. && pair.J_eq[0] == rates.species[0].equilibrium.energy);
}

static void check_decay_quadrature(void) {
  double n, e, logs[2], hi;
  int panels;
  const ghl_error_codes_t invalid = ghl_error_nrpyleakage_medium_invalid;
  REQUIRE(!nrpyl_material_from_log(NAN, &n));
  REQUIRE(
        nrpyl_cc_decay_joint_moments(
              1., 0., 0., 1, -NRPyLeakage_m_e_c2 - 1.e-12, NULL, logs, NULL)
        == ghl_success);
  REQUIRE(logs[0] > 0. && logs[1] > 0.);
  const double bad_windows[][6]
        = { { 0., 0., 0., 1., -2., 2. },          { INFINITY, 0., 0., 1., -2., 2. },
            { 1., NAN, 0., 1., -2., 2. },         { 1., 0., INFINITY, 1., -2., 2. },
            { 1., 0., 0., 1., NAN, 2. },          { 1., 0., 0., 0., -2., 2. },
            { 1., 0., 0., 1., -2., 0. },          { 1., 0., 0., 1., -2., INFINITY },
            { 1., 0., 0., 1., -2.e6, 2. },        { 1., 0., 0., 1., -2., 1.e-12 },
            { DBL_MAX, 0., 0., 1., -1., DBL_MAX } };
  for(size_t i = 0; i < sizeof bad_windows / sizeof *bad_windows; i++) {
    const double *v = bad_windows[i];
    REQUIRE(
          nrpyl_cc_decay_window(v[0], v[1], v[2], (int)v[3], v[4], v[5], &hi, &panels)
          == invalid);
  }
  REQUIRE(
        nrpyl_cc_decay_moments(1., 0., 0., 1, -2., (nrpyl_cc_decay_mode)3, &n, &e)
        == invalid);
  REQUIRE(
        nrpyl_cc_decay_moments(
              0., 0., 0., 1, -2., nrpyl_cc_decay_material_emission, &n, &e)
        == invalid);
  REQUIRE(
        nrpyl_cc_decay_moments(
              1., 0., 0., 1, -2., nrpyl_cc_decay_inverse_absorption, &n, &e)
        == ghl_success);
  REQUIRE(
        nrpyl_cc_decay_moments(
              1., 0., 1.e90, 1, -2., nrpyl_cc_decay_inverse_absorption, &n, &e)
        == invalid);
  REQUIRE(!nrpyl_decay_normalization(1.e110, &n, &e));
  REQUIRE(!nrpyl_decay_normalization(-1000., &n, &e));
  /* An invalid component must not leave a partially updated pair. */
  n = e = logs[0] = logs[1] = 7.;
  REQUIRE(nrpyl_decay_publish_pair(0., 0., NAN, 0., &n, &e, logs) == invalid);
  REQUIRE(
        nrpyl_decay_publish_pair(0., 0., -INFINITY, INFINITY, &n, &e, logs) == invalid);
  REQUIRE(n == 7. && e == 7. && logs[0] == 7. && logs[1] == 7.);
  REQUIRE(
        nrpyl_decay_publish_pair(0., 0., -INFINITY, -INFINITY, &n, &e, logs)
        == ghl_success);
  REQUIRE(logs[0] == -INFINITY && logs[1] == -INFINITY && n == 0. && e == 0.);
  for(int i = 0; i < 2; i++) {
    double bad = i ? -1. : INFINITY;
    REQUIRE(
          nrpyl_decay_publish_pair(bad, 0., -INFINITY, -INFINITY, &n, &e, NULL)
          == invalid);
    REQUIRE(
          nrpyl_decay_publish_pair(0., bad, -INFINITY, -INFINITY, &n, &e, NULL)
          == invalid);
    REQUIRE(nrpyl_decay_publish(1., 2., 3., 4., 5., bad, NULL, logs, NULL) == invalid);
    REQUIRE(n == 0. && e == 0. && logs[0] == -INFINITY && logs[1] == -INFINITY);
  }
  REQUIRE(
        nrpyl_cc_decay_moments(
              1.e100, -1.e103, 0., 1, -2., nrpyl_cc_decay_material_emission, &n, &e)
        == ghl_success);
  REQUIRE(n == 0. && e == 0.);
  double emit[2], inverse[2], material[2];
  /* Independent integral in sqrt(1-x), with both edges at x=0.9999. */
  REQUIRE(
        nrpyl_cc_decay_joint_moments(
              1., NRPyLeakage_m_e_c2 + .0001, .9999, -1, NRPyLeakage_m_e_c2 + 1., emit,
              inverse, material)
        == ghl_success);
  REQUIRE(fabs(material[1] / .053167162382098618 - 1.) < 5.e-12);
  REQUIRE(
        nrpyl_cc_decay_joint_moments(0., 0., 0., 1, -2., emit, inverse, material)
        == invalid);
  for(int i = 0; i < 2; i++) {
    REQUIRE(
          nrpyl_cc_decay_joint_moments(
                1., 0., 0., 1, 0., i ? emit : NULL, inverse, i ? material : NULL)
          == ghl_success);
    REQUIRE(inverse[0] == 0. && inverse[1] == 0.);
    REQUIRE(
          nrpyl_cc_decay_moments_with_logs(
                1., 0., 0., 1, 0., nrpyl_cc_decay_material_emission, &n, &e,
                i ? logs : NULL)
          == ghl_success);
    REQUIRE(n == 0. && e == 0.);
  }
  REQUIRE(emit[0] == 0. && emit[1] == 0. && material[0] == 0. && material[1] == 0.);
  REQUIRE(logs[0] == -INFINITY && logs[1] == -INFINITY);

  /* Compare joint and separate moments for saturated and dilute occupations. */
  const double states[][4]
        = { { 1., 0., 1., -2. },   { 1., -50., 0., -2. },  { 1., 0., -41., -2. },
            { 1., 0., 257., -2. }, { 51., 0., 0., -2. },   { 1., 0., 0., -81. },
            { 1., 255., 0., -3. }, { 1., 300., 0., -2. },  { 1., -700., 0., -2. },
            { 1., 700., 0., -2. }, { 1.e100, 0., 0., -2. } };
  for(size_t i = 0; i < sizeof states / sizeof *states; i++) {
    const double T = states[i][0], mu = states[i][1], eta = states[i][2],
                 q = states[i][3];
    double only[2], joint_emit[2], joint_inverse[2];
    REQUIRE(
          nrpyl_cc_decay_joint_moments(T, mu, eta, 1, q, NULL, only, NULL)
          == ghl_success);
    REQUIRE(
          nrpyl_cc_decay_joint_moments(T, mu, eta, 1, q, joint_emit, joint_inverse, NULL)
          == ghl_success);
    REQUIRE(only[0] == joint_inverse[0] && only[1] == joint_inverse[1]);
    REQUIRE(
          nrpyl_cc_decay_joint_moments(T, mu, eta, 1, q, emit, inverse, material)
          == ghl_success);
    for(int mode = 0; mode <= 2; mode++) {
      const double *pair = mode == 0 ? material : mode == 1 ? emit : inverse;
      REQUIRE(
            nrpyl_cc_decay_moments(T, mu, eta, 1, q, (nrpyl_cc_decay_mode)mode, &n, &e)
            == ghl_success);
      if(mode != nrpyl_cc_decay_material_emission) {
        const double *joint
              = mode == nrpyl_cc_decay_blocked_emission ? joint_emit : joint_inverse;
        REQUIRE(
              close_relative(n, joint[0], 5.e-12)
              && close_relative(e, joint[1], 5.e-12));
      }
      REQUIRE(close_relative(n, pair[0], 1.e-11) && close_relative(e, pair[1], 1.e-11));
      REQUIRE(
            nrpyl_cc_decay_moments_with_logs(
                  T, mu, eta, 1, q, (nrpyl_cc_decay_mode)mode, &n, &e, logs)
            == ghl_success);
      REQUIRE(
            close_relative(exp(logs[0]), pair[0], 1.e-11)
            && close_relative(exp(logs[1]), pair[1], 1.e-11));
    }
  }
  /* Independent 120-point Gauss-Legendre integration in sqrt(hi-x),
   * split about both Fermi edges. A blocked rate can vanish in linear
   * units while its logarithm still contributes to detailed balance. */
  const double cold[][8]
        = { { 150., 0., -4980.886785199491, -4980.990463381053, 18.420028473146896,
              -4979.788372973448, -4979.842815694364, 18.419818320238633 },
            { 50., 5000., 41.95732465654086, 34.06872027574155, 9.615752595373932,
              50.09982161048464, 42.58591346714404, 9.903434273032124 },
            { 40., 3000., 42.268558246799394, 41.99552975627645, -2980.924961754638,
              50.55943306895719, 50.42078279169906, -2980.218395311024 },
            { 60., 7000., 41.503011849276405, -2958.0044928662123, 16.533122936921842,
              49.44841744197105, -2949.4031118442945, 16.568520401835592 } };
  for(size_t i = 0; i < sizeof cold / sizeof *cold; ++i) {
    double values[2][3];
    ghl_abort_if_error(nrpyl_cc_decay_integrate(
          .01, cold[i][0], cold[i][1], -1, 100., NULL, NULL, NULL, values));
    for(int w = 0; w < 2; ++w) {
      for(int m = 0; m < 3; ++m) {
        REQUIRE(fabs(values[w][m] - cold[i][2 + 3 * w + m]) < 5.e-12);
      }
    }
  }
  /* Antineutrino energy moment just inside the upper edge of one panel.
   * Reference from independent high-precision integration in E_nu/T. */
  REQUIRE(
        nrpyl_cc_decay_joint_moments(
              50., 700., -10., -1, 100.51099894949617, emit, inverse, NULL)
        == ghl_success);
  REQUIRE(close_relative(emit[1], 2.3043638853905516e-6, 5.e-12));
  /* F3 must remain finite even when the linear phase space underflows. */
  REQUIRE(
        nrpyl_cc_decay_joint_moments(1.e100, 0., 1.e100, 1, -2., emit, inverse, material)
        == invalid);
  REQUIRE(
        nrpyl_cc_decay_joint_moments(1., 0., 1.e100, 1, -2., emit, inverse, material)
        == invalid);
}

static void check_decay_range(void) {
  const ghl_error_codes_t invalid = ghl_error_nrpyleakage_medium_invalid;
  const ghl_error_codes_t overflow = ghl_error_nrpyleakage_nonfinite_output;
  const ghl_nrpyleakage_medium medium = { .use_decay = true };
  const ghl_nrpyleakage_config cfg = { .nucleon_decay = true };
  nrpyl_material_state state = { .X_n = .5,
                                 .X_p = .5,
                                 .Y_np = .5,
                                 .Y_pn = .5,
                                 .rho_cgs = 1.e12,
                                 .log_targets = { log(.5), log(.5) },
                                 .reaction_gap = -3. };
  nrpyl_fermi_integrals fermi;
  REQUIRE(nrpyl_fermi_moments(0., &fermi) == ghl_success);
  nrpyl_decay_tail tails[2] = { 0 };
  nrpyl_beta_moments a, b, c, d;
  REQUIRE(
        nrpyl_selected_beta_source_moments(
              &cfg, &medium, 0., &state, 0., 0., &fermi, &fermi, &a, &b, &c, &d, tails)
        == invalid);
  REQUIRE(
        nrpyl_recover_decay_tail(&medium, &state, 0., 0., 1, true, NULL, tails)
        == invalid);
  /* An underflowed population must be reconstructed from the fractions. */
  for(int i = 0; i < 2; i++) {
    tails[0] = (nrpyl_decay_tail){ 0 };
    state.Y_np = i ? .5 : 0.;
    state.Y_pn = i ? 0. : .5;
    a = b = (nrpyl_beta_moments){ 0 };
    REQUIRE(
          nrpyl_add_decay_pair(&medium, &state, 1., 0., 1, &a, &b, tails)
          == ghl_success);
    REQUIRE(
          tails->recovered && tails->opacity.number > 0. && tails->emission.energy > 0.);
  }
  state.rho_cgs = 0.;
  REQUIRE(
        nrpyl_recover_decay_tail(&medium, &state, 1., 0., 1, true, NULL, tails)
        == ghl_error_nrpyleakage_blocking);
  state.Y_np = state.Y_pn = .5;
  state.rho_cgs = 1.e12;
  for(int i = 0; i < 4; i++) {
    a = b = (nrpyl_beta_moments){ 1., 2. };
    double *bad[] = { &a.number, &a.energy, &b.number, &b.energy };
    *bad[i] = INFINITY;
    REQUIRE(nrpyl_add_decay_pair(&medium, &state, 1., 0., 1, &a, &b, tails) == invalid);
    REQUIRE(isinf(*bad[i]));
  }
  /* Reject overflow in every rate accumulated on top of capture. */
  for(int i = 0; i < 8; i++) {
    ghl_nrpyleakage_material_rates_v1 rates = { 0 };
    ghl_nrpyleakage_cc_rates_v1 *cc = &rates.capture[0];
    double *fields[] = { &cc->eta_blocked.number,      &cc->eta_blocked.energy,
                         &cc->eta_unblocked.number,    &cc->eta_unblocked.energy,
                         &cc->kappa_absorption.number, &cc->kappa_absorption.energy,
                         &cc->kappa_relaxation.number, &cc->kappa_relaxation.energy };
    *fields[i] = INFINITY;
    REQUIRE(
          nrpyl_material_fill_cc(
                &cfg, &medium, &state, 1., 0., &fermi, 0, 1., 1., &rates)
          == overflow);
  }
  /* In geometric units the opacity overflows before the cgs value. */
  state.rho_cgs = DBL_MAX;
  state.reaction_gap = -3.e8;
  REQUIRE(
        nrpyl_recover_decay_tail(&medium, &state, 1.e8, 0., 1, false, NULL, tails)
        == overflow);
  state.reaction_gap = -3.e12;
  REQUIRE(
        nrpyl_recover_decay_tail(&medium, &state, 1.e12, 0., 1, false, NULL, tails)
        == overflow);
  state.reaction_gap = -3.;
  REQUIRE(
        nrpyl_recover_decay_tail(&medium, &state, 1., 0., 1, true, NULL, tails)
        == overflow);
  /* The extra temperature factor overflows only the energy moment. */
  state.rho_cgs = 1.e232;
  state.reaction_gap = -3.e10;
  state.mu_e = 1.e13;
  REQUIRE(
        nrpyl_recover_decay_tail(&medium, &state, 1.e10, 0., 1, true, NULL, tails)
        == overflow);

  REQUIRE(isfinite(tails->emission.number) && isinf(tails->emission.energy));

  /* Choose a density with normal number opacity and subnormal energy opacity. */
  state.reaction_gap = -1.;
  state.mu_e = 0.;
  double inverse[2];
  REQUIRE(
        nrpyl_cc_decay_joint_moments(1., 0., 0., 1, -1., NULL, inverse, NULL)
        == ghl_success);
  state.rho_cgs = 2. * DBL_MIN
                  / (nrpyl_nucleon_opacity_scale(1., 1.) * nrpyl_cc_strength()
                     * state.Y_np * inverse[0]);
  b = (nrpyl_beta_moments){ 0 };
  tails[0] = (nrpyl_decay_tail){ 0 };
  REQUIRE(
        nrpyl_add_decay_pair(&medium, &state, 1., 0., 1, NULL, &b, tails)
        == ghl_success);
  REQUIRE(tails->recovered && isnormal(tails->opacity.number));
  REQUIRE(fpclassify(tails->opacity.energy) == FP_SUBNORMAL);

  /* At a narrow endpoint energy has an additional power of x. Sweep the
   * Fermi tail through underflow for each direction. */
  for(int sign = -1; sign <= 1; sign += 2) {
    state.rho_cgs = 1.e12;
    for(int mu = 695; mu <= 750; mu++) {
      state.mu_e = sign * mu;
      a = b = (nrpyl_beta_moments){ 0 };
      tails[0] = (nrpyl_decay_tail){ 0 };
      REQUIRE(
            nrpyl_add_decay_pair(&medium, &state, 1., 0., 1, &a, &b, tails)
            == ghl_success);
      if(tails->recovered) {
        REQUIRE(tails->opacity.number >= 0. && tails->emission.number >= 0.);
        REQUIRE(a.number == 0. && b.number == 0.);
      }
    }
    REQUIRE(tails->recovered);
  }
  /* The diffusion ratio exceeds DBL_MAX even though the rate is normal.
   * Evaluate the diffusion limit directly, without the large ratio. */
  const nrpyl_decay_tail ordinary = { 0 };
  const double limited
        = nrpyl_effective_emission_with_decay(1.e42, 1.e8, 1.e-296, 1.e35, &ordinary, 1);
  REQUIRE(
        close_relative(limited, 1.e-296 * 1.e35 * NRPyLeakage_c_light / 6.e16, 1.e-12));
  REQUIRE(nrpyl_effective_emission_with_decay(1., 1., 0., 1., &ordinary, 1) == 0.);
  const double tiny = DBL_MIN / 4.;
  const nrpyl_decay_tail tail = { .recovered = true,
                                  .opacity = { tiny, tiny },
                                  .log_opacity = { log(tiny), log(tiny) } };
  REQUIRE(nrpyl_effective_emission_with_decay(0., 1., tiny, 1., &tail, 0) == 0.);
  REQUIRE(
        nrpyl_effective_emission_with_decay(1., 1., 1., 1., &tail, 0)
        == nrpyl_effective_emission_rate(1., 1., 1., 1.));
  REQUIRE(close_relative(
        nrpyl_effective_emission_with_decay(1., 1., 2. * tiny, 1., &tail, 0),
        2. * tiny * NRPyLeakage_c_light / 6., 1.e-12));
}

static void check_decay_output_fallbacks(const ghl_eos_parameters *eos) {
  const ghl_nrpyleakage_config cfg = { .nucleon_decay = true };
  const ghl_nrpyleakage_medium medium
        = { .use_decay = true, .disable_nucleon_blocking = true };
  const ghl_neutrino_optical_depths tau = { 0 };
  const ghl_error_codes_t overflow = ghl_error_nrpyleakage_nonfinite_output;
  ghl_neutrino_opacities kappa = { .nue = { NAN, NAN } };
  ghl_neutrino_luminosities lum = { NAN, NAN, NAN };
  double R = NAN, Q = NAN;

  /* A dilute inverse reaction forces tail recovery. Only the energy
   * emissivity overflows, so the signed number source must survive. */
  X_n = X_p = .5;
  const double T = 1.e50;
  muhat = -3. * T;
  mu_e = 1000. * T;
  REQUIRE(
        NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
              &cfg, &medium, eos, 1.e-5, .1, T, &tau, &kappa, &R, &Q)
        == overflow);
  REQUIRE(isfinite(R) && R < 0. && Q == 0.);
  REQUIRE(kappa.nue[0] == 0. && kappa.nue[1] == 0.);
  REQUIRE(
        NRPyLeakage_compute_neutrino_luminosities_with_config(
              &cfg, &medium, eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, T, 1., &tau,
              &lum)
        == overflow);
  REQUIRE(lum.nue == 0. && lum.anue == 0. && lum.nux == 0.);

  /* Overflow both inverse moments while leaving the other flavors inactive. */
  allow_large_rho = true;
  muhat = -3.e106;
  mu_e = 0.;
  kappa = (ghl_neutrino_opacities){ .anue = { NAN, NAN }, .nux = { NAN, NAN } };
  REQUIRE(
        NRPyLeakage_compute_neutrino_opacities_with_config(
              &cfg, &medium, eos, 1.e100, .1, 1.e106, &tau, &kappa)
        == overflow);
  allow_large_rho = false;
  for(int i = 0; i < 2; ++i) {
    REQUIRE(kappa.nue[i] == nrpyl_opacity_floor_geom());
    REQUIRE(kappa.anue[i] == 0. && kappa.nux[i] == 0.);
  }
}

static void check_material_decay(const ghl_eos_parameters *eos) {
  ghl_nrpyleakage_medium medium = { .use_decay = true, .disable_reaction_shift = true };
  ghl_nrpyleakage_config cfg = { .nucleon_decay = true };
  ghl_nrpyleakage_material_rates_v1 rates;
  X_n = X_p = .5;
  mu_e = 0.;
  for(int species = 0; species < 2; species++) {
    muhat = species ? 3. : -3.;
    for(int capture = 0; capture < 3; capture++) {
      cfg.beta_nue = capture == 1;
      cfg.beta_anue = capture == 2;
      REQUIRE(
            NRPyLeakage_compute_material_rates_v1(
                  &cfg, &medium, eos, 1.e-6, .2, 1., &rates, NULL)
            == ghl_success);
      REQUIRE(rates.capture_relaxation_eligible == (capture == 0));
      REQUIRE(rates.capture[species].eta_blocked.number > 0.);
      REQUIRE(rates.capture[species].kappa_absorption.energy > 0.);
      if(!capture) {
        REQUIRE(rates.capture[1 - species].eta_blocked.number == 0.);
        REQUIRE(rates.capture[species].kappa_relaxation.number > 0.);
      }
    }
  }
  cfg = (ghl_nrpyleakage_config){ 0 };
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &cfg, &medium, eos, 1.e-6, .2, 1., &rates, NULL)
        == ghl_success);
  REQUIRE(!rates.capture_selected[0] && !rates.capture_selected[1]);
  nrpyl_material_state state = { .X_n = .5,
                                 .X_p = .5,
                                 .Y_np = .5,
                                 .Y_pn = .5,
                                 .rho_cgs = 1.e12,
                                 .log_targets = { log(.5), log(.5) },
                                 .reaction_gap = -3. };
  nrpyl_fermi_integrals fermi;
  REQUIRE(nrpyl_fermi_moments(0., &fermi) == ghl_success);
  cfg.nucleon_decay = true;
  for(int i = 0; i < 2; i++) {
    state.X_n = i;
    state.X_p = 1 - i;
    REQUIRE(
          nrpyl_material_fill_cc(
                &cfg, &medium, &state, 1., 0., &fermi, 0, 1., 1., &rates)
          == ghl_success);
    REQUIRE(rates.capture[0].eta_blocked.number == 0.);
  }
  state.X_n = state.X_p = .5;
  state.mu_e = -800.;
  REQUIRE(
        nrpyl_material_fill_cc(&cfg, &medium, &state, 1., 0., &fermi, 0, 1., 1., &rates)
        == ghl_success);
  REQUIRE(rates.capture[0].kappa_absorption.number > 0.);
  state.rho_cgs = DBL_MAX;
  state.mu_e = 800.;
  REQUIRE(
        nrpyl_material_fill_cc(&cfg, &medium, &state, 1., 0., &fermi, 0, 1., 1., &rates)
        == ghl_error_nrpyleakage_nonfinite_output);
  state.reaction_gap = -2.e6;
  REQUIRE(
        nrpyl_material_fill_cc(&cfg, &medium, &state, 1., 0., &fermi, 0, 1., 1., &rates)
        == ghl_error_nrpyleakage_medium_invalid);
}

static void check_scattering_range(const ghl_eos_parameters *eos) {
  const ghl_nrpyleakage_config cfg = { .scatter_neutrons = true };
  const ghl_nrpyleakage_medium bare
        = { .disable_nucleon_blocking = true, .disable_reaction_shift = true };
  const double smallest = nextafter(0., 1.);
  ghl_nrpyleakage_material_rates_v1 rates;
  mu_e = muhat = X_p = 0.;
  X_n = .51;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &cfg, &bare, eos, smallest, .2, 3., &rates, NULL)
        == ghl_success);
  /*
   * Independent zero-degeneracy F4/F2 and F5/F3 integrals give 0.547
   * and 0.879 binary64 subnormal quanta. Both round to one quantum.
   */
  REQUIRE(rates.species[2].scatter_e2.number == smallest);
  REQUIRE(rates.species[2].scatter_e2.energy == smallest);

  const ghl_nrpyleakage_config alpha = { .alpha_scattering = true };
  ghl_nrpyleakage_medium alpha_targets = bare;
  alpha_targets.use_alpha_scattering = alpha_targets.has_X_a = true;
  alpha_targets.X_a = .5;
  X_n = 0.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &alpha, &alpha_targets, eos, smallest, .2, 10., &rates, NULL)
        == ghl_success);
  /* The two exact coherent moments are 0.572 and 0.920 subnormal quanta. */
  REQUIRE(rates.species[2].scatter_e2.number == smallest);
  REQUIRE(rates.species[2].scatter_e2.energy == smallest);

  const ghl_nrpyleakage_config mixed
        = { .scatter_neutrons = true, .alpha_scattering = true };
  X_n = .3;
  alpha_targets.X_a = .6;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &mixed, &alpha_targets, eos, smallest, .2, 3.5, &rates, NULL)
        == ghl_success);
  /*
   * Independently rounded number contributions vanish separately, but
   * their group is 0.522 subnormal quanta and must round to one.
   */
  REQUIRE(rates.species[2].scatter_e2.number == smallest);
  REQUIRE(rates.species[2].scatter_e2.energy == smallest);

  // At this density the split coefficients must be assembled using their
  // scaled coefficients. Compare each published contribution with its
  // single-channel result, allowing one quantum for the separately rounded sum.
  const ghl_nrpyleakage_config heavy = { .coherent_scattering = true };
  const ghl_nrpyleakage_config both
        = { .coherent_scattering = true, .alpha_scattering = true };
  alpha_targets.use_coherent_scattering = alpha_targets.has_X_h = true;
  alpha_targets.has_Abar = alpha_targets.has_Zbar = true;
  alpha_targets.X_h = .08;
  alpha_targets.Abar = 56.;
  alpha_targets.Zbar = 26.;
  ghl_nrpyleakage_material_rates_v1 heavy_rates, alpha_rates;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &heavy, &alpha_targets, eos, smallest, .2, 10., &heavy_rates, NULL)
        == ghl_success);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &alpha, &alpha_targets, eos, smallest, .2, 10., &alpha_rates, NULL)
        == ghl_success);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &both, &alpha_targets, eos, smallest, .2, 10., &rates, NULL)
        == ghl_success);
  for(int s = 0; s < 3; ++s) {
    const ghl_nrpyleakage_species_rates_v1 *r = &rates.species[s];
    REQUIRE(r->scatter_heavy_nucleus.number == heavy_rates.species[s].scatter_e2.number);
    REQUIRE(r->scatter_heavy_nucleus.energy == heavy_rates.species[s].scatter_e2.energy);
    REQUIRE(r->scatter_alpha.number == alpha_rates.species[s].scatter_e2.number);
    REQUIRE(r->scatter_alpha.energy == alpha_rates.species[s].scatter_e2.energy);
    REQUIRE(r->scatter_heavy_nucleus.energy > 0. && r->scatter_alpha.energy > 0.);
    REQUIRE(
          fabs(r->scatter_e2.energy - r->scatter_alpha.energy
               - r->scatter_heavy_nucleus.energy)
          <= smallest);
  }
  allow_large_rho = true;
  X_n = 0.;
  alpha_targets.X_a = .5;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &cfg, &bare, eos, 1.e271, .2, 1.e24, &rates, NULL)
        == ghl_success);
  REQUIRE(
        rates.species[2].scatter_e2.number == 0.
        && rates.species[2].scatter_e2.energy == 0.);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &alpha, &alpha_targets, eos, 1.e271, .2, 1., &rates, NULL)
        == ghl_success);
  const double charge = 8. * NRPyLeakage_sinthw2;
  const double alpha_scale
        = 1.e271
          * (NRPyLeakage_units_geom_to_cgs_D * NRPyLeakage_sigma_0 / NRPyLeakage_amu)
          * .5 * charge * charge / (96. * NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2);
  REQUIRE(close_relative(
        rates.species[2].scatter_e2.number, alpha_scale * 12.93941766505998, 3.e-8));
  REQUIRE(close_relative(
        rates.species[2].scatter_e2.energy, alpha_scale * 20.81345145807960, 3.e-8));

  X_n = 1.e-80;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &cfg, &bare, eos, 1.e271, .2, 1.e24, &rates, NULL)
        == ghl_success);
  const double strength = (5. * NRPyLeakage_alpha * NRPyLeakage_alpha + 1.) / 24.;
  const double scaled
        = (1.e271 * X_n) * 1.e48
          * (NRPyLeakage_units_geom_to_cgs_D * NRPyLeakage_N_A * NRPyLeakage_sigma_0)
          * strength / (NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2);
  /* Independent FD integrals here differ from the inherited FD fits. */
  REQUIRE(close_relative(
        rates.species[2].scatter_e2.number, scaled * 12.93941766505998, 2.e-3));
  REQUIRE(close_relative(
        rates.species[2].scatter_e2.energy, scaled * 20.81345145807960, 2.e-3));
  allow_large_rho = false;
  X_n = .51;
  X_p = .21;
}

static void check_range_failure(
      const ghl_eos_parameters *eos,
      const ghl_nrpyleakage_config *cfg,
      const ghl_nrpyleakage_medium *medium,
      double rho,
      double T,
      ghl_error_codes_t status) {
  ghl_nrpyleakage_material_rates_v1 rates = { .capture_relaxation_eligible = true };
  ghl_nrpyleakage_pair_coefficients packet = { .eta_N = { 13., 14., 15. } };
  unsigned char before_rates[sizeof rates], before_pair[sizeof packet];
  memcpy(before_rates, &rates, sizeof rates);
  memcpy(before_pair, &packet, sizeof packet);
  const ghl_error_codes_t actual = NRPyLeakage_compute_material_rates_v1(
        cfg, medium, eos, rho, .2, T, &rates, &packet);
  if(actual != status) {
    ghl_error(
          "Range witness at rho=%g, T=%g, mu_e=%g, muhat=%g expected %d, got %d\n", rho,
          T, mu_e, muhat, status, actual);
  }
  REQUIRE(!memcmp(before_rates, &rates, sizeof rates));
  REQUIRE(!memcmp(before_pair, &packet, sizeof packet));
}

static void check_material_range_errors(const ghl_eos_parameters *eos) {
  const ghl_nrpyleakage_medium bare
        = { .disable_nucleon_blocking = true, .disable_reaction_shift = true };
  const ghl_nrpyleakage_config none = { 0 }, brems = { .brems_nux_anux = true },
                               scatter = { .scatter_neutrons = true },
                               capture = { .beta_nue = true };
  const ghl_error_codes_t range = ghl_error_nrpyleakage_nonfinite_output;
  allow_large_rho = true;
  mu_e = muhat = 0.;
  X_n = X_p = .3;
  /*
   * Distinguish overflow in the number coefficient from overflow only
   * after multiplying by the mean energy. The test supplies a synthetic EOS.
   */
  check_range_failure(eos, &brems, &bare, 1.e103, 1.e20, range);
  check_range_failure(eos, &brems, &bare, 1.e86, 1.e20, range);
  check_range_failure(eos, &scatter, &bare, 1.e271, 1.e24, range);
  check_range_failure(eos, &capture, &bare, 1.e130, 1.e30, range);
  check_range_failure(eos, &capture, &bare, 1.e100, 1.e30, range);
  /*
   * Charge-current emissivity before blocking can overflow even when
   * blocked gain is finite. Separately, a target can absorb with no gain.
   */
  muhat = -200.e30;
  check_range_failure(eos, &capture, &bare, 1.e130, 1.e30, range);
  muhat = 0.;
  X_p = 0.;
  check_range_failure(eos, &capture, &bare, 1.e271, 1.e24, range);
  const ghl_nrpyleakage_config mixed_scatter
        = { .scatter_neutrons = true, .coherent_scattering = true };
  ghl_nrpyleakage_medium heavy = bare;
  heavy.use_coherent_scattering = heavy.has_X_h = heavy.has_Abar = heavy.has_Zbar = true;
  heavy.X_h = .4;
  heavy.Abar = 56.;
  heavy.Zbar = 26.;
  X_n = .6;
  /*
   * The coherent and free factors are finite individually. The larger
   * density first overflows their number sum, the smaller their energy sum.
   */
  check_range_failure(eos, &mixed_scatter, &heavy, 1.36e289, 1.e10, range);
  check_range_failure(eos, &mixed_scatter, &heavy, 8.48e288, 1.e10, range);
  const ghl_nrpyleakage_config split_scatter
        = { .coherent_scattering = true, .alpha_scattering = true };
  heavy.use_alpha_scattering = heavy.has_X_a = true;
  heavy.X_a = .1;
  X_n = .3;
  check_range_failure(eos, &split_scatter, &heavy, 1.e289, 1.e12, range);

  /*
   * The baryon density overflows in cgs even though rho and the
   * opacity scale are representable. At zero degeneracy F4/F2 < 16
   * and F5/F3 > 16, so only the energy moment exceeds DBL_MAX.
   */
  const double rho = 1.e270;
  const double charge = heavy.Abar - (2. - 4. * NRPyLeakage_sinthw2) * heavy.Zbar;
  const double coefficient
        = rho * (NRPyLeakage_units_geom_to_cgs_D * NRPyLeakage_sigma_0 / NRPyLeakage_amu)
          * (heavy.X_h / heavy.Abar) * charge * charge
          / (24. * NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2);
  const double T = sqrt((DBL_MAX / 16.) / coefficient);
  const ghl_nrpyleakage_config heavy_only = { .coherent_scattering = true };
  ghl_nrpyleakage_material_rates_v1 below;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &heavy_only, &heavy, eos, rho, .2, T / 2., &below, NULL)
        == ghl_success);
  REQUIRE(close_relative(
        below.species[2].scatter_e2.number / (DBL_MAX / 64.), 12.93941766505998, 3.e-8));
  REQUIRE(close_relative(
        below.species[2].scatter_e2.energy / (DBL_MAX / 64.), 20.81345145807960, 3.e-8));
  check_range_failure(eos, &heavy_only, &heavy, rho, T, range);
  check_range_failure(eos, &split_scatter, &heavy, rho, T, range);

  /*
   * The bare nucleon scale overflows, but both weighted contributions
   * fit individually. Their combined energy must still be rejected.
   */
  const double nucleon_scale
        = rho * (NRPyLeakage_units_geom_to_cgs_D * NRPyLeakage_N_A * NRPyLeakage_sigma_0)
          / (NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2);
  const double T_mixed = sqrt(2. * (DBL_MAX / nucleon_scale));
  const double neutron_strength
        = (5. * NRPyLeakage_alpha * NRPyLeakage_alpha + 1.) / 24.;
  X_n = .30 / (neutron_strength * 20.81345145807960);
  ghl_nrpyleakage_medium mixed_targets = heavy;
  mixed_targets.X_h *= (.30 / 20.81345145807960) * (nucleon_scale / coefficient);
  ghl_nrpyleakage_material_rates_v1 elastic, coherent;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &scatter, &bare, eos, rho, .2, T_mixed, &elastic, NULL)
        == ghl_success);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &heavy_only, &mixed_targets, eos, rho, .2, T_mixed, &coherent, NULL)
        == ghl_success);
  REQUIRE(
        elastic.species[2].scatter_e2.energy / DBL_MAX
              + coherent.species[2].scatter_e2.energy / DBL_MAX
        > 1.);
  REQUIRE(
        elastic.species[2].scatter_e2.number / DBL_MAX
              + coherent.species[2].scatter_e2.number / DBL_MAX
        < 1.);
  check_range_failure(eos, &mixed_scatter, &mixed_targets, rho, T_mixed, range);
  X_n = X_p = .3;
  // Distinguish overflow in the grey mean from overflow already in
  // the temperature-weighted coefficient. Both failures are transactional.
  check_range_failure(
        eos, &mixed_scatter, &heavy, 1.e250, 1.e30,
        ghl_error_nrpyleakage_medium_invalid);
  check_range_failure(eos, &mixed_scatter, &heavy, 1.e252, 1.e30, range);
  check_range_failure(eos, &none, &bare, 1.e-5, 1.e75, range);
  check_range_failure(eos, &none, &bare, 1.e-5, 1.e95, range);
  /*
   * Electron-flavor forward gain overflows at a finite LTE population.
   * Ask for the packet so the late validation must preserve both outputs.
   */
  const ghl_nrpyleakage_config pair_only = { .pair_nue_anue = true };
  check_range_failure(eos, &pair_only, &bare, 1.e-5, 1.e40, range);
  const ghl_nrpyleakage_config heavy_pair = { .pair_nux_anux = true };
  const ghl_nrpyleakage_config heavy_plasmon = { .plasmon_nux_anux = true };
  check_range_failure(eos, &heavy_pair, &bare, 1.e-5, 1.e40, range);
  check_range_failure(eos, &heavy_plasmon, &bare, 1.e-5, 1.e32, range);
  check_range_failure(eos, &heavy_plasmon, &bare, 1.e-5, 1.e40, range);

  ghl_nrpyleakage_material_rates_v1 rates;
  mu_e = -625.e-20;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &none, &bare, eos, 1.e-5, .2, 1.e-20, &rates, NULL)
        == ghl_success);
  REQUIRE(isnormal(rates.species[0].equilibrium.number));
  REQUIRE(fpclassify(rates.species[0].equilibrium.energy) == FP_SUBNORMAL);
  mu_e = -660.e-20;
  check_range_failure(eos, &none, &bare, 1.e-5, 1.e-20, range);

  mu_e = DBL_MAX;
  muhat = -DBL_MAX;
  check_range_failure(eos, &none, &bare, 1.e-5, 1., range);
  muhat = mu_e;
  check_range_failure(eos, &none, &bare, 1.e-5, .01, range);
  for(int sign = -1; sign <= 1; sign += 2) {
    mu_e = muhat = sign * 1.e155;
    const ghl_nrpyleakage_config selected
          = { .beta_nue = sign > 0, .beta_anue = sign < 0 };
    const ghl_nrpyleakage_medium shifted = { .disable_nucleon_blocking = true };
    REQUIRE(
          NRPyLeakage_compute_material_rates_v1(
                &selected, &shifted, eos, 1.e-300, .2, 1., &rates, NULL)
          == ghl_success);
    const ghl_nrpyleakage_cc_rates_v1 exposed = rates.capture[sign < 0];
    /*
     * Independent phase-space integrals at eta=0 over (x+q)^2 x^k
     * times the dimensional weak/target factors. The raw integrals
     * alone exceed DBL_MAX. The inherited FD fits set the comparison error.
     */
    REQUIRE(close_relative(exposed.eta_unblocked.number, 3.811090752e49, 2.e-3));
    REQUIRE(close_relative(exposed.eta_unblocked.energy, 1.201017373e50, 2.e-3));
    REQUIRE(exposed.eta_blocked.number > 0. && exposed.kappa_absorption.energy > 0.);
    check_range_failure(eos, &selected, &shifted, 1.e-5, 1., range);
  }
  /*
   * A synthetic chemistry callback can return finite lepton potentials
   * for which the inherited FD polynomial itself exceeds binary64.
   * These states are outside the tabulated material domain. Both
   * outputs must be preserved whether the first or second moment fails.
   */
  for(int k = 60; k <= 65; k += 5) {
    mu_e = muhat = pow(10., k);
    check_range_failure(
          eos, &capture, &bare, 1.e-300, 1., ghl_error_nrpyleakage_blocking);
  }
  mu_e = muhat = 0.;
  const ghl_nrpyleakage_config both = { .beta_nue = true, .beta_anue = true };
  const ghl_nrpyleakage_medium unshifted = { .disable_reaction_shift = true };
  /*
   * Single-target endpoint has exactly zero gain for one flavor and
   * exactly zero absorption for the other in the unshifted closure.
   */
  X_n = .3;
  X_p = 0.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &both, &unshifted, eos, 1.e-5, .2, 1., &rates, NULL)
        == ghl_success);
  REQUIRE(rates.capture[0].eta_unblocked.number == 0.);
  REQUIRE(rates.capture[1].kappa_absorption.energy == 0.);
  REQUIRE(rates.capture[0].kappa_absorption.energy > 0.);
  REQUIRE(rates.capture[1].eta_unblocked.number > 0.);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &both, NULL, eos, 1.e-5, .2, 1., &rates, NULL)
        == ghl_success);
  REQUIRE(rates.capture[0].kappa_absorption.energy == 0.);
  REQUIRE(rates.capture[1].eta_unblocked.number == 0.);
  allow_large_rho = false;
  X_n = .51;
  X_p = .21;
}

static void check_thermal_weights(const ghl_nrpyleakage_material_rates_v1 *rates) {
  const ghl_nrpyleakage_species_rates_v1 heavy = rates->species[2];
  double F2, F3, F4, F5;
  REQUIRE(NRPyLeakage_Fermi_Dirac_integrals(2, 0., &F2) == ghl_success);
  REQUIRE(NRPyLeakage_Fermi_Dirac_integrals(3, 0., &F3) == ghl_success);
  REQUIRE(NRPyLeakage_Fermi_Dirac_integrals(4, 0., &F4) == ghl_success);
  REQUIRE(NRPyLeakage_Fermi_Dirac_integrals(5, 0., &F5) == ghl_success);
  REQUIRE(heavy.scatter_e2.energy > 0.);
  REQUIRE(close_relative(
        heavy.scatter_e2.energy / heavy.scatter_e2.number, (F5 / F3) / (F4 / F2),
        2.e-13));
}

/**
 * At fixed composition the heavy-nucleus opacity is linear in X_h.
 * Scale a normal result to a trace abundance whose coefficient at
 * unit density underflows before the density and T^2 factors enter.
 */
static void check_trace_scattering(void) {
  const ghl_nrpyleakage_config config = { .coherent_scattering = true };
  const ghl_nrpyleakage_composition state = { 5., 5., .7, .2 };
  const double rho = 1.e15 / NRPyLeakage_units_geom_to_cgs_D;
  ghl_nrpyleakage_medium medium = { .use_coherent_scattering = true,
                                    .has_X_h = true,
                                    .X_h = .1,
                                    .has_Abar = true,
                                    .Abar = 50.,
                                    .has_Zbar = true,
                                    .Zbar = 20. };
  ghl_nrpyleakage_material_rates_v1 reference, trace;
  ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
        &config, &medium, &state, rho, .2, 50., &reference, NULL));
  medium.X_h = 1.e-305;
  ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
        &config, &medium, &state, rho, .2, 50., &trace, NULL));
  const ghl_nrpyleakage_moment_pair_v1 expected
        = reference.species[0].scatter_heavy_nucleus;
  const ghl_nrpyleakage_moment_pair_v1 actual = trace.species[0].scatter_heavy_nucleus;
  if(!close_relative(actual.number, expected.number * 1.e-304, 5.e-13)
     || !close_relative(actual.energy, expected.energy * 1.e-304, 5.e-13)) {
    ghl_error(
          "Trace heavy-nucleus opacity mismatch, expected (%.17e, %.17e), got (%.17e, "
          "%.17e)\n",
          expected.number * 1.e-304, expected.energy * 1.e-304, actual.number,
          actual.energy);
  }

  /* A normal alpha contribution must not hide a subnormal heavy component. */
  ghl_nrpyleakage_config mixed = config;
  mixed.alpha_scattering = true;
  medium.use_alpha_scattering = medium.has_X_a = true;
  medium.X_a = .05;
  medium.X_h = 1.e-318;
  ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
        &mixed, &medium, &state, rho, .2, 50., &trace, NULL));
  REQUIRE(
        trace.species[0].scatter_heavy_nucleus.number
        == (expected.number * 10.) * medium.X_h);
  REQUIRE(
        trace.species[0].scatter_heavy_nucleus.energy
        == (expected.energy * 10.) * medium.X_h);

  /* A zero abundance needs no representative mass or charge. */
  medium.X_h = 0.;
  for(int i = 0; i < 2; ++i) {
    medium.has_Abar = medium.has_Zbar = i != 0;
    ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
          &config, &medium, &state, rho, .2, 50., &trace, NULL));
    if(trace.species[0].scatter_heavy_nucleus.number != 0.
       || trace.species[0].scatter_heavy_nucleus.energy != 0.) {
      ghl_error("Nonzero heavy-nucleus opacity at X_h = 0\n");
    }
  }
}

static void check_scattering(const ghl_eos_parameters *eos, double rho) {
  mu_e = muhat = 4.0;
  const ghl_nrpyleakage_medium composition = { .use_coherent_scattering = true,
                                               .has_X_h = true,
                                               .X_h = .1,
                                               .has_Abar = true,
                                               .Abar = 56.,
                                               .has_Zbar = true,
                                               .Zbar = 26.,
                                               .use_alpha_scattering = true,
                                               .has_X_a = true,
                                               .X_a = .05 };
  ghl_nrpyleakage_config cfg = { .coherent_scattering = true, .alpha_scattering = true };
  ghl_nrpyleakage_material_rates_v1 nuclei, elastic, recoil;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &cfg, &composition, eos, rho, .2, 3., &nuclei, NULL)
        == ghl_success);
  ghl_nrpyleakage_material_rates_v1 heavy, alpha;
  const ghl_nrpyleakage_config heavy_only = { .coherent_scattering = true };
  const ghl_nrpyleakage_config alpha_only = { .alpha_scattering = true };
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &heavy_only, &composition, eos, rho, .2, 3., &heavy, NULL)
        == ghl_success);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &alpha_only, &composition, eos, rho, .2, 3., &alpha, NULL)
        == ghl_success);
  for(int s = 0; s < 3; ++s) {
    const ghl_nrpyleakage_species_rates_v1 *r = &nuclei.species[s];
    REQUIRE(close_relative(
          r->scatter_heavy_nucleus.number, heavy.species[s].scatter_e2.number, 4.e-15));
    REQUIRE(close_relative(
          r->scatter_heavy_nucleus.energy, heavy.species[s].scatter_e2.energy, 4.e-15));
    REQUIRE(close_relative(
          r->scatter_alpha.number, alpha.species[s].scatter_e2.number, 4.e-15));
    REQUIRE(close_relative(
          r->scatter_alpha.energy, alpha.species[s].scatter_e2.energy, 4.e-15));
    REQUIRE(r->scatter_free.number == 0. && r->scatter_free.energy == 0.);
    REQUIRE(
          !nuclei.scatter_recoil_applied && !nuclei.capture_selected[0]
          && !nuclei.capture_selected[1]);
  }
  cfg.scatter_neutrons = cfg.scatter_protons = true;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &cfg, &composition, eos, rho, .2, 3., &elastic, NULL)
        == ghl_success);
  cfg.nc_recoil = true;
  ghl_nrpyleakage_medium recoil_veto = composition;
  recoil_veto.disable_nc_recoil = true;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &cfg, &recoil_veto, eos, rho, .2, 3., &recoil, NULL)
        == ghl_success);
  REQUIRE(!memcmp(&recoil, &elastic, sizeof recoil));
  const ghl_error_codes_t error = NRPyLeakage_compute_material_rates_v1(
        &cfg, &composition, eos, rho, .2, 3., &recoil, NULL);
#if NRPyLeakage_enable_nc_recoil_form_factors
  REQUIRE(error == ghl_success);
  REQUIRE(recoil.scatter_recoil_applied);
  for(int s = 0; s < 3; ++s) {
    REQUIRE(
          recoil.species[s].scatter_free.number
          == recoil.species[s].scatter_fixed.number);
    REQUIRE(
          recoil.species[s].scatter_free.energy
          == recoil.species[s].scatter_fixed.energy);
    REQUIRE(recoil.species[s].scatter_e2.number == nuclei.species[s].scatter_e2.number);
    REQUIRE(recoil.species[s].scatter_e2.energy == nuclei.species[s].scatter_e2.energy);
    REQUIRE(elastic.species[s].scatter_e2.energy > nuclei.species[s].scatter_e2.energy);
    REQUIRE(elastic.species[s].scatter_fixed.energy == 0.);
    REQUIRE(recoil.species[s].scatter_fixed.energy > 0.);
    REQUIRE(recoil.species[s].scatter_fixed.number > 0.);
    REQUIRE(!close_relative(
          recoil.species[s].scatter_fixed.energy,
          elastic.species[s].scatter_e2.energy - nuclei.species[s].scatter_e2.energy,
          1.e-8));
  }
#else
  REQUIRE(error == ghl_error_nrpyleakage_blocking);
#endif
  // A configuration-only recoil request uses the EOS free targets and
  // moves their whole contribution into the fixed energy-law group.
  const ghl_nrpyleakage_config recoil_only
        = { .scatter_neutrons = true, .nc_recoil = true };
  const ghl_error_codes_t no_medium = NRPyLeakage_compute_material_rates_v1(
        &recoil_only, NULL, eos, rho, .2, 3., &recoil, NULL);
#if NRPyLeakage_enable_nc_recoil_form_factors
  REQUIRE(no_medium == ghl_success && recoil.scatter_recoil_applied);
  REQUIRE(recoil.species[2].scatter_e2.energy == 0.);
  REQUIRE(
        recoil.species[2].scatter_free.energy == recoil.species[2].scatter_fixed.energy);
  REQUIRE(recoil.species[2].scatter_fixed.energy > 0.);
#else
  REQUIRE(no_medium == ghl_error_nrpyleakage_blocking);
#endif
}

static void check_pair_range(const ghl_eos_parameters *eos, double rho) {
  const ghl_nrpyleakage_config ann = { .pair_nue_anue = true, .pair_nux_anux = true };
  mu_e = muhat = 8.01;
  ghl_nrpyleakage_material_rates_v1 rates;
  ghl_nrpyleakage_pair_coefficients packet;
  memset(&packet, 0xff, sizeof packet);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &ann, NULL, eos, rho, .2, .01, &rates, &packet)
        == ghl_success);
  REQUIRE(packet.has_log_annihilation);
  const ghl_nrpyleakage_pair_radiation vacuum = { 0 };
  const ghl_neutrino_opacities base = { 0 };
  ghl_neutrino_opacities opacity;
  ghl_nrpyleakage_pair_sources sources;
  REQUIRE(
        NRPyLeakage_compute_pair_sources(&packet, &vacuum, &base, &sources, &opacity)
        == ghl_success);
  REQUIRE(sources.number_source == 0.);
  REQUIRE(sources.energy_source[0] > 0. && sources.energy_source[1] > 0.);
  REQUIRE(sources.extinction[0] == 0. && sources.extinction[1] == 0.);

  /*
   * The heavy channel has a different weak coefficient but the same
   * dilute-leg range problem. Its dimensional number gain survives here.
   */
  mu_e = muhat = 7.86;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &ann, NULL, eos, rho, .2, .01, &rates, &packet)
        == ghl_success);
  REQUIRE(fpclassify(rates.heavy_thermal_emission.number) == FP_SUBNORMAL);
  REQUIRE(close_relative(
        rates.heavy_thermal_emission.number,
        packet.eta_N[0] * (NRPyLeakage_C1pC2_nux_anux / NRPyLeakage_C1pC2_nue_anue),
        2.e-6));

  const ghl_nrpyleakage_config reciprocal
        = { .plasmon_nue_anue = true, .brems_nue_anue = true };
  mu_e = 5.0;
  muhat = 3.0;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &reciprocal, NULL, eos, rho, .2, 3., &rates, &packet)
        == ghl_success);
  const ghl_nrpyleakage_pair_radiation equilibrium
        = { .n = { packet.n_eq[0], packet.n_eq[1] },
            .J = { packet.J_eq[0], packet.J_eq[1] } };
  REQUIRE(
        NRPyLeakage_compute_pair_sources(
              &packet, &equilibrium, &base, &sources, &opacity)
        == ghl_success);
  REQUIRE(sources.number_source == 0.);
  REQUIRE(fabs(sources.energy_source[0]) <= 1.e-13 * packet.eta_E[0][2]);
  REQUIRE(fabs(sources.energy_source[1]) <= 1.e-13 * packet.eta_E[1][2]);
  REQUIRE(sources.extinction[0] > 0. && sources.extinction[1] > 0.);
}

static void check_thermal_range(const ghl_eos_parameters *eos, double rho) {
  ghl_nrpyleakage_material_rates_v1 rates;
  const ghl_nrpyleakage_config brems = { .brems_nux_anux = true };
  const ghl_nrpyleakage_medium static_targets
        = { .disable_nucleon_blocking = true, .disable_reaction_shift = true };
  X_n = X_p = 1.e-175;
  mu_e = muhat = 0.0;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &brems, &static_targets, eos, rho, .2, 1., &rates, NULL)
        == ghl_success);
  REQUIRE(fpclassify(rates.heavy_thermal_emission.number) == FP_SUBNORMAL);
  REQUIRE(close_relative(
        rates.heavy_thermal_emission.energy / rates.heavy_thermal_emission.number,
        NRPyLeakage_Brems_C2 / NRPyLeakage_Brems_C1, 2.e-8));
  X_n = X_p = 0.0;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &brems, &static_targets, eos, rho, .2, 1., &rates, NULL)
        == ghl_success);
  REQUIRE(
        rates.heavy_thermal_emission.number == 0.
        && rates.heavy_thermal_emission.energy == 0.);

  const ghl_nrpyleakage_config plasmon = { .plasmon_nux_anux = true };
  mu_e = muhat = 14000.0;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &plasmon, NULL, eos, rho, .2, 1., &rates, NULL)
        == ghl_success);
  REQUIRE(rates.heavy_thermal_emission.number > 0.0);
  REQUIRE(rates.heavy_thermal_emission.energy > rates.heavy_thermal_emission.number);
}

static void check_subnormal_capture_scaling(const ghl_eos_parameters *eos) {
  const ghl_nrpyleakage_config capture = { .beta_nue = true, .beta_anue = true };
  const ghl_nrpyleakage_medium free
        = { .disable_nucleon_blocking = true, .disable_reaction_shift = true };
  mu_e = muhat = 0.;
  X_n = X_p = .3;
  ghl_nrpyleakage_material_rates_v1 normal, diluted;
  const double rho = 1.e-6;
  const double tiny_rho = 1.e-311;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture, &free, eos, rho, .3, 1., &normal, NULL)
        == ghl_success);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture, &free, eos, tiny_rho, .3, 1., &diluted, NULL)
        == ghl_success);
  for(int s = 0; s < 2; ++s) {
    // With fixed targets and zero shift every capture coefficient is linear
    // in density. Divide by density before comparing subnormal opacities.
    const ghl_nrpyleakage_cc_rates_v1 a = normal.capture[s], b = diluted.capture[s];
    REQUIRE(fpclassify(b.kappa_absorption.number) == FP_SUBNORMAL);
    REQUIRE(fpclassify(b.kappa_absorption.energy) == FP_SUBNORMAL);
    REQUIRE(close_relative(
          a.kappa_absorption.number / rho, b.kappa_absorption.number / tiny_rho, 1.e-7));
    REQUIRE(close_relative(
          a.kappa_absorption.energy / rho, b.kappa_absorption.energy / tiny_rho, 1.e-7));
    REQUIRE(close_relative(
          a.eta_unblocked.number / rho, b.eta_unblocked.number / tiny_rho, 2.e-12));
    REQUIRE(close_relative(
          a.eta_blocked.energy / rho, b.eta_blocked.energy / tiny_rho, 2.e-12));
    REQUIRE(b.kappa_relaxation.number == 0. && b.kappa_relaxation.energy == 0.);
  }
  // Equal free populations remain finite in an eligible dilute evaluation.
  // A vanishingly small ordinary gain does not erase the relaxation identity.
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture, NULL, eos, tiny_rho, .3, 1., &diluted, NULL)
        == ghl_success);
  REQUIRE(diluted.capture_relaxation_eligible);
  for(int s = 0; s < 2; ++s) {
    const ghl_nrpyleakage_cc_rates_v1 c = diluted.capture[s];
    const ghl_nrpyleakage_moment_pair_v1 e = diluted.species[s].equilibrium;
    REQUIRE(c.kappa_relaxation.number > 0. && c.kappa_relaxation.energy > 0.);
    REQUIRE(close_relative(
          c.kappa_relaxation.number * NRPyLeakage_c_light * e.number,
          c.eta_unblocked.number, 1.e-7));
    REQUIRE(close_relative(
          c.kappa_relaxation.energy * NRPyLeakage_c_light * e.energy,
          c.eta_unblocked.energy, 1.e-7));
  }
  X_n = .51;
  X_p = .21;
}

static void check_material_selector_limits(const ghl_eos_parameters *eos) {
  const ghl_nrpyleakage_config alpha = { .alpha_scattering = true };
  const ghl_nrpyleakage_medium missing_alpha = { .use_alpha_scattering = true };
  const ghl_nrpyleakage_config recoil = { .scatter_protons = true, .nc_recoil = true };
  const ghl_nrpyleakage_config protons = { .scatter_protons = true };
  const ghl_nrpyleakage_config heavy_pairs = { .pair_nux_anux = true };
  const ghl_nrpyleakage_medium bare = { .disable_nucleon_blocking = true };
  ghl_nrpyleakage_material_rates_v1 standard, tail;
  mu_e = muhat = 0.;
  X_n = X_p = .3;
  check_range_failure(
        eos, &alpha, &missing_alpha, 1.e-6, 1.,
        ghl_error_nrpyleakage_medium_unavailable);
#if NRPyLeakage_enable_nc_recoil_form_factors
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &recoil, NULL, eos, 1.e-6, .2, 3., &tail, NULL)
        == ghl_success);
  REQUIRE(
        tail.scatter_recoil_applied && tail.species[2].scatter_e2.energy == 0.
        && tail.species[2].scatter_fixed.energy > 0.
        && tail.species[2].scatter_fixed.energy == tail.species[2].scatter_free.energy);
  /* The source of the composition cannot change the LTE recoil domain. */
  muhat = 6.49;
  const ghl_nrpyleakage_composition composition = { muhat, mu_e, X_n, X_p };
  ghl_abort_if_error(NRPyLeakage_compute_material_rates_v1(
        &recoil, NULL, eos, 1.e-6, .2, .01, &standard, NULL));
  ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
        &recoil, NULL, &composition, 1.e-6, .2, .01, &tail, NULL));
  REQUIRE(!memcmp(standard.species, tail.species, sizeof tail.species));
  muhat = 0.;
#else
  check_range_failure(eos, &recoil, NULL, 1.e-6, 3., ghl_error_nrpyleakage_blocking);
#endif

  X_p = 0.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &recoil, &bare, eos, 1.e-6, .2, 3., &tail, NULL)
        == ghl_success);
  REQUIRE(!tail.scatter_recoil_applied);
  for(int s = 0; s < 3; ++s) {
    REQUIRE(
          tail.species[s].scatter_free.number == 0.
          && tail.species[s].scatter_free.energy == 0.);
    REQUIRE(
          tail.species[s].scatter_fixed.number == 0.
          && tail.species[s].scatter_fixed.energy == 0.);
  }
  X_p = .3;

  // A large grey moment can produce normal scattering from a subnormal bare scale.
  muhat = 100.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &protons, &bare, eos, 1.e-6, .2, 1., &standard, NULL)
        == ghl_success);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &protons, &bare, eos, 1.e-308, .2, 1., &tail, NULL)
        == ghl_success);
  REQUIRE(isnormal(tail.species[1].scatter_free.energy));
  REQUIRE(close_relative(
        standard.species[1].scatter_free.energy / 1.e-6,
        tail.species[1].scatter_free.energy / 1.e-308, 2.e-12));

  // At fixed zero degeneracy the massless pair moments scale as T^8 and T^9.
  muhat = 0.;
  const double T = 1.e-38;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &heavy_pairs, NULL, eos, 1.e-6, .2, 1., &standard, NULL)
        == ghl_success);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &heavy_pairs, NULL, eos, 1.e-6, .2, T, &tail, NULL)
        == ghl_success);
  REQUIRE(isnormal(tail.heavy_thermal_emission.number));
  REQUIRE(fpclassify(tail.heavy_thermal_emission.energy) == FP_SUBNORMAL);
  REQUIRE(
        fabs(log(tail.heavy_thermal_emission.number)
             - log(standard.heavy_thermal_emission.number) - 8. * log(T))
        < 2.e-12);
  REQUIRE(
        fabs(log(tail.heavy_thermal_emission.energy)
             - log(standard.heavy_thermal_emission.energy) - 9. * log(T))
        < 2.e-10);
  X_n = .51;
  X_p = .21;
}

static void check_material_capture_limits(const ghl_eos_parameters *eos) {
  const ghl_nrpyleakage_config capture = { .beta_nue = true }, none = { 0 };
  const ghl_nrpyleakage_medium bare
        = { .disable_reaction_shift = true, .disable_nucleon_blocking = true };
  const ghl_nrpyleakage_medium keep_shift = { .disable_nucleon_blocking = true };
  ghl_nrpyleakage_material_rates_v1 standard, tail;
  X_n = X_p = .3;
  // Vary the outgoing lepton vacancy at fixed zero neutrino degeneracy.
  mu_e = muhat = 600.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture, &bare, eos, 1.e-6, .2, 1., &standard, NULL)
        == ghl_success);
  const double blocked_mu[] = { 705., 717. };
  for(int k = 0; k < 2; ++k) {
    mu_e = muhat = blocked_mu[k];
    REQUIRE(
          NRPyLeakage_compute_material_rates_v1(
                &capture, &bare, eos, 1.e-6, .2, 1., &tail, NULL)
          == ghl_success);
    const double vacancy_ratio = exp(600. - blocked_mu[k]);
    REQUIRE(fpclassify(tail.capture[0].kappa_absorption.number) == FP_SUBNORMAL);
    REQUIRE(close_relative(
          tail.capture[0].kappa_absorption.number,
          standard.capture[0].kappa_absorption.number * vacancy_ratio, 2.e-6));
    REQUIRE(close_relative(
          tail.capture[0].kappa_absorption.energy,
          standard.capture[0].kappa_absorption.energy * vacancy_ratio, 2.e-6));
  }

  // Synthetic EOS values isolate representability and the transactional return.
  allow_large_rho = true;
  mu_e = 1.e32;
  muhat = -4.e31;
  check_range_failure(
        eos, &capture, &bare, 1.e110, 1.e30, ghl_error_nrpyleakage_nonfinite_output);
  mu_e = 1.e120;
  muhat = 0.;
  check_range_failure(
        eos, &none, NULL, 1.e-6, 1., ghl_error_nrpyleakage_nonfinite_output);

  X_n = 1.e-300;
  muhat = DBL_MAX;
  mu_e = DBL_MAX - 2.7e307;
  check_range_failure(
        eos, &capture, &keep_shift, 1.e-5, 1.e304, ghl_error_nrpyleakage_blocking);
  X_n = .01;
  mu_e = 0.;
  muhat = -1.e55;
  check_range_failure(
        eos, &capture, &keep_shift, 1.e100, 1., ghl_error_nrpyleakage_blocking);

  X_n = X_p = .3;
  muhat = 675.e-12;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture, NULL, eos, 1.e90, .2, 1.e-12, &tail, NULL)
        == ghl_success);
  REQUIRE(
        fpclassify(tail.species[0].equilibrium.energy) == FP_SUBNORMAL
        && isnormal(tail.capture[0].eta_unblocked.energy));
  REQUIRE(close_relative(
        (tail.species[0].equilibrium.energy * NRPyLeakage_c_light)
              * tail.capture[0].kappa_relaxation.energy,
        tail.capture[0].eta_unblocked.energy, 2.e-11));
  // Keep the number gain, LTE density and ordinary opacity normal while
  // the stimulated relaxation coefficient crosses into the subnormal range.
  mu_e = muhat = 4.;
  X_p = .3 * exp(-4.);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture, NULL, eos, 0x1.4p-1019, .2, 1., &tail, NULL)
        == ghl_success);
  const ghl_nrpyleakage_cc_rates_v1 *cc = &tail.capture[0];
  REQUIRE(tail.capture_relaxation_eligible);
  REQUIRE(isnormal(cc->eta_blocked.number) && isnormal(cc->eta_unblocked.number));
  REQUIRE(isnormal(cc->kappa_absorption.number));
  REQUIRE(isnormal(tail.species[0].equilibrium.number));
  REQUIRE(fpclassify(cc->kappa_relaxation.number) == FP_SUBNORMAL);
  REQUIRE(close_relative(
        tail.species[0].equilibrium.number * NRPyLeakage_c_light
              * cc->kappa_relaxation.number,
        cc->eta_unblocked.number, 2.e-11));

  // At these finite synthetic inputs the gains and ordinary opacity fit,
  // but the final log-domain relaxation coefficient exceeds binary64.
  X_p = X_n;
  const double hot_T = 1.e51;
  mu_e = ldexp(hot_T, 61);
  muhat = nextafter(nextafter(mu_e, INFINITY), INFINITY);
  check_range_failure(
        eos, &capture, NULL, 1.e210, hot_T, ghl_error_nrpyleakage_nonfinite_output);

  mu_e = muhat = 0.;
  X_n = .51;
  X_p = .21;
  allow_large_rho = false;
}

static void check_reverse_overlap_underflow(const ghl_eos_parameters *eos) {
  const double temperatures[] = { .1260, .1255, .1250 };
  const double expected[] = { .55027201, .54652582, .54276487 };
  const double rho = 8.1e14 / NRPyLeakage_units_geom_to_cgs_D;
  for(int flavor = 0; flavor < 2; ++flavor) {
    X_n = flavor == 0 ? .92 : .08;
    X_p = 1.0 - X_n;
    mu_e = flavor == 0 ? 207.1 : -207.1;
    muhat = flavor == 0 ? 300.1 : -300.1;
    for(size_t i = 0; i < sizeof temperatures / sizeof temperatures[0]; ++i) {
      ghl_nrpyleakage_material_rates_v1 rates;
      REQUIRE(
            NRPyLeakage_compute_material_rates_v1(
                  NULL, NULL, eos, rho, .08, temperatures[i], &rates, NULL)
            == ghl_success);
      REQUIRE(rates.capture_relaxation_eligible);
      const ghl_nrpyleakage_cc_rates_v1 capture = rates.capture[flavor];
      REQUIRE(close_relative(capture.kappa_relaxation.number, expected[i], 2.e-8));
      REQUIRE(capture.kappa_relaxation.energy >= capture.kappa_absorption.energy);
      REQUIRE(capture.eta_unblocked.number > 0.0 && capture.eta_unblocked.energy > 0.0);
    }
  }

  X_n = X_p = nextafter(0., 1.);
  mu_e = muhat = 0.;
  allow_large_rho = true;
  ghl_nrpyleakage_material_rates_v1 rates;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, eos, 1.e289, .2, 1.e-20, &rates, NULL)
        == ghl_success);
  REQUIRE(close_relative(rates.capture[0].eta_unblocked.number, 8.77635e-95, 2.e-6));
  allow_large_rho = false;
}

static void check_overlap_midpoint_and_endpoint(void) {
  const ghl_nrpyleakage_medium unblocked = { .disable_nucleon_blocking = true };
  double B_n, B_p, Y_np, Y_pn, eta;
  double logs[2];
  REQUIRE(
        nrpyl_prepare_nucleon_targets(
              NULL, 1.e300, 1.e-20, 1.e-312, nextafter(1.e-312, 1.), &B_n, &B_p, &Y_np,
              &Y_pn, &eta, NULL, NULL, logs, NULL)
        == ghl_success);
  REQUIRE(eta < 0.0 && robust_isfinite(logs[0]) && robust_isfinite(logs[1]));
  for(int unblocking = 0; unblocking < 2; ++unblocking) {
    REQUIRE(
          nrpyl_prepare_nucleon_targets(
                unblocking ? &unblocked : NULL, 1.e14, 1., .3, nextafter(.3, 1.), &B_n,
                &B_p, &Y_np, &Y_pn, &eta, NULL, NULL, logs, NULL)
          == ghl_success);
    REQUIRE(close_relative(exp(logs[0]), Y_np, 1.e-12));
    REQUIRE(close_relative(exp(logs[1]), Y_pn, 1.e-12));
  }
  REQUIRE(
        nrpyl_prepare_nucleon_targets(
              NULL, 1.e14, 1., 0., .3, &B_n, &B_p, &Y_np, &Y_pn, &eta, NULL, NULL, logs,
              NULL)
        == ghl_success);
  REQUIRE(nrpyl_is_negative_infinity(logs[0]) && logs[1] == log(.3));
}

static void check_subnormal_thermal_factors(const ghl_eos_parameters *eos) {
  const ghl_nrpyleakage_medium bare = {
    .disable_nucleon_blocking = true,
    .disable_reaction_shift = true,
  };
  const ghl_nrpyleakage_config proton = { .scatter_protons = true };
  const ghl_nrpyleakage_config brems = { .brems_nux_anux = true };
  const ghl_nrpyleakage_config pair = { .pair_nux_anux = true };
  ghl_nrpyleakage_material_rates_v1 rates;
  allow_large_rho = true;
  mu_e = muhat = 0.0;
  X_n = .5;
  X_p = 2.0 * nextafter(0., 1.);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &proton, &bare, eos, 1.e100, .2, 1., &rates, NULL)
        == ghl_success);
  REQUIRE(close_relative(
        rates.species[2].scatter_free.number, 1.04416760996e-224, 1.e-10));
  X_p = 0.0;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &brems, &bare, eos, 1.e250, .2, 1.e-71, &rates, NULL)
        == ghl_success);
  REQUIRE(
        close_relative(rates.heavy_thermal_emission.number, 4.52114011949e222, 1.e-10));
  X_p = .5;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &pair, &bare, eos, 1.e-12, .2, 1.25e-36, &rates, NULL)
        == ghl_success);
  REQUIRE(close_relative(rates.heavy_thermal_emission.energy, 4.6952507e-294, 1.e-8));
  const ghl_nrpyleakage_config plasmon = { .plasmon_nux_anux = true };
  const double T = .01;
  const double g = 745.1 / NRPyLeakage_gamma_0;
  mu_e = muhat = T * sqrt(g * g - M_PI * M_PI / 3.0);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &plasmon, &bare, eos, 1.e-4, .2, T, &rates, NULL)
        == ghl_success);
  REQUIRE(
        close_relative(rates.heavy_thermal_emission.number, 4.1100233974e-293, 1.e-10));
  allow_large_rho = false;
}

#endif

int main(void) {
  const ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated };
  ghl_nrpyleakage_material_rates_v1 rates = { .capture_relaxation_eligible = true };
  ghl_nrpyleakage_pair_coefficients packet = { .eta_N = { 99. } };
  const double rho = 1.e-5;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, NAN, .2, 3., &rates, &packet)
        == ghl_error_nrpyleakage_medium_invalid);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, rho, NAN, 3., &rates, &packet)
        == ghl_error_nrpyleakage_medium_invalid);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, rho, -.1, 3., &rates, &packet)
        == ghl_error_nrpyleakage_medium_invalid);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, rho, .2, 0., &rates, &packet)
        == ghl_error_nrpyleakage_medium_invalid);
  REQUIRE(rates.capture_relaxation_eligible && packet.eta_N[0] == 99.);
#ifdef GHL_DISABLE_HDF5
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, rho, .2, 3., &rates, &packet)
        == ghl_error_used_disabled_hdf5);
  REQUIRE(rates.capture_relaxation_eligible && packet.eta_N[0] == 99.);
#else
  check_shifted_degeneracy_overflow();
  check_prepared_rates();
  check_prepared_lte_limits();
  check_dilute_absorption();
  check_prepared_relaxation();
  check_capture_slope_guards();
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = chemistry;
  const ghl_eos_parameters hybrid = { .eos_type = ghl_eos_hybrid };
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &hybrid, rho, .2, 3., &rates, &packet)
        == ghl_error_invalid_eos_type);
  REQUIRE(calls == 0 && rates.capture_relaxation_eligible && packet.eta_N[0] == 99.);
  mu_e = 4.;
  muhat = 8.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, rho, .2, 3., &rates, &packet)
        == ghl_success);
  REQUIRE(calls == 1);
  check_thermal_weights(&rates);
  REQUIRE(rates.capture_relaxation_eligible);
  for(int s = 0; s < 2; ++s) {
    REQUIRE(rates.capture[s].eta_unblocked.number > rates.capture[s].eta_blocked.number);
    REQUIRE(rates.capture[s].kappa_absorption.energy > 0.);
    REQUIRE(rates.species[s].equilibrium.energy == packet.J_eq[s]);
    REQUIRE(rates.species[s].equilibrium.number == packet.n_eq[s]);
    REQUIRE(close_relative(
          NRPyLeakage_c_light * rates.capture[s].kappa_relaxation.number
                * rates.species[s].equilibrium.number,
          rates.capture[s].eta_unblocked.number, 2.e-13));
  }
  const ghl_nrpyleakage_material_rates_v1 saved = rates;
  const ghl_nrpyleakage_pair_coefficients saved_pair = packet;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, 2., .2, 3., &rates, &packet)
        == ghl_error_table_max_rho);
  REQUIRE(
        !memcmp(&rates, &saved, sizeof rates)
        && !memcmp(&packet, &saved_pair, sizeof packet));
  const ghl_nrpyleakage_medium bad_inverse = { .pair_inverse = 0x100u };
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, &bad_inverse, &eos, rho, .2, 3., &rates, &packet)
        == ghl_error_nrpyleakage_pair_invalid);
  REQUIRE(
        !memcmp(&rates, &saved, sizeof rates)
        && !memcmp(&packet, &saved_pair, sizeof packet));
  const ghl_nrpyleakage_medium diagnostic = { .disable_reaction_shift = true };
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, &diagnostic, &eos, rho, .2, 3., &rates, NULL)
        == ghl_success);
  REQUIRE(!rates.capture_relaxation_eligible);
  REQUIRE(
        rates.capture[0].kappa_relaxation.energy == 0.
        && rates.capture[0].kappa_absorption.energy > 0.);
  const ghl_nrpyleakage_config capture_only = { .beta_nue = true };
  mu_e = muhat = -780.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture_only, &diagnostic, &eos, rho, .2, 1., &rates, NULL)
        == ghl_success);
  /*
   * Static population weights make the Boltzmann limit calculable
   * independently of the kinetic-nucleon inversion.
   */
  const ghl_nrpyleakage_medium static_targets
        = { .disable_reaction_shift = true, .disable_nucleon_blocking = true };
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture_only, &static_targets, &eos, rho, .2, 1., &rates, NULL)
        == ghl_success);
  const double prefactor
        = 4. * 3.14159265358979323846 * NRPyLeakage_N_A * NRPyLeakage_beta * rho
          * NRPyLeakage_units_geom_to_cgs_D / NRPyLeakage_hc3
          * ((3. * NRPyLeakage_alpha * NRPyLeakage_alpha + 1.) / 4.) * X_p;
  REQUIRE(close_relative(
        rates.capture[0].eta_unblocked.number, exp(log(24. * prefactor) - 780.),
        2.e-12));
  REQUIRE(close_relative(
        rates.capture[0].eta_unblocked.energy, exp(log(120. * prefactor) - 780.),
        2.e-12));
  REQUIRE(rates.capture[0].eta_blocked.number > 0.);

  /*
   * Both the unblocked capture moment and the LTE density carry the same
   * fugacity in the dilute limit. The ratio must survive even when the
   * dimensional LTE density has only a few nonzero bits.
   */
  muhat = 0.;
  mu_e = -650.;
  ghl_nrpyleakage_material_rates_v1 dilute;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture_only, NULL, &eos, rho, .2, 1., &dilute, NULL)
        == ghl_success);
  REQUIRE(dilute.capture[0].kappa_relaxation.number > 0.);
  mu_e = -816.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &capture_only, NULL, &eos, rho, .2, 1., &rates, NULL)
        == ghl_success);
  REQUIRE(fpclassify(rates.species[0].equilibrium.number) == FP_SUBNORMAL);
  REQUIRE(close_relative(
        rates.capture[0].kappa_relaxation.number,
        dilute.capture[0].kappa_relaxation.number, 2.e-12));
  REQUIRE(close_relative(
        rates.capture[0].kappa_relaxation.energy,
        dilute.capture[0].kappa_relaxation.energy, 2.e-12));

  const ghl_nrpyleakage_config none = { 0 };
  mu_e = 0.;
  muhat = 801.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &none, NULL, &eos, rho, .2, 1., &rates, &packet)
        == ghl_success);
  REQUIRE(fpclassify(rates.species[0].equilibrium.number) == FP_SUBNORMAL);
  REQUIRE(rates.species[0].equilibrium.number == packet.n_eq[0]);
  muhat = -1200.;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              &none, NULL, &eos, rho, .2, 1., &rates, &packet)
        == ghl_error_nrpyleakage_nonfinite_output);

  check_trace_scattering();
  check_scattering(&eos, rho);
  check_pair_range(&eos, rho);
  check_thermal_range(&eos, rho);
  check_scattering_range(&eos);
  check_material_range_errors(&eos);
  check_subnormal_capture_scaling(&eos);
  check_material_selector_limits(&eos);
  check_material_capture_limits(&eos);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, NULL, rho, .2, 3., &rates, NULL)
        == ghl_error_nrpyleakage_medium_invalid);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(NULL, NULL, &eos, rho, .2, 3., NULL, NULL)
        == ghl_error_nrpyleakage_medium_invalid);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(NULL, NULL, &eos, 0., .2, 3., &rates, NULL)
        == ghl_error_nrpyleakage_medium_invalid);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, rho, 2., 3., &rates, NULL)
        == ghl_error_nrpyleakage_medium_invalid);
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, rho, .2, NAN, &rates, NULL)
        == ghl_error_nrpyleakage_medium_invalid);
  check_reverse_overlap_underflow(&eos);
  check_subnormal_thermal_factors(&eos);
  check_overlap_midpoint_and_endpoint();
  check_decay_quadrature();
  check_decay_range();
  check_material_decay(&eos);
  check_decay_output_fallbacks(&eos);
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = NULL;
  REQUIRE(
        NRPyLeakage_compute_material_rates_v1(
              NULL, NULL, &eos, rho, .2, 3., &rates, NULL)
        == ghl_error_invalid_eos_type);

#endif
  return 0;
}
