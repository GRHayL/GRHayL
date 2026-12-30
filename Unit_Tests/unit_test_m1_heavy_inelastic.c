/* Check inelastic scattering. See neps_reference/ for independent rates. */
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_fermi_dirac.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "ghl_m1.h"
#include "ghl_m1_transport.h"
#include "ghl_neutrino_rate_provider.h"
#include "m1_test_utils.h"
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(condition) M1_TEST_RECORD_CHECK(failures, condition)
static ghl_m1_parameters params;
static ghl_metric_quantities metric;
static ghl_primitive_quantities prims;
static const ghl_m1_neutrino_parameters nu = { .Gamma_N_floor = 1.e-14 };
/*
 * Retain archived NEPS integration tolerance; the microscopic error is
 * measured separately, never hidden inside this numerical tolerance.
 */
static bool near(const double actual, const double expected) {
  return isfinite(actual) && isfinite(expected)
         && fabs(actual - expected) <= 2.e-8 * fmax(fabs(actual), fabs(expected));
}

static void
check_near(const char *quantity, const double actual, const double expected) {
  if(!near(actual, expected)) {
    ghl_warn("%s mismatch: expected %.17e, got %.17e\n", quantity, expected, actual);
    ++failures;
  }
}

#define CHECK_NEAR(actual, expected) check_near(#actual, actual, expected)

static ghl_m1_neutrino_state equilibrium(double T, double eta) {
  ghl_m1_neutrino_state s = { 0 };
  ghl_abort_if_error(
        ghl_m1_neutrino_inelastic_equilibrium_moments(T, eta, 4, &s.N, &s.E));
  return s;
}
static ghl_m1_neutrino_rates make_rates(double T, double eta) {
  const ghl_m1_neutrino_state eq = equilibrium(T, eta);
  return (ghl_m1_neutrino_rates){
    .species = ghl_m1_neutrino_nux,
    .n_eq = eq.N,
    .J_eq = eq.E,
    .mean_energy = eq.E / eq.N,
    .inelastic_scattering = true,
    .spectral = { .available = true, .temperature_MeV = T, .mu_e_MeV = 2 * T }
  };
}
static int update(
      ghl_m1_neutrino_rates *r,
      ghl_m1_neutrino_state *in,
      double dt,
      ghl_m1_neutrino_state *out) {
  ghl_m1_neutrino_exchange x;
  ghl_m1_neutrino_source_diagnostics d;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  int err = ghl_m1_solve_neutrino_source_update(
        NULL, &params, &nu, &metric, &prims, r, in, in, dt, 1.e50, out, &x, &d, &nd);
  if(err == ghl_success) {
    CHECK(out->N == in->N);
    CHECK(x.dN_rad_total == 0);
    CHECK(x.dYe_matter == 0 && x.dL_rad_cc == 0);
    CHECK(x.dTau_matter == -metric.sqrt_detgamma * x.dE_rad);
    for(int k = 0; k < 3; ++k) {
      CHECK(x.dS_matter[k] == -metric.sqrt_detgamma * x.dF_rad[k]);
    }
    CHECK(out->E > 0 && hypot(hypot(out->F[0], out->F[1]), out->F[2]) <= out->E);
    CHECK(d.implicit.residual_scaled_norm <= 1);
  }
  else {
    CHECK(memcmp(in, out, sizeof(*in)) == 0);
    CHECK(x.dE_rad == 0 && x.dTau_matter == 0 && x.dN_rad_total == 0);
    for(int k = 0; k < 3; ++k) {
      CHECK(x.dF_rad[k] == 0 && x.dS_matter[k] == 0);
    }
  }
  return err;
}
static void thermalization(void) {
  // Use the stored dilute, nondegenerate and degenerate states.
  const double etas[] = { -3, 0, 4 };
  for(unsigned i = 0; i < sizeof(etas) / sizeof(*etas); ++i) {
    ghl_m1_neutrino_rates r = make_rates(3, -1);
    ghl_m1_neutrino_state eq = equilibrium(3, etas[i]), out;
    ghl_m1_neutrino_inelastic_coefficients c;
    ghl_abort_if_error(
          ghl_m1_compute_neutrino_inelastic_coefficients(&r, eq.E, eq.N, &c));
    CHECK_NEAR(c.J_eq_number, eq.E);
    CHECK_NEAR(c.temperature_ratio, 1);
    CHECK(fabs(c.energy_source) <= 2.e-8 * c.energy_relaxation * eq.E);
    CHECK(c.energy_relaxation > 0 && c.momentum_relaxation > 0);
    ghl_abort_if_error(update(&r, &eq, 1 / c.energy_relaxation, &out));
    CHECK_NEAR(out.E, eq.E);
    for(int sign = -1; sign <= 1; sign += 2) {
      ghl_m1_neutrino_state s = eq;
      s.E *= 1 + 0.1 * sign;
      s.F[0] = 0.03 * s.E;
      ghl_abort_if_error(
            ghl_m1_compute_neutrino_inelastic_coefficients(&r, s.E, s.N, &c));
      CHECK(c.energy_source * sign < 0);
      const double dt = 1 / c.energy_relaxation;
      ghl_abort_if_error(update(&r, &s, dt, &out));
      CHECK((out.E - s.E) * sign < 0);
      CHECK(fabs(out.E - eq.E) < fabs(s.E - eq.E));
      CHECK(fabs(out.F[0]) < fabs(s.F[0]));
      // Independently evaluate the backward Euler equation, including endpoint
      // number dependence, rather than accepting diagnostics alone.
      ghl_abort_if_error(
            ghl_m1_compute_neutrino_inelastic_coefficients(&r, out.E, out.N, &c));
      CHECK(fabs(out.E - s.E - dt * c.energy_source)
            <= params.newton_absolute_tolerance
                     + params.newton_tolerance * fmax(out.E, s.E));
    }
    ghl_m1_neutrino_state s = eq;
    s.E *= 1.2;
    ghl_abort_if_error(update(&r, &s, 1.e5 / c.energy_relaxation, &out));
    CHECK(fabs(out.E - eq.E)
          < 2.e-5 * eq.E); /* Stiff relaxation case from the reference data. */
    prims.vU[0] = 0.15;
    ghl_abort_if_error(update(&r, &s, 0.02 / c.energy_relaxation, &out));
    prims.vU[0] = 0;
    r.spectral.mu_e_MeV = 1000;
    CHECK(update(&r, &s, 1 / c.energy_relaxation, &out) != ghl_success);
  }
}
static void cold_stiff_thermalization(void) {
  const ghl_m1_neutrino_species_t species[]
        = { ghl_m1_neutrino_nue, ghl_m1_neutrino_anue, ghl_m1_neutrino_nux };
  for(unsigned i = 0; i < sizeof(species) / sizeof(*species); ++i) {
    ghl_m1_neutrino_rates rates = make_rates(30.0, 0.0);
    rates.species = species[i];
    const bool heavy = rates.species == ghl_m1_neutrino_nux;
    const double multiplicity = heavy ? 4.0 : 1.0;
    rates.lepton_weight = rates.spectral.sign
          = heavy ? 0 : (rates.species == ghl_m1_neutrino_nue ? 1 : -1);
    rates.omit_inelastic_outside_radiation_domain = heavy;
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
          30.0, 0.0, multiplicity, &rates.n_eq, &rates.J_eq));
    rates.mean_energy = rates.J_eq / rates.n_eq;

    ghl_m1_neutrino_state initial = { 0 }, endpoint;
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
          9.0, -4.0, multiplicity, &initial.N, &initial.E));
    initial.F[0] = 0.4 * initial.E;
    ghl_m1_neutrino_inelastic_coefficients coefficients;
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &rates, initial.E, initial.N, &coefficients));
    const double dt = 16.0 / coefficients.energy_relaxation;
    const double target = coefficients.J_eq_number;
    ghl_abort_if_error(update(&rates, &initial, dt, &endpoint));

    CHECK(endpoint.E > 3.0 * initial.E && endpoint.E < target);
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &rates, endpoint.E, endpoint.N, &coefficients));
    CHECK(!coefficients.omitted_outside_radiation_domain);
    CHECK_NEAR(endpoint.E, initial.E + dt * coefficients.energy_source);
    CHECK_NEAR(
          endpoint.F[0], initial.F[0] / (1.0 + dt * coefficients.momentum_relaxation));

    prims.vU[0] = 0.15;
    ghl_abort_if_error(update(&rates, &initial, dt, &endpoint));
    ghl_m1_sources source;
    double number_source;
    ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
          &params, &nu, &metric, &prims, &endpoint, &rates, &source, &number_source));
    CHECK(endpoint.E > initial.E && number_source == 0.0);
    CHECK_NEAR(endpoint.E, initial.E + dt * source.S_E);
    CHECK_NEAR(endpoint.F[0], initial.F[0] + dt * source.S[0]);
    prims.vU[0] = 0.0;
  }
}

static void instantaneous(void) {
  ghl_m1_neutrino_rates r = make_rates(3, 0);
  ghl_m1_neutrino_state s = equilibrium(3, 0);
  s.E *= 1.2;
  s.F[0] = 0.03 * s.E;
  ghl_m1_neutrino_inelastic_coefficients c;
  ghl_m1_sources source;
  double number;
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(&r, s.E, s.N, &c));
  ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
        &params, &nu, &metric, &prims, &s, &r, &source, &number));
  CHECK(number == 0);
  CHECK_NEAR(source.S_E, c.energy_source);
  CHECK_NEAR(source.S[0], -c.momentum_relaxation * s.F[0]);
  ghl_m1_neutrino_parameters transported = nu;
  transported.transported_spectrum = true;
  ghl_m1_sources transported_source;
  double transported_number;
  ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
        &params, &transported, &metric, &prims, &s, &r, &transported_source,
        &transported_number));
  CHECK(transported_number == number && transported_source.S_E == source.S_E);
  for(int k = 0; k < 3; ++k) {
    CHECK(transported_source.S[k] == source.S[k]);
  }
  double matter_E, matter_F[3];
  ghl_abort_if_error(
        ghl_m1_compute_matter_coupling_sources(&metric, &source, &matter_E, matter_F));
  CHECK(matter_E == -metric.lapse * metric.sqrt_detgamma * source.S_E);
  for(int k = 0; k < 3; ++k) {
    CHECK(matter_F[k] == -metric.lapse * metric.sqrt_detgamma * source.S[k]);
  }
  ghl_m1_neutrino_rates all_rates[3] = { r, r, r };
  ghl_m1_neutrino_state all_states[3] = { s, s, s };
  ghl_m1_neutrino_parameters all_nu[3] = { nu, nu, nu };
  for(int j = 0; j < 2; ++j) {
    all_rates[j].species = (ghl_m1_neutrino_species_t)j;
    all_rates[j].lepton_weight = j == 0 ? 1 : -1;
    all_rates[j].spectral.sign = j == 0 ? 1 : -1;
    all_rates[j].inelastic_scattering = false;
  }
  double opacity[3];
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        &params, all_nu, &metric, &prims, all_states, all_rates, opacity));
  CHECK(opacity[0] == 0 && opacity[1] == 0 && near(opacity[2], c.momentum_relaxation));
  // Compare shared material lookups against standalone flavor calls for
  // every electron-channel mask, including different spectra per leg.
  for(int j = 0; j < 2; ++j) {
    all_states[j].E *= (1. + .1 * j) / 4.;
    all_states[j].N /= 4.;
    all_states[j].F[0] /= 4.;
    all_rates[j].J_eq /= 4.;
    all_rates[j].n_eq /= 4.;
  }
  for(unsigned mask = 1; mask <= 3; ++mask) {
    for(int j = 0; j < 2; ++j) {
      all_rates[j].inelastic_scattering = (mask & (1u << j)) != 0;
    }
    ghl_m1_neutrino_collision_rhs rhs[3];
    ghl_abort_if_error(ghl_m1_compute_neutrino_collision_rhs(
          &params, all_nu, &metric, &prims, all_states, all_rates, rhs));
    ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
          &params, all_nu, &metric, &prims, all_states, all_rates, opacity));
    for(int j = 0; j < 3; ++j) {
      ghl_m1_neutrino_inelastic_coefficients single;
      ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
            &all_rates[j], all_states[j].E, all_states[j].N, &single));
      CHECK_NEAR(opacity[j], single.momentum_relaxation);
      CHECK_NEAR(rhs[j].E_rad_rhs, single.energy_source);
      CHECK_NEAR(rhs[j].F_rad_rhs[0], -single.momentum_relaxation * all_states[j].F[0]);
      CHECK(rhs[j].N_rad_rhs == 0.);
    }
  }
  const double partner_number[3] = { s.N, s.N, s.N };
  opacity[0] = opacity[1] = opacity[2] = -1;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(all_rates, partner_number, opacity)
        != ghl_success);
  CHECK(opacity[0] == -1 && opacity[1] == -1 && opacity[2] == -1);
  // Ordinary emission/absorption and elastic drag coexist at the same
  // equilibrium without turning scattering into a number reaction.
  ghl_m1_neutrino_rates combined = r;
  combined.kappa_a_N = 0.4;
  combined.kappa_a_E = 0.7;
  combined.kappa_s = 0.2;
  combined.kappa_tr = combined.kappa_a_E + combined.kappa_s;
  combined.eta_N = combined.kappa_a_N * combined.n_eq;
  combined.eta_E = combined.kappa_a_E * combined.J_eq;
  ghl_m1_neutrino_state eq = { .N = combined.n_eq, .E = combined.J_eq };
  ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
        &params, &nu, &metric, &prims, &eq, &combined, &source, &number));
  CHECK(fabs(number) <= 2.e-8 * combined.eta_N);
  CHECK(fabs(source.S_E) <= 2.e-8 * fmax(combined.eta_E, c.energy_relaxation * eq.E));
  r.inelastic_scattering = false;
  ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
        &params, &nu, &metric, &prims, &s, &r, &source, &number));
  CHECK(number == 0 && source.S_E == 0);
  for(int k = 0; k < 3; ++k) {
    CHECK(source.S[k] == 0);
  }
#ifndef GHL_DISABLE_HDF5
  ghl_neutrino_rate_provider_context provider, legacy;
  ghl_abort_if_error(ghl_neutrino_rate_provider_initialize_default(&provider));
  ghl_abort_if_error(ghl_neutrino_rate_provider_initialize_nrpyleakage(&legacy));
  CHECK(provider.channel_mask & ghl_neutrino_rate_channel_inelastic_scattering);
  CHECK(!(legacy.channel_mask & ghl_neutrino_rate_channel_inelastic_scattering));
  ghl_m1_neutrino_rates disabled[3], enabled[3];
  double mismatch[3];
  bool valid[3];
  // Check the reaction selected at the tabulated thermodynamic state.
  // The microscopic rates and EOS interpolation are tested separately.
  const int disabled_mask
        = provider.channel_mask & ~ghl_neutrino_rate_channel_inelastic_scattering;
  ghl_abort_if_error(ghl_m1_neutrino_rate_backend_assemble(
        disabled_mask, 4, 1.e-4, 8, .20, 12, 18, 5, 20, .70, .20, disabled, mismatch,
        valid));
  ghl_abort_if_error(ghl_m1_neutrino_rate_backend_assemble(
        provider.channel_mask, 4, 1.e-4, 8, .20, 12, 18, 5, 20, .70, .20, enabled,
        mismatch, valid));
  for(int j = 0; j < 3; ++j) {
    CHECK(enabled[j].inelastic_scattering == (j == ghl_m1_neutrino_nux));
    CHECK(!disabled[j].inelastic_scattering);
#define SAME(field) CHECK(enabled[j].field == disabled[j].field)
    SAME(eta_N);
    SAME(eta_E);
    SAME(kappa_a_N);
    SAME(kappa_a_E);
    SAME(kappa_s);
    SAME(kappa_tr);
    SAME(n_eq);
    SAME(J_eq);
    SAME(mean_energy);
    SAME(lepton_weight);
    SAME(eta_N_cc);
    SAME(kappa_a_N_cc);
    for(int k = 0; k < ghl_m1_neutrino_pair_process_count; ++k) {
      SAME(eta_N_pair[k]);
      SAME(eta_E_pair[k]);
    }
#undef SAME
  }
#endif
}
static void check_paired_coefficients(
      const ghl_m1_neutrino_rates initial[2],
      const ghl_m1_neutrino_state states[2]) {
  for(int material = 0; material < 4; ++material) {
    ghl_m1_neutrino_rates rates[2] = { initial[0], initial[1] };
    // Just below a grid node, adding the coordinate offset can round up.
    // Also exercise separate material lookups for unequal mu_e or T.
    for(int s = 0; s < 2; ++s) {
      rates[s].spectral.mu_e_MeV
            = nextafter(-1.0, -INFINITY) * rates[s].spectral.temperature_MeV;
    }
    if(material == 1) {
      rates[1].spectral.mu_e_MeV = 0.0;
    }
    if(material == 2) {
      rates[1].spectral.temperature_MeV *= 1.125;
    }
    if(material == 3) {
      // A heavy-flavor partner uses a different table at the same T and mu_e.
      rates[1] = make_rates(rates[0].spectral.temperature_MeV, 0.);
      rates[1].spectral.mu_e_MeV = rates[0].spectral.mu_e_MeV;
    }
    ghl_m1_neutrino_inelastic_coefficients pair[2], single;
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_coefficients_pair_validated(
          &rates[0], states[0].E, states[0].N, &rates[1], states[1].E, states[1].N,
          pair));
    for(int s = 0; s < 2; ++s) {
      ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
            &rates[s], states[s].E, states[s].N, &single));
      CHECK(pair[s].energy_relaxation == single.energy_relaxation);
      CHECK(pair[s].momentum_relaxation == single.momentum_relaxation);
      CHECK(pair[s].energy_source == single.energy_source);
      CHECK(pair[s].J_eq_number == single.J_eq_number);
      CHECK(pair[s].temperature_ratio == single.temperature_ratio);
      CHECK(pair[s].eta_number_equilibrium == single.eta_number_equilibrium);
      CHECK(pair[s].omitted_outside_radiation_domain
            == single.omitted_outside_radiation_domain);
      CHECK(pair[s].momentum_bound_applied == single.momentum_bound_applied);
    }
    ghl_m1_neutrino_inelastic_coefficients before[2];
    memcpy(before, pair, sizeof pair);
    for(int bad = 0; bad < 2; ++bad) {
      CHECK(ghl_m1_neutrino_inelastic_coefficients_pair_validated(
                  &rates[0], bad == 0 ? -1.0 : states[0].E, states[0].N, &rates[1],
                  bad == 1 ? -1.0 : states[1].E, states[1].N, pair)
            != ghl_success);
      CHECK(!memcmp(pair, before, sizeof before));
    }
  }
}

static void electron_pair_source(void) {
  const ghl_m1_neutrino_parameters nu_params[2] = { nu, nu };
  ghl_m1_neutrino_rates rates[2];
  ghl_m1_neutrino_state input[2] = { 0 };
  ghl_m1_neutrino_state scattered[2] = { 0 }, combined[2] = { 0 }, sequential[2] = { 0 };
  double dt = DBL_MAX;
  for(int s = 0; s < 2; ++s) {
    rates[s] = make_rates(3.0, 0.0);
    rates[s].species = (ghl_m1_neutrino_species_t)s;
    rates[s].lepton_weight = rates[s].spectral.sign = s == ghl_m1_neutrino_nue ? 1 : -1;
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
          3.0, 0.0, 1.0, &rates[s].n_eq, &rates[s].J_eq));
    rates[s].mean_energy = rates[s].J_eq / rates[s].n_eq;
    input[s].N = rates[s].n_eq;
    input[s].E = rates[s].J_eq * (s == ghl_m1_neutrino_nue ? 1.2 : 0.8);
    input[s].F[0] = 0.03 * input[s].E;
    ghl_m1_neutrino_inelastic_coefficients coeff = { 0 };
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &rates[s], input[s].E, input[s].N, &coeff));
    dt = fmin(dt, 0.1 / coeff.energy_relaxation);
  }

  check_paired_coefficients(rates, input);
  // Inelastic scattering alone preserves the number moment. With charged
  // current absorption active, the same spectral solve must evolve number.
  for(int target_is_zero = 0; target_is_zero <= 1; ++target_is_zero) {
    ghl_m1_neutrino_rates combined_rates = rates[0];
    if(target_is_zero) {
      combined_rates.n_eq = combined_rates.J_eq = 0.;
    }
    combined_rates.kappa_a_N = combined_rates.kappa_a_N_cc = .125 / dt;
    combined_rates.eta_N = combined_rates.eta_N_cc
          = combined_rates.kappa_a_N * combined_rates.n_eq;
    ghl_m1_neutrino_state start = input[0], endpoint;
    start.N *= .9;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics solve;
    ghl_m1_neutrino_diagnostics diagnostics = { 0 };
    ghl_abort_if_error(ghl_m1_solve_neutrino_implicit_homogeneous_update(
          &params, &nu, &metric, &prims, &combined_rates, dt, 1.e50, &start, &endpoint,
          &exchange, &solve, &diagnostics));
    const double expected = (start.N + dt * combined_rates.eta_N) / (1. + .125);
    CHECK(!solve.used_fallback_substepping && near(endpoint.N, expected));
    CHECK_NEAR(exchange.dL_rad_cc, expected - start.N);
  }
  ghl_m1_neutrino_rates pair_only[2];
  for(int s = 0; s < 2; ++s) {
    ghl_abort_if_error(update(&rates[s], &input[s], dt, &scattered[s]));
    CHECK(fabs(scattered[s].E - rates[s].J_eq) < fabs(input[s].E - rates[s].J_eq));
    rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_plasmon] = 0.1 * rates[s].n_eq / dt;
    rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 0.1 * rates[s].J_eq / dt;
    pair_only[s] = rates[s];
    pair_only[s].inelastic_scattering = false;
  }

  ghl_m1_neutrino_exchange exchange[2] = { 0 }, sequential_exchange[2] = { 0 };
  ghl_m1_neutrino_source_diagnostics diag[2], sequential_diag[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
  ghl_m1_neutrino_diagnostics sequential_nd[2] = { { 0 }, { 0 } };
  ghl_abort_if_error(ghl_m1_solve_neutrino_pair_source_update(
        &params, nu_params, &metric, &prims, rates, input, input, dt, 1.e50, combined,
        exchange, diag, nd));
  ghl_abort_if_error(ghl_m1_solve_neutrino_pair_source_update(
        &params, nu_params, &metric, &prims, pair_only, scattered, scattered, dt, 1.e50,
        sequential, sequential_exchange, sequential_diag, sequential_nd));
  for(int s = 0; s < 2; ++s) {
    CHECK_NEAR(combined[s].E, sequential[s].E);
    CHECK_NEAR(combined[s].F[0], sequential[s].F[0]);
    CHECK_NEAR(combined[s].N, sequential[s].N);
    CHECK(exchange[s].dL_rad_cc == 0.0 && exchange[s].dYe_matter == 0.0);
    CHECK(exchange[s].dTau_matter == -metric.sqrt_detgamma * exchange[s].dE_rad);
  }
}

static void check_heavy_domain_policy(void) {
  ghl_m1_neutrino_rates r = make_rates(3.0, 0.0);
  CHECK(ghl_m1_neutrino_heavy_inelastic_material_supported(-10.0));
  CHECK(ghl_m1_neutrino_heavy_inelastic_material_supported(64.0));
  CHECK(ghl_m1_neutrino_heavy_inelastic_material_supported(nextafter(64.0, INFINITY)));
  CHECK(!ghl_m1_neutrino_heavy_inelastic_material_supported(-11.0));
  CHECK(!ghl_m1_neutrino_heavy_inelastic_material_supported(65.0));
  CHECK(!ghl_m1_neutrino_heavy_inelastic_material_supported(NAN));
  const double invalid_scale[] = { -1.0, NAN };
  for(int i = 0; i < 2; ++i) {
    for(int scale = 0; scale < 2; ++scale) {
      ghl_m1_neutrino_diagnostics diagnostics = { 0 };
      ghl_m1_neutrino_rates invalid = r;
      if(scale == 0) {
        invalid.inelastic_number_scale = invalid_scale[i];
      }
      else {
        invalid.inelastic_energy_scale = invalid_scale[i];
      }
      CHECK(ghl_m1_validate_neutrino_rates(&invalid, &diagnostics)
            == ghl_error_m1_microphysics_failure);
      CHECK(diagnostics.provider_validation_failures == 1);
      CHECK(ghl_m1_validate_neutrino_rates(&invalid, NULL)
            == ghl_error_m1_microphysics_failure);
    }
  }
  ghl_m1_neutrino_rates calibrated = r;
  calibrated.inelastic_number_scale = calibrated.inelastic_energy_scale = 1.0;
  ghl_m1_neutrino_inelastic_coefficients lte;
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
        &calibrated, calibrated.J_eq, calibrated.n_eq, &lte));
  CHECK(lte.temperature_ratio == 1.0 && lte.energy_source == 0.0);
  CHECK(lte.energy_relaxation > 0.0 && !lte.omitted_outside_radiation_domain);
  // Check LTE in the first cell and on both changes of electron-axis spacing.
  const double electron_eta[] = { -9.5, -4.9, 5.5 };
  for(size_t i = 0; i < sizeof electron_eta / sizeof electron_eta[0]; ++i) {
    calibrated.spectral.mu_e_MeV = electron_eta[i] * calibrated.spectral.temperature_MeV;
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &calibrated, calibrated.J_eq, calibrated.n_eq, &lte));
    CHECK(lte.energy_source == 0.0 && !lte.omitted_outside_radiation_domain);
    CHECK(isfinite(lte.energy_relaxation) && lte.energy_relaxation > 0.0);
    CHECK(isfinite(lte.momentum_relaxation) && lte.momentum_relaxation > 0.0);
  }
  // Adjacent representable degeneracies straddle the first tail plane and
  // the roundoff clamp at the upper boundary. Both joins must be continuous.
  const double tail_edges[] = { 30.0, 39.0, 64.0 };
  for(size_t i = 0; i < sizeof tail_edges / sizeof tail_edges[0]; ++i) {
    const double mu = tail_edges[i] * calibrated.spectral.temperature_MeV;
    ghl_m1_neutrino_inelastic_coefficients across;
    calibrated.spectral.mu_e_MeV = mu;
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &calibrated, calibrated.J_eq, calibrated.n_eq, &lte));
    calibrated.spectral.mu_e_MeV = nextafter(mu, INFINITY);
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &calibrated, calibrated.J_eq, calibrated.n_eq, &across));
    CHECK(lte.energy_source == 0.0 && across.energy_source == 0.0);
    CHECK_NEAR(lte.energy_relaxation, across.energy_relaxation);
    CHECK_NEAR(lte.momentum_relaxation, across.momentum_relaxation);
  }
  // Change the provider's number-density unit by a factor of eight while
  // keeping energy units fixed. The same cooling state must give identical
  // energy exchange and momentum relaxation in both representations.
  const double J = 1.125 * r.J_eq;
  ghl_m1_neutrino_inelastic_coefficients original, rescaled;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_inelastic_coefficients(&r, J, r.n_eq, &original));
  calibrated = r;
  calibrated.inelastic_number_scale = 8.;
  calibrated.n_eq *= 8.;
  calibrated.mean_energy /= 8.;
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
        &calibrated, J, calibrated.n_eq, &rescaled));
  CHECK(original.energy_source < 0.
        && near(rescaled.energy_source, original.energy_source));
  CHECK(rescaled.energy_relaxation == original.energy_relaxation);
  CHECK(rescaled.momentum_relaxation == original.momentum_relaxation);
  const ghl_m1_neutrino_state outside[] = { { .N = 0.0, .E = r.J_eq },
                                            equilibrium(0.1, 0.0),
                                            equilibrium(100.0, -8.0),
                                            equilibrium(3.0, 15.0) };
  for(size_t i = 0; i < sizeof outside / sizeof outside[0]; ++i) {
    const ghl_m1_neutrino_state *s = &outside[i];
    ghl_m1_neutrino_inelastic_coefficients c = { .energy_source = -3.0 };
    r.omit_inelastic_outside_radiation_domain = false;
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, s->E, s->N, &c)
          != ghl_success);
    CHECK(c.energy_source == -3.0);
    r.omit_inelastic_outside_radiation_domain = true;
    ghl_abort_if_error(
          ghl_m1_compute_neutrino_inelastic_coefficients(&r, s->E, s->N, &c));
    CHECK(c.omitted_outside_radiation_domain);
    CHECK(c.energy_source == 0.0 && c.energy_relaxation == 0.0
          && c.momentum_relaxation == 0.0);
  }
  ghl_m1_neutrino_inelastic_coefficients c;
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(&r, 0.0, 0.0, &c));
  CHECK(!c.omitted_outside_radiation_domain && c.energy_source == 0.0);
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, -1.0, r.n_eq, &c)
        == ghl_error_m1_invalid_state);
}

static void check_number_grid_continuity(void) {
  const double T = 3., eta = -3.;
  double n, J;
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(T, eta, 1., &n, &J));
  const ghl_m1_neutrino_rates rates = {
    .species = ghl_m1_neutrino_nue,
    .lepton_weight = 1.,
    .n_eq = n,
    .J_eq = J,
    .mean_energy = J / n,
    .inelastic_scattering = true,
    .spectral
    = { .available = true, .temperature_MeV = T, .mu_e_MeV = 2. * T, .sign = 1 }
  };
  ghl_m1_neutrino_inelastic_coefficients anchor;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, n, &anchor));
  // The cell proposal adds 12 to eta before rounding. At a node a
  // neighboring binary64 number density can put eta in the previous cell
  // even when its proposed coordinate rounds up to the node.
  for(int side = 0; side < 2; ++side) {
    double adjacent = n;
    for(int ulp = 0; ulp < 16; ++ulp) {
      adjacent = nextafter(adjacent, side ? INFINITY : 0.);
      ghl_m1_neutrino_inelastic_coefficients coeff;
      ghl_abort_if_error(
            ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, adjacent, &coeff));
      CHECK_NEAR(coeff.energy_relaxation, anchor.energy_relaxation);
      CHECK_NEAR(coeff.momentum_relaxation, anchor.momentum_relaxation);
      CHECK_NEAR(coeff.eta_number_equilibrium, eta);
    }
  }

  // Number degeneracy 12 is the last tabulated node for electron flavors.
  ghl_m1_neutrino_rates last = rates;
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
        T, 12., 1., &last.n_eq, &last.J_eq));
  last.mean_energy = last.J_eq / last.n_eq;
  last.inelastic_energy_scale = last.inelastic_number_scale = 1.;
  ghl_m1_neutrino_inelastic_coefficients endpoint;
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
        &last, last.J_eq, last.n_eq, &endpoint));
  CHECK_NEAR(endpoint.eta_number_equilibrium, 12.);
  CHECK(endpoint.energy_source == 0. && endpoint.momentum_relaxation > 0.);
  // Roundoff just beyond either electron-table edge must give the endpoint rate.
  const double edges[] = { -10., 30. };
  for(int i = 0; i < 2; ++i) {
    ghl_m1_neutrino_rates edge = rates;
    edge.spectral.mu_e_MeV = edges[i] * T;
    ghl_m1_neutrino_inelastic_coefficients at, near;
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(&edge, J, n, &at));
    edge.spectral.mu_e_MeV += copysign(1.e-13, edges[i]);
    ghl_abort_if_error(
          ghl_m1_compute_neutrino_inelastic_coefficients(&edge, J, n, &near));
    CHECK_NEAR(at.energy_relaxation, near.energy_relaxation);
    CHECK_NEAR(at.momentum_relaxation, near.momentum_relaxation);
    edge.spectral.mu_e_MeV += copysign(T, edges[i]);
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&edge, J, n, &near)
          == ghl_error_m1_microphysics_failure);
  }
  // The heavy-only degeneracy tail must never be used for either electron
  // flavor. A failed material lookup leaves the entire pair unpublished.
  ghl_m1_neutrino_rates pair_rates[2] = { rates, rates };
  pair_rates[1].species = ghl_m1_neutrino_anue;
  pair_rates[1].lepton_weight = -1.;
  pair_rates[1].spectral.sign = -1;
  for(int s = 0; s < 2; ++s) {
    pair_rates[s].spectral.mu_e_MeV = 31. * T;
    ghl_m1_neutrino_inelastic_coefficients pair[2]
          = { { .energy_source = 1. }, { .energy_source = 2. } };
    CHECK(ghl_m1_neutrino_inelastic_coefficients_pair_validated(
                &pair_rates[0], J, n, &pair_rates[1], J, n, pair)
          == ghl_error_m1_microphysics_failure);
    CHECK(pair[0].energy_source == 1. && pair[1].energy_source == 2.);
    pair_rates[s].spectral.mu_e_MeV = 30. * T;
  }
  ghl_m1_neutrino_inelastic_coefficients ends[2];
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_coefficients_pair_validated(
        &pair_rates[0], J, n, &pair_rates[1], J, n, ends));
  CHECK(ends[0].energy_relaxation > 0. && ends[1].energy_relaxation > 0.);

  // Equal spectra and material coordinates still have flavor-dependent
  // scattering coefficients. A cache entry can only serve its own flavor.
  ghl_m1_neutrino_inelastic_workspace workspace = { 0 };
  ghl_m1_neutrino_inelastic_coefficients cached;
  for(int s = 0; s < 2; ++s) {
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_coefficients_with_workspace(
          &pair_rates[s], J, n, &cached, &workspace));
    CHECK(cached.energy_relaxation == ends[s].energy_relaxation);
    CHECK(cached.momentum_relaxation == ends[s].momentum_relaxation);
  }
  CHECK(workspace.evaluations == 2 && workspace.hits == 0);
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_coefficients_with_workspace(
        &pair_rates[1], J, n, &cached, &workspace));
  CHECK(workspace.evaluations == 2 && workspace.hits == 1);

  // A common rescaling of both moments and their calibration units leaves
  // the electron scattering coordinates unchanged, even without an EOS.
  pair_rates[0].inelastic_number_scale = pair_rates[0].inelastic_energy_scale = 2.;
  pair_rates[0].n_eq *= 2.;
  pair_rates[0].J_eq *= 2.;
  ghl_m1_neutrino_inelastic_coefficients rescaled;
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
        &pair_rates[0], 2. * J, 2. * n, &rescaled));
  CHECK_NEAR(rescaled.energy_relaxation, ends[0].energy_relaxation);
  CHECK_NEAR(rescaled.momentum_relaxation, ends[0].momentum_relaxation);
  // A calibration changes units for nonequilibrium number moments too.
  // The equilibrium energy must be reconstructed at that number.
  ghl_m1_neutrino_rates unscaled = rates;
  unscaled.spectral.mu_e_MeV = pair_rates[0].spectral.mu_e_MeV;
  ghl_m1_neutrino_inelastic_coefficients reference;
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
        &unscaled, J, 0.9 * n, &reference));
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
        &pair_rates[0], 2. * J, 1.8 * n, &rescaled));
  CHECK_NEAR(rescaled.energy_relaxation, reference.energy_relaxation);
  CHECK_NEAR(rescaled.momentum_relaxation, reference.momentum_relaxation);
  CHECK_NEAR(rescaled.J_eq_number, 2. * reference.J_eq_number);
  CHECK(!near(rescaled.J_eq_number, pair_rates[0].J_eq));

  // Roundoff-sized excursions past the hot table edge clamp to its final
  // cell. A larger excursion is outside the electron scattering domain.
  ghl_m1_neutrino_inelastic_coefficients hot_edge;
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
        4. * T * (1. + 1.e-12), 0., 1., &n, &J));
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, n, &hot_edge));
  CHECK_NEAR(hot_edge.temperature_ratio, 4.);
  const ghl_m1_neutrino_inelastic_coefficients before = hot_edge;
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
        4. * T * (1. + 1.e-7), 0., 1., &n, &J));
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, n, &hot_edge)
        == ghl_error_m1_microphysics_failure);
  CHECK(!memcmp(&hot_edge, &before, sizeof hot_edge));
}

static void check_pauli_limit(void) {
  // For a filled massless Fermi sphere of unit radius, the dimensionless
  // number and energy moments are 1/3 and 1/4. Recover their two code-unit
  // conversion factors from the ordinary eta=0 packet.
  ghl_m1_neutrino_rates rates = make_rates(3., 0.);
  double F2, F3;
  CHECK(ghl_m1_neutrino_fermi_dirac_integrals(0., &F2, &F3)
        == ghl_m1_neutrino_fermi_dirac_success);
  const double n = rates.n_eq / (3. * F2), J = rates.J_eq / (4. * F3);
  ghl_m1_neutrino_inelastic_coefficients coeff = { .energy_source = -13. };
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, n, &coeff)
        == ghl_error_m1_invalid_state);
  CHECK(coeff.energy_source == -13.);
  rates.omit_inelastic_outside_radiation_domain = true;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, n, &coeff));
  CHECK(coeff.omitted_outside_radiation_domain && coeff.energy_source == 0.
        && coeff.momentum_relaxation == 0. && coeff.energy_relaxation == 0.);
  // A moment below the Pauli bound remains invalid with omission enabled.
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&rates, 0.9 * J, n, &coeff)
        == ghl_error_m1_invalid_state);

  // The source API must propagate both invalid spectral moments and an
  // inconsistent vacuum without writing either source.
  ghl_m1_sources source = { .S_E = -2. };
  double number_source = -3.;
  ghl_m1_neutrino_state state = { .E = 0.9 * J, .N = n };
  CHECK(ghl_m1_compute_neutrino_interaction_sources(
              &params, &nu, &metric, &prims, &state, &rates, &source, &number_source)
        == ghl_error_m1_invalid_state);
  CHECK(source.S_E == -2. && number_source == -3.);
  ghl_m1_neutrino_parameters transported = nu;
  transported.transported_spectrum = true;
  state.N = 0.0;
  rates.kappa_s_energy_squared = rates.kappa_s = rates.kappa_tr = 1.0;
  CHECK(ghl_m1_compute_neutrino_interaction_sources(
              &params, &transported, &metric, &prims, &state, &rates, &source,
              &number_source)
        == ghl_error_m1_invalid_state);
  CHECK(source.S_E == -2. && number_source == -3.);
}

static void check_invalid_equilibrium(void) {
  double n = -2.0, J = -3.0;
  CHECK(ghl_m1_neutrino_inelastic_equilibrium_moments(1., 0., 4., NULL, &J)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_neutrino_inelastic_equilibrium_moments(1., 0., 4., &n, NULL)
        == ghl_error_m1_null_pointer);
  const struct {
    double T, eta, multiplicity;
  } inputs[] = { { NAN, 0., 4. },
                 { 0., 0., 4. },
                 { 1., 0., INFINITY },
                 { 1., 0., 0. },
                 { 1., NAN, 4. },
                 { 1., 3.e77, 4. }, /* F3 exceeds binary64 range. */
                 { DBL_MAX, 0., 4. },
                 { DBL_MIN, 0., 4. },
                 // J scales as T^4, so it can leave binary64 range before n does.
                 { 1.e82, 0., 4. },
                 { 1.e-90, 0., 4. } };
  for(size_t i = 0; i < sizeof inputs / sizeof inputs[0]; ++i) {
    CHECK(ghl_m1_neutrino_inelastic_equilibrium_moments(
                inputs[i].T, inputs[i].eta, inputs[i].multiplicity, &n, &J)
          == ghl_error_m1_microphysics_failure);
    CHECK(n == -2.0 && J == -3.0);
  }
}

static void check_invalid_coefficient_inputs(void) {
  ghl_m1_neutrino_rates r = make_rates(3., 0.);
  ghl_m1_neutrino_inelastic_coefficients pair[2], before[2];
  memset(pair, 0x3c, sizeof pair);
  memcpy(before, pair, sizeof before);
  for(int missing = 0; missing < 3; ++missing) {
    CHECK(ghl_m1_neutrino_inelastic_coefficients_pair_validated(
                missing == 0 ? NULL : &r, r.J_eq, r.n_eq, missing == 1 ? NULL : &r,
                r.J_eq, r.n_eq, missing == 2 ? NULL : pair)
          == ghl_error_m1_null_pointer);
  }
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(NULL, r.J_eq, r.n_eq, pair)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, r.J_eq, r.n_eq, NULL)
        == ghl_error_m1_null_pointer);

  CHECK(ghl_m1_neutrino_inelastic_coefficients_validated(
              NULL, r.J_eq, r.n_eq, pair, NULL)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_neutrino_inelastic_coefficients_validated(&r, r.J_eq, r.n_eq, NULL, NULL)
        == ghl_error_m1_null_pointer);
  // The number-density unit scales as T^3. These finite moments exceed
  // the binary64 coordinate range when evaluated at the smallest normal T.
  ghl_m1_neutrino_rates cold = r;
  cold.species = ghl_m1_neutrino_nue;
  cold.lepton_weight = cold.spectral.sign = 1;
  cold.spectral.temperature_MeV = DBL_MIN;
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&cold, r.J_eq, r.n_eq, pair)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(pair, before, sizeof pair));

  // The fast electron coordinates may underflow even with positive moments.
  // Also exercise the case where matching a finite number requires an
  // equilibrium energy outside double range.
  ghl_m1_neutrino_rates electron = cold;
  electron.spectral.temperature_MeV = r.spectral.temperature_MeV;
  const double least = nextafter(0., 1.);
  const double moments[][2] = {
    { least, r.n_eq },
    { r.J_eq, least },
    { r.J_eq, DBL_MAX },
  };
  for(size_t i = 0; i < sizeof moments / sizeof moments[0]; ++i) {
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(
                &electron, moments[i][0], moments[i][1], pair)
          == ghl_error_m1_invalid_state);
    CHECK(!memcmp(pair, before, sizeof pair));
  }
  double dense_n, dense_J;
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
        electron.spectral.temperature_MeV, 20., 1., &dense_n, &dense_J));
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&electron, dense_J, dense_n, pair)
        == ghl_error_m1_microphysics_failure);
  CHECK(!memcmp(pair, before, sizeof pair));

  const double bad[] = { NAN, -1. };
  for(size_t i = 0; i < sizeof bad / sizeof bad[0]; ++i) {
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, bad[i], r.n_eq, pair)
          == ghl_error_m1_invalid_state);
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, r.J_eq, bad[i], pair)
          == ghl_error_m1_invalid_state);
  }
  // The physical density is positive but division by the spectral number
  // unit takes it below the smallest representable table coordinate.
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(
              &r, r.J_eq, nextafter(0., 1.), pair)
        == ghl_error_m1_invalid_state);
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, 0., r.n_eq, pair)
        == ghl_error_m1_invalid_state);
  // The heavy-flavor radiation omission option cannot repair missing
  // material data below the electron degeneracy axis.
  r.omit_inelastic_outside_radiation_domain = true;
  r.spectral.mu_e_MeV = -11. * r.spectral.temperature_MeV;
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, r.J_eq, r.n_eq, pair)
        == ghl_error_m1_microphysics_failure);
  r.species = ghl_m1_neutrino_species_count;
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, r.J_eq, r.n_eq, pair)
        == ghl_error_m1_microphysics_failure);
  CHECK(ghl_m1_neutrino_inelastic_coefficients_validated(&r, r.J_eq, r.n_eq, pair, NULL)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(before, pair, sizeof before) == 0);

#if FLT_RADIX == 2 && DBL_MAX_EXP == 1024 && LDBL_MAX_EXP > DBL_MAX_EXP
  // Scale the calibration units inversely to T^3 and T^4. This keeps the
  // reconstructed spectra in-domain while the T^5 rates exceed DBL_MAX.
  const ghl_m1_neutrino_species_t flavors[]
        = { ghl_m1_neutrino_nue, ghl_m1_neutrino_nux };
  for(size_t i = 0; i < sizeof flavors / sizeof flavors[0]; ++i) {
    r.species = flavors[i];
    r.lepton_weight = r.spectral.sign = r.species == ghl_m1_neutrino_nue ? 1 : 0;
    const double multiplicity = r.species == ghl_m1_neutrino_nue ? 1.0 : 4.0;
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
          3., 0., multiplicity, &r.n_eq, &r.J_eq));
    r.mean_energy = r.J_eq / r.n_eq;
    r.spectral.temperature_MeV = ldexp(3., 225);
    r.spectral.mu_e_MeV = 0.;
    r.inelastic_number_scale = ldexp(1., -675);
    r.inelastic_energy_scale = ldexp(1., -900);
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, r.J_eq, r.n_eq, pair)
          == ghl_error_m1_microphysics_failure);
    CHECK(!memcmp(before, pair, sizeof before));
  }
#endif
}

/*
 * Check the limits of the Fermi-Dirac moment table and the material
 * inputs for pair reactions. Compare with the exact Fermi-Dirac calculation
 * or check the error code and verify that the output is unchanged.
 */
static void check_dimensional_coefficients(void) {
  // A bad product in any channel invalidates the entire packet, even
  // when a calibrated energy would otherwise replace that channel.
  const double calibrated = 1.;
  for(int k = 0; k < 3; ++k) {
    for(int high = 0; high < 2; ++high) {
      double values[] = { 1., 1., 1. };
      values[k] = high ? INFINITY : 0.;
      ghl_m1_neutrino_inelastic_coefficients c = { .energy_relaxation = values[0],
                                                   .momentum_relaxation = values[1],
                                                   .J_eq_number = values[2] };
      CHECK(ghl_m1_neutrino_inelastic_source(2., false, &calibrated, &c)
            == ghl_error_m1_microphysics_failure);
      long double wide[] = { 1.L, 1.L, 1.L };
      wide[k] = high ? nextafterl(DBL_MAX, INFINITY) : 0.L;
      CHECK(ghl_m1_neutrino_inelastic_narrow(wide[0], wide[1], wide[2], 2., false, &c)
            == ghl_error_m1_microphysics_failure);
    }
  }

  // A beam with J=4 cools at 6 energy units per unit time. Independent
  // interpolation must never damp its flux more slowly than that.
  const double drag[] = { 1., 1.5, 2. };
  for(int i = 0; i < 3; ++i) {
    ghl_m1_neutrino_inelastic_coefficients c = { .energy_relaxation = 2.,
                                                 .momentum_relaxation = drag[i],
                                                 .J_eq_number = 1. };
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_source(4., false, NULL, &c));
    CHECK(c.energy_source == -6.);
    CHECK(c.momentum_relaxation == fmax(1.5, drag[i]));
    CHECK(c.momentum_bound_applied == (i == 0));
  }
}

static void check_neps_boundary_witnesses(void) {
  check_dimensional_coefficients();
  double F2, F3;
  CHECK(ghl_m1_neutrino_fermi_dirac_integrals(0., &F2, &F3)
        == ghl_m1_neutrino_fermi_dirac_success);
  ghl_m1_neutrino_rates heavy = make_rates(3., 0.);
  ghl_m1_neutrino_rates nue = heavy;
  nue.species = ghl_m1_neutrino_nue;
  nue.lepton_weight = nue.spectral.sign = 1;
  ghl_abort_if_error(
        ghl_m1_neutrino_inelastic_equilibrium_moments(3., 0., 1., &nue.n_eq, &nue.J_eq));
  nue.mean_energy = nue.J_eq / nue.n_eq;
  ghl_m1_neutrino_inelastic_coefficients c, before, result;
  memset(&c, 0x3c, sizeof c);
  memcpy(&before, &c, sizeof c);

  // A dilute thermal state normalizes to ln(n) below the direct equilibrium
  // map. The exact fallback cannot represent eta = -20 on any table, so the
  // state is rejected without changing the output.
  {
    ghl_m1_neutrino_state dilute;
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
          3., -20., 4., &dilute.N, &dilute.E));
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&heavy, dilute.E, dilute.N, &c)
          != ghl_success);
    CHECK(!memcmp(&c, &before, sizeof c));
  }

  // Both flavors reject energies below the fixed-number Pauli bound.
  const double pauli_log
        = (4. / 3.) * 1.0986122886681096914 - 2. * 0.69314718055994530942;
  for(int k = 0; k < 2; ++k) {
    const ghl_m1_neutrino_rates *r = k ? &heavy : &nue;
    const double below_pauli = k ? -6.42 : -11.07;
    const double j_norm = exp((4. / 3.) * log(F2) + pauli_log + below_pauli);
    const double J = j_norm * r->J_eq / F3;
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(r, J, r->n_eq, &c)
          == ghl_error_m1_invalid_state);
    CHECK(!memcmp(&c, &before, sizeof c));
  }

  // Invert cold, degenerate electron-neutrino moments at known temperature.
  // The two sides of the cold table edge share its limiting coefficient.
  for(int i = 0; i < 2; ++i) {
    const double theta = i ? .0625 * (1. - 2.e-11) : .09;
    double N, J;
    ghl_abort_if_error(
          ghl_m1_neutrino_inelastic_equilibrium_moments(3. * theta, 100., 1., &N, &J));
    ghl_m1_neutrino_rates cold = nue;
    cold.spectral.mu_e_MeV = -7. * 3.;
    ghl_abort_if_error(
          ghl_m1_compute_neutrino_inelastic_coefficients(&cold, J, N, &result));
    CHECK(fabs(result.temperature_ratio - theta) < 1.e-10);
    CHECK(result.energy_source > 0.);
  }
  // Positive excess below the cold tail and number above the direct
  // equilibrium map both require full inversion and lie outside the table.
  const double cold_J = exp((4. / 3.) * log(F2) + pauli_log + exp(-11.)) * nue.J_eq / F3;
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&nue, cold_J, nue.n_eq, &c)
        == ghl_error_m1_microphysics_failure);
  CHECK(!memcmp(&c, &before, sizeof c));
  const ghl_m1_neutrino_state dense = equilibrium(3., 20.);
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&heavy, dense.E, dense.N, &c)
        == ghl_error_m1_microphysics_failure);
  CHECK(!memcmp(&c, &before, sizeof c));

  // Re-evaluate the fixed-number target across dilute and degenerate
  // spectra. Roundoff in the energy units must not create appreciable heat.
  for(int eta = -10; eta <= 10; ++eta) {
    double N, J;
    ghl_abort_if_error(
          ghl_m1_neutrino_inelastic_equilibrium_moments(3., eta, 1., &N, &J));
    ghl_abort_if_error(
          ghl_m1_compute_neutrino_inelastic_coefficients(&nue, J, N, &result));
    const double target = result.J_eq_number;
    ghl_abort_if_error(
          ghl_m1_compute_neutrino_inelastic_coefficients(&nue, target, N, &result));
    CHECK_NEAR(result.temperature_ratio, 1.);
    CHECK(fabs(result.energy_source)
          <= 16. * DBL_EPSILON * result.energy_relaxation * target);
  }

  // An enormous energy per particle lies above the transport fit and
  // exceeds the temperature domain after full inversion.
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(
              &heavy, 1.e10 * heavy.J_eq, heavy.n_eq, &c)
        == ghl_error_m1_microphysics_failure);
  CHECK(!memcmp(&c, &before, sizeof c));

  // A less extreme hot dilute state remains in the table at theta = 2.
  {
    ghl_m1_neutrino_state hot;
    ghl_abort_if_error(
          ghl_m1_neutrino_inelastic_equilibrium_moments(6., -5., 4., &hot.N, &hot.E));
    ghl_abort_if_error(
          ghl_m1_compute_neutrino_inelastic_coefficients(&heavy, hot.E, hot.N, &result));
    CHECK_NEAR(result.temperature_ratio, 2.);
    CHECK(result.energy_source < 0.);
  }

  // At the hot table boundary the exact inversion must recover theta = 4
  // over a range of degeneracies, including points within roundoff of
  // the edge on either side.
  for(int eta = -4; eta <= 2; ++eta) {
    for(int side = -10; side <= 4; ++side) {
      ghl_m1_neutrino_state edge;
      const double temperature = 12. * (1. + side * 128. * DBL_EPSILON);
      ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
            temperature, eta, 1., &edge.N, &edge.E));
      ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
            &nue, edge.E, edge.N, &result));
      CHECK_NEAR(result.temperature_ratio, 4.);
      CHECK(result.energy_source < 0.);
    }
  }

  // The T^5 fast-path scale overflows binary64 at T = 1e69 and underflows to
  // zero at T = 1e-70. Both relaxation rates fail validation.
  for(int sign = -1; sign <= 1; sign += 2) {
    ghl_m1_neutrino_rates extreme = nue;
    extreme.spectral.temperature_MeV = sign > 0 ? 1.e69 : 1.e-70;
    extreme.spectral.mu_e_MeV = 2. * extreme.spectral.temperature_MeV;
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
          extreme.spectral.temperature_MeV, 0., 1., &extreme.n_eq, &extreme.J_eq));
    extreme.mean_energy = extreme.J_eq / extreme.n_eq;
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(
                &extreme, extreme.J_eq, extreme.n_eq, &c)
          == ghl_error_m1_microphysics_failure);
    CHECK(!memcmp(&c, &before, sizeof c));
  }

  // At heavy-flavor equilibrium the wide T^5 products are positive on
  // extended-precision platforms but both rates round to zero in double.
  {
    const ghl_m1_neutrino_rates cold = make_rates(1.e-70, 0.);
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&cold, cold.J_eq, cold.n_eq, &c)
          == ghl_error_m1_microphysics_failure);
    CHECK(!memcmp(&c, &before, sizeof c));
  }

  // The slow path's final product overflows binary64 when a deeply cooled
  // heavy state sits at T = 1e60: valid rates, invalid energy source.
  {
    ghl_m1_neutrino_rates hot = heavy;
    hot.spectral.temperature_MeV = 1.e60;
    hot.spectral.mu_e_MeV = 2.e60;
    ghl_m1_neutrino_state cold;
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
          5.e59, 0., 4., &cold.N, &cold.E));
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&hot, cold.E, cold.N, &c)
          == ghl_error_m1_invalid_state);
    CHECK(!memcmp(&c, &before, sizeof c));
  }

  // During mild cooling the drag exceeds its lower bound.
  {
    ghl_m1_neutrino_inelastic_coefficients eq_c;
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &heavy, heavy.J_eq, heavy.n_eq, &eq_c));
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &heavy, 1.001 * eq_c.J_eq_number, heavy.n_eq, &result));
    CHECK(result.energy_source < 0.);
    CHECK(!result.momentum_bound_applied);
  }

  // A heavy first flavor cannot share electron material in pair evaluation;
  // both members still match their single evaluations.
  {
    ghl_m1_neutrino_rates anue = nue;
    anue.species = ghl_m1_neutrino_anue;
    anue.lepton_weight = anue.spectral.sign = -1;
    ghl_m1_neutrino_inelastic_coefficients pr[2], single;
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_coefficients_pair_validated(
          &heavy, heavy.J_eq, heavy.n_eq, &anue, anue.J_eq, anue.n_eq, pr));
    for(int s = 0; s < 2; ++s) {
      ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
            s ? &anue : &heavy, s ? anue.J_eq : heavy.J_eq, s ? anue.n_eq : heavy.n_eq,
            &single));
      CHECK(pr[s].energy_relaxation == single.energy_relaxation);
      CHECK(pr[s].momentum_relaxation == single.momentum_relaxation);
      CHECK(pr[s].energy_source == single.energy_source);
      CHECK(pr[s].J_eq_number == single.J_eq_number);
      CHECK(pr[s].temperature_ratio == single.temperature_ratio);
      CHECK(pr[s].eta_number_equilibrium == single.eta_number_equilibrium);
    }
  }

  // mu_e/T overflows binary64: the electron-axis bracket rejects nonfinite
  // coordinates even inside an otherwise valid normalized state.
  {
    ghl_m1_neutrino_rates extreme = nue;
    extreme.spectral.temperature_MeV = 1.e-70;
    extreme.spectral.mu_e_MeV = DBL_MAX;
    const double ratio = 1.e-70 / 3.;
    extreme.n_eq = nue.n_eq * ratio * ratio * ratio;
    extreme.J_eq = extreme.n_eq * ratio * nue.mean_energy;
    extreme.mean_energy = extreme.J_eq / extreme.n_eq;
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(
                &extreme, extreme.J_eq, extreme.n_eq, &c)
          == ghl_error_m1_microphysics_failure);
    CHECK(!memcmp(&c, &before, sizeof c));
  }

#if FLT_RADIX == 2 && DBL_MAX_EXP == 1024 && LDBL_MAX_EXP > DBL_MAX_EXP
  // Finite inputs drive the normalized energy above DBL_MAX or below the
  // subnormal floor.
  const double least = nextafter(0., 1.);
  const ghl_m1_neutrino_species_t flavors[]
        = { ghl_m1_neutrino_nue, ghl_m1_neutrino_nux };
  for(size_t i = 0; i < sizeof flavors / sizeof flavors[0]; ++i) {
    for(int dir = 0; dir < 2; ++dir) {
      ghl_m1_neutrino_rates r = flavors[i] == ghl_m1_neutrino_nux ? heavy : nue;
      r.inelastic_energy_scale = dir ? DBL_MAX : least;
      const double J = dir ? least : DBL_MAX;
      CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, J, r.n_eq, &c)
            == ghl_error_m1_invalid_state);
      CHECK(!memcmp(&c, &before, sizeof c));
    }
  }

  // A finite calibration makes the number unit subnormal and selects the
  // wide calculation. The physical energy and scattering rates are unchanged.
  {
    ghl_m1_neutrino_rates cold = nue;
    cold.spectral.temperature_MeV = ldexp(3., -75);
    cold.spectral.mu_e_MeV = ldexp(nue.spectral.mu_e_MeV, -75);
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
          cold.spectral.temperature_MeV, -1., 1., &cold.n_eq, &cold.J_eq));
    cold.mean_energy = cold.J_eq / cold.n_eq;
    const double J = 1.1 * cold.J_eq;
    ghl_m1_neutrino_inelastic_coefficients reference;
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &cold, J, cold.n_eq, &reference));
    const int shift = -1035 - ilogb(cold.n_eq);
    const double scaled_number = ldexp(cold.n_eq, shift);
    cold.inelastic_number_scale = ldexp(1., shift);
    CHECK(fpclassify(scaled_number) == FP_SUBNORMAL);
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &cold, J, scaled_number, &result));
    CHECK_NEAR(result.energy_relaxation, reference.energy_relaxation);
    CHECK_NEAR(result.momentum_relaxation, reference.momentum_relaxation);
    CHECK_NEAR(result.temperature_ratio, reference.temperature_ratio);
    CHECK_NEAR(result.eta_number_equilibrium, reference.eta_number_equilibrium);
    CHECK_NEAR(result.J_eq_number, reference.J_eq_number);
    CHECK_NEAR(result.energy_source, reference.energy_source);
    CHECK(result.momentum_bound_applied == reference.momentum_bound_applied);
    // Use the same subnormal number unit at thermal equilibrium.
    for(int i = 1; i <= 12; ++i) {
      const double N = i * scaled_number;
      ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
            &cold, i * cold.J_eq, N, &result));
      const double target = result.J_eq_number;
      ghl_abort_if_error(
            ghl_m1_compute_neutrino_inelastic_coefficients(&cold, target, N, &result));
      CHECK_NEAR(result.temperature_ratio, 1.);
      CHECK_NEAR(result.J_eq_number, target);
      // Near equilibrium, the exact solve replaces the polynomial fit
      // and supplies the fixed point.
      const double exact = result.J_eq_number;
      ghl_abort_if_error(
            ghl_m1_compute_neutrino_inelastic_coefficients(&cold, exact, N, &result));
      CHECK_NEAR(result.J_eq_number, exact);
    }
  }
#endif
}

static void boundaries(void) {
  ghl_m1_neutrino_rates r = make_rates(3, 0);
  ghl_m1_neutrino_inelastic_coefficients c = { 0 }, sentinel;
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(&r, 0, 0, &c));
  CHECK(c.energy_source == 0 && c.momentum_relaxation == 0);
  memset(&c, 0x3c, sizeof(c));
  sentinel = c;
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, 1, 0, &c) != ghl_success);
  CHECK(memcmp(&c, &sentinel, sizeof(c)) == 0);
  ghl_m1_neutrino_state s = equilibrium(3, 0);
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, DBL_MIN, s.N, &c)
        != ghl_success);
  CHECK(memcmp(&c, &sentinel, sizeof(c)) == 0);
  // E and F alone do not determine the fixed-number scattering source.
  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(&s);
  ghl_m1_sources ef = { .S_E = -13., .S = { 1., 2., 3. } };
  const ghl_m1_sources ef_before = ef;
  CHECK(ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              &params, &metric, &prims, &rad, &r, NULL, &ef)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(&ef, &ef_before, sizeof ef) == 0);
  r.spectral.available = false;
  ghl_m1_neutrino_diagnostics diagnostics = { 0 };
  CHECK(ghl_m1_validate_neutrino_rates(&r, &diagnostics)
        == ghl_error_m1_microphysics_failure);
  CHECK(diagnostics.provider_validation_failures == 1);
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, s.E, s.N, &c)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(&c, &sentinel, sizeof(c)) == 0);
  r = make_rates(3, 0);
  CHECK(fesetround(FE_DOWNWARD) == 0);
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, s.E, s.N, &c) != ghl_success);
  CHECK(fesetround(FE_TONEAREST) == 0);
  r.inelastic_scattering = false;
  ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(&r, s.E, s.N, &c));
  CHECK(c.energy_source == 0 && c.energy_relaxation == 0 && c.momentum_relaxation == 0);
}

/*
 * Frozen coefficients isolate the rest-frame integrator from the nonlinear
 * scattering closure. Energy relaxes at 1, flux at 2, number stays fixed.
 */
static void check_frozen_relaxation(void) {
  ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nux,
                                  .n_eq = 1.,
                                  .J_eq = 1.,
                                  .mean_energy = 1.,
                                  .eta_E = 1.,
                                  .kappa_a_E = 1.,
                                  .kappa_s = 1.,
                                  .kappa_tr = 2. };
  const ghl_m1_neutrino_state start = { .N = 1., .E = 2., .F = { .2, 0., 0. } };
  double previous = 0.;
  for(int steps = 8; steps <= 128; steps *= 2) {
    const double h = 1. / steps;
    ghl_m1_neutrino_state state = start;
    for(int i = 0; i < steps; ++i) {
      ghl_m1_neutrino_state next;
      ghl_abort_if_error(update(&rates, &state, h, &next));
      CHECK_NEAR(next.E, 1. + (state.E - 1.) / (1. + h));
      CHECK_NEAR(next.F[0], state.F[0] / (1. + 2. * h));
      state = next;
    }
    const double error
          = fabs(state.E - (1. + exp(-1.))) + fabs(state.F[0] - .2 * exp(-2.));
    if(previous > 0.) {
      CHECK(previous / error > 1.85 && previous / error < 2.1);
    }
    previous = error;
  }
  ghl_m1_neutrino_state initial = start, stiff;
  ghl_abort_if_error(update(&rates, &initial, 1000., &stiff));
  CHECK_NEAR(stiff.E, 1. + 1. / 1001.);
  CHECK_NEAR(stiff.F[0], .2 / 2001.);
}

int main(void) {
  // Existing NEPS numerical configuration, unchanged convergence criterion.
  ghl_abort_if_error(ghl_m1_initialize_with_newton_tolerances(
        1.e-10, 1.e-40, 1.e-6, 1.e-6, 1.e-40, 80, 1.e-9, 1.e-35, &params));
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  prims = (ghl_primitive_quantities){
    .rho = 1.e-6, .press = 1.e-7, .eps = .1, .Y_e = .3, .temperature = 3
  };
  check_frozen_relaxation();
  check_number_grid_continuity();
  check_pauli_limit();
  check_invalid_equilibrium();
  check_invalid_coefficient_inputs();
  check_heavy_domain_policy();
  boundaries();
  check_neps_boundary_witnesses();
  instantaneous();
  thermalization();
  cold_stiff_thermalization();
  electron_pair_source();
  if(failures) {
    return 1;
  }
  puts("NEPS equilibrium/sign/number/exchange/domain/rollback tests passed");
  return 0;
}
