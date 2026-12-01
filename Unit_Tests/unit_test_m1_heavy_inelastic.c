/* Integration invariants. Independent microscopic oracle: neps_reference/. */
#include "ghl_m1.h"
#include "ghl_m1_transport.h"
#include "ghl_neutrino_rate_provider.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_fd.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
#include <float.h>
#include <fenv.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(c)                                                 \
  do {                                                           \
    if(!(c)) {                                                   \
      fprintf(stderr, "heavy NEPS line %d: %s\n", __LINE__, #c); \
      ++failures;                                                \
    }                                                            \
  } while(0)
static ghl_m1_parameters params;
static ghl_metric_quantities metric;
static ghl_primitive_quantities prims;
static const ghl_m1_neutrino_parameters nu = { .Gamma_N_floor = 1.e-14 };
/* Retain archived NEPS integration tolerance; the microscopic error is
 * measured separately, never hidden inside this numerical tolerance. */
static int near(double a, double b) {
  return isfinite(a) && isfinite(b) && fabs(a - b) <= 2.e-8 * fmax(fabs(a), fabs(b));
}
static ghl_m1_neutrino_state equilibrium(double T, double eta) {
  ghl_m1_neutrino_state s = { 0 };
  CHECK(ghl_m1_neutrino_inelastic_equilibrium_moments(T, eta, 4, &s.N, &s.E)
        == ghl_success);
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
  /* Reuse the archived dilute, nondegenerate, degenerate witnesses. */
  const double etas[] = { -3, 0, 4 };
  for(unsigned i = 0; i < sizeof(etas) / sizeof(*etas); ++i) {
    ghl_m1_neutrino_rates r = make_rates(3, -1);
    ghl_m1_neutrino_state eq = equilibrium(3, etas[i]), out;
    ghl_m1_neutrino_inelastic_coefficients c;
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, eq.E, eq.N, &c)
          == ghl_success);
    CHECK(near(c.J_eq_number, eq.E));
    CHECK(near(c.temperature_ratio, 1));
    CHECK(fabs(c.energy_source) <= 2.e-8 * c.energy_relaxation * eq.E);
    CHECK(c.energy_relaxation > 0 && c.momentum_relaxation > 0);
    CHECK(update(&r, &eq, 1 / c.energy_relaxation, &out) == ghl_success);
    CHECK(near(out.E, eq.E));
    for(int sign = -1; sign <= 1; sign += 2) {
      ghl_m1_neutrino_state s = eq;
      s.E *= 1 + 0.1 * sign;
      s.F[0] = 0.03 * s.E;
      CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, s.E, s.N, &c)
            == ghl_success);
      CHECK(c.energy_source * sign < 0);
      const double dt = 1 / c.energy_relaxation;
      CHECK(update(&r, &s, dt, &out) == ghl_success);
      CHECK((out.E - s.E) * sign < 0);
      CHECK(fabs(out.E - eq.E) < fabs(s.E - eq.E));
      CHECK(fabs(out.F[0]) < fabs(s.F[0]));
      /* Independently evaluate the published BE equation, including endpoint
       * number dependence, rather than accepting diagnostics alone. */
      CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, out.E, out.N, &c)
            == ghl_success);
      CHECK(fabs(out.E - s.E - dt * c.energy_source)
            <= params.newton_absolute_tolerance
                     + params.newton_tolerance * fmax(out.E, s.E));
    }
    ghl_m1_neutrino_state s = eq;
    s.E *= 1.2;
    CHECK(update(&r, &s, 1.e5 / c.energy_relaxation, &out) == ghl_success);
    CHECK(fabs(out.E - eq.E) < 2.e-5 * eq.E); /* archived stiff relaxation witness */
    prims.vU[0] = 0.15;
    CHECK(update(&r, &s, 0.02 / c.energy_relaxation, &out) == ghl_success);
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
    const int error = update(&rates, &initial, dt, &endpoint);
    CHECK(error == ghl_success);
    if(error != ghl_success) {
      continue;
    }

    CHECK(endpoint.E > 3.0 * initial.E && endpoint.E < target);
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &rates, endpoint.E, endpoint.N, &coefficients));
    CHECK(!coefficients.omitted_outside_radiation_domain);
    CHECK(near(endpoint.E, initial.E + dt * coefficients.energy_source));
    CHECK(near(
          endpoint.F[0], initial.F[0] / (1.0 + dt * coefficients.momentum_relaxation)));

    prims.vU[0] = 0.15;
    const int moving_error = update(&rates, &initial, dt, &endpoint);
    CHECK(moving_error == ghl_success);
    if(moving_error == ghl_success) {
      ghl_m1_sources source;
      double number_source;
      ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
            &params, &nu, &metric, &prims, &endpoint, &rates, &source, &number_source));
      CHECK(endpoint.E > initial.E && number_source == 0.0);
      CHECK(near(endpoint.E, initial.E + dt * source.S_E));
      CHECK(near(endpoint.F[0], initial.F[0] + dt * source.S[0]));
    }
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
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, s.E, s.N, &c) == ghl_success);
  CHECK(ghl_m1_compute_neutrino_interaction_sources(
              &params, &nu, &metric, &prims, &s, &r, &source, &number)
        == ghl_success);
  CHECK(number == 0);
  CHECK(near(source.S_E, c.energy_source));
  CHECK(near(source.S[0], -c.momentum_relaxation * s.F[0]));
  ghl_m1_neutrino_parameters transported = nu;
  transported.transported_spectrum = true;
  ghl_m1_sources transported_source;
  double transported_number;
  CHECK(ghl_m1_compute_neutrino_interaction_sources(
              &params, &transported, &metric, &prims, &s, &r, &transported_source,
              &transported_number)
        == ghl_success);
  CHECK(transported_number == number && transported_source.S_E == source.S_E);
  for(int k = 0; k < 3; ++k) {
    CHECK(transported_source.S[k] == source.S[k]);
  }
  double matter_E, matter_F[3];
  CHECK(ghl_m1_compute_matter_coupling_sources(&metric, &source, &matter_E, matter_F)
        == ghl_success);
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
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &params, all_nu, &metric, &prims, all_states, all_rates, opacity)
        == ghl_success);
  CHECK(opacity[0] == 0 && opacity[1] == 0 && near(opacity[2], c.momentum_relaxation));
  const double partner_number[3] = { s.N, s.N, s.N };
  opacity[0] = opacity[1] = opacity[2] = -1;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(all_rates, partner_number, opacity)
        != ghl_success);
  CHECK(opacity[0] == -1 && opacity[1] == -1 && opacity[2] == -1);
  /* Ordinary emission/absorption and elastic drag coexist at the same
   * equilibrium without turning scattering into a number reaction. */
  ghl_m1_neutrino_rates combined = r;
  combined.kappa_a_N = 0.4;
  combined.kappa_a_E = 0.7;
  combined.kappa_s = 0.2;
  combined.kappa_tr = combined.kappa_a_E + combined.kappa_s;
  combined.eta_N = combined.kappa_a_N * combined.n_eq;
  combined.eta_E = combined.kappa_a_E * combined.J_eq;
  ghl_m1_neutrino_state eq = { .N = combined.n_eq, .E = combined.J_eq };
  CHECK(ghl_m1_compute_neutrino_interaction_sources(
              &params, &nu, &metric, &prims, &eq, &combined, &source, &number)
        == ghl_success);
  CHECK(fabs(number) <= 2.e-8 * combined.eta_N);
  CHECK(fabs(source.S_E) <= 2.e-8 * fmax(combined.eta_E, c.energy_relaxation * eq.E));
  r.inelastic_scattering = false;
  CHECK(ghl_m1_compute_neutrino_interaction_sources(
              &params, &nu, &metric, &prims, &s, &r, &source, &number)
        == ghl_success);
  CHECK(number == 0 && source.S_E == 0);
  for(int k = 0; k < 3; ++k) {
    CHECK(source.S[k] == 0);
  }
#ifndef GHL_DISABLE_HDF5
  ghl_neutrino_rate_provider_context provider, legacy;
  CHECK(ghl_neutrino_rate_provider_initialize_default(&provider) == ghl_success);
  CHECK(ghl_neutrino_rate_provider_initialize_nrpyleakage(&legacy) == ghl_success);
  CHECK(provider.channel_mask & ghl_neutrino_rate_channel_inelastic_scattering);
  CHECK(!(legacy.channel_mask & ghl_neutrino_rate_channel_inelastic_scattering));
  ghl_m1_neutrino_rates disabled[3], enabled[3];
  double mismatch[3];
  bool valid[3];
  /* Existing raw-kernel thermo witness; this is a branch-preservation check,
   * not a microscopic oracle or an EOS interpolation test. */
  CHECK(ghl_m1_neutrino_rate_backend_assemble(
              legacy.channel_mask, 4, 1.e-4, 8, .20, 12, 18, 5, 20, .70, .20, disabled,
              mismatch, valid)
        == ghl_success);
  CHECK(ghl_m1_neutrino_rate_backend_assemble(
              provider.channel_mask, 4, 1.e-4, 8, .20, 12, 18, 5, 20, .70, .20, enabled,
              mismatch, valid)
        == ghl_success);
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
  ghl_m1_neutrino_rates rates[2] = { initial[0], initial[1] };
  for(int material = 0; material < 3; ++material) {
    /* Just below a grid node, adding the coordinate offset can round up.
     * Also exercise separate material lookups for unequal mu_e or T. */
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
    CHECK(ghl_m1_neutrino_inelastic_equilibrium_moments(
                3.0, 0.0, 1.0, &rates[s].n_eq, &rates[s].J_eq)
          == ghl_success);
    rates[s].mean_energy = rates[s].J_eq / rates[s].n_eq;
    input[s].N = rates[s].n_eq;
    input[s].E = rates[s].J_eq * (s == ghl_m1_neutrino_nue ? 1.2 : 0.8);
    input[s].F[0] = 0.03 * input[s].E;
    ghl_m1_neutrino_inelastic_coefficients coeff = { 0 };
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(
                &rates[s], input[s].E, input[s].N, &coeff)
          == ghl_success);
    dt = fmin(dt, 0.1 / coeff.energy_relaxation);
  }

  check_paired_coefficients(rates, input);
  ghl_m1_neutrino_rates pair_only[2];
  for(int s = 0; s < 2; ++s) {
    CHECK(update(&rates[s], &input[s], dt, &scattered[s]) == ghl_success);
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
  CHECK(ghl_m1_solve_neutrino_pair_source_update(
              &params, nu_params, &metric, &prims, rates, input, input, dt, 1.e50,
              combined, exchange, diag, nd)
        == ghl_success);
  CHECK(ghl_m1_solve_neutrino_pair_source_update(
              &params, nu_params, &metric, &prims, pair_only, scattered, scattered, dt,
              1.e50, sequential, sequential_exchange, sequential_diag, sequential_nd)
        == ghl_success);
  for(int s = 0; s < 2; ++s) {
    CHECK(near(combined[s].E, sequential[s].E));
    CHECK(near(combined[s].F[0], sequential[s].F[0]));
    CHECK(near(combined[s].N, sequential[s].N));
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
  /* Adjacent representable degeneracies straddle the first tail plane and
   * the roundoff clamp at the upper boundary. Both joins must be continuous. */
  const double tail_edges[] = { 30.0, 64.0 };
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
    CHECK(near(lte.energy_relaxation, across.energy_relaxation));
    CHECK(near(lte.momentum_relaxation, across.momentum_relaxation));
  }
  /* Change the provider's number-density unit by a factor of eight while
   * keeping energy units fixed. The same cooling state must give identical
   * energy exchange and momentum relaxation in both representations. */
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
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, s->E, s->N, &c)
          == ghl_success);
    CHECK(c.omitted_outside_radiation_domain);
    CHECK(c.energy_source == 0.0 && c.energy_relaxation == 0.0
          && c.momentum_relaxation == 0.0);
  }
  ghl_m1_neutrino_inelastic_coefficients c;
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, 0.0, 0.0, &c) == ghl_success);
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
  /* The cell proposal adds 12 to eta before rounding. At a node a
   * neighboring binary64 number density can put eta in the previous cell
   * even when its proposed coordinate rounds up to the node. */
  for(int side = 0; side < 2; ++side) {
    double adjacent = n;
    for(int ulp = 0; ulp < 16; ++ulp) {
      adjacent = nextafter(adjacent, side ? INFINITY : 0.);
      ghl_m1_neutrino_inelastic_coefficients coeff;
      ghl_abort_if_error(
            ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, adjacent, &coeff));
      CHECK(near(coeff.energy_relaxation, anchor.energy_relaxation));
      CHECK(near(coeff.momentum_relaxation, anchor.momentum_relaxation));
      CHECK(near(coeff.eta_number_equilibrium, eta));
    }
  }

  /* The heavy-only degeneracy tail must never be used for either electron
   * flavor. A failed material lookup leaves the entire pair unpublished. */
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
}

static void check_pauli_limit(void) {
  /* For a filled massless Fermi sphere of unit radius, the dimensionless
   * number and energy moments are 1/3 and 1/4. Recover their two code-unit
   * conversion factors from the ordinary eta=0 packet. */
  ghl_m1_neutrino_rates rates = make_rates(3., 0.);
  double F2, F3;
  CHECK(ghl_m1_neutrino_fd_integrals(0., &F2, &F3) == ghl_m1_neutrino_fd_success);
  const double n = rates.n_eq / (3. * F2), J = rates.J_eq / (4. * F3);
  ghl_m1_neutrino_inelastic_coefficients coeff = { .energy_source = -13. };
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, n, &coeff)
        == ghl_error_m1_invalid_state);
  CHECK(coeff.energy_source == -13.);
  rates.omit_inelastic_outside_radiation_domain = true;
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&rates, J, n, &coeff)
        == ghl_success);
  CHECK(coeff.omitted_outside_radiation_domain && coeff.energy_source == 0.
        && coeff.momentum_relaxation == 0. && coeff.energy_relaxation == 0.);
  /* A moment below the Pauli bound remains invalid with omission enabled. */
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&rates, 0.9 * J, n, &coeff)
        == ghl_error_m1_invalid_state);

  /* The source API must propagate both invalid spectral moments and an
   * inconsistent vacuum without publishing either source. */
  ghl_m1_sources source = {.S_E = -2.};
  double number_source = -3.;
  ghl_m1_neutrino_state state = {.E = 0.9 * J, .N = n};
  CHECK(ghl_m1_compute_neutrino_interaction_sources(
        &params, &nu, &metric, &prims, &state, &rates, &source, &number_source)
        == ghl_error_m1_invalid_state);
  CHECK(source.S_E == -2. && number_source == -3.);
  ghl_m1_neutrino_parameters transported = nu;
  transported.transported_spectrum = true;
  state.N = 0.0;
  CHECK(ghl_m1_compute_neutrino_interaction_sources(
        &params, &transported, &metric, &prims, &state, &rates, &source, &number_source)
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
                 { DBL_MAX, 0., 4. },
                 { DBL_MIN, 0., 4. },
                 /* J scales as T^4, so it can leave binary64 range before n does. */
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

  const double bad[] = { NAN, -1. };
  for(size_t i = 0; i < sizeof bad / sizeof bad[0]; ++i) {
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, bad[i], r.n_eq, pair)
          == ghl_error_m1_invalid_state);
    CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, r.J_eq, bad[i], pair)
          == ghl_error_m1_invalid_state);
  }
  /* The physical density is positive but division by the spectral number
   * unit takes it below the smallest representable table coordinate. */
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(
              &r, r.J_eq, nextafter(0., 1.), pair)
        == ghl_error_m1_invalid_state);
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, 0., r.n_eq, pair)
        == ghl_error_m1_invalid_state);
  /* The heavy-flavor radiation omission option cannot repair missing
   * material data below the electron degeneracy axis. */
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
}

static void boundaries(void) {
  ghl_m1_neutrino_rates r = make_rates(3, 0);
  ghl_m1_neutrino_inelastic_coefficients c = { 0 }, sentinel;
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, 0, 0, &c) == ghl_success);
  CHECK(c.energy_source == 0 && c.momentum_relaxation == 0);
  memset(&c, 0x3c, sizeof(c));
  sentinel = c;
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, 1, 0, &c) != ghl_success);
  CHECK(memcmp(&c, &sentinel, sizeof(c)) == 0);
  ghl_m1_neutrino_state s = equilibrium(3, 0);
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, DBL_MIN, s.N, &c)
        != ghl_success);
  CHECK(memcmp(&c, &sentinel, sizeof(c)) == 0);
  /* E and F alone do not determine the fixed-number scattering source. */
  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(&s);
  ghl_m1_sources ef = { .S_E = -13., .S = { 1., 2., 3. } };
  const ghl_m1_sources ef_before = ef;
  CHECK(ghl_m1_neutrino_compute_EF_interaction_sources_diagnostics(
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
  CHECK(ghl_m1_compute_neutrino_inelastic_coefficients(&r, s.E, s.N, &c) == ghl_success);
  CHECK(c.energy_source == 0 && c.energy_relaxation == 0 && c.momentum_relaxation == 0);
}

int main(void) {
  /* Existing NEPS numerical configuration, unchanged convergence criterion. */
  CHECK(ghl_m1_initialize_with_newton_tolerances(
              1.e-10, 1.e-40, 1.e-6, 1.e-6, 1.e-40, 80, 1.e-9, 1.e-35, &params)
        == ghl_success);
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  prims = (ghl_primitive_quantities){
    .rho = 1.e-6, .press = 1.e-7, .eps = .1, .Y_e = .3, .temperature = 3
  };
  check_number_grid_continuity();
  check_pauli_limit();
  check_invalid_equilibrium();
  check_invalid_coefficient_inputs();
  check_heavy_domain_policy();
  boundaries();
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
