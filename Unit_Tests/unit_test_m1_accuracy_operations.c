#include "../GRHayL/Radiation/ghl_m1_closure_private.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "ghl_m1.h"
#include "ghl_m1_stress_energy.h"
#include "ghl_m1_transport.h"
#include "m1_test_utils.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(condition) M1_TEST_RECORD_CHECK(failures, condition)

static void state_transport_opacity(void) {
  ghl_m1_parameters p;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &p));
  ghl_metric_quantities g;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &g);
  ghl_primitive_quantities v = { .u0 = 1 };
  ghl_m1_neutrino_parameters nu[3] = { { 0 } };
  ghl_m1_neutrino_state states[3]
        = { { .E = 2, .N = 1 }, { .E = 2, .N = 2 }, { .E = 2, .N = 1 } };
  ghl_m1_neutrino_rates rates[3] = { { 0 } };
  const double weights[3] = { 1, -1, 0 };
  for(int s = 0; s < 3; ++s) {
    rates[s].species = (ghl_m1_neutrino_species_t)s;
    rates[s].lepton_weight = weights[s];
    rates[s].n_eq = 1;
    rates[s].J_eq = 2;
    rates[s].mean_energy = 2;
    rates[s].kappa_s = rates[s].kappa_tr = s + 1;
  }
  rates[0].eta_E_pair[0] = .5;
  rates[1].eta_E_pair[0] = 1;
  double out[3] = { -1, -2, -3 };
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        &p, nu, &g, &v, states, rates, out));
  // Forward annihilation emission contributes zero energy opacity.
  CHECK(out[0] == 1. && out[1] == 2. && out[2] == 3.);
  // Inverse plasmon extinction still scales with the partner density.
  // The two density ratios are 2 and 1 for nue and anue, respectively.
  const int plasmon = ghl_m1_neutrino_pair_process_plasmon;
  rates[0].eta_E_pair[plasmon] = .5;
  rates[1].eta_E_pair[plasmon] = 1.;
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        &p, nu, &g, &v, states, rates, out));
  CHECK(out[0] == 1.5 && out[1] == 2.5 && out[2] == 3.);
  const double before[3] = { out[0], out[1], out[2] };
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              NULL, nu, &g, &v, states, rates, out)
        == ghl_error_m1_null_pointer);
  rates[2].species = ghl_m1_neutrino_nue;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &p, nu, &g, &v, states, rates, out)
        == ghl_error_m1_microphysics_failure);
  rates[2].species = ghl_m1_neutrino_nux;
  states[1].E = NAN;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              &p, nu, &g, &v, states, rates, out)
        != ghl_success);
  CHECK(memcmp(out, before, sizeof out) == 0);
  states[1].E = 2;
  rates[1].kappa_s_energy_squared = rates[1].kappa_s;
  nu[1].transported_spectrum = true;
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        &p, nu, &g, &v, states, rates, out));
  CHECK(out[0] == 1.5 && out[1] == 1. && out[2] == 3.);
  // Both species must use the same inverse plasmon selection.
  rates[1].pair_inverse = ghl_pair_inverse_disable_plasmon;
  ghl_m1_neutrino_collision_rhs collision[3] = { { .E_rad_rhs = -1. } };
  const ghl_m1_neutrino_collision_rhs saved_collision[3] = { { .E_rad_rhs = -1. } };
  CHECK(ghl_m1_compute_neutrino_collision_rhs(&p, nu, &g, &v, states, rates, collision)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(collision, saved_collision, sizeof collision) == 0);
  rates[1].pair_inverse = ghl_pair_inverse_default;
  const double invalid_peak[] = { NAN, 1.5 };
  for(size_t i = 0; i < sizeof invalid_peak / sizeof invalid_peak[0]; ++i) {
    nu[1].pair_max_occupation = invalid_peak[i];
    CHECK(ghl_m1_compute_neutrino_collision_rhs(&p, nu, &g, &v, states, rates, collision)
          == ghl_error_m1_invalid_state);
    CHECK(memcmp(collision, saved_collision, sizeof collision) == 0);
  }

  ghl_m1_neutrino_opacities op = { .kappa_s = 19 }, sentinel = op;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(NULL, &rates[1], 2, 1, &op)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu[1], &rates[1], NAN, 1, &op)
        == ghl_error_m1_invalid_state);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu[1], &rates[1], 2, 0, &op)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&op, &sentinel, sizeof op) == 0);
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu[1], &rates[1], 0, 0, &op));
  CHECK(op.kappa_s == rates[1].kappa_s);
}

static void species_stress_energy(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &params));
  ghl_metric_quantities metric;
  ghl_initialize_metric(2.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  ghl_primitive_quantities prims = { .u0 = .5 };
  ghl_m1_neutrino_state state[3] = { { .E = 3., .N = NAN }, { .E = 6. }, { .N = 7. } };
  ghl_stress_energy tensor;

  ghl_abort_if_error(ghl_m1_compute_neutrino_species_stress_energy(
        &params, &metric, &prims, state, &tensor));
  // At rest with zero flux, P^ij = E delta^ij/3 and R^00 = E/alpha^2.
  for(int mu = 0; mu < 4; ++mu) {
    for(int nu = 0; nu < 4; ++nu) {
      const double expected = mu != nu ? 0. : mu == 0 ? .75 : 1.;
      CHECK(tensor.T4[mu][nu] == expected);
    }
  }
  ghl_abort_if_error(ghl_m1_compute_neutrino_species_tmunu_lowered(
        &params, &metric, &prims, state, &tensor));
  // The zero E/F species contributes nothing, and R_00 = alpha^2 sum(E).
  for(int mu = 0; mu < 4; ++mu) {
    for(int nu = mu; nu < 4; ++nu) {
      const double expected = mu != nu ? 0. : mu == 0 ? 36. : 3.;
      CHECK(tensor.T4[mu][nu] == expected);
    }
  }

  const ghl_stress_energy before = tensor;
  CHECK(ghl_m1_compute_neutrino_species_stress_energy(
              NULL, &metric, &prims, state, &tensor)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              &params, &metric, &prims, NULL, &tensor)
        == ghl_error_m1_null_pointer);
  prims.temperature = NAN;
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              &params, &metric, &prims, state, &tensor)
        == ghl_error_m1_invalid_state);
  prims.temperature = 0.;
  prims.BU[2] = INFINITY;
  CHECK(ghl_m1_compute_neutrino_species_stress_energy(
              &params, &metric, &prims, state, &tensor)
        == ghl_error_m1_invalid_state);
  prims.BU[2] = 0.;
  state[2].F[2] = NAN;
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              &params, &metric, &prims, state, &tensor)
        == ghl_error_m1_invalid_state);
  state[0].E = INFINITY;
  CHECK(ghl_m1_compute_neutrino_species_stress_energy(
              &params, &metric, &prims, state, &tensor)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&tensor, &before, sizeof tensor) == 0);
}

static void pair_number_boundaries(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &params));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu[2] = { 0 };
  const int plasmon = ghl_m1_neutrino_pair_process_plasmon;
  ghl_m1_neutrino_rates rates[2] = { 0 };
  for(int s = 0; s < 2; ++s) {
    rates[s].species = (ghl_m1_neutrino_species_t)s;
    rates[s].lepton_weight = s == 0 ? 1. : -1.;
    rates[s].n_eq = rates[s].J_eq = rates[s].mean_energy = 1.;
    rates[s].pair_inverse = ghl_pair_inverse_off;
    rates[s].eta_N_pair[plasmon] = .75 * DBL_MAX;
  }
  for(int saturated = 0; saturated < 2; ++saturated) {
    ghl_m1_neutrino_state initial[2] = { { .E = 1., .N = 1. }, { .E = 1., .N = 1. } };
    initial[saturated].N = .75 * DBL_MAX;
    ghl_m1_neutrino_state out[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics solve[2] = { 0 };
    ghl_m1_neutrino_diagnostics diagnostics[2] = { 0 };
    CHECK(ghl_m1_solve_neutrino_pair_source_update(
                &params, nu, &metric, &rest, rates, initial, initial, 1., 1., out,
                exchange, solve, diagnostics)
          == ghl_error_m1_implicit_terminal_fallback);
    for(int s = 0; s < 2; ++s) {
      CHECK(out[s].E == initial[s].E && out[s].N == initial[s].N);
      CHECK(exchange[s].dN_rad_total == 0. && exchange[s].dE_rad == 0.);
      CHECK(solve[s].terminal_no_update
            && diagnostics[s].source_terminal_fallbacks == 1);
    }
  }

  for(int s = 0; s < 2; ++s) {
    rates[s].pair_inverse = ghl_pair_inverse_default;
    rates[s].eta_N_pair[plasmon] = 0.;
  }
  // With all pair channels disabled neither leg can lose particles.
  for(int empty = 0; empty < 2; ++empty) {
    ghl_m1_neutrino_state initial[2] = { { .E = 2., .N = .5 }, { .E = 2., .N = .5 } };
    initial[empty].N = 0.;
    ghl_m1_neutrino_state out[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics solve[2] = { 0 };
    ghl_m1_neutrino_diagnostics diagnostics[2] = { 0 };
    ghl_abort_if_error(ghl_m1_solve_neutrino_pair_source_update(
          &params, nu, &metric, &rest, rates, initial, initial, .25, 1., out, exchange,
          solve, diagnostics));
    for(int s = 0; s < 2; ++s) {
      CHECK(out[s].N == initial[s].N && out[s].E == initial[s].E);
      CHECK(exchange[s].dN_rad_total == 0. && exchange[s].dE_rad == 0.);
    }
  }
}

static void streaming_limits(void) {
  ghl_m1_parameters p;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &p));
  // Exercise the original thin dyad at the limits of the double range.
  p.comoving_minerbo = false;
  CHECK(ghl_m1_set_state_admission(ghl_m1_state_admission_positive, NULL)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_set_state_admission((ghl_m1_state_admission_t)99, &p)
        == ghl_error_m1_invalid_state_admission);
  ghl_abort_if_error(ghl_m1_set_state_admission(ghl_m1_state_admission_positive, &p));
  // For this oblique ray, the first squared rescale can round one ulp
  // outside the cone. A second repair must be an exact no-op.
  p.epsilon_c = .1;
  ghl_metric_quantities flat;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &flat);
  ghl_m1_rad_state edge
        = { .E = .005, .F = { 0x1.b129aef2ee18fp-9, 0x1.be004b297e75ep-9 } };
  ghl_abort_if_error(ghl_m1_realizability_repair(&p, &flat, &edge));
  const ghl_m1_rad_state repaired = edge;
  ghl_abort_if_error(ghl_m1_realizability_repair(&p, &flat, &edge));
  CHECK(edge.F[0] == repaired.F[0] && edge.F[1] == repaired.F[1]);
  p.epsilon_c = 1.e-18;
  ghl_metric_quantities g;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &g);
  ghl_m1_rad_state rad = { 0 };
  ghl_abort_if_error(ghl_m1_realizability_repair(&p, &g, &rad));
  CHECK(rad.E == 0.);
  for(int i = 0; i < 3; ++i) {
    rad.F[i] = DBL_MIN;
    CHECK(ghl_m1_realizability_repair(&p, &g, &rad) == ghl_error_m1_invalid_state);
    CHECK(rad.F[i] == DBL_MIN);
    rad.F[i] = 0.;
  }
  rad = (ghl_m1_rad_state){ .E = 1., .F = { 0x1p600 } };
  ghl_abort_if_error(ghl_m1_realizability_repair(&p, &g, &rad));
  CHECK(rad.F[0] == 0x1p-600);

  // A stationary beam has zero contravariant spatial and covariant time
  // components. A distribution with equal transverse counter-streams
  // has the same cancellation along x, with nonzero transverse pressure.
  ghl_stress_energy up, down;
  for(int i = 0; i < 2; ++i) {
    const double f = i == 0 ? 1. : .5;
    g.betaU[0] = f;
    rad = (ghl_m1_rad_state){ .E = 1., .F = { f } };
    const ghl_m1_closure c = { .P = { { f * f }, { 0., 1. - f * f } } };
    ghl_abort_if_error(ghl_m1_compute_stress_energy(&p, &g, &rad, &c, &up));
    ghl_abort_if_error(ghl_m1_compute_stress_energy_covariant(&p, &g, &rad, &c, &down));
    double flux_E, flux_F[3];
    ghl_abort_if_error(ghl_m1_compute_physical_flux(&g, 0, &rad, &c, &flux_E, flux_F));
    CHECK(flux_E == 0. && flux_F[0] == 0.);
    CHECK(up.T4[1][1] == 0. && up.T4[0][1] == 0. && up.T4[2][2] == 1. - f * f);
    CHECK(down.T4[0][0] == (1. - f * f) * (1. - f * f));
    CHECK(down.T4[0][1] == -f * (1. - f * f));
  }
  // The covariant projection itself can exceed binary64.
  g.betaU[0] = -DBL_MAX;
  rad = (ghl_m1_rad_state){ .E = 2., .F = { 2. } };
  const ghl_m1_closure beam = { .P = { { 2. } } };
  CHECK(ghl_m1_compute_stress_energy_covariant(&p, &g, &rad, &beam, &down)
        == ghl_error_m1_invalid_state);
  // For gamma^xx = 4 the beam has P^xx = 4 E, outside binary64.
  // Both the primary and Eulerian closures must reject it.
  ghl_metric_quantities stretched;
  ghl_initialize_metric(1., 0., 0., 0., .25, 0., 0., 1., 0., 1., &stretched);
  const ghl_m1_rad_state large = { .E = 0x1p1022, .F = { 0x1p1021 } };
  const ghl_primitive_quantities stationary = { .u0 = 1. };
  ghl_m1_closure untouched = { .chi = -1. };
  CHECK(ghl_m1_compute_closure_with_primitives(
              &p, &stretched, &stationary, &large, &untouched)
        != ghl_success);
  CHECK(untouched.chi == -1.);
  // A near-stationary pair of rays also exercises the small nonzero
  // energy contraction in the moving frame.
  const double f = 1. - 0x1p-20;
  rad = (ghl_m1_rad_state){ .E = 1., .F = { f } };
  ghl_m1_closure c = { .P = { { f * f }, { 0., 1. - f * f } } };
  g.betaU[0] = 1.;
  ghl_abort_if_error(ghl_m1_compute_stress_energy_covariant(&p, &g, &rad, &c, &down));
  CHECK(down.T4[0][0] == 0x1p-40);
  g.betaU[0] = 0.;
  const ghl_primitive_quantities fluid = { .vU = { f }, .u0 = 1. / sqrt(1. - f * f) };
  ghl_m1_comoving com;
  ghl_abort_if_error(ghl_m1_compute_comoving_moments(&p, &g, &fluid, &rad, &c, &com));
  CHECK(fabs(com.J - (1. - f * f)) < 1.e-15);
  ghl_abort_if_error(ghl_m1_closure_private_eulerian_pressure(&g, &rad, f, c.P, &c.chi));
  ghl_abort_if_error(ghl_m1_compute_comoving_moments(&p, &g, &fluid, &rad, &c, &com));
  const double longitudinal = (1. - f) * (1. - f) * (6. * f * f + 10. * f + 5.) / 15.;
  const double expected = 1. - f * f + f * f * longitudinal / (1. - f * f);
  CHECK(fabs(com.J / expected - 1.) < 1.e-9);

  // With a moderately forward spectrum and faster fluid, the current
  // is counterstreaming in the comoving frame.
  rad.F[0] = .75;
  ghl_abort_if_error(
        ghl_m1_closure_private_eulerian_pressure(&g, &rad, .75, c.P, &c.chi));
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_state state = { .N = 2., .E = 1., .F = { .75 } };
  double flux[3], velocity[3];
  ghl_abort_if_error(ghl_m1_compute_neutrino_number_flux_from_closure(
        &p, &nu, &g, &fluid, &state, &c, flux, velocity));
  CHECK(fabs(velocity[0] - (.75 - c.P[0][0] * f) / (1. - .75 * f)) < 1.e-14);
  CHECK(flux[0] == 2. * velocity[0]);

  // The shift is smaller than half an ulp of the primitive velocity.
  // For a parallel beam the thick bracket reduces to (1 - V)^2.
  g.betaU[0] = 0x1p-55;
  rad.F[0] = 1.;
  double thick;
  bool valid;
  ghl_abort_if_error(ghl_m1_compute_Jthick(&p, &g, &fluid, &rad, &thick, &valid));
  const double gap = 0x1p-20 - g.betaU[0];
  const double reference = 3. * gap * gap / (2. + gap * (2. - gap));
  CHECK(valid && fabs(thick / reference - 1.) < 1.e-14);

  // Volume 8 restores products that round to zero before densitization.
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 64., &g);
  ghl_metric_quantities dx = { .lapse = 0x1p-54 }, dy = { 0 }, dz = { 0 };
  ghl_extrinsic_curvature K = { .K = { { 0x1p-53 } } };
  ghl_m1_sources source;
  rad = (ghl_m1_rad_state){ .E = DBL_MIN, .F = { DBL_MIN } };
  c = (ghl_m1_closure){ .P = { { DBL_MIN } } };
  for(int i = 0; i < 2; ++i) {
    ghl_abort_if_error(
          ghl_m1_compute_geometry_sources(&p, &g, &dx, &dy, &dz, &K, &rad, &c, &source));
    const double term = i == 0 ? 0x1p-1073 : 2.;
    CHECK(source.S_E == term && source.S[0] == -term);
    rad.E = rad.F[0] = c.P[0][0] = 1.;
    K.K[0][0] = .5;
    dx.lapse = .25;
  }
  rad.F[0] = 0.;
  rad.E = c.P[0][0] = DBL_MIN;
  K.K[0][0] = 0x1p-53;
  ghl_abort_if_error(
        ghl_m1_compute_geometry_sources(&p, &g, &dx, &dy, &dz, &K, &rad, &c, &source));
  CHECK(source.S_E == 4. * 0x1p-1074);
  // The coordinate pressure-curvature product exceeds the double range.
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 0x1p-200, &g);
  rad = (ghl_m1_rad_state){ .E = 0x1p700 };
  const ghl_primitive_quantities static_fluid = { .u0 = 1 };
  ghl_abort_if_error(
        ghl_m1_compute_closure_with_primitives(&p, &g, &static_fluid, &rad, &c));
  K.K[0][0] = 0x1p400;
  ghl_abort_if_error(
        ghl_m1_compute_geometry_sources(&p, &g, &dy, &dy, &dy, &K, &rad, &c, &source));
  CHECK(fabs(source.S_E / (0x1p1000 / 3.) - 1.) < 4 * DBL_EPSILON);

  // A transverse flux component can disappear in F/|F| but survive
  // multiplication by the lapse or energy.
  ghl_initialize_metric(0x1p100, 0., 0., 0., 1., 0., 0., 1., 0., 1., &g);
  rad = (ghl_m1_rad_state){ .E = 0x1p99, .F = { 0x1p99, DBL_MIN } };
  double speed;
  ghl_abort_if_error(
        ghl_m1_compute_thin_limit_characteristic_speed(&g, &rad, 1, &speed));
  CHECK(speed == 2. * DBL_MIN);
  rad.E = 0x1p100;
  g.lapse = 1.;
  const ghl_primitive_quantities rest = { .u0 = 1. };
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(&p, &g, &rest, &rad, &c));
  CHECK(isfinite(c.P[0][1]) && c.P[0][1] > 0.);
  g.lapse = 0x1p540;
  ghl_abort_if_error(ghl_m1_compute_stress_energy(&p, &g, &rad, &c, &up));
  CHECK(up.T4[0][0] == 0x1p-980);

  ghl_abort_if_error(
        ghl_m1_set_state_admission(ghl_m1_state_admission_configured_floor, &p));
  CHECK(p.state_admission == ghl_m1_state_admission_configured_floor);
}

static void check_range_limits(void) {
  ghl_metric_quantities g;
  m1_setup_flat_metric(&g);
  ghl_m1_parameters p;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &p));
  CHECK(ghl_m1_undensitize_energy(&p, 2., p.E_floor) == 0.5 * p.E_floor);
  p.state_admission = ghl_m1_state_admission_positive;
  ghl_m1_rad_state rad = { .E = -DBL_MIN };
  CHECK(ghl_m1_validate_realizability_state_flux(&p, &g, &rad, 64, NULL, NULL)
        == ghl_error_m1_invalid_state);
  rad.E = 0;
  CHECK(!ghl_m1_is_null_beam(&g, &rad));
  const double large[] = { DBL_MAX, 0, 0 };
  CHECK(ghl_m1_isotropic_energy_from_flux(&rad, large, 3) == 0);
  rad.E = DBL_MAX;
  CHECK(ghl_m1_isotropic_energy_from_flux(&rad, large, 3) == 0);
  rad.E = 2;
  CHECK(ghl_m1_isotropic_energy_from_flux(&rad, large, 3) == 0);
  ghl_m1_closure c = { .P = { { DBL_MAX }, { 0, DBL_MAX } } };
  CHECK(!ghl_m1_matches_beam_pressure(&rad, &c, large));
  CHECK(ghl_m1_validate_closure_tensor(&g, &rad, &c) == ghl_error_m1_invalid_state);
  ghl_m1_compensated_pair sum = { 0 };
  ghl_m1_add_triple_product(&sum, DBL_MIN, 0.25, INFINITY);
  CHECK(!isfinite(sum.hi + sum.lo));
  // Lowering must propagate a nonfinite factor in either metric slot
  // and recover finite products even with a large second factor.
  double lowered[3][3];
  const double tensor[3][3] = { { 1, 0x1p-600 }, { 0x1p-600, 0 } };
  g.gammaDD[1][1] = 0x1p600;
  ghl_m1_lower_spatial_tensor(&g, tensor, lowered);
  CHECK(lowered[0][1] == 1 && lowered[1][0] == 1);
  g.gammaDD[1][1] = NAN;
  ghl_m1_lower_spatial_tensor(&g, tensor, lowered);
  CHECK(isnan(lowered[0][1]) && isnan(lowered[1][0]));
  m1_setup_flat_metric(&g);
  c.P[0][0] = NAN;
  ghl_m1_lower_spatial_tensor(&g, c.P, lowered);
  CHECK(isnan(lowered[0][0]));

  // Near the light cone, recomputation from the primitive velocity
  // must reject both overflow and a negative metric contraction.
  const double light[] = { 1, 0, 0 };
  double W;
  ghl_primitive_quantities damaged = { .vU = { DBL_MAX } };
  CHECK(ghl_m1_lorentz_factor(&g, &damaged, light, &W) == ghl_error_u0_singular);
  g.gammaDD[0][1] = -4;
  const double diagonal[] = { .6, .8, 0 };
  CHECK(ghl_m1_lorentz_factor(&g, NULL, diagonal, &W) == ghl_error_u0_singular);
  m1_setup_flat_metric(&g);

  // Equal first two scales and a small third axis require diagonal equilibration.
  g.gammaDD[0][0] = g.gammaDD[1][1] = 0x1p600;
  g.gammaDD[2][2] = 0x1p-600;
  const double x[] = { 1, 0.5, 1 };
  double norm;
  CHECK(ghl_m1_scaled_vector_norm(g.gammaDD, x, &norm) == ghl_success);
  CHECK(norm == 0x1p300 * sqrt(1.25));
  CHECK(ghl_m1_scaled_norm_ratio(g.gammaDD, x, DBL_MIN, &norm)
        == ghl_error_m1_invalid_state);
  // A vanished normalized contraction is an error. A representable
  // contraction divided by a sufficiently large scale may round to zero.
  norm = -1;
  CHECK(ghl_m1_finish_equilibrated_norm_ratio(0., 0, 1., &norm)
        == ghl_error_m1_invalid_state);
  CHECK(norm == -1);
  CHECK(ghl_m1_finish_equilibrated_norm_ratio(1., -600, 0x1p600, &norm) == ghl_success);
  CHECK(norm == 0);
  c = (ghl_m1_closure){ .P = { { 0x1p-600 }, { 0, 0x1p-600 }, { 0, 0, 0x1p600 } } };
  CHECK(ghl_m1_validate_closure_tensor_psd(&g, &c) == ghl_success);
  g.gammaDD[1][2] = INFINITY;
  CHECK(ghl_m1_validate_closure_tensor_psd(&g, &c) == ghl_error_m1_invalid_state);
  const int axis[] = { 0, 0, 0 };
  const double bad[] = { 1, DBL_MAX };
  for(int i = 0; i < 2; i++) {
    const double singular[3][3] = { { 1, bad[i] }, { bad[i], 1 }, { 0, 0, 1 } };
    CHECK(ghl_m1_validate_lowered_tensor_psd(singular, axis, c.P, 0)
          == ghl_error_m1_invalid_state);
  }
}

static void check_supplied_pressure(void) {
  ghl_metric_quantities g;
  m1_setup_flat_metric(&g);
  ghl_m1_parameters p;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-18, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &p));
  p.epsilon_c = 1.e-18;
  ghl_primitive_quantities v = { .vU = { 0.99999 } };
  ghl_m1_rad_state rad = { .E = 1, .F = { 1 } };
  ghl_m1_closure c = { .P = { { 1 } } };
  double J, H[3];
  // Neither endpoint admits the interior covariance projection.
  for(int i = 0; i < 2; i++) {
    rad.F[0] = i;
    ghl_abort_if_error(
          ghl_m1_closure_private_eulerian_pressure(&g, &rad, i, c.P, &c.chi));
    CHECK(!ghl_m1_eulerian_minerbo_projection(
          &g, &v, &rad, &c, v.vU, 3, i, rad.F, &J, H));
  }
  const ghl_primitive_quantities rest = { .u0 = 1 };
  ghl_m1_comoving com;
  ghl_abort_if_error(ghl_m1_compute_comoving_moments(&p, &g, &rest, &rad, &c, &com));
  CHECK(com.J == 1 && com.HU[0] == 1);
  // A resolved trace offset forbids both beam substitution and trace repair.
  c.P[0][0] += 32 * DBL_EPSILON;
  // Respect the supplied tensor with either a stale or a matching flux factor.
  for(int i = 0; i < 2; ++i) {
    c.xi = i;
    ghl_abort_if_error(ghl_m1_compute_comoving_moments(&p, &g, &v, &rad, &c, &com));
    const double u = v.vU[0];
    CHECK(fabs(com.J - (SQR(1 - u) + 32 * DBL_EPSILON * u * u) / ((1 - u) * (1 + u)))
          < 1.e-18);
  }
  // Near streaming, the rounded Pxx loses the small difference that determines J.
  const ghl_primitive_quantities fast = { .vU = { sqrt(1. - 1.e-6) } };
  const ghl_m1_rad_state ray = { .E = 1., .F = { 1. - 0x1p-34, 9. * 0x1p-20 } };
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(&p, &g, &fast, &ray, &c));
  ghl_abort_if_error(ghl_m1_compute_comoving_moments(&p, &g, &fast, &ray, &c, &com));
  const double q = (1. - fast.vU[0]) * (1. + fast.vU[0]);
  CHECK(fabs(hypot(sqrt(q) * com.HU[0], com.HU[1]) / com.J - c.xi) < 1.e-12);

  g.gammaUU[0][0] = 4;
  rad.E = DBL_MAX;
  CHECK(!ghl_m1_eulerian_minerbo_projection(&g, &v, &rad, &c, v.vU, 3, 1, rad.F, &J, H));
}

static void counterflow_number_flux(void) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &params));
  const ghl_primitive_quantities fluid = { .u0 = 1.25, .vU = { 0.6 } };
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_state state
        = { .E = 0x1p400, .N = 0x1p600, .F = { -0x1p399, 0x1p-700, 0 } };
  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(&state);
  ghl_m1_closure closure;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &fluid, &rad, &closure));
  double flux[3], velocity[3];
  ghl_abort_if_error(ghl_m1_compute_neutrino_number_flux_from_closure(
        &params, &nu, &metric, &fluid, &state, &closure, flux, velocity));
  // For longitudinal h = Hx/J, Pxy/Fy = (v + b h)/(1 + v b h).
  // Fy/E underflows, but its dimensional contribution must survive.
  const double v = fluid.vU[0], h = -0.87146207809609174;
  const double b = (3. + h + 3. * h * h) / 5.;
  const double ratio = (v + b * h) / (1. + v * b * h);
  const double expected = (state.N / state.E) * state.F[1] * (1. - v * ratio)
                          / (1. - v * (state.F[0] / state.E));
  CHECK(fabs(flux[1] / expected - 1.0) < 16 * DBL_EPSILON);
  // A subnormal transverse velocity can contribute a normal number flux.
  ghl_primitive_quantities tilted = fluid;
  tilted.vU[1] = 0x1p-1060;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &tilted, &rad, &closure));
  ghl_abort_if_error(ghl_m1_compute_neutrino_number_flux_from_closure(
        &params, &nu, &metric, &tilted, &state, &closure, flux, velocity));
  const double transverse
        = state.F[1] - v * closure.P[1][0] - tilted.vU[1] * closure.P[1][1];
  const double reference
        = (state.N / state.E) * transverse / (1. - v * (state.F[0] / state.E));
  CHECK(fabs(flux[1] / reference - 1.) < 16 * DBL_EPSILON);

  // With E below one the transverse numerator can itself be subnormal.
  // Use the unscaled transverse momentum to check the large-N flux.
  tilted.vU[0] = .875;
  tilted.u0 = 1. / sqrt(1. - SQR(tilted.vU[0]));
  const double fy[] = { 0x1p-1040, .75 * DBL_MIN, DBL_MIN, 1.125 * DBL_MIN };
  for(size_t i = 0; i < sizeof fy / sizeof fy[0]; ++i) {
    const ghl_m1_neutrino_state faint
          = { .E = .9375, .N = 0x1p600, .F = { -.875, fy[i] } };
    const ghl_m1_rad_state moment = ghl_m1_neutrino_project_rad_state(&faint);
    ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
          &params, &metric, &tilted, &moment, &closure));
    ghl_abort_if_error(ghl_m1_compute_neutrino_number_flux_from_closure(
          &params, &nu, &metric, &tilted, &faint, &closure, flux, velocity));
    const long double numerator = fy[i] - (long double)tilted.vU[0] * closure.P[1][0]
                                  - (long double)tilted.vU[1] * closure.P[1][1];
    const long double denom = faint.E - (long double)tilted.vU[0] * faint.F[0]
                              - (long double)tilted.vU[1] * fy[i];
    const double expected_flux = faint.N * numerator / denom;
    CHECK(fabs(flux[1] - expected_flux) <= 4 * (faint.N * 0x1p-1074));
  }
  // For a pencil beam the number flux is N F^i/E, even when F^i/E underflows.
  ghl_m1_neutrino_state beam = state;
  beam.F[0] = -beam.E;
  const ghl_m1_rad_state pencil = ghl_m1_neutrino_project_rad_state(&beam);
  params.epsilon_c = 0.;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &fluid, &pencil, &closure));
  for(int empty = 0; empty < 2; ++empty) {
    beam.N = empty ? 0. : state.N;
    ghl_abort_if_error(ghl_m1_compute_neutrino_number_flux_from_closure(
          &params, &nu, &metric, &fluid, &beam, &closure, flux, velocity));
    CHECK(flux[0] == -beam.N && flux[1] == (beam.N / beam.E) * beam.F[1]);
  }
}

int main(void) {
  counterflow_number_flux();
  check_range_limits();
  check_supplied_pressure();
  streaming_limits();
  state_transport_opacity();
  species_stress_energy();
  pair_number_boundaries();
  if(failures) {
    return 1;
  }
  puts("M1 independent operation accuracy and transactional checks passed");
  return 0;
}
