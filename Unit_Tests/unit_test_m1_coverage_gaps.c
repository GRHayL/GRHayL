#include "ghl_m1.h"
#include "ghl_m1_transport.h"
#include "ghl_m1_stress_energy.h"
#include "ghl_m1_dense_solver.h"
#include "ghl_pair_inverse_width.h"
#include "ghl_pair_forward_blocking.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
#include "ghl_neutrino_rate_provider.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_nrpyleakage_kernel.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_pair_extinction.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include <math.h>
#include <float.h>
#include <fenv.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(x)                                      \
  do {                                                \
    if(!(x)) {                                        \
      fprintf(stderr, "line %d: %s\n", __LINE__, #x); \
      ++failures;                                     \
    }                                                 \
  } while(0)

static void check_degenerate_pair_range(void) {
#if !defined(NRPYL_PAIR_SCALED_FORCE_UNSUPPORTED) && !defined(__FAST_MATH__)        \
      && FLT_RADIX == 2 && LDBL_MANT_DIG > DBL_MANT_DIG && LDBL_MIN_10_EXP <= -4910 \
      && LDBL_MAX_10_EXP >= 4910
  const double eta[3] = { 500., 0., 0. };
  const int mask
        = ghl_neutrino_rate_channel_pair | ghl_neutrino_rate_channel_bremsstrahlung;
  ghl_m1_nrpyleakage_thermo_state thermo;
  ghl_m1_nrpyleakage_raw_rates raw, saved;
  /* At |mu_e/T| = 900, either the electron or positron moment is too
   * dilute to yield nonzero pair emissivities. Bremsstrahlung survives. */
  for(int sign = -1; sign <= 1; sign += 2) {
    const double mu = 45. * sign;
    ghl_abort_if_error(ghl_m1_nrpyleakage_build_thermo_state_from_eos_quantities(
          1.e-4, .5, .05, mu, mu, 0., mu, .5, .5, &thermo));
    ghl_abort_if_error(ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
          &thermo, eta, mask, &raw));
    for(int s = 0; s < ghl_m1_nrpyleakage_species_count; ++s) {
      CHECK(raw.species[s].eta_N_pair_cgs == 0.
            && raw.species[s].eta_E_pair_mev_cgs == 0.);
      CHECK(isfinite(raw.species[s].eta_N_brems_cgs)
            && raw.species[s].eta_N_brems_cgs > 0.);
    }
  }
  memcpy(&saved, &raw, sizeof raw);
  const int rounding = fegetround();
  const int changed_rounding = fesetround(FE_DOWNWARD);
  CHECK(changed_rounding == 0);
  if(changed_rounding == 0) {
    const ghl_error_codes_t error
          = ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
                &thermo, eta, mask, &raw);
    CHECK(fesetround(rounding) == 0);
    CHECK(error == ghl_error_m1_microphysics_failure
          && !memcmp(&raw, &saved, sizeof raw));
  }
  /* At mu_e/T = 800, neutrino blocking drives the pair emission to zero
   * while the conservative upper bound still admits a nonzero value. */
  ghl_abort_if_error(ghl_m1_nrpyleakage_build_thermo_state_from_eos_quantities(
        1.e-4, .5, .05, 40., 40., 0., 40., .5, .5, &thermo));
  CHECK(ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
              &thermo, eta, mask, &raw)
        == ghl_error_m1_microphysics_failure);
  CHECK(!memcmp(&raw, &saved, sizeof raw));
#endif
}

static void check_pair_blocking_underflow(void) {
  const int mask = ghl_neutrino_rate_channel_pair;
  ghl_m1_nrpyleakage_thermo_state thermo;
  ghl_abort_if_error(ghl_m1_nrpyleakage_build_thermo_state_from_eos_quantities(
        1.e-4, .5, 3., 0., 0., 0., 0., 0., 1., &thermo));
  double eta[3] = { 0. };
  ghl_m1_nrpyleakage_raw_rates raw, saved;
  ghl_abort_if_error(ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
        &thermo, eta, mask, &raw));
  memcpy(&saved, &raw, sizeof raw);
  for(int s = 0; s < 2; ++s) {
    /* The blocking factor underflows, but the rate prefactor can make
     * the emissivity representable. This kernel rejects present inputs
     * when its bound cannot certify rounding to zero. */
    eta[s] = 760.;
    memcpy(&raw, &saved, sizeof raw);
    CHECK(ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
                &thermo, eta, mask, &raw)
          == ghl_error_m1_microphysics_failure);
    CHECK(!memcmp(&raw, &saved, sizeof raw));
#if FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MIN_EXP == -1021 && DBL_MAX_EXP == 1024 \
      && !defined(__FAST_MATH__)
    /* At higher degeneracy, the electron-flavor pair rate rounds to zero.
     * Heavy-lepton emission is independent of either electron flavor. */
    eta[s] = 1500.;
    ghl_abort_if_error(ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
          &thermo, eta, mask, &raw));
    for(int electron = 0; electron < 2; ++electron) {
      CHECK(raw.species[electron].eta_N_pair_cgs == 0.);
      CHECK(raw.species[electron].eta_E_pair_mev_cgs == 0.);
    }
    const int heavy = ghl_m1_nrpyleakage_nux;
    CHECK(raw.species[heavy].eta_N_pair_cgs == saved.species[heavy].eta_N_pair_cgs);
    CHECK(raw.species[heavy].eta_E_pair_mev_cgs
          == saved.species[heavy].eta_E_pair_mev_cgs);
#endif
    eta[s] = 0.;
  }
}

static void check_orphan_provider_context(void) {
  /* Adapter data without an adapter is invalid in either HDF5 mode; context
   * validation precedes EOS lookup and must not publish a partial bundle. */
  ghl_neutrino_rate_provider_context provider
        = { .nu_x_multiplicity = 4, .equilibrium_recovery_rate = 1 };
  provider.medium_eos_adapter_context = &provider;
  const ghl_primitive_quantities prims = { .rho = 1, .temperature = 1, .Y_e = .5 };
  ghl_m1_neutrino_rates rates[3] = { { 0 } };
  ghl_m1_neutrino_rates before[3];
  memcpy(before, rates, sizeof(before));
  CHECK(ghl_neutrino_rate_provider_compute_cell(
              &provider, NULL, NULL, NULL, &prims, rates)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(rates, before, sizeof(rates)) == 0);
#ifdef GHL_DISABLE_HDF5
  provider.medium_eos_adapter_context = NULL;
  const double radiation[3] = { 0. };
  ghl_m1_neutrino_inelastic_coefficients coefficients[3] = { { .energy_source = -1. } };
  ghl_m1_neutrino_inelastic_coefficients saved[3];
  memcpy(saved, coefficients, sizeof saved);
  ghl_neutrino_rate_provider_diagnostics diagnostics = { 0 };
  CHECK(ghl_neutrino_rate_provider_initialize_default(&provider)
        == ghl_error_used_disabled_hdf5);
  CHECK(ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
              &provider, NULL, &diagnostics, NULL, &prims, radiation, radiation, rates,
              coefficients)
        == ghl_error_used_disabled_hdf5);
  CHECK(diagnostics.last_error == ghl_error_used_disabled_hdf5
        && !memcmp(rates, before, sizeof rates)
        && !memcmp(coefficients, saved, sizeof saved));
#endif
}

static void check_transport_opacity(void) {
  ghl_m1_neutrino_rates rates[3] = { 0 };
  for(int i = 0; i < 3; ++i) {
    rates[i].species = (ghl_m1_neutrino_species_t)i;
    rates[i].n_eq = i == 1 ? 2 : 1;
    rates[i].J_eq = i == 1 ? 8 : 3;
    rates[i].kappa_tr = .5 + .2 * i;
  }
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = .6;
  rates[1].eta_E_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] = .8;
  double partner[3] = { 4, 3, 9 }, out[3] = { -1, -2, -3 };
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates, partner, out) == ghl_success);
  CHECK(fabs(out[0] - .9) < 1.e-14 && fabs(out[1] - 1) < 1.e-14
        && fabs(out[2] - .9) < 1.e-14);
  const double sentinel[3] = { out[0], out[1], out[2] };
  rates[1].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = .8;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates, partner, out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(out, sentinel, sizeof(out)) == 0);
  rates[1].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 0.0;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(NULL, partner, out)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates, NULL, out)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates, partner, NULL)
        == ghl_error_m1_null_pointer);
  rates[2].kappa_tr = -1.0;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates, partner, out)
        == ghl_error_m1_microphysics_failure);
  rates[2].kappa_tr = 0.9;
  rates[1].species = ghl_m1_neutrino_nue;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates, partner, out)
        == ghl_error_m1_microphysics_failure);
  rates[1].species = ghl_m1_neutrino_anue;
  rates[2].species = ghl_m1_neutrino_nue;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates, partner, out)
        == ghl_error_m1_microphysics_failure);
  rates[2].species = ghl_m1_neutrino_nux;
  partner[0] = NAN;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates, partner, out) != ghl_success);
  partner[0] = 4;
  rates[2].kappa_tr = INFINITY;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates, partner, out)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(out, sentinel, sizeof(out)) == 0);
}

static void check_transport_from_closures(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims) {
  ghl_m1_neutrino_parameters nu[3] = { 0 };
  ghl_m1_neutrino_state state[3];
  ghl_m1_closure closure[3];
  ghl_m1_neutrino_rates rates[3];
  double result[3], from_states[3];
  for(int s = 0; s < 3; ++s) {
    nu[s].transported_spectrum = true;
    state[s] = (ghl_m1_neutrino_state){ .N = 1., .E = 2., .F = { .125 } };
    const ghl_m1_rad_state radiation = ghl_m1_neutrino_project_rad_state(&state[s]);
    ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
          params, metric, prims, &radiation, &closure[s]));
    rates[s] = (ghl_m1_neutrino_rates){ .species = (ghl_m1_neutrino_species_t)s,
                                        .lepton_weight = s == 0   ? 1.
                                                         : s == 1 ? -1.
                                                                  : 0.,
                                        .n_eq = 1.,
                                        .J_eq = 1.,
                                        .mean_energy = 1.,
                                        .kappa_s = s + 1.,
                                        .kappa_tr = s + 1. };
  }
  /* The scaled constituent reaches the smallest normal number exactly. */
  rates[0].kappa_tr = rates[0].kappa_s = DBL_MIN / 4.;
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        params, nu, metric, prims, state, rates, from_states));
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_closures(
        params, nu, metric, prims, state, closure, rates, result));
  CHECK(result[0] == DBL_MIN && result[1] == 8. && result[2] == 12.);
  CHECK(!memcmp(result, from_states, sizeof result));

  for(int missing = 0; missing < 8; ++missing) {
    CHECK(ghl_m1_compute_neutrino_transport_opacities_from_closures(
                missing == 0 ? NULL : params, missing == 1 ? NULL : nu,
                missing == 2 ? NULL : metric, missing == 3 ? NULL : prims,
                missing == 4 ? NULL : state, missing == 5 ? NULL : closure,
                missing == 6 ? NULL : rates, missing == 7 ? NULL : result)
          == ghl_error_m1_null_pointer);
  }
  rates[1].species = ghl_m1_neutrino_nue;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_closures(
              params, nu, metric, prims, state, closure, rates, result)
        == ghl_error_m1_microphysics_failure);
  rates[1].species = ghl_m1_neutrino_anue;
  state[1].N = -1.;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_closures(
              params, nu, metric, prims, state, closure, rates, result)
        == ghl_error_m1_invalid_state);
  state[1].N = 1.;

  /* Independent transported and pair contributions each fit on their own. */
  rates[0].kappa_s = rates[0].kappa_tr = DBL_MAX / 5.;
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = DBL_MAX / 2.;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_closures(
              params, nu, metric, prims, state, closure, rates, result)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(result, from_states, sizeof result));
  rates[0].kappa_s = rates[0].kappa_tr = DBL_MIN / 4.;
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 0.;

  rates[2].kappa_s = -1.;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_closures(
              params, nu, metric, prims, state, closure, rates, result)
        == ghl_error_m1_microphysics_failure);
  rates[2].kappa_s = 3.;
  state[1].N = 2.;
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = DBL_MAX;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_closures(
              params, nu, metric, prims, state, closure, rates, result)
        == ghl_error_m1_invalid_state);
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 0.;
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 1.;
  const double invalid_excess[] = { NAN, -1. };
  for(size_t i = 0; i < sizeof invalid_excess / sizeof invalid_excess[0]; ++i) {
    rates[0].annihilation_number_unblocking_excess = invalid_excess[i];
    CHECK(ghl_m1_compute_neutrino_transport_opacities_from_closures(
                params, nu, metric, prims, state, closure, rates, result)
          == ghl_error_m1_invalid_state);
  }
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 0.;
  rates[0].annihilation_number_unblocking_excess = 0.;
  nu[2].transported_spectrum = false;
  state[2].N = 0.;
  rates[2].inelastic_scattering = true;
  rates[2].spectral
        = (ghl_m1_neutrino_spectral_data){ .available = true, .temperature_MeV = 3. };
  /* Scattering at nonzero energy with no particles is undefined. */
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_closures(
              params, nu, metric, prims, state, closure, rates, result)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(result, from_states, sizeof result));
}

static void check_pair_transport_width(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims) {
  ghl_m1_neutrino_parameters nu[3] = { 0 };
  ghl_m1_neutrino_state state[3];
  ghl_m1_neutrino_rates rates[3];
  for(int s = 0; s < 3; ++s) {
    state[s] = (ghl_m1_neutrino_state){ .E = 2., .N = 1. };
    rates[s] = (ghl_m1_neutrino_rates){ .species = (ghl_m1_neutrino_species_t)s,
                                        .lepton_weight = s == 0   ? 1.
                                                         : s == 1 ? -1.
                                                                  : 0.,
                                        .n_eq = 1.,
                                        .J_eq = 1.,
                                        .mean_energy = 1. };
  }
  const int s = ghl_m1_neutrino_anue;
  rates[s].annihilation_unblocked_energy_ratio = 3.;
  rates[s].annihilation_equilibrium_width = 1.;
  double opacity[3] = { -1., -1., -1. };
  /* Both mean energies double, so their ratios contribute 4 and the width
   * correction contributes 2 * width. The second width factor overflows
   * by itself, but the product with its reciprocal emissivity is finite. */
  const double width[] = { 1., 0x1p1023 };
  for(int i = 0; i < 2; ++i) {
    nu[s].pair_spectral_width = width[i];
    rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 1. / width[i];
    ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
          params, nu, metric, prims, state, rates, opacity));
    CHECK(opacity[0] == 0. && opacity[s] == 8. && opacity[2] == 0.);
  }
  const struct {
    double width, equilibrium_width, max_occupation;
  } invalid[] = { { NAN, 1., 0. }, { .5, 1., 0. },  { 1., NAN, 0. },
                  { 1., .5, 0. },  { 1., 1., -1. }, { 1., 1., 2. } };
  const double sentinel[3] = { -1., -2., -3. };
  memcpy(opacity, sentinel, sizeof opacity);
  /* With unit emissivity the final extinction itself exceeds binary64. */
  rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 1.;
  CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
              params, nu, metric, prims, state, rates, opacity)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(opacity, sentinel, sizeof opacity));
  for(size_t i = 0; i < sizeof invalid / sizeof invalid[0]; ++i) {
    nu[s].pair_spectral_width = invalid[i].width;
    rates[s].annihilation_equilibrium_width = invalid[i].equilibrium_width;
    nu[s].pair_max_occupation = invalid[i].max_occupation;
    CHECK(ghl_m1_compute_neutrino_transport_opacities_from_states(
                params, nu, metric, prims, state, rates, opacity)
          == ghl_error_m1_invalid_state);
    CHECK(!memcmp(opacity, sentinel, sizeof opacity));
  }

  /* Zero antineutrino number uses the equilibrium mean in the
   * dilation. Its width is ignored and its opacity uses the nonzero
   * electron-neutrino target density. */
  state[s].N = 0.;
  nu[s].pair_max_occupation = 0.;
  nu[s].pair_spectral_width = 2.;
  rates[s].annihilation_equilibrium_width = 0.;
  rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 1.;
  rates[ghl_m1_neutrino_nue].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 1.;
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        params, nu, metric, prims, state, rates, opacity));
  CHECK(opacity[0] == 0. && opacity[s] == 2. && opacity[2] == 0.);

  /* Scale the two mean energies together until the sum overflows.
   * Their relative dilation and the residual extinction remain 4 and 8. */
  nu[s].pair_spectral_width = rates[s].annihilation_equilibrium_width = 1.;
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 0.;
  for(int exponent = 1022; exponent <= 1023; ++exponent) {
    for(int electron = 0; electron < 2; ++electron) {
      state[electron].N = rates[electron].n_eq = 0x1p-100;
      rates[electron].mean_energy = scalbn(1., exponent);
      rates[electron].J_eq = scalbn(1., exponent - 100);
      state[electron].E = 2. * rates[electron].J_eq;
    }
    rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = rates[s].J_eq;
    ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
          params, nu, metric, prims, state, rates, opacity));
    CHECK(opacity[0] == 0. && opacity[s] == 8. && opacity[2] == 0.);
  }
}

static void check_pair_extinction_range(void) {
  const ghl_m1_pair_weight scaled_unit = { .scaled = { .mantissa = .5, .exponent = 1 } };
  ghl_m1_neutrino_rates rates = { .J_eq = 1. };
  double scaled_extinction = -1.;
  const double invalid_emissivity[] = { -1., NAN };
  for(size_t i = 0; i < sizeof invalid_emissivity / sizeof invalid_emissivity[0]; ++i) {
    rates.eta_E_pair[ghl_m1_neutrino_pair_process_pair] = invalid_emissivity[i];
    CHECK(ghl_m1_pair_energy_extinction_with_dilation(
                &rates, 1., 1., &scaled_unit, &scaled_extinction)
          == ghl_error_m1_invalid_state);
    CHECK(scaled_extinction == -1.);
  }

  const double smallest = nextafter(0.0, 1.0);
  rates.eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 1.0;
  const double invalid_equilibrium[] = { 0.0, -1.0, INFINITY };
  for(size_t i = 0; i < sizeof invalid_equilibrium / sizeof invalid_equilibrium[0];
      ++i) {
    rates.J_eq = invalid_equilibrium[i];
    CHECK(ghl_m1_pair_energy_extinction_with_dilation(
                &rates, 1.0, 1.0, &scaled_unit, &scaled_extinction)
          == ghl_error_m1_invalid_state);
    rates.J_eq = 1.0;
    CHECK(ghl_m1_pair_energy_extinction_with_dilation(
                &rates, 1.0, invalid_equilibrium[i], &scaled_unit, &scaled_extinction)
          == ghl_error_m1_invalid_state);
    CHECK(scaled_extinction == -1.0);
  }
  rates.J_eq = smallest;
  CHECK(ghl_m1_pair_energy_extinction_with_dilation(
              &rates, 1.0, 1.0, &scaled_unit, &scaled_extinction)
        == ghl_error_m1_invalid_state);
  CHECK(scaled_extinction == -1.0);
  CHECK(ghl_m1_pair_energy_extinction_with_dilation(
              &rates, smallest, 1.0, &scaled_unit, &scaled_extinction)
        == ghl_success);
  CHECK(scaled_extinction == 1.0);

  const struct {
    double emissivity, energy_eq, partner_number, partner_eq, expected;
  } cases[] = {
    { 0.0, 1.0, 1.0, 1.0, 0.0 },
    { 1.0, 1.0, 0.0, 1.0, 0.0 },
    { 3.0, 2.0, 4.0, 8.0, 0.75 },
    /* A quotient rounded to zero and two distinct subnormal intermediates. */
    { smallest, 2.0, 2.0, 1.0, smallest },
    { DBL_MIN, 2.0, 4.0, 1.0, 2.0 * DBL_MIN },
    { 1.0, 1.0, smallest, smallest, 1.0 },
    /* The first division overflows although the full ratio is finite. */
    { DBL_MAX, 0.5, 0.5, 2.0, 0.5 * DBL_MAX },
  };
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    double extinction = -1.0;
    CHECK(ghl_m1_pair_extinction_arithmetic(
                cases[i].emissivity, cases[i].energy_eq, cases[i].partner_number,
                cases[i].partner_eq, &extinction)
          == ghl_success);
    CHECK(extinction == cases[i].expected);
  }
  double extinction = -1.0;
  CHECK(ghl_m1_pair_extinction_arithmetic(DBL_MAX, 1.0, 2.0, 1.0, &extinction)
        == ghl_error_m1_invalid_state);
  CHECK(extinction == -1.0);
  CHECK(ghl_m1_pair_extinction_arithmetic(smallest, 2.0, 1.0, 1.0, &extinction)
        == ghl_error_m1_invalid_state);
  CHECK(extinction == -1.0);
}

/* Width corrections depend on spectral means. Scaling each species' two
 * energies by the same power of two preserves the correction even when
 * the sum of energies or the individual mean energies exceed DBL_MAX. */
static void check_pair_width_scaling(void) {
  const double equilibrium[2] = { 1., 1. };
  const double equilibrium_large[2] = { 0x1.8p1020, 0x1.8p1020 };
  const double density_small[2] = { 0x1p-64, 0x1p-64 };
  const double shapes[][2] = { { 0.25, 0.25 }, { 1., 1. }, { 1.5, 1.5 }, { 4., 8. } };
  const double unblocked[] = { 0., 1., 2., INFINITY };
  for(size_t i = 0; i < sizeof shapes / sizeof shapes[0]; ++i) {
    const double large[]
          = { shapes[i][0] * equilibrium_large[0], shapes[i][1] * equilibrium_large[1] };
    for(size_t j = 0; j < sizeof unblocked / sizeof unblocked[0]; ++j) {
      const ghl_scaled_positive ordinary = ghl_pair_inverse_width_scaled(
            3., 2., unblocked[j], shapes[i], equilibrium, equilibrium, equilibrium);
      const ghl_scaled_positive extreme = ghl_pair_inverse_width_scaled(
            3., 2., unblocked[j], large, density_small, equilibrium_large,
            density_small);
      CHECK(ordinary.mantissa == extreme.mantissa
            && ordinary.exponent == extreme.exponent);
      const double factor = scalbn(ordinary.mantissa, ordinary.exponent);
      if(unblocked[j] <= 1. || shapes[i][0] <= 1.) {
        CHECK(factor == 1.5);
      }
      else {
        CHECK(isfinite(factor) && factor > 1.5);
      }
    }
  }

  /* With no particles, the corresponding mean defaults to its LTE value. */
  for(int absent = 0; absent < 2; ++absent) {
    double n[] = { 1., 1. }, J[] = { 1., 1. };
    n[absent] = J[absent] = 0.;
    const ghl_scaled_positive at_lte
          = ghl_pair_inverse_width_scaled(3., 2., 2., J, n, equilibrium, equilibrium);
    CHECK(scalbn(at_lte.mantissa, at_lte.exponent) == 1.5);
  }
}

static void check_pair_blocking_limits(void) {
  const ghl_pair_forward_leg vacant = ghl_pair_forward_vacancy(0., 0.5, 0.25);
  CHECK(vacant.gain == 1. && !vacant.limited && !vacant.kink);
  CHECK(ghl_pair_prepare_inverse_material(1.0, 10.0, 0.0, 0.0).unblocked_number == 0.0);
  const ghl_pair_inverse_material large_ratio
        = ghl_pair_prepare_inverse_material(1.0, 0.0, DBL_MAX, DBL_MIN);
  CHECK(large_ratio.unblocked_number == DBL_MAX
        && large_ratio.degenerate_fraction == 1.0);

  /* The same positive mean-product weight can enter in either form.
   * Both forms give the same result below, at, and above unity. */
  const ghl_m1_neutrino_parameters nu[2] = { 0 };
  const ghl_m1_neutrino_current current[2] = { 0 };
  ghl_m1_neutrino_rates rates[2] = { 0 };
  rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_pair] = 1.;
  rates[0].annihilation_number_unblocking_excess = 2.;
  rates[0].annihilation_number_blocking_scale = 1.;
  const double inputs[] = { 0.5, 1., 2. };
  for(size_t i = 0; i < sizeof inputs / sizeof inputs[0]; ++i) {
    ghl_m1_pair_weight normal = { .normal = inputs[i] };
    ghl_m1_pair_weight scaled = { .scaled = ghl_scaled_positive_from_double(inputs[i]) };
    ghl_m1_pair_unblock_number(nu, current, rates, &normal);
    ghl_m1_pair_unblock_number(nu, current, rates, &scaled);
    const ghl_scaled_positive result = ghl_m1_pair_weight_scaled(&scaled);
    CHECK(scalbn(result.mantissa, result.exponent) == normal.normal);
    CHECK(normal.normal == (inputs[i] <= 1. ? inputs[i] : 3.));
  }

  /* An overflowed normal product must remain usable once multiplied by
   * a small rate later. Here the hard fraction rounds to one exactly. */
  ghl_m1_pair_weight extreme = { .normal = 0x1p1023 };
  rates[0].annihilation_number_unblocking_excess = 3.;
  ghl_m1_pair_unblock_number(nu, current, rates, &extreme);
  CHECK(extreme.normal == 0. && extreme.scaled.mantissa == 0.5
        && extreme.scaled.exponent == 1026);
}

/* The cold and threshold limits involve an independently normalized inverse
 * reaction even when every forward emissivity has rounded to zero. */
static void check_pair_fermi_surface(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims) {
  ghl_nrpyleakage_pair_coefficients c
        = { .n_eq = { 1., 1. },
            .J_eq = { 1., 1. },
            .annihilation_equilibrium_width = { 1.3, 1.3 },
            .annihilation_number_blocking_scale = 100.,
            .inverse_annihilation = { .unblocked_number = 1.,
                                      .mu_e = 2000.,
                                      .temperature = .01,
                                      .degenerate_fraction = 1. } };
  ghl_nrpyleakage_pair_radiation rad
        = { .n = { .125, .125 }, .J = { .25, .25 }, .spectral_width = { 1., 1. } };
  const ghl_neutrino_opacities base = { 0 };
  ghl_neutrino_opacities opacity;
  ghl_nrpyleakage_pair_sources src;
  CHECK(NRPyLeakage_compute_pair_sources(&c, &rad, &base, &src, &opacity)
        == ghl_success);
  CHECK(src.number_source == 0. && src.energy_source[0] == 0.
        && src.energy_source[1] == 0.);

  /* With a vanishing Fermi energy the inverse vacancy of both narrow
   * spectra is unity. P=4 gives the LTE interpolation weight 27/32. */
  c.inverse_annihilation = ghl_pair_prepare_inverse_material(DBL_MIN, 0., 1., 0.);
  CHECK(NRPyLeakage_compute_pair_sources(&c, &rad, &base, &src, &opacity)
        == ghl_success);
  CHECK(src.number_source == -(27. / 32.) * .25 * .25);
  CHECK(src.energy_source[0] == 2. * src.number_source
        && src.energy_source[1] == src.energy_source[0]);

  /* With no forward emission the paired BE number solve obeys
   * N_new + dt*A*N_new^2 = N_old. The energy solve uses the new partner
   * density. Face extinction uses the density at the supplied state. */
  ghl_m1_neutrino_parameters nu[3] = { 0 };
  ghl_m1_neutrino_rates rates[3] = { 0 };
  ghl_m1_neutrino_state state[3], updated[2];
  for(int s = 0; s < 3; ++s) {
    rates[s].species = (ghl_m1_neutrino_species_t)s;
    rates[s].n_eq = rates[s].J_eq = rates[s].mean_energy = 1.;
    state[s] = (ghl_m1_neutrino_state){ .N = .125, .E = .25 };
    if(s < 2) {
      rates[s].lepton_weight = s == 0 ? 1. : -1.;
      rates[s].annihilation_equilibrium_width = 1.3;
      rates[s].inverse_annihilation = c.inverse_annihilation;
      nu[s].pair_spectral_width = 1.;
    }
  }
  rates[0].annihilation_number_blocking_scale = c.annihilation_number_blocking_scale;
  const double dt = .125, absorption = 4. * (27. / 32.);
  double face[3];
  ghl_abort_if_error(ghl_m1_compute_neutrino_transport_opacities_from_states(
        params, nu, metric, prims, state, rates, face));
  CHECK(face[0] == absorption * state[0].N && face[1] == face[0] && face[2] == 0.);
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { 0 };
  ghl_abort_if_error(ghl_m1_solve_neutrino_pair_source_update(
        params, nu, metric, prims, rates, state, state, dt, 1., updated, exchange,
        diagnostics, nd));
  const double expected_n
        = 2. * state[0].N / (1. + sqrt(1. + 4. * dt * absorption * state[0].N));
  const double expected_e = state[0].E / (1. + dt * absorption * expected_n);
  for(int s = 0; s < 2; ++s) {
    CHECK(fabs(updated[s].N - expected_n) < 8. * DBL_EPSILON * expected_n);
    CHECK(fabs(updated[s].E - expected_e) < 8. * DBL_EPSILON * expected_e);
  }

  /* In the transition both limiting kernels contribute to the extinction. */
  c.eta_N[0] = .1;
  c.eta_E[0][0] = c.eta_E[1][0] = .2;
  c.inverse_annihilation = ghl_pair_prepare_inverse_material(1., 4.5, 1., .1);
  const double fraction = c.inverse_annihilation.degenerate_fraction;
  CHECK(fraction > 0. && fraction < 1.);
  double k[3];
  const double weights[3] = { 0., 1., fraction };
  for(int j = 0; j < 3; ++j) {
    c.inverse_annihilation.degenerate_fraction = weights[j];
    CHECK(NRPyLeakage_compute_pair_sources(&c, &rad, &base, &src, &opacity)
          == ghl_success);
    k[j] = src.extinction[0];
  }
  CHECK(fabs(k[2] - ((1. - fraction) * k[0] + fraction * k[1]))
        <= 4 * DBL_EPSILON * k[2]);
  rad.spectral_width[0] = .5;
  CHECK(NRPyLeakage_compute_pair_sources(&c, &rad, &base, &src, &opacity)
        == ghl_error_nrpyleakage_pair_invalid);
  rad.spectral_width[0] = 1.;
  c.inverse_annihilation.mu_e = NAN;
  CHECK(NRPyLeakage_compute_pair_sources(&c, &rad, &base, &src, &opacity)
        == ghl_error_nrpyleakage_pair_invalid);
}

static void check_inverse_number_bound_range(void) {
  const double empty_n[2] = { 1., 0. }, empty_J[2] = { 1., 0. };
  const double peak[2] = { .125, .125 };
  const ghl_pair_inverse_bound empty
        = ghl_pair_inverse_number_bound(1., empty_n, empty_J, peak, .5, 0.);
  CHECK(empty.factor == 1. && !empty.limited && !empty.kink);

  ghl_m1_neutrino_rates rates[2] = { 0 };
  rates[1].eta_N_pair[ghl_m1_neutrino_pair_process_pair] = 1.;
  bool active = false;
  CHECK(ghl_m1_check_pair_annihilation(rates, &active) == ghl_success && active);

  /* Values isolate range loss in the scale, common factor, and either
   * leg's cube-root argument or weight. The last row saturates the bound. */
  const struct {
    double scale, n[2], J[2], peak[2], expected;
  } cases[] = {
    { 0x1p-300, { 1., 1. }, { 1., 1. }, { .125, .125 }, 1.5 },
    { 1., { 1., 1. }, { 0x1p511, 0x1p512 }, { .125, .125 }, 1.5 },
    { 1., { 1., 1. }, { 1., 1. }, { .125, 0x1p-600 }, 1.125 },
    { 1., { 1., 1. }, { 1., 1. }, { 0x1p-600, .125 }, 1.125 },
    { 1., { 0x1p-400, 1. }, { 0x1p400, 0x1p400 }, { .125, .125 }, 1.5 },
    { 1., { 1., 0x1p-400 }, { 0x1p400, 0x1p400 }, { .125, .125 }, 1.5 },
    { 0x1p300, { 1., 1. }, { 1., 1. }, { .125, .125 }, 1. },
  };
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    const ghl_pair_inverse_bound bound = ghl_pair_inverse_number_bound(
          cases[i].scale, cases[i].n, cases[i].J, cases[i].peak, .5, 0.);
    CHECK(fabs(bound.factor - cases[i].expected) <= DBL_EPSILON);
  }
}

#ifndef GHL_DISABLE_HDF5
static void check_pair_material_without_number_unblocking(void) {
  ghl_m1_neutrino_rates rates[3];
  double mismatch[3];
  bool valid[3];
  CHECK(ghl_m1_neutrino_rate_backend_assemble(
              ghl_neutrino_rate_channel_pair, 4., 1.e-5, 2., .1, 4., -2., 1., 5., .7, .2,
              rates, mismatch, valid)
        == ghl_success);
  CHECK(rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_pair] > 0.
        && rates[0].annihilation_number_unblocking_excess == 0.
        && rates[0].annihilation_number_blocking_scale == 0.);
}
#endif

static void check_spectral_rate_metadata(void) {
  ghl_m1_neutrino_rates rates
        = { .species = ghl_m1_neutrino_nue,
            .lepton_weight = 1.0,
            .n_eq = 1.0,
            .J_eq = 1.0,
            .mean_energy = 1.0,
            .spectral = { .available = true, .temperature_MeV = 1.0, .sign = 1 } };
  ghl_m1_neutrino_spectral_data *const spectral = &rates.spectral;
  ghl_m1_neutrino_diagnostics diagnostics = { 0 };
  CHECK(ghl_m1_validate_neutrino_rates(&rates, &diagnostics) == ghl_success);
  CHECK(diagnostics.provider_validation_failures == 0);

  /* Each metadata field is validated independently before any spectral use. */
  double *const finite_fields[]
        = { &spectral->temperature_MeV,    &spectral->mu_e_MeV,
            &spectral->reaction_shift_MeV, &spectral->eta,
            &spectral->target_absorption,  &spectral->target_emission };
  double *const nonnegative_fields[]
        = { &spectral->target_absorption, &spectral->target_emission };
  for(size_t i = 0; i < sizeof finite_fields / sizeof finite_fields[0]; ++i) {
    const double saved = *finite_fields[i];
    *finite_fields[i] = NAN;
    CHECK(ghl_m1_validate_neutrino_rates(&rates, &diagnostics)
          == ghl_error_m1_microphysics_failure);
    *finite_fields[i] = saved;
  }
  for(size_t i = 0; i < sizeof nonnegative_fields / sizeof nonnegative_fields[0]; ++i) {
    *nonnegative_fields[i] = -1.0;
    CHECK(ghl_m1_validate_neutrino_rates(&rates, &diagnostics)
          == ghl_error_m1_microphysics_failure);
    *nonnegative_fields[i] = 0.0;
  }
  spectral->temperature_MeV = 0.0;
  CHECK(ghl_m1_validate_neutrino_rates(&rates, &diagnostics)
        == ghl_error_m1_microphysics_failure);
  spectral->temperature_MeV = 1.0;
  spectral->sign = -1;
  CHECK(ghl_m1_validate_neutrino_rates(&rates, &diagnostics)
        == ghl_error_m1_microphysics_failure);
  spectral->sign = 1;
  CHECK(ghl_m1_validate_neutrino_rates(&rates, &diagnostics) == ghl_success);

  rates.species = ghl_m1_neutrino_nux;
  rates.lepton_weight = 0.0;
  spectral->sign = 0;
  spectral->target_absorption = 1.0;
  CHECK(ghl_m1_validate_neutrino_rates(&rates, NULL)
        == ghl_error_m1_microphysics_failure);
  spectral->target_absorption = 0.0;
  spectral->target_emission = 1.0;
  CHECK(ghl_m1_validate_neutrino_rates(&rates, NULL)
        == ghl_error_m1_microphysics_failure);
  spectral->target_emission = 0.0;
  CHECK(ghl_m1_validate_neutrino_rates(&rates, &diagnostics) == ghl_success);
  CHECK(diagnostics.provider_validation_failures
        == sizeof finite_fields / sizeof finite_fields[0]
                 + sizeof nonnegative_fields / sizeof nonnegative_fields[0] + 2);
}

static void check_moment_interfaces(
      const ghl_m1_parameters *params,
      const ghl_m1_neutrino_parameters *nu,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_state *state) {
  ghl_m1_closure closure;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_closure(params, metric, prims, state, &closure));
  double derived, cached = -1.0;
  ghl_abort_if_error(ghl_m1_compute_neutrino_comoving_number_density(
        params, nu, metric, prims, state, &derived));
  CHECK(ghl_m1_compute_neutrino_comoving_number_density_from_closure(
              params, nu, metric, prims, state, &closure, &cached)
        == ghl_success);
  CHECK(cached == derived);
  CHECK(ghl_m1_compute_neutrino_comoving_number_density_from_closure(
              params, nu, metric, prims, state, &closure, NULL)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_compute_neutrino_comoving_number_density_from_closure(
              params, nu, metric, prims, state, NULL, &cached)
        == ghl_error_m1_null_pointer);
  CHECK(cached == derived);

  double con[3], cov[3], W;
  CHECK(ghl_m1_compute_eulerian_velocity(metric, prims, con, cov, &W) == ghl_success);
  CHECK(W == prims->u0 && !memcmp(con, cov, sizeof con));
  CHECK(ghl_m1_compute_eulerian_velocity(metric, prims, con, NULL, &W) == ghl_success);
  for(int missing = 0; missing < 4; ++missing) {
    CHECK(ghl_m1_compute_eulerian_velocity(
                missing == 0 ? NULL : metric, missing == 1 ? NULL : prims,
                missing == 2 ? NULL : con, cov, missing == 3 ? NULL : &W)
          == ghl_error_m1_null_pointer);
  }
  const ghl_m1_rad_state radiation = ghl_m1_neutrino_project_rad_state(state);
  CHECK(ghl_m1_validate_realizability(params, metric, &radiation, 1.0) == ghl_success);
  CHECK(ghl_m1_validate_realizability(NULL, metric, &radiation, 1.0)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_validate_realizability(params, NULL, &radiation, 1.0)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_validate_realizability(params, metric, NULL, 1.0)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_validate_realizability(params, metric, &radiation, NAN)
        == ghl_error_m1_invalid_state);
  CHECK(ghl_m1_validate_realizability(params, metric, &radiation, -1.0)
        == ghl_error_m1_invalid_state);

  double ratio;
  CHECK(ghl_m1_finish_scaled_norm_ratio(DBL_MAX, 0.25, 0.5, 0.5, &ratio) == ghl_success);
  CHECK(ratio == 0.5 * DBL_MAX);

  const double invalid_norms[][3]
        = { { INFINITY, 1.0, 1.0 }, { -DBL_MAX, 1.0, 0.5 }, { 0.0, 1.0, 1.0 },
            { 1.0, NAN, 1.0 },      { 1.0, -1.0, 1.0 },     { 1.0, 1.0, 0.0 },
            { 1.0, 1.0, NAN } };
  for(size_t i = 0; i < sizeof invalid_norms / sizeof invalid_norms[0]; ++i) {
    ratio = -1.0;
    CHECK(ghl_m1_finish_scaled_norm_ratio(
                invalid_norms[i][0], invalid_norms[i][1], invalid_norms[i][2], 1.0,
                &ratio)
                == ghl_error_m1_invalid_state
          && ratio == -1.0);
  }
  /* E^2 fits at this energy, but counterstreaming radiation boosts the
   * comoving moment enough to overflow J^2. The restarted closure must
   * reproduce the same root and normalized pressure as the unit state. */
  const ghl_primitive_quantities moving = { .u0 = 1.25, .vU = { 0.6, 0., 0. } };
  const double boost_energy = 0.9 * sqrt(DBL_MAX);
  const ghl_m1_rad_state unit_beam = { .E = 1., .F = { -0.5, 0., 0. } };
  const ghl_m1_rad_state large_beam
        = { .E = boost_energy, .F = { -0.5 * boost_energy, 0., 0. } };
  ghl_m1_closure ordinary_beam, boosted_beam;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        params, metric, &moving, &unit_beam, &ordinary_beam));
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        params, metric, &moving, &large_beam, &boosted_beam));
  CHECK(ordinary_beam.solve_status == ghl_m1_closure_solve_converged);
  CHECK(boosted_beam.solve_status == ordinary_beam.solve_status);
  CHECK(fabs(boosted_beam.xi - ordinary_beam.xi) < 128. * DBL_EPSILON);
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      CHECK(fabs(boosted_beam.P[i][j] / boost_energy - ordinary_beam.P[i][j])
            < 128. * DBL_EPSILON);
    }
  }

  /* A tiny transverse flux makes the thin pressure dyad subnormal.
   * Its two symmetric components must agree after rescaling. */
  ghl_m1_rad_state tail = { .E = 1.0, .F = { 0.4, 1.e-161, 1.e-161 } };
  ghl_m1_closure_decomposition_diagnostic unit;
  ghl_abort_if_error(ghl_m1_compute_closure_decomposition_diagnostic(
        params, metric, prims, &tail, &unit));
  CHECK(unit.Pthin_DD[1][2] == unit.Pthin_DD[2][1] && unit.Pthin_DD[1][2] > 0.0);

  /* The three diagonal terms can overflow when summed before division.
   * Check the trace per unit E against the scale-equivalent unit state. */
  ghl_m1_rad_state extreme = { .E = DBL_MAX, .F = { 0.4 * DBL_MAX, 0., 0. } };
  ghl_m1_closure_decomposition_diagnostic large;
  const ghl_error_codes_t trace_status = ghl_m1_compute_closure_decomposition_diagnostic(
        params, metric, prims, &extreme, &large);
  if(trace_status == ghl_success) {
    CHECK(isfinite(large.Pthick_trace_over_3));
    CHECK(fabs(large.Pthick_trace_over_3 / extreme.E - unit.Pthick_trace_over_3)
          < 8.0 * DBL_EPSILON);
  }
  else {
    CHECK(LDBL_MAX_EXP == DBL_MAX_EXP && trace_status == ghl_error_m1_invalid_state);
  }

  ghl_m1_neutrino_state species[3] = { *state, *state, *state };
  ghl_stress_energy result, before;
  ghl_abort_if_error(ghl_m1_compute_neutrino_species_tmunu_lowered(
        params, metric, prims, species, &result));
  memcpy(&before, &result, sizeof before);
  for(int missing = 0; missing < 5; ++missing) {
    CHECK(ghl_m1_compute_neutrino_species_stress_energy(
                missing == 0 ? NULL : params, missing == 1 ? NULL : metric,
                missing == 2 ? NULL : prims, missing == 3 ? NULL : state,
                missing == 4 ? NULL : &result)
          == ghl_error_m1_null_pointer);
    CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
                missing == 0 ? NULL : params, missing == 1 ? NULL : metric,
                missing == 2 ? NULL : prims, missing == 3 ? NULL : species,
                missing == 4 ? NULL : &result)
          == ghl_error_m1_null_pointer);
    CHECK(ghl_m1_compute_stress_energy_covariant(
                missing == 0 ? NULL : params, missing == 1 ? NULL : metric,
                missing == 2 ? NULL : &radiation, missing == 3 ? NULL : &closure,
                missing == 4 ? NULL : &result)
          == ghl_error_m1_null_pointer);
  }
  const double lapse[] = { NAN, -1.0, DBL_MAX };
  for(size_t i = 0; i < sizeof lapse / sizeof lapse[0]; ++i) {
    ghl_metric_quantities invalid = *metric;
    invalid.lapse = lapse[i];
    CHECK(ghl_m1_compute_stress_energy_covariant(
                params, &invalid, &radiation, &closure, &result)
          == ghl_error_m1_invalid_metric);
  }
  CHECK(!memcmp(&result, &before, sizeof result));
  species[2].E = -1.0;
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              params, metric, prims, species, &result)
        != ghl_success);
  CHECK(!memcmp(&result, &before, sizeof result));
  species[2] = *state;
  /* The closure admits a 128-epsilon cone tolerance, the tensor admits 64.
   * Failure while lowering the third species must preserve the complete sum. */
  species[2].E = 1.0;
  species[2].F[0] = sqrt(1.0 - params->epsilon_c) * (1.0 + 96.0 * DBL_EPSILON);
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_closure(params, metric, prims, &species[2], &closure));
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              params, metric, prims, species, &result)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(&result, &before, sizeof result));
  CHECK(ghl_m1_compute_neutrino_species_stress_energy(
              params, metric, prims, &species[2], &result)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(&result, &before, sizeof result));
  for(int k = 0; k < 3; ++k) {
    /* Zero energy skips a species only if every component of F is zero. */
    species[2] = (ghl_m1_neutrino_state){ 0 };
    species[2].F[k] = 1.;
    CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
                params, metric, prims, species, &result)
          == ghl_error_m1_invalid_state);
    CHECK(ghl_m1_compute_neutrino_species_stress_energy(
                params, metric, prims, &species[2], &result)
          == ghl_error_m1_invalid_state);
    ghl_primitive_quantities bad = *prims;
    bad.BU[k] = NAN;
    CHECK(ghl_m1_compute_neutrino_species_stress_energy(
                params, metric, &bad, state, &result)
          == ghl_error_m1_invalid_state);
    bad = *prims;
    bad.vU[k] = INFINITY;
    CHECK(ghl_m1_compute_neutrino_species_stress_energy(
                params, metric, &bad, state, &result)
          == ghl_error_m1_invalid_state);
    CHECK(!memcmp(&result, &before, sizeof result));
  }

  /* Each tensor fits on its own while the sum of three energies overflows. */
  for(int s = 0; s < 3; ++s) {
    species[s] = (ghl_m1_neutrino_state){ .E = DBL_MAX / 2. };
  }
  ghl_stress_energy one;
  ghl_abort_if_error(ghl_m1_compute_neutrino_species_stress_energy(
        params, metric, prims, species, &one));
  CHECK(one.T4[0][0] == species[0].E);
  CHECK(ghl_m1_compute_neutrino_species_tmunu_lowered(
              params, metric, prims, species, &result)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(&result, &before, sizeof result));

  /* R_00 gains two powers of lapse when lowered at zero shift. */
  ghl_metric_quantities stretched_time;
  ghl_initialize_metric(2., 0., 0., 0., 1., 0., 0., 1., 0., 1., &stretched_time);
  const ghl_m1_rad_state isotropic = ghl_m1_neutrino_project_rad_state(species);
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_closure(params, metric, prims, species, &closure));
  CHECK(ghl_m1_compute_stress_energy_covariant(
              params, &stretched_time, &isotropic, &closure, &result)
        == ghl_error_m1_invalid_state);
  CHECK(!memcmp(&result, &before, sizeof result));
}

int main(void) {
  check_degenerate_pair_range();
  check_pair_blocking_underflow();
  check_orphan_provider_context();
  check_transport_opacity();
  check_pair_extinction_range();
  check_pair_width_scaling();
  check_pair_blocking_limits();
  check_inverse_number_bound_range();
#ifndef GHL_DISABLE_HDF5
  check_pair_material_without_number_unblocking();
#endif
  check_spectral_rate_metadata();
  ghl_m1_parameters m1;
  (void)ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-8, 1.e-10, 40, 1.e-10, &m1);
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_primitive_quantities prims = { 0 };
  prims.u0 = 1;
  ghl_m1_neutrino_state state = { .N = 1, .E = 3 };
  ghl_m1_neutrino_parameters nu = { .transported_spectrum = true,
                                    .N_floor = 1.e-12,
                                    .J_floor = 1.e-14,
                                    .Gamma_N_floor = 1.e-12 };
  check_transport_from_closures(&m1, &metric, &prims);
  check_pair_transport_width(&m1, &metric, &prims);
  check_pair_fermi_surface(&m1, &metric, &prims);
  check_moment_interfaces(&m1, &nu, &metric, &prims, &state);
  ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nue,
                                  .lepton_weight = 1,
                                  .n_eq = 1,
                                  .J_eq = 1,
                                  .mean_energy = 1 };
  ghl_m1_neutrino_state out;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics solve;
  ghl_m1_neutrino_diagnostics diag;
  ghl_m1_neutrino_diagnostics_initialize(&diag);
  const double thresholds[] = { 0, NAN, INFINITY };
  for(int i = 0; i < 3; ++i) {
    CHECK(ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
                &m1, &nu, &metric, &prims, &rates, .1, 1, thresholds[i], &state, &out,
                &exchange, &solve, &diag)
          == ghl_error_m1_invalid_state);
    CHECK(out.E == state.E && out.N == state.N && exchange.dE_rad == 0);
  }
  ghl_m1_neutrino_source_options opts
        = { .policy = ghl_m1_neutrino_source_branched_compatibility,
            .thermalized_number_threshold = 0,
            .thick_equilibrium_threshold = -1,
            .scattering_threshold = -1,
            .allow_closure_fallback = true };
  ghl_m1_neutrino_source_diagnostics dispatch;
  CHECK(ghl_m1_solve_neutrino_source_update(
              &opts, &m1, &nu, &metric, &prims, &rates, &state, &state, .1, 1, &out,
              &exchange, &dispatch, &diag)
        == ghl_error_m1_invalid_state);
  CHECK(out.E == state.E && exchange.dE_rad == 0);
  /* The moving zero-flux state selects a fallback pressure tensor even
   * with a vanishing collision source. Check all Cartesian directions. */
  ghl_m1_neutrino_source_options policy = opts;
  policy.thermalized_number_threshold = -1.0;
  for(int axis = 0; axis < 3; ++axis) {
    ghl_primitive_quantities moving = { .u0 = 1.0 / sqrt(0.96) };
    moving.vU[axis] = .2;
    policy.allow_closure_fallback = true;
    ghl_abort_if_error(ghl_m1_solve_neutrino_source_update(
          &policy, &m1, &nu, &metric, &moving, &rates, &state, &state, 0.1, 1.0, &out,
          &exchange, &dispatch, &diag));
    CHECK(dispatch.closure_fallback_used);
    policy.allow_closure_fallback = false;
    CHECK(ghl_m1_solve_neutrino_source_update(
                &policy, &m1, &nu, &metric, &moving, &rates, &state, &state, 0.1, 1.0,
                &out, &exchange, &dispatch, &diag)
          == ghl_error_m1_implicit_solve_failure);
    CHECK(dispatch.closure_fallback_used && out.N == state.N && out.E == state.E);
    CHECK(!memcmp(out.F, state.F, sizeof out.F) && exchange.dE_rad == 0.0);
  }
  policy.allow_closure_fallback = false;
  ghl_abort_if_error(ghl_m1_solve_neutrino_source_update(
        &policy, &m1, &nu, &metric, &prims, &rates, &state, &state, .1, 1., &out,
        &exchange, &dispatch, &diag));
  CHECK(!dispatch.closure_fallback_used && out.N == state.N && out.E == state.E);
  /* Nucleus-only elastic scattering has kappa(T_rad)=kappa_LTE*(T_rad/T)^2.
   * At fluid rest J=E and n=N, so the coupled spectral system reduces to
   * constant E,N and the exact BE attenuation F/(1+dt*kappa). */
  rates = (ghl_m1_neutrino_rates){
    .species = ghl_m1_neutrino_nux,
    .kappa_s = .4,
    .kappa_tr = .4,
    .n_eq = 1,
    .J_eq = 3,
    .mean_energy = 3,
    .spectral = { .available = true, .temperature_MeV = 1, .eta = 0, .sign = 0 }
  };
  const double ratios[] = { .5, 1, 2 };
  for(int i = 0; i < 3; ++i) {
    state = (ghl_m1_neutrino_state){ .E = 3 * ratios[i], .N = 1, .F = { .3, 0, 0 } };
    const double kappa = .4 * ratios[i] * ratios[i];
    ghl_m1_sources rhs;
    double number_rhs;
    CHECK(ghl_m1_compute_neutrino_interaction_sources(
                &m1, &nu, &metric, &prims, &state, &rates, &rhs, &number_rhs)
          == ghl_success);
    CHECK(fabs(rhs.S_E) < 1.e-13 && fabs(number_rhs) < 1.e-13);
    CHECK(fabs(rhs.S[0] + kappa * .3) < 1.e-12);
    CHECK(ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
                &m1, &nu, &metric, &prims, &rates, .1, 1, -1, &state, &out, &exchange,
                &solve, &diag)
          == ghl_success);
    CHECK(fabs(out.E - state.E) < 1.e-10 && fabs(out.N - state.N) < 1.e-10);
    CHECK(fabs(out.F[0] - .3 / (1 + .1 * kappa)) < 1.e-10);
    opts.thermalized_number_threshold = -1;
    CHECK(ghl_m1_solve_neutrino_source_update(
                &opts, &m1, &nu, &metric, &prims, &rates, &state, &state, .1, 1, &out,
                &exchange, &dispatch, &diag)
          == ghl_success);
    CHECK(fabs(out.F[0] - .3 / (1 + .1 * kappa)) < 1.e-10);
  }
  /* Generic providers may omit spectral metadata. At rest the grey
   * opacities scale by (E_out/N_out)^2, and the emissivities stay fixed. */
  state = (ghl_m1_neutrino_state){ .E = 2.0, .N = 1.0 };
  rates = (ghl_m1_neutrino_rates){ .species = ghl_m1_neutrino_nue,
                                   .lepton_weight = 1,
                                   .n_eq = 1,
                                   .J_eq = 1,
                                   .mean_energy = 1 };
  rates.kappa_a_N = rates.kappa_a_E = 1;
  rates.kappa_tr = 1;
  rates.eta_N = rates.eta_E = 1;
  rates.eta_N_cc = rates.kappa_a_N_cc = 1;
  const ghl_error_codes_t grey_spectrum
        = ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
              &m1, &nu, &metric, &prims, &rates, .1, 1, -1, &state, &out, &exchange,
              &solve, &diag);
  CHECK(grey_spectrum == ghl_success);
  CHECK(out.E > 1.0 && out.E < state.E && out.N > 0.0 && out.N < state.N);
  const double mean_energy = out.E / out.N;
  const double factor = mean_energy * mean_energy;
  CHECK(fabs(out.E - state.E - .1 * (1.0 - factor * out.E)) < 1.e-10);
  CHECK(fabs(out.N - state.N - .1 * (1.0 - factor * out.N)) < 1.e-10);
  CHECK(fabs(exchange.dE_rad - (out.E - state.E)) < 1.e-12);
  if(!failures) {
    puts("M1 coverage-gap analytical/transactional checks passed");
  }
  return failures != 0;
}
