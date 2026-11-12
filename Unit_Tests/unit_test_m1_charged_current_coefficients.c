/* Coefficient-convention regression. Spectral quadrature is an independent
 * external check; here the established FD helper fixes its own approximation,
 * while the material-emission normalization is derived independently. */
#include "ghl_m1.h"
#include "ghl_radiation.h"
#include "ghl_neutrino_rate_provider.h"
#include "ghl_nrpyleakage.h"
#include "ghl_nrpyleakage_nucleon_blocking.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include <assert.h>
#include <float.h>
#include <stdio.h>

static void check_scaled(const double actual, const double expected, const double scale) {
  /* These checks compare rearrangements with at most 32 rounded arithmetic
   * operations (including unit conversion), not physical-model accuracy. */
  const double u = DBL_EPSILON / 2.0;
  const double gamma32 = 32.0 * u / (1.0 - 32.0 * u);
  if(!isfinite(actual) || !isfinite(expected)
     || fabs(actual - expected) > gamma32 * scale) {
    fprintf(stderr, "CC convention: %.17g != %.17g\n", actual, expected);
    assert(0);
  }
}

static void check(const double actual, const double expected) {
  check_scaled(actual, expected, fabs(actual) + fabs(expected));
}

int main(void) {
#ifdef GHL_DISABLE_HDF5
  puts("CC physical backend unavailable without HDF5");
  return 0;
#else
  const double rho_cgs = 1.0e12;
  const double rho = rho_cgs / NRPyLeakage_units_geom_to_cgs_D;
  const double T = 4.0;
  double Bn, Bp, Ynp, Ypn, deta;
  assert(NRPyLeakage_compute_nucleon_blocking(
             rho_cgs, T, 0.5, 0.5, &Bn, &Bp, &Ynp, &Ypn, &deta) == ghl_success);
  assert(deta == 0.0);
  const double L0 = NRPyLeakage_units_geom_to_cgs_L;
  const double volume = L0 * L0 * L0;
  const double t0 = NRPyLeakage_units_geom_to_cgs_T;
  const double E0 = NRPyLeakage_units_geom_to_cgs_M
                    * NRPyLeakage_c_light * NRPyLeakage_c_light;
  const double prefactor = 8.0 * NRPyLeakage_N_A * NRPyLeakage_beta
        * pow(T, 5) * rho_cgs * M_PI / NRPyLeakage_hc3
        * (3.0 * NRPyLeakage_alpha * NRPyLeakage_alpha + 1.0) / 8.0;
  /* q=0, equal kinetic populations; both signs of physical equilibrium
   * degeneracy are tested with the SAME electron chemical potential. */
  const double electron_degeneracies[] = { -5.0, 0.0, 5.0 };
  for(size_t k = 0; k < sizeof(electron_degeneracies)/sizeof(*electron_degeneracies); ++k) {
    const double mu_e = T * electron_degeneracies[k];
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    double mismatch[ghl_m1_neutrino_species_count];
    bool valid[ghl_m1_neutrino_species_count];
    assert(ghl_m1_neutrino_rate_backend_assemble(
               ghl_neutrino_rate_channel_charged_current, 4.0,
               rho, T, 0.5, 0.0, mu_e, 0.0, 0.0, 0.5, 0.5,
               rates, mismatch, valid) == ghl_success);
    for(int s = 0; s < 2; ++s) {
      const int sign = s == 0 ? 1 : -1;
      double F4, F5;
#if NRPyLeakage_enable_charged_lepton_mass
      /* This is a coefficient-convention test. Hold the independently
       * validated spectral quadrature fixed, as legacy holds its FD fit fixed. */
      assert(nrpyl_cc_massive_moments(T, mu_e, 0.0, sign, 0.0, 0, &F4, &F5)
             == ghl_success);
#else
      assert(NRPyLeakage_Fermi_Dirac_integrals(4, sign * mu_e / T, &F4) == ghl_success);
      assert(NRPyLeakage_Fermi_Dirac_integrals(5, sign * mu_e / T, &F5) == ghl_success);
      /* This coefficient-convention check holds the separately validated
       * correction quadrature fixed, just as it holds the FD fit fixed. */
      double wm_N = 1.0, wm_E = 1.0;
#if NRPyLeakage_enable_weak_magnetism_ab
      assert(nrpyl_wm_beta_factors(T, 0.0, 0.0, sign * mu_e / T,
                                 sign, &wm_N, &wm_E) == 0);
#endif
      F4 *= wm_N;
      F5 *= wm_E;
#endif
      const double population = s == 0 ? Ypn : Ynp;
      const double emission_N = population * prefactor * F4 * volume * t0;
      const double emission_E = T * population * prefactor * F5
                                * 1.602176634e-6 * volume * t0 / E0;
      check(rates[s].eta_N, emission_N);
      check(rates[s].eta_E, emission_E);
      check(rates[s].kappa_a_N, emission_N / rates[s].n_eq);
      check(rates[s].kappa_a_E, emission_E / rates[s].J_eq);
      check(rates[s].eta_N_cc, emission_N);
      check(rates[s].kappa_a_N_cc, rates[s].kappa_a_N);
      assert(ghl_m1_validate_neutrino_rates(&rates[s], NULL) == ghl_success);
      /* The intercept above and independent amplitude-perturbation slopes. */
      ghl_m1_parameters m1;
      assert(ghl_m1_initialize(1e-10, 1e-30, 1e-8, 1e-6, 1e-12, 20, 1e-10, &m1)
             == ghl_success);
      ghl_m1_neutrino_parameters nu = { 0 };
      ghl_metric_quantities metric = { .lapse = 1.0, .lapseinv = 1.0,
          .lapseinv2 = 1.0, .detgamma = 1.0, .sqrt_detgamma = 1.0 };
      for(int d = 0; d < 3; ++d) metric.gammaDD[d][d] = metric.gammaUU[d][d] = 1.0;
      ghl_primitive_quantities prims = { .rho = rho, .temperature = T, .Y_e = 0.5 };
      /* These near-LTE amplitudes remain Pauli-realizable even for eta=5:
       * amplitude <= 1+exp(-5). They are exact binary test inputs. */
      const double amplitudes[] = { 0x1p-20, 0.5, 1.0 - 0x1p-10, 1.0, 1.0 + 0x1p-10 };
      for(size_t a = 0; a < sizeof(amplitudes)/sizeof(*amplitudes); ++a) {
        const double amplitude = amplitudes[a];
        ghl_m1_neutrino_state state = { .E = amplitude * rates[s].J_eq,
            .N = amplitude * rates[s].n_eq };
        ghl_m1_sources source;
        double number_source;
        assert(ghl_m1_compute_neutrino_interaction_sources(
                   &m1, &nu, &metric, &prims, &state, &rates[s], &source,
                   &number_source) == ghl_success);
        /* At LTE cancellation is exact in this identity; outside LTE the
         * independent intercept fixes both sign and amplitude of the slope. */
        check_scaled(source.S_E, emission_E - rates[s].kappa_a_E * state.E,
                     fabs(emission_E) + fabs(rates[s].kappa_a_E * state.E));
        check_scaled(number_source, emission_N - rates[s].kappa_a_N * state.N,
                     fabs(emission_N) + fabs(rates[s].kappa_a_N * state.N));
      }
      /* The existing number update has a closed-form positive stiff endpoint.
       * Choose an exact power-of-two dimensionless stiffness, not a solver cap. */
      const double dt = 0x1p20 / rates[s].kappa_a_N;
      const double initial_N = 0.5 * rates[s].n_eq;
      double endpoint_N;
      assert(ghl_m1_update_neutrino_number_backward_euler(
                 &nu, &rates[s], dt, 1.0, initial_N,
                 &endpoint_N) == ghl_success);
      const double expected_N = (initial_N + dt * emission_N)
                                / (1.0 + dt * rates[s].kappa_a_N);
      check(endpoint_N, expected_N);
      assert(endpoint_N >= initial_N && endpoint_N <= rates[s].n_eq);
    }
    assert(rates[2].eta_N == 0.0 && rates[2].eta_E == 0.0);
    ghl_metric_quantities metric;
    ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
    ghl_primitive_quantities prims = { .rho = rho, .temperature = T, .Y_e = 0.5 };
    ghl_m1_parameters m1;
    assert(ghl_m1_initialize(1e-10, 1e-30, 1e-8, 1e-6, 1e-12, 20, 1e-10, &m1)
           == ghl_success);
    ghl_m1_neutrino_parameters nu[ghl_m1_neutrino_species_count] = { { 0 } };
    ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count];
    for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
      const double amplitude = s == 0 ? 0.5 : 0.75;
      state[s] = (ghl_m1_neutrino_state){ .E = amplitude * rates[s].J_eq,
          .N = amplitude * rates[s].n_eq };
    }
    ghl_m1_neutrino_collision_rhs rhs[ghl_m1_neutrino_species_count];
    assert(ghl_m1_compute_neutrino_collision_rhs(
               &m1, nu, &metric, &prims, state, rates, rhs) == ghl_success);
    for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
      assert(rhs[s].E_matter_rhs == -rhs[s].E_rad_rhs);
      assert(rhs[s].L_matter_cc_rhs == -rhs[s].L_rad_cc_rhs);
      assert(rhs[s].L_rad_cc_rhs == rates[s].lepton_weight * rhs[s].N_rad_rhs);
      for(int d = 0; d < 3; ++d)
        assert(rhs[s].S_matter_rhs[d] == -rhs[s].F_rad_rhs[d]);
    }
  }
  puts("Charged-current material-emission/effective-coefficient checks passed");
  return 0;
#endif
}
