#include "ghl_m1.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_kernel.h"
#include "ghl_radiation.h"
#include "ghl_nrpyleakage.h"
#include "ghl_nrpyleakage_nucleon_blocking.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "ghl_neutrino_rate_provider.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(condition) do { if(!(condition)) { \
  fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #condition); ++failures; \
} } while(0)

static ghl_m1_neutrino_rates cold_rates(double mu_e) {
  ghl_m1_neutrino_rates r = {0};
  r.species = ghl_m1_neutrino_nue;
  r.lepton_weight = 1.0;
  r.n_eq = r.J_eq = r.mean_energy = 1.0;
  r.spectral = (ghl_m1_neutrino_spectral_data){
    .available = true, .temperature_MeV = 0.1, .mu_e_MeV = mu_e,
    .reaction_shift_MeV = 20.0, .eta = 500.0,
    .target_absorption = 1.0, .sign = 1, .massive_phase = true
  };
  return r;
}

static int close_to(double actual, long double expected) {
  return expected > 0.0L && isfinite(actual)
      && fabsl((long double)actual / expected - 1.0L) < 2.e-12L;
}

static void check_dilute_recovery(void) {
  const double degeneracy[2] = {-2.0, -50.0};
  ghl_m1_neutrino_parameters nu = {.transported_spectrum = true};
  for(int j = 0; j < 2; ++j) {
    ghl_m1_neutrino_rates r = cold_rates(0.0);
    r.spectral.eta = degeneracy[j];
    r.spectral.reaction_shift_MeV = -80.0;
    r.spectral.has_absorption_scale = true;
    r.spectral.log_absorption_scale = 0.0;
    long double cold[3], hot[3];
    CHECK(ghl_m1_neutrino_spectral_log_moments(&r.spectral,0.1,cold) == ghl_success);
    CHECK(ghl_m1_neutrino_spectral_log_moments(&r.spectral,0.2,hot) == ghl_success);
    CHECK((double)expl(cold[0]) == 0.0 && (double)expl(cold[1]) == 0.0);
    ghl_m1_neutrino_opacities out;
    CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu,&r,2.0,1.0,&out) == ghl_success);
    for(int i = 0; i < 2; ++i) {
      const int k = i+2;
      long double series = 0.0L;
      for(int n = 1; n <= 32; ++n)
        series += (n%2 ? 1.0L : -1.0L)*expl((n-1)*degeneracy[j])/powl(n,k+1);
      const long double exact_scaled = (i == 0 ? 2.0L : 6.0L)*series;
      double fitted;
      CHECK(NRPyLeakage_Fermi_Dirac_integrals(k,degeneracy[j],&fitted) == ghl_success);
      const long double fitted_scaled = fitted*expl(-degeneracy[j]);
      const long double expected = expl(hot[i])*exact_scaled/fitted_scaled;
      CHECK(close_to(i == 0 ? out.kappa_a_N : out.kappa_a_E,expected));
    }
    /* Failure in the other moment must not publish the recovered first one. */
    r.kappa_a_E = r.kappa_tr = r.eta_E = DBL_MAX/4.0;
    out = (ghl_m1_neutrino_opacities){.kappa_a_N = -9.0};
    const ghl_m1_neutrino_opacities sentinel = out;
    CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu,&r,2.0,1.0,&out) == ghl_error_m1_invalid_state);
    CHECK(memcmp(&out,&sentinel,sizeof(out)) == 0);
  }
}

#ifndef GHL_DISABLE_HDF5
static void check_backend_recovery(void) {
  const double T = 0.1, rho_cgs = 2.e15;
  const double rho = rho_cgs / NRPyLeakage_units_geom_to_cgs_D;
  double Bn, Bp, Ynp, Ypn, delta;
  CHECK(NRPyLeakage_compute_nucleon_blocking(rho_cgs,T,0.8,0.2,
        &Bn,&Bp,&Ynp,&Ypn,&delta) == ghl_success);
  CHECK(delta > 800.0 && Ynp > 0.0 && Ypn == 0.0);
  const double muhat = 20.0 + T*delta, mu_e = muhat + 50.0;
  ghl_m1_neutrino_rates rates[3];
  double mismatch[3]; bool valid[3];
  CHECK(ghl_m1_neutrino_rate_backend_assemble(
        ghl_neutrino_rate_channel_charged_current,4.0,rho,T,0.2,
        muhat,mu_e,938.0,938.0+muhat,0.8,0.2,rates,mismatch,valid) == ghl_success);
  CHECK(rates[0].kappa_a_N == 0.0 && rates[0].kappa_a_E == 0.0);
  CHECK(rates[0].spectral.has_absorption_scale);
  const long double prefactor = NRPyLeakage_N_A*rho_cgs
        *NRPyLeakage_beta*(1.0+3.0*NRPyLeakage_alpha*NRPyLeakage_alpha)/4.0
        *NRPyLeakage_units_geom_to_cgs_T;
  CHECK(fabsl(expl(rates[0].spectral.log_absorption_scale)/prefactor-1.0L) < 2.e-14L);
  ghl_m1_neutrino_parameters nu = {.transported_spectrum = true};
  ghl_m1_neutrino_opacities out;
  const double J = 10.0*rates[0].J_eq;
  const double ratio = (J/rates[0].n_eq)/rates[0].mean_energy;
  long double hot[3];
  CHECK(ghl_m1_neutrino_spectral_log_moments(&rates[0].spectral,T*ratio,hot) == ghl_success);
  const long double eta = rates[0].spectral.eta, pi = acosl(-1.0L);
  const long double exact[2] = {eta*(eta*eta+pi*pi)/3.0L,
    eta*eta*eta*eta/4.0L+pi*pi*eta*eta/2.0L+7.0L*pi*pi*pi*pi/60.0L};
  double fitted[2];
  for(int i = 0; i < 2; ++i)
    CHECK(NRPyLeakage_Fermi_Dirac_integrals(i+2,(double)eta,&fitted[i]) == ghl_success);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu,&rates[0],J,rates[0].n_eq,&out) == ghl_success);
  CHECK(close_to(out.kappa_a_N,prefactor*expl(hot[0])*exact[0]/fitted[0]));
  CHECK(close_to(out.kappa_a_E,prefactor*expl(hot[1])*exact[1]/fitted[1]));
  CHECK(ghl_m1_validate_neutrino_rates(&rates[0],NULL) == ghl_success);
  /* The provider must not mark a masked-off reaction as a rounded-zero one. */
  CHECK(ghl_m1_neutrino_rate_backend_assemble(
        0,4.0,rho,T,0.2,muhat,mu_e,938.0,938.0+muhat,
        0.8,0.2,rates,mismatch,valid) == ghl_success);
  CHECK(!rates[0].spectral.has_absorption_scale);
  CHECK(rates[0].spectral.target_absorption == 0.0 && rates[0].spectral.target_emission == 0.0);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu,&rates[0],
        10.0*rates[0].J_eq,rates[0].n_eq,&out) == ghl_success);
  CHECK(out.kappa_a_N == 0.0 && out.kappa_a_E == 0.0);
}
#endif

int main(void) {
  ghl_m1_neutrino_parameters nu = {.transported_spectrum = true};
  ghl_m1_neutrino_rates r = cold_rates(150.0);
  ghl_m1_neutrino_opacities out = {.kappa_a_N = -7.0};
  const ghl_m1_neutrino_opacities sentinel = out;
  /* Missing absolute normalization cannot resolve an active rounded-zero
   * LTE channel. Reject it transactionally instead of silently erasing it. */
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);

  /* With the absolute scale present, recover both rounded-zero coefficients.
   * The closed degenerate FD polynomials are exact up to exp(-eta), and are
   * independent of the production normalization quadrature. */
  r.spectral.has_absorption_scale = true;
  r.spectral.log_absorption_scale = 0.0;
  long double cold[3], hot[3];
  CHECK(ghl_m1_neutrino_spectral_log_moments(&r.spectral, 0.1, cold) == ghl_success);
  CHECK(ghl_m1_neutrino_spectral_log_moments(&r.spectral, 0.2, hot) == ghl_success);
  const long double eta = 500.0L, pi = acosl(-1.0L);
  const long double exact_F[2] = {eta*(eta*eta+pi*pi)/3.0L,
    eta*eta*eta*eta/4.0L + pi*pi*eta*eta/2.0L + 7.0L*pi*pi*pi*pi/60.0L};
  double fitted_F[2];
  for(int i = 0; i < 2; ++i)
    CHECK(NRPyLeakage_Fermi_Dirac_integrals(i+2, (double)eta, &fitted_F[i]) == ghl_success);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out) == ghl_success);
  CHECK(close_to(out.kappa_a_N, expl(hot[0])*exact_F[0]/fitted_F[0]));
  CHECK(close_to(out.kappa_a_E, expl(hot[1])*exact_F[1]/fitted_F[1]));
  CHECK(out.mean_energy_ratio == 2.0);

  /* Recover only the missing moment; retain the other moment's LTE anchor. */
  r.kappa_a_E = r.kappa_tr = r.eta_E = 1.e-290;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out) == ghl_success);
  CHECK(close_to(out.kappa_a_N, expl(hot[0])*exact_F[0]/fitted_F[0]));
  CHECK(close_to(out.kappa_a_E, 1.e-290L*expl(hot[1]-cold[1])));

  /* A huge dimensionless ratio may multiply a tiny LTE coefficient into
   * an ordinary finite opacity. Diagnostic ratio range must not reject it. */
  r = cold_rates(142.0);
  CHECK(ghl_m1_neutrino_spectral_log_moments(&r.spectral, 0.1, cold) == ghl_success);
  CHECK(ghl_m1_neutrino_spectral_log_moments(&r.spectral, 1.0, hot) == ghl_success);
  CHECK(hot[0] - cold[0] > logl(DBL_MAX));
  r.kappa_a_N = r.kappa_a_N_cc = r.eta_N = r.eta_N_cc = (double)expl(cold[0]);
  r.kappa_a_E = r.kappa_tr = r.eta_E = (double)expl(cold[1]);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 10.0, 1.0, &out)
        == ghl_success);
  CHECK(close_to(out.kappa_a_N, expl(hot[0])));
  CHECK(close_to(out.kappa_a_E, expl(hot[1])));
  CHECK(out.absorption_number_factor == DBL_MAX);
  CHECK(out.absorption_energy_factor == DBL_MAX);

  /* Disabled spectral averaging and LTE anchoring retain the stored rates. */
  nu.transported_spectrum = false;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 10.0, 1.0, &out) == ghl_success);
  CHECK(out.kappa_a_N == r.kappa_a_N && out.kappa_a_E == r.kappa_a_E);
  nu.transported_spectrum = true;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, r.J_eq, r.n_eq, &out) == ghl_success);
  CHECK(out.kappa_a_N == r.kappa_a_N && out.kappa_a_E == r.kappa_a_E);

  /* An explicitly absent channel is different from an active tiny one. */
  r = cold_rates(150.0);
  r.spectral.target_absorption = 0.0;
  r.spectral.has_absorption_scale = true;
  r.spectral.log_absorption_scale = 0.0;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out) == ghl_success);
  CHECK(out.kappa_a_N == 0.0 && out.kappa_a_E == 0.0);

  /* A bad scale and a truly overflowing final opacity fail transactionally. */
  r.spectral.log_absorption_scale = NAN;
  out = sentinel;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 2.0, 1.0, &out) != ghl_success);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);
  r = cold_rates(0.0);
  r.spectral.temperature_MeV = 1.0;
  r.spectral.reaction_shift_MeV = r.spectral.eta = 0.0;
  r.kappa_a_N = r.kappa_a_N_cc = r.eta_N = r.eta_N_cc = DBL_MAX/4.0;
  r.kappa_a_E = r.kappa_tr = r.eta_E = DBL_MAX/4.0;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu, &r, 10.0, 1.0, &out)
        == ghl_error_m1_invalid_state);
  CHECK(memcmp(&out, &sentinel, sizeof(out)) == 0);
#ifndef GHL_DISABLE_HDF5
  check_backend_recovery();
#endif
  check_dilute_recovery();
  if(failures) return 1;
  puts("Spectral opacity underflow/overflow checks passed");
  return 0;
}
