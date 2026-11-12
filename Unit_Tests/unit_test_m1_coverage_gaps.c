#include "ghl_m1.h"
#include "ghl_m1_transport.h"
#include "ghl_m1_dense_solver.h"
#include "ghl_neutrino_rate_provider.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include <math.h>
#include <float.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(x) do { if(!(x)) { fprintf(stderr,"line %d: %s\n",__LINE__,#x); ++failures; } } while(0)

static void check_orphan_provider_context(void) {
  /* Adapter data without an adapter is invalid in either HDF5 mode; context
   * validation precedes EOS lookup and must not publish a partial bundle. */
  ghl_neutrino_rate_provider_context provider={.nu_x_multiplicity=4,
    .equilibrium_recovery_rate=1};
  provider.medium_eos_adapter_context=&provider;
  const ghl_primitive_quantities prims={.rho=1,.temperature=1,.Y_e=.5};
  ghl_m1_neutrino_rates rates[3]={{0}};
  ghl_m1_neutrino_rates before[3];
  memcpy(before,rates,sizeof(before));
  CHECK(ghl_neutrino_rate_provider_compute_cell(&provider,NULL,NULL,NULL,&prims,rates)
        ==ghl_error_m1_microphysics_failure);
  CHECK(memcmp(rates,before,sizeof(rates))==0);
}

static void check_transport_opacity(void) {
  ghl_m1_neutrino_rates rates[3] = {0};
  for(int i=0;i<3;++i) {
    rates[i].species=(ghl_m1_neutrino_species_t)i;
    rates[i].n_eq=i==1 ? 2 : 1;
    rates[i].J_eq=i==1 ? 8 : 3;
    rates[i].kappa_tr=.5+.2*i;
  }
  rates[0].eta_E_pair[0]=.6;
  rates[1].eta_E_pair[0]=.8;
  double partner[3]={4,3,9}, out[3]={-1,-2,-3};
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates,partner,out)==ghl_success);
  CHECK(fabs(out[0]-.9)<1.e-14 && fabs(out[1]-1)<1.e-14 && fabs(out[2]-.9)<1.e-14);
  const double sentinel[3]={out[0],out[1],out[2]};
  CHECK(ghl_m1_compute_neutrino_transport_opacities(NULL,partner,out)==ghl_error_m1_null_pointer);
  rates[1].species=ghl_m1_neutrino_nue;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates,partner,out)==ghl_error_m1_microphysics_failure);
  rates[1].species=ghl_m1_neutrino_anue;
  rates[2].species=ghl_m1_neutrino_nue;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates,partner,out)==ghl_error_m1_microphysics_failure);
  rates[2].species=ghl_m1_neutrino_nux;
  partner[0]=NAN;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates,partner,out)!=ghl_success);
  partner[0]=4; rates[2].kappa_tr=INFINITY;
  CHECK(ghl_m1_compute_neutrino_transport_opacities(rates,partner,out)==ghl_error_m1_microphysics_failure);
  CHECK(memcmp(out,sentinel,sizeof(out))==0);
}

int main(void) {
  check_orphan_provider_context();
  check_transport_opacity();
  ghl_m1_parameters m1;
  (void)ghl_m1_initialize(1.e-10,1.e-10,1.e-6,1.e-8,1.e-10,40,1.e-10,&m1);
  ghl_metric_quantities metric;
  ghl_initialize_metric(1,0,0,0,1,0,0,1,0,1,&metric);
  ghl_primitive_quantities prims = {0};
  prims.u0 = 1;
  ghl_m1_neutrino_state state = {.N=1,.E=3};
  ghl_m1_neutrino_parameters nu = {.transported_spectrum=true,
      .N_floor=1.e-12,.J_floor=1.e-14,.Gamma_N_floor=1.e-12};
  ghl_m1_neutrino_rates rates = {.species=ghl_m1_neutrino_nue,
      .lepton_weight=1,.n_eq=1,.J_eq=1,.mean_energy=1};
  ghl_m1_neutrino_state out;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics solve;
  ghl_m1_neutrino_diagnostics diag;
  ghl_m1_neutrino_diagnostics_initialize(&diag);
  const double thresholds[] = {0,NAN,INFINITY};
  for(int i=0;i<3;++i) {
    CHECK(ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
        &m1,&nu,&metric,&prims,&rates,.1,1,thresholds[i],&state,&out,&exchange,&solve,&diag)
        ==ghl_error_m1_invalid_state);
    CHECK(out.E==state.E && out.N==state.N && exchange.dE_rad==0);
  }
  ghl_m1_neutrino_source_options opts = {
      .policy=ghl_m1_neutrino_source_branched_compatibility,
      .thermalized_number_threshold=0,.thick_equilibrium_threshold=-1,
      .scattering_threshold=-1,.allow_closure_fallback=true};
  ghl_m1_neutrino_source_diagnostics dispatch;
  CHECK(ghl_m1_solve_neutrino_source_update(&opts,&m1,&nu,&metric,&prims,&rates,
        &state,&state,.1,1,&out,&exchange,&dispatch,&diag)==ghl_error_m1_invalid_state);
  CHECK(out.E==state.E && exchange.dE_rad==0);
  /* Nucleus-only elastic scattering has kappa(T_rad)=kappa_LTE*(T_rad/T)^2.
   * At fluid rest J=E and n=N, so the coupled spectral system reduces to
   * constant E,N and the exact BE attenuation F/(1+dt*kappa). */
  rates=(ghl_m1_neutrino_rates){.species=ghl_m1_neutrino_nux,
      .kappa_s=.4,.kappa_tr=.4,.n_eq=1,.J_eq=3,.mean_energy=3,
      .spectral={.available=true,.temperature_MeV=1,.eta=0,.sign=0,.scattering_heavy=1}};
  const double ratios[]={.5,1,2};
  for(int i=0;i<3;++i) {
    state=(ghl_m1_neutrino_state){.E=3*ratios[i],.N=1,.F={.3,0,0}};
    const double kappa=.4*ratios[i]*ratios[i];
    ghl_m1_sources rhs;
    double number_rhs;
    CHECK(ghl_m1_compute_neutrino_interaction_sources(&m1,&nu,&metric,&prims,
          &state,&rates,&rhs,&number_rhs)==ghl_success);
    CHECK(fabs(rhs.S_E)<1.e-13 && fabs(number_rhs)<1.e-13);
    CHECK(fabs(rhs.S[0]+kappa*.3)<1.e-12);
    CHECK(ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
          &m1,&nu,&metric,&prims,&rates,.1,1,-1,&state,&out,&exchange,&solve,&diag)==ghl_success);
    CHECK(fabs(out.E-state.E)<1.e-10 && fabs(out.N-state.N)<1.e-10);
    CHECK(fabs(out.F[0]-.3/(1+.1*kappa))<1.e-10);
    opts.thermalized_number_threshold=-1;
    CHECK(ghl_m1_solve_neutrino_source_update(&opts,&m1,&nu,&metric,&prims,&rates,
          &state,&state,.1,1,&out,&exchange,&dispatch,&diag)==ghl_success);
    CHECK(fabs(out.F[0]-.3/(1+.1*kappa))<1.e-10);
  }
  /* No spectrum metadata: the delegated spectral route must fail safely. */
  rates=(ghl_m1_neutrino_rates){.species=ghl_m1_neutrino_nue,.lepton_weight=1,
      .n_eq=1,.J_eq=1,.mean_energy=1};
  rates.kappa_a_N=rates.kappa_a_E=1;
  rates.kappa_tr=1;
  rates.eta_N=rates.eta_E=1;
  rates.eta_N_cc=rates.kappa_a_N_cc=1;
  const ghl_error_codes_t missing_spectrum = ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
        &m1,&nu,&metric,&prims,&rates,.1,1,-1,&state,&out,&exchange,&solve,&diag);
  if(missing_spectrum!=ghl_error_m1_implicit_terminal_fallback)
    fprintf(stderr,"missing spectrum returned %d\n",(int)missing_spectrum);
  CHECK(missing_spectrum==ghl_error_m1_implicit_terminal_fallback);
  CHECK(out.E==state.E && exchange.dE_rad==0);
  if(!failures) puts("M1 coverage-gap analytical/transactional checks passed");
  return failures!=0;
}
