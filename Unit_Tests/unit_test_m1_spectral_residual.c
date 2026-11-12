/* Compile the actual spectral solver under a private entry name to inspect
 * its residual directly. No copied equations or production test hooks.
 * Collision-free moving transport has the exact residual x-base, independent
 * of the angular closure and of the finite timestep. */
#define ghl_m1_solve_neutrino_spectral_update test_spectral_update
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.c"
#undef ghl_m1_solve_neutrino_spectral_update
#include <stdio.h>

static int failures;
#define CHECK(x) do { if(!(x)) { fprintf(stderr,"line %d: %s\n",__LINE__,#x); ++failures; } } while(0)

int main(void) {
  ghl_m1_parameters p;
  CHECK(ghl_m1_initialize(1e-5,1e-15,1,1e-6,1e-10,100,1e-10,&p)==ghl_success);
  const ghl_m1_neutrino_parameters nu={.transported_spectrum=true};
  ghl_metric_quantities g;
  ghl_initialize_metric(1,0,0,0,1,0,0,1,0,1,&g);
  ghl_primitive_quantities prim={.u0=1/sqrt(.99),.vU={.1,0,0}};
  ghl_m1_neutrino_rates rates={.species=ghl_m1_neutrino_nux,
    .n_eq=1,.J_eq=3,.mean_energy=3};
  spectral_context c={.m1=&p,.nu=&nu,.metric=&g,.prims=&prim,.rates=&rates,
    .h=.5,.energy_scale=1,.number_scale=1,.base={3,.1,-.2,.3,1}};
  const double x[5]={3,.1,-.2,.3,1};
  double r[5],jac[5][5];
  CHECK(residual(&c,x,r)==ghl_success);
  for(int i=0;i<5;++i) CHECK(r[i]==0);
  CHECK(jacobian(&c,x,r,jac)==ghl_success);
  for(int i=0;i<5;++i) for(int j=0;j<5;++j) CHECK(jac[i][j]==(double)(i==j));
  double trial[5]; memcpy(trial,x,sizeof(trial)); trial[0]=3.5;
  CHECK(residual(&c,trial,r)==ghl_success);
  CHECK(r[0]==.5);
  for(int i=1;i<5;++i) CHECK(r[i]==0);
  c.number_scale=DBL_MAX; trial[4]=2;
  CHECK(residual(&c,trial,r)==ghl_error_m1_implicit_admissibility);
  c.number_scale=1; memcpy(trial,x,sizeof(trial));
  /* At rest, an unrepresentable BE coefficient must fail, not publish NaN. */
  prim=(ghl_primitive_quantities){.u0=1};
  rates.kappa_s=rates.kappa_tr=2;
  rates.spectral=(ghl_m1_neutrino_spectral_data){.available=true,
    .temperature_MeV=1,.scattering_heavy=1};
  c.h=DBL_MAX;
  CHECK(residual(&c,trial,r)==ghl_error_m1_invalid_state);

  const ghl_m1_neutrino_state in={.N=1,.E=3};
  ghl_m1_neutrino_state out;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics diag;
  ghl_m1_neutrino_diagnostics nd={0};
  CHECK(test_spectral_update(NULL,&nu,&g,&prim,&rates,1,1,&in,&out,&exchange,&diag,&nd)
        ==ghl_error_m1_null_pointer);
  CHECK(test_spectral_update(&p,&nu,&g,&prim,&rates,-1,1,&in,&out,&exchange,&diag,&nd)
        ==ghl_error_m1_invalid_state);
  CHECK(out.E==in.E && out.N==in.N && exchange.dE_rad==0);
  g.lapse=0;
  CHECK(test_spectral_update(&p,&nu,&g,&prim,&rates,1,1,&in,&out,&exchange,&diag,&nd)
        ==ghl_error_m1_invalid_metric);
  g.lapse=1; rates.species=(ghl_m1_neutrino_species_t)-1;
  CHECK(test_spectral_update(&p,&nu,&g,&prim,&rates,1,1,&in,&out,&exchange,&diag,&nd)
        ==ghl_error_m1_microphysics_failure);
  CHECK(out.E==in.E && out.N==in.N && exchange.dE_rad==0);
  return failures ? 1 : 0;
}
