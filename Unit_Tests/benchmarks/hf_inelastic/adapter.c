/* Primitive-array ABI: independently compile public and branch DSOs with
 * identical compiler flags and local symbol binding. Timing includes only
 * the documented operations in hf_rates/hf_source, never EOS load or seeds. */
#define _POSIX_C_SOURCE 200809L
#include "ghl_radiation.h"
#include "ghl_nrpyleakage.h"
#include "ghl_nrpyeos_tabulated.h"
#include "ghl_eos_functions.h"
#ifndef BENCH_PUBLIC
#include "ghl_neutrino_rate_provider.h"
#include "ghl_m1_neutrino_inelastic.h"
#include "ghl_m1_neutrino_fermi_dirac.h"
#endif
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
  ghl_eos_parameters eos;
#ifndef BENCH_PUBLIC
  ghl_neutrino_rate_provider_context provider;
#endif
} hf_eos;
static volatile double sink;
static double seconds(clockid_t clock) {
  struct timespec t; clock_gettime(clock,&t); return t.tv_sec+1.e-9*t.tv_nsec;
}
void *hf_open(const char *path) {
  hf_eos *h=calloc(1,sizeof(*h)); if(!h) return NULL;
  h->eos.eos_type=ghl_eos_tabulated;
  h->eos.table_type=ghl_eos_table_stellarcollapse;
  h->eos.clean_sound_speed=true;
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T=
      NRPyEOS_muhat_mue_mup_mun_Xn_and_Xp_from_rho_Ye_T;
  if(NRPyEOS_read_table_set_EOS_params(path,&h->eos)) { free(h); return NULL; }
#ifndef BENCH_PUBLIC
  if(ghl_neutrino_rate_provider_initialize_nrpyleakage(&h->provider)) {
    NRPyEOS_free_memory(&h->eos); free(h); return NULL;
  }
#endif
  return h;
}
void hf_close(void *handle) {
  if(handle) { hf_eos *h=handle; NRPyEOS_free_memory(&h->eos); free(h); }
}
int hf_thermo(void *handle,double rho_cgs,double T,double Ye,double out[6]) {
  hf_eos *h=handle;
  return NRPyEOS_muhat_mue_mup_mun_Xn_and_Xp_from_rho_Ye_T(&h->eos,
      rho_cgs/NRPyLeakage_units_geom_to_cgs_D,Ye,T,
      &out[0],&out[1],&out[2],&out[3],&out[4],&out[5]);
}
/* Source setup only: fixed number prescribed by eta_eq at matter T,
 * radiation temperature theta*T, heavy aggregate. Not inside timed work. */
int hf_seed(double T,double eta_eq,double theta,double out[2]) {
#ifdef BENCH_PUBLIC
  (void)T;(void)eta_eq;(void)theta;(void)out;return -1;
#else
  double f2,f3,eta,j;
  int e=ghl_m1_neutrino_fermi_dirac_integrals(eta_eq,&f2,&f3);
  if(e || !isfinite(theta) || theta<=0) return -1;
  e=ghl_m1_neutrino_fermi_dirac_equilibrium(f2/(theta*theta*theta),&eta,&j);
  if(e) return e;
  /* This helper only constructs prescribed initial moments. The actual
   * coefficient API reconstructs them again in every enabled timed call. */
  return ghl_m1_neutrino_inelastic_equilibrium_moments(T*theta,eta,4,&out[0],&out[1]);
#endif
}
int hf_rates(void *handle,int enabled,double rho_cgs,double T,double Ye,
             double J,double N,double out[16]) {
  hf_eos *h=handle; memset(out,0,16*sizeof(*out));
  const double rho=rho_cgs/NRPyLeakage_units_geom_to_cgs_D;
#ifdef BENCH_PUBLIC
  (void)enabled;(void)J;(void)N;
  ghl_neutrino_optical_depths tau={0}; ghl_neutrino_opacities k;
  double R,Q;
  int e=NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms(
      &h->eos,rho,Ye,T,&tau,&k,&R,&Q);
  if(e) return e;
  out[0]=k.nue[0];out[1]=k.nue[1];out[2]=k.anue[0];out[3]=k.anue[1];
  out[4]=k.nux[0];out[5]=k.nux[1];out[6]=R;out[7]=Q;
#else
  ghl_neutrino_rate_provider_context provider=h->provider;
  if(enabled) provider.channel_mask|=ghl_neutrino_rate_channel_inelastic_scattering;
  ghl_primitive_quantities prim={.rho=rho,.Y_e=Ye,.temperature=T};
  ghl_m1_neutrino_rates rates[3];
  int e=ghl_neutrino_rate_provider_compute_cell(&provider,NULL,NULL,&h->eos,&prim,rates);
  if(e) return e;
  ghl_m1_neutrino_inelastic_coefficients c;
  e=ghl_m1_compute_neutrino_inelastic_coefficients(&rates[2],J,N,&c);
  if(e) return e;
  out[0]=c.energy_relaxation;out[1]=c.momentum_relaxation;
  out[2]=c.energy_source;out[3]=c.J_eq_number;
  out[4]=rates[2].n_eq;out[5]=rates[2].J_eq;out[6]=rates[2].kappa_tr;
  for(int s=0;s<3;++s)out[7]=fmax(out[7],fmax(rates[s].kappa_tr,rates[s].kappa_a_N));
  out[8]=rates[2].eta_N;out[9]=rates[2].eta_E;
  out[10]=c.temperature_ratio;out[11]=c.eta_number_equilibrium;
  out[12]=c.momentum_bound_applied;
#endif
  return 0;
}
int hf_rate_batch(void *handle,int enabled,double rho,double T,double Ye,
                  double J,double N,uint64_t loops,double timing[2],double out[16]) {
  const double w=seconds(CLOCK_MONOTONIC),c=seconds(CLOCK_PROCESS_CPUTIME_ID);
  for(uint64_t i=0;i<loops;++i) {
    int e=hf_rates(handle,enabled,rho,T,Ye,J,N,out); if(e)return e;
    sink+=out[0];
  }
  timing[0]=seconds(CLOCK_PROCESS_CPUTIME_ID)-c;
  timing[1]=seconds(CLOCK_MONOTONIC)-w;
  return 0;
}
#ifndef BENCH_PUBLIC
typedef struct {
 ghl_m1_parameters m1; ghl_m1_neutrino_parameters nu;
 ghl_metric_quantities metric; ghl_primitive_quantities prim;
 ghl_m1_neutrino_rates rates; ghl_m1_neutrino_state initial;
 double dt,nb;
} hf_source_context;
#endif
void *hf_source_open(void *handle,int enabled,double rho_cgs,double T,double Ye,
                     double J,double N,double flux,double dt,double velocity) {
#ifdef BENCH_PUBLIC
 (void)handle;(void)enabled;(void)rho_cgs;(void)T;(void)Ye;(void)J;(void)N;
 (void)flux;(void)dt;(void)velocity;return NULL;
#else
 hf_eos *h=handle;hf_source_context *s=calloc(1,sizeof(*s));if(!s)return NULL;
 ghl_neutrino_rate_provider_context provider=h->provider;
 if(enabled)provider.channel_mask|=ghl_neutrino_rate_channel_inelastic_scattering;
 s->prim=(ghl_primitive_quantities){.rho=rho_cgs/NRPyLeakage_units_geom_to_cgs_D,
    .Y_e=Ye,.temperature=T,.vU={velocity,0,0}};
 ghl_m1_neutrino_rates all[3];
 int e=ghl_neutrino_rate_provider_compute_cell(&provider,NULL,NULL,&h->eos,&s->prim,all);
 if(e){free(s);return NULL;}s->rates=all[2];
 /* Same existing NEPS integration numerical controls as the focused test. */
 e=ghl_m1_initialize_with_newton_tolerances(1.e-10,1.e-40,1.e-6,1.e-6,
      1.e-40,80,1.e-9,1.e-35,&s->m1);
 if(e){free(s);return NULL;}
 s->nu=(ghl_m1_neutrino_parameters){.Gamma_N_floor=1.e-14};
 ghl_initialize_metric(1,0,0,0,1,0,0,1,0,1,&s->metric);
 s->initial=(ghl_m1_neutrino_state){.E=J,.N=N,.F={flux*J,0,0}};
 s->dt=dt;
 const double L=NRPyLeakage_units_geom_to_cgs_L;
 s->nb=rho_cgs*NRPyLeakage_N_A*L*L*L;
 return s;
#endif
}
void hf_source_close(void *handle) { free(handle); }
int hf_source(void *handle,double out[16],int counts[5]) {
#ifdef BENCH_PUBLIC
 (void)handle;(void)out;(void)counts;return -1;
#else
 hf_source_context *s=handle;ghl_m1_neutrino_state result;
 ghl_m1_neutrino_exchange x;ghl_m1_neutrino_source_diagnostics d;
 ghl_m1_neutrino_diagnostics nd={0};
 int e=ghl_m1_solve_neutrino_source_update(NULL,&s->m1,&s->nu,&s->metric,&s->prim,
     &s->rates,&s->initial,&s->initial,s->dt,s->nb,&result,&x,&d,&nd);
 memset(out,0,16*sizeof(*out));
 out[0]=result.E;out[1]=result.N;
 for(int k=0;k<3;++k){out[2+k]=result.F[k];out[7+k]=x.dS_matter[k];}
 out[5]=x.dE_rad;out[6]=x.dTau_matter;out[10]=x.dN_rad_total;
 out[11]=x.dYe_matter;out[12]=d.implicit.residual_scaled_norm;
 out[13]=s->initial.E;out[14]=s->initial.N;
 counts[0]=d.implicit.newton_iterations;counts[1]=d.implicit.line_search_backtracks;
 counts[2]=d.implicit.fallback_substeps;counts[3]=d.implicit.solution_path_flags;
 counts[4]=d.path;
 return e;
#endif
}
int hf_source_batch(void *handle,uint64_t loops,double timing[2],double out[16],int counts[5]) {
 const double w=seconds(CLOCK_MONOTONIC),c=seconds(CLOCK_PROCESS_CPUTIME_ID);
 for(uint64_t i=0;i<loops;++i){int e=hf_source(handle,out,counts);if(e)return e;sink+=out[0];}
 timing[0]=seconds(CLOCK_PROCESS_CPUTIME_ID)-c;timing[1]=seconds(CLOCK_MONOTONIC)-w;
 return 0;
}
