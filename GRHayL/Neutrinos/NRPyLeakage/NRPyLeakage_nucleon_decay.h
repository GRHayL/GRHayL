#ifndef NRPYLEAKAGE_NUCLEON_DECAY_H_
#define NRPYLEAKAGE_NUCLEON_DECAY_H_

#include "ghl_nrpyleakage_charged_lepton_mass.h"

/* Dimensionless E_l*p_l/scale^2 from L-m_e, also used to inspect
 * spectral coefficients. Factoring the excess resolves the endpoint root. */
static inline double nrpyl_cc_decay_phase_scaled(const double excess,const double scale) {
  if(excess<=0.) return 0.;
  const double mass=NRPyLeakage_m_e_c2;
  return ((mass+excess)/scale)*sqrt((excess/scale)*((2.*mass+excess)/scale));
}

/* Elastic decay and inverse decay, complementary to ordinary capture.
 * sign=+1: p -> n e+ nu; sign=-1: n -> p e- antinu.
 * L=-E-sign*q > m_e. Modes and T scalings match massive CC moments:
 * 0 material emission, 1 neutrino-blocked emission, 2 ordinary absorption.
 * Nucleon response factors and weak normalization belong to the caller.
 * No capture weak-magnetism/recoil factor is applied to this branch (nuX).
 */
static inline ghl_error_codes_t nrpyl_cc_decay_moments(
    const double T, const double mu_e, const double eta_nu, const int sign,
    const double q, const int mode, double *number, double *energy) {
  const double step=NRPyLeakage_cc_quadrature_step;
  if(!(T>0.0) || !isfinite(T) || !isfinite(mu_e) || !isfinite(eta_nu)
     || !isfinite(q) || (sign!=1 && sign!=-1) || mode<0 || mode>2
     || !(step>0.0) || !isfinite(step) || NRPyLeakage_cc_free_nucleon_kinematics)
    return ghl_error_nrpyleakage_medium_invalid;
  const double hi=(-sign*q-NRPyLeakage_m_e_c2)/T;
  if(hi<=0.0) { *number=*energy=0.0; return ghl_success; }
  const double count=ceil(hi/step);
  if(!isfinite(hi) || hi>1.e6 || !isfinite(count) || count>INT_MAX || count<1.)
    return ghl_error_nrpyleakage_medium_invalid;
  const int panels=(int)count;
  const double width=hi/panels;
  const double nodes[16]={
    0.0052995325041750307,0.0277124884633837,0.067184398806084122,0.1222977958224985,
    0.19106187779867811,0.27099161117138632,0.35919822461037054,0.45249374508118129,
    0.54750625491881877,0.64080177538962946,0.72900838882861363,0.80893812220132189,
    0.87770220417750155,0.93281560119391593,0.9722875115366163,0.99470046749582497
  };
  const double weights[16]={
    0.013576229705877088,0.031126761969323728,0.047579255841246303,0.062314485627767036,
    0.074797994408288354,0.084578259697501323,0.09130170752246182,0.09472530522753432,
    0.09472530522753432,0.09130170752246182,0.084578259697501323,0.074797994408288354,
    0.062314485627767036,0.047579255841246303,0.031126761969323728,0.013576229705877088
  };
  const int dilute=mode==2 && eta_nu < -40.;
  double N=0.,E=0.,log_N=-INFINITY,log_E=-INFINITY;
  for(int panel=0;panel<panels;++panel) for(int i=0;i<16;++i) {
    /* Square the distance from each panel's upper edge. At the physical
     * endpoint this resolves sqrt(L-m_e) without threshold cancellation. */
    const double u=nodes[i], x=hi-panel*width-width*u*u;
    const double excess=T*(panel*width+width*u*u);
    const double phase=nrpyl_cc_decay_phase_scaled(excess,T);
    const double z=(NRPyLeakage_m_e_c2+sign*mu_e+excess)/T;
    const double pref=weights[i]*2.*width*u*x*x*phase;
    double occupation;
    if(mode==2)
      occupation=(dilute?exp(-x):nrpyl_cc_vacancy(x-eta_nu))*nrpyl_cc_vacancy(z);
    else {
      occupation=nrpyl_cc_vacancy(-z);
      if(mode==1)occupation*=nrpyl_cc_vacancy(eta_nu-x);
    }
    if(occupation<1.e-250 && pref>0.) {
      double log_occ=mode==2
        ? (dilute?-x:nrpyl_cc_log_vacancy(x-eta_nu))+nrpyl_cc_log_vacancy(z)
        : nrpyl_cc_log_vacancy(-z)+(mode==1?nrpyl_cc_log_vacancy(eta_nu-x):0.);
      const double value=log(pref)+log_occ;
      log_N=nrpyl_cc_log_add(log_N,value);
      log_E=nrpyl_cc_log_add(log_E,value+log(x));
    } else { const double value=pref*occupation;N+=value;E+=value*x; }
  }
  if(mode==2) {
    double F2=2.,F3=6.;
    if(!dilute) {
      if(NRPyLeakage_Fermi_Dirac_integrals(2,eta_nu,&F2)
         || NRPyLeakage_Fermi_Dirac_integrals(3,eta_nu,&F3))
        return ghl_error_nrpyleakage_medium_invalid;
    }
    N/=F2;E/=F3;log_N-=log(F2);log_E-=log(F3);
  }
  N+=exp(log_N);E+=exp(log_E);
  if(!isfinite(N) || !isfinite(E) || N<0. || E<0.)
    return ghl_error_nrpyleakage_medium_invalid;
  *number=N;*energy=E;
  return ghl_success;
}
#endif
