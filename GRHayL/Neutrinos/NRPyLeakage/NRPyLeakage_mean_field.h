#ifndef NRPYLEAKAGE_MEAN_FIELD_H_
#define NRPYLEAKAGE_MEAN_FIELD_H_

#include "ghl_radiation.h"
#include "ghl_nrpyleakage_medium.h"
#include "ghl_nrpyleakage_nucleon_blocking.h"
#include "ghl_nrpyleakage_quasiparticle.h"

static inline bool nrpyl_medium_enabled(const ghl_nrpyleakage_medium *m) {
  return m != NULL && (m->use_dU || m->use_dm_eff);
}

static inline ghl_error_codes_t nrpyl_medium_validate(const ghl_nrpyleakage_medium *m) {
  if(m != NULL && m->use_decay && NRPyLeakage_cc_free_nucleon_kinematics)
    return ghl_error_nrpyleakage_medium_invalid;
  if(!nrpyl_medium_enabled(m)) return ghl_success;
  if((m->use_dU && !m->has_dU) || (m->use_dm_eff && !m->has_dm_eff))
    return ghl_error_nrpyleakage_medium_unavailable;
  if((m->use_dU && !isfinite(m->dU_MeV))
     || (m->use_dm_eff && !isfinite(m->dm_eff_MeV))
     || NRPyLeakage_cc_free_nucleon_kinematics)
    return ghl_error_nrpyleakage_medium_invalid;
  if(!m->has_quasiparticles) return ghl_error_nrpyleakage_medium_unavailable;
  if(!(m->m_n_eff_MeV>0.) || !isfinite(m->m_n_eff_MeV)
     || !(m->m_p_eff_MeV>0.) || !isfinite(m->m_p_eff_MeV)
     || !isfinite(m->mu_n_kin_MeV) || !isfinite(m->mu_p_kin_MeV)
     || !(m->nb_fm3>0.) || !isfinite(m->nb_fm3))
    return ghl_error_nrpyleakage_medium_invalid;
  return ghl_success;
}

/* Prepare finite occupations. Public outputs remain unchanged on failure. */
static inline ghl_error_codes_t nrpyl_medium_prepare(
    const ghl_nrpyleakage_medium *m, const double T, const double muhat,
    const double Xn, const double Xp, const double legacy_q,
    double *q, double *Ynp, double *Ypn) {
  const ghl_error_codes_t error=nrpyl_medium_validate(m);
  if(error) return error;
  if(!nrpyl_medium_enabled(m)) { *q=legacy_q; return ghl_success; }
  nrpyl_qp_state state;
  const ghl_error_codes_t err=nrpyl_qp_build(m,T,muhat,Xn,Xp,&state);
  if(err) return err;
  *q=state.q;*Ynp=state.Ynp;*Ypn=state.Ypn;
  return ghl_success;
}

static inline ghl_error_codes_t nrpyl_medium_density_validate(
    const ghl_nrpyleakage_medium *m,const double rho_cgs) {
  const ghl_error_codes_t err=nrpyl_medium_validate(m);
  if(err) return err;
  if(!nrpyl_medium_enabled(m)) return ghl_success;
  const double nb=rho_cgs*NRPyLeakage_N_A*1.e-39;
  if(!isfinite(nb) || !(nb>0.) || !isfinite(m->nb_fm3)
     || fabs(nb-m->nb_fm3)>5.e-6*nb)
    return ghl_error_nrpyleakage_medium_invalid;
  return ghl_success;
}

/* Existing generated expressions multiply a target population externally.
 * Divide the complete response by that same integrated overlap here. */
static inline ghl_error_codes_t nrpyl_medium_qp_moments(
    const ghl_nrpyleakage_medium *m,double T,double mu_e,double eta,
    int sign,double q,int mode,nrpyl_beta_moments *out) {
  nrpyl_qp_state state;double densities[2],n,e;
  ghl_error_codes_t err=nrpyl_qp_init(m,T,q,&state,densities);
  if(err) return err;
  err=nrpyl_qp_moments(&state,mu_e,eta,sign,mode,m->use_decay,&n,&e);
  if(err) return err;
  const double Y=mode==2?(sign>0?state.Ynp:state.Ypn):(sign>0?state.Ypn:state.Ynp);
  if(Y==0.) {
    if(n!=0. || e!=0.) return ghl_error_nrpyleakage_medium_invalid;
    out->number=out->energy=0.;
  } else {out->number=n/Y;out->energy=e/Y;}
  return ghl_success;
}

/* Add only decay; do not change the preexisting capture approximation. */
static inline ghl_error_codes_t nrpyl_medium_add_decay(
    const ghl_nrpyleakage_medium *m, const double T, const double mu_e,
    const double eta, const int sign, const double q, const int mode,
    nrpyl_beta_moments *out) {
  if(m == NULL || !m->use_decay || nrpyl_medium_enabled(m)) return ghl_success;
  double n,e;
  const ghl_error_codes_t err=nrpyl_cc_decay_moments(T,mu_e,eta,sign,q,mode,&n,&e);
  if(err != ghl_success) return err;
  n+=out->number;e+=out->energy;
  if(!isfinite(n) || !isfinite(e)) return ghl_error_nrpyleakage_medium_invalid;
  out->number=n;out->energy=e;
  return ghl_success;
}

/* Enabled medium rates always resolve massive charged-lepton phase space,
 * lepton/neutrino blocking and the same threshold for inverse reactions.
 * Disabled calls preserve the existing mass-flag and algebraic behavior. */
static inline ghl_error_codes_t nrpyl_medium_emission_moments(
    const ghl_nrpyleakage_medium *m, const double T, const double mu_e,
    const double eta, const int sign, const double q, nrpyl_beta_moments *out) {
  const ghl_error_codes_t err=nrpyl_medium_enabled(m)
    ? nrpyl_medium_qp_moments(m,T,mu_e,eta,sign,q,1,out)
    : nrpyl_compute_beta_emission_moments(T,mu_e,eta,sign,q,out);
  if(err != ghl_success) return err;
  return nrpyl_medium_add_decay(m,T,mu_e,eta,sign,q,1,out);
}
static inline ghl_error_codes_t nrpyl_medium_absorption_moments(
    const ghl_nrpyleakage_medium *m, const double T, const double mu_e,
    const double eta, const int sign, const double q,
    const nrpyl_fermi_integrals *fermi, nrpyl_beta_moments *out) {
  const ghl_error_codes_t err=nrpyl_medium_enabled(m)
    ? nrpyl_medium_qp_moments(m,T,mu_e,eta,sign,q,2,out)
    : nrpyl_compute_beta_absorption_moments_with_fermi(T,mu_e,eta,sign,q,fermi,out);
  if(err != ghl_success) return err;
  return nrpyl_medium_add_decay(m,T,mu_e,eta,sign,q,2,out);
}

#endif
