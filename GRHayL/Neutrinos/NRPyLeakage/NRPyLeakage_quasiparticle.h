#ifndef NRPYLEAKAGE_QUASIPARTICLE_H_
#define NRPYLEAKAGE_QUASIPARTICLE_H_

#include "ghl_nrpyleakage_medium.h"
#include "ghl_nrpyleakage_nucleon_decay.h"

/* Equal-momentum quasiparticle response. This resolves unequal dispersions;
 * it does not include momentum transfer, recoil redistribution or correlations.
 * Integrals use two spin states and hbar*c in MeV fm. */
#ifndef NRPyLeakage_qp_step
#define NRPyLeakage_qp_step 2.0
#endif
#define NRPYL_QP_MAX_NODES 16384
#define NRPYL_CC_VACUUM_GAP 1.29333251

typedef struct {
  double T,q,Ynp,Ypn,nb_fm3;
  int count;
  double gap[NRPYL_QP_MAX_NODES];
  double np[NRPYL_QP_MAX_NODES],pn[NRPYL_QP_MAX_NODES];
} nrpyl_qp_state;

static inline double nrpyl_qp_kin(double p,double m) {
  return p*p/(hypot(p,m)+m);
}

/* Internal initialization also serves moment wrappers after public preparation.
 * Both density checks and thermodynamic compatibility belong to build below. */
static inline ghl_error_codes_t nrpyl_qp_init(
    const ghl_nrpyleakage_medium *m,double T,double q,nrpyl_qp_state *s,
    double density[2]) {
  if(!m || !m->has_quasiparticles) return ghl_error_nrpyleakage_medium_unavailable;
  if(!(T>0.) || !isfinite(T) || !isfinite(q)
     || !(m->m_n_eff_MeV>0.) || !isfinite(m->m_n_eff_MeV)
     || !(m->m_p_eff_MeV>0.) || !isfinite(m->m_p_eff_MeV)
     || !isfinite(m->mu_n_kin_MeV) || !isfinite(m->mu_p_kin_MeV)
     || !(m->nb_fm3>0.) || !isfinite(m->nb_fm3)
     || !(NRPyLeakage_qp_step>0.) || !isfinite(NRPyLeakage_qp_step))
    return ghl_error_nrpyleakage_medium_invalid;
  const double mn=m->m_n_eff_MeV,mp=m->m_p_eff_MeV;
  const double ref=fmin(mn,mp);
  const double kn=fmax(0.,m->mu_n_kin_MeV)+56.*T;
  const double kp=fmax(0.,m->mu_p_kin_MeV)+56.*T;
  const double pmax=fmax(sqrt(kn)*sqrt(kn+2.*mn),sqrt(kp)*sqrt(kp+2.*mp));
  const double hi=nrpyl_qp_kin(pmax,ref)/T;
  const double panels_d=ceil(hi/NRPyLeakage_qp_step);
  if(!isfinite(panels_d) || panels_d<1. || panels_d>NRPYL_QP_MAX_NODES/16)
    return ghl_error_nrpyleakage_medium_invalid;
  const int panels=(int)panels_d;
  const double width=hi/panels;
  double dn=0.,dp=0.,ynp=0.,ypn=0.;
  s->count=0;s->T=T;s->q=q;s->nb_fm3=m->nb_fm3;
  for(int j=0;j<panels;++j) for(int k=0;k<8;++k) for(int side=-1;side<=1;side+=2) {
    /* Squared local coordinate removes sqrt(x) at the origin. */
    const double u=.5*(1.+side*nrpyl_wm_x[k]);
    const double x=width*(j+u*u),kin=T*x;
    const double p=sqrt(kin)*sqrt(kin+2.*ref);
    const double wt=nrpyl_wm_w[k]*width*u*T*p*(kin+ref)
       /(9.8696044010893586188*197.3269804*197.3269804*197.3269804*m->nb_fm3);
    const double en=nrpyl_qp_kin(p,mn),ep=nrpyl_qp_kin(p,mp);
    const double zn=(en-m->mu_n_kin_MeV)/T,zp=(ep-m->mu_p_kin_MeV)/T;
    const double fn=nrpyl_cc_vacancy(zn),fp=nrpyl_cc_vacancy(zp);
    const int i=s->count++;
    s->gap[i]=q+en-ep;
    s->np[i]=wt*fn*nrpyl_cc_vacancy(-zp);
    s->pn[i]=wt*fp*nrpyl_cc_vacancy(-zn);
    dn+=wt*fn;dp+=wt*fp;ynp+=s->np[i];ypn+=s->pn[i];
  }
  if(!isfinite(dn+dp+ynp+ypn)) return ghl_error_nrpyleakage_medium_invalid;
  s->Ynp=ynp;s->Ypn=ypn;density[0]=dn;density[1]=dp;
  return ghl_success;
}

static inline ghl_error_codes_t nrpyl_qp_build(
    const ghl_nrpyleakage_medium *m,double T,double muhat,double Xn,double Xp,
    nrpyl_qp_state *s) {
  if(!m) return ghl_error_nrpyleakage_medium_unavailable;
  if((m->use_dU && !m->has_dU) || (m->use_dm_eff && !m->has_dm_eff))
    return ghl_error_nrpyleakage_medium_unavailable;
  const double q=(m->use_dm_eff?m->dm_eff_MeV:NRPYL_CC_VACUUM_GAP)
                +(m->use_dU?m->dU_MeV:0.);
  if(!isfinite(muhat) || !isfinite(Xn) || !isfinite(Xp)
     || Xn<0. || Xp<0. || Xn>1. || Xp>1.
     || fabs((m->mu_n_kin_MeV-m->mu_p_kin_MeV)-(muhat-q))
        >1.e-8*fmax(1.,fmax(fabs(muhat),fabs(q))))
    return ghl_error_nrpyleakage_medium_invalid;
  if(m->use_dm_eff && fabs((m->m_n_eff_MeV-m->m_p_eff_MeV)-m->dm_eff_MeV)
       >1.e-8*fmax(1.,fabs(m->dm_eff_MeV)))
    return ghl_error_nrpyleakage_medium_invalid;
  double d[2];
  ghl_error_codes_t err=nrpyl_qp_init(m,T,q,s,d);
  if(err) return err;
  /* Archived DD2 occupations reproduce the tabulated free densities to ~5e-7.
   * This envelope permits table rounding, not inconsistent EOS closures. */
  if((Xn==0. ? d[0]!=0. : fabs(d[0]/Xn-1.)>5.e-6)
     || (Xp==0. ? d[1]!=0. : fabs(d[1]/Xp-1.)>5.e-6))
    return ghl_error_nrpyleakage_medium_invalid;
  return ghl_success;
}

/* Per-baryon MeV^2 absorption and unblocked material emission. */
static inline ghl_error_codes_t nrpyl_qp_spectral(
    const nrpyl_qp_state *s,double mu_e,double E,int sign,bool decay,
    double *absorption,double *emission) {
  if(!s || !isfinite(mu_e) || !isfinite(E) || E<0. || (sign!=1 && sign!=-1))
    return ghl_error_nrpyleakage_medium_invalid;
  double a=0.,e=0.;
  for(int i=0;i<s->count;++i) {
    const double wa=sign>0?s->np[i]:s->pn[i],we=sign>0?s->pn[i]:s->np[i];
    const double L=E+sign*s->gap[i];
    double phase=nrpyl_cc_lepton_phase(L,NRPyLeakage_m_e_c2);
#if NRPyLeakage_enable_weak_magnetism_ab
    phase*=nrpyl_wm_absorption(E,sign);
#endif
    const double z=(L-sign*mu_e)/s->T;
    a+=wa*phase*nrpyl_cc_vacancy(-z);e+=we*phase*nrpyl_cc_vacancy(z);
    if(decay) {
      const double Ld=-E-sign*s->gap[i];
      const double pd=nrpyl_cc_lepton_phase(Ld,NRPyLeakage_m_e_c2);
      const double zd=(Ld+sign*mu_e)/s->T;
      a+=wa*pd*nrpyl_cc_vacancy(zd);e+=we*pd*nrpyl_cc_vacancy(-zd);
    }
  }
  if(!isfinite(a+e)) return ghl_error_nrpyleakage_medium_invalid;
  *absorption=a;*emission=e;return ghl_success;
}

/* Complete dimensionless response, including targets. */
static inline ghl_error_codes_t nrpyl_qp_moments(
    const nrpyl_qp_state *s,double mu_e,double eta,int sign,int mode,bool decay,
    double *number,double *energy) {
  double N=0.,E=0.;
  for(int i=0;i<s->count;++i) {
    double n,e;
    ghl_error_codes_t err=nrpyl_cc_massive_moments(s->T,mu_e,eta,sign,s->gap[i],mode,&n,&e);
    if(err) return err;
    if(decay) {
      double nd,ed;
      err=nrpyl_cc_decay_moments(s->T,mu_e,eta,sign,s->gap[i],mode,&nd,&ed);
      if(err) return err;
      n+=nd;e+=ed;
    }
    const double w=mode==2?(sign>0?s->np[i]:s->pn[i]):(sign>0?s->pn[i]:s->np[i]);
    N+=w*n;E+=w*e;
  }
  if(!isfinite(N+E)) return ghl_error_nrpyleakage_medium_invalid;
  *number=N;*energy=E;return ghl_success;
}

/* Log normalized stimulated averages, material and radiation temperatures
 * independent. Integrate each momentum node with its own exact threshold. */
static inline ghl_error_codes_t nrpyl_qp_log_averages(
    const nrpyl_qp_state *s,double mu_e,double Tnu,double eta,int sign,bool decay,
    double logs[2]) {
  if(!(Tnu>0.) || !isfinite(Tnu) || !isfinite(eta) || !isfinite(mu_e)
     || (sign!=1 && sign!=-1)) return ghl_error_nrpyleakage_medium_invalid;
  double norm[2]={-INFINITY,-INFINITY},sum[2]={-INFINITY,-INFINITY};
  /* Numerically normalize the same spectrum; no FD fit error in ratios. */
  const double end=fmax(0.,eta)+64.;
  if(end>32700.) return ghl_error_nrpyleakage_medium_invalid;
  for(int j=0;j<(int)ceil(end/2.);++j) for(int k=0;k<8;++k) for(int side=-1;side<=1;side+=2) {
    const double width=fmin(2.,end-2.*j),x=2.*j+.5*width*(1.+side*nrpyl_wm_x[k]);
    const double v=log(.5*width*nrpyl_wm_w[k])+2.*log(x)
      +nrpyl_cc_log_vacancy(x-eta)-(eta<0.?eta:0.);
    norm[0]=nrpyl_cc_log_add(norm[0],v);norm[1]=nrpyl_cc_log_add(norm[1],v+log(x));
  }
  for(int i=0;i<s->count;++i) for(int branch=0;branch<=(decay?1:0);++branch) {
    const double gap=s->gap[i];
    const double lo=branch?0.:fmax(0.,NRPyLeakage_m_e_c2-sign*gap)/Tnu;
    const double hi=branch?(-sign*gap-NRPyLeakage_m_e_c2)/Tnu:fmax(lo,fmax(0.,eta))+64.;
    if(hi<=lo) continue;
    const double edge=branch?(-sign*mu_e-sign*gap)/Tnu:sign*(mu_e-gap)/Tnu;
    const double thermal=s->T/Tnu;
    double left=lo;int panels=0;
    while(left<hi) {
      if(++panels>16384 || hi-lo>32700.) return ghl_error_nrpyleakage_medium_invalid;
      const bool near=left>=edge-32.*thermal && left<edge+32.*thermal;
      double right=fmin(hi,left+(near?fmin(2.,thermal):2.));
      const double cuts[3]={edge-32.*thermal,edge,edge+32.*thermal};
      for(int c=0;c<3;++c) if(cuts[c]>left && cuts[c]<right) right=cuts[c];
      if(!(right>left)) return ghl_error_nrpyleakage_medium_invalid;
      for(int k=0;k<8;++k) for(int side=-1;side<=1;side+=2) {
        const double u=.5*(1.+side*nrpyl_wm_x[k]),span=right-left;
        const double x=branch?right-span*u*u:left+span*u*u;
        const double Enu=Tnu*x,L=branch?-Enu-sign*gap:Enu+sign*gap;
        const double phase=nrpyl_cc_lepton_phase(L,NRPyLeakage_m_e_c2);
        if(phase<=0.) continue;
        const double wa=sign>0?s->np[i]:s->pn[i],we=sign>0?s->pn[i]:s->np[i];
        const double z=branch?(L+sign*mu_e)/s->T:(L-sign*mu_e)/s->T;
        double pop=nrpyl_cc_log_add(wa>0.?log(wa)+nrpyl_cc_log_vacancy(branch?z:-z):-INFINITY,
                                  we>0.?log(we)+nrpyl_cc_log_vacancy(branch?-z:z):-INFINITY);
        double value=log(nrpyl_wm_w[k]*span*u)+2.*log(x)+log(phase)+pop
          +nrpyl_cc_log_vacancy(x-eta)-(eta<0.?eta:0.);
#if NRPyLeakage_enable_weak_magnetism_ab
        if(!branch) value+=log(nrpyl_wm_absorption(Enu,sign));
#endif
        sum[0]=nrpyl_cc_log_add(sum[0],value);sum[1]=nrpyl_cc_log_add(sum[1],value+log(x));
      }
      left=right;
    }
  }
  if(isnan(sum[0]) || isnan(sum[1])) return ghl_error_nrpyleakage_medium_invalid;
  logs[0]=sum[0]-norm[0];logs[1]=sum[1]-norm[1];return ghl_success;
}
#endif
