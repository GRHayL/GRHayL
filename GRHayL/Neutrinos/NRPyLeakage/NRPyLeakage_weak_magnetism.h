#ifndef GHL_NRPYLEAKAGE_WEAK_MAGNETISM_H_
#define GHL_NRPYLEAKAGE_WEAK_MAGNETISM_H_

/* Canonical NRPyLeakage physics. M1 consumes this same implementation. */

#include <ghl_build_config.h>
#include <math.h>
#include "ghl_nrpyleakage.h"

/* Opt-in, library-wide build configuration. Configured builds supply these
 * values through ghl_build_config.h; direct builds may define them globally. */
#ifndef NRPyLeakage_enable_weak_magnetism_ab
#define NRPyLeakage_enable_weak_magnetism_ab 0
#endif
#ifndef NRPyLeakage_enable_weak_magnetism_sc
#define NRPyLeakage_enable_weak_magnetism_sc 0
#endif
#ifndef NRPyLeakage_WM_ga
#define NRPyLeakage_WM_ga NRPyLeakage_alpha
#endif
#ifndef NRPyLeakage_WM_sinthw2
#define NRPyLeakage_WM_sinthw2 NRPyLeakage_sinthw2
#endif
#ifndef NRPyLeakage_WM_mass_MeV
#define NRPyLeakage_WM_mass_MeV 939.0
#endif

/* Horowitz, PRD 65, 043001 (2002), Appendix B, B1--B17.
 * target=1 proton NC, 2 neutron NC, 3 charged current.
 * Effective angle-independent Q^2 follows B10, as in nuX_NuRates.
 * Factors alone do not change thresholds, blocking, or base couplings. */
static inline void nrpyl_wm_form_factors(
      const double E, const int target, double *v, double *a, double *f) {
  const double e=E/NRPyLeakage_WM_mass_MeV;
  const double t=0.5*e*e/(1.0+e);
  const double g=1.0/((1.0+4.97*t)*(1.0+4.97*t));
  const double h=1.0/(1.0+5.6*t);
  const double p1=(1.0+2.793*t)*g/(1.0+t);
  const double p2=1.793*g/(1.0+t);
  const double n1=-1.913*t*(1.0-h)*g/(1.0+t);
  const double n2=-1.913*(1.0+t*h)*g/(1.0+t);
  const double axial=NRPyLeakage_WM_ga/((1.0+3.53*t)*(1.0+3.53*t));
  const double weak=0.5-2.0*NRPyLeakage_WM_sinthw2;
  if(target==3) { *v=p1-n1; *a=axial; *f=p2-n2; }
  else if(target==1) { *v=weak*p1-0.5*n1; *a=0.5*axial; *f=weak*p2-0.5*n2; }
  else { *v=weak*n1-0.5*p1; *a=-0.5*axial; *f=weak*n2-0.5*p2; }
}

/** Horowitz Eq.22. sign=+1 neutrino, -1 antineutrino. E in MeV. */
static inline double nrpyl_wm_absorption(const double E,const int sign) {
  if(!robust_isfinite(E) || E<0.0 || (sign!=1 && sign!=-1)) return NAN;
  double v,a,f;
  nrpyl_wm_form_factors(E,3,&v,&a,&f);
  const double e=E/NRPyLeakage_WM_mass_MeV;
  const double e2=e*e, q=1.0+2.0*e, r=1.0+4.0*e/3.0;
  const double even=v*v*(1.0+4.0*e+16.0*e2/3.0)+3.0*a*a*r*r
                    +8.0*v*f*e2/3.0+5.0*f*f*e2*(1.0+2.0*e/5.0)/3.0;
  const double odd=4.0*(v+f)*a*e*r;
  return (even+sign*odd)/((1.0+3.0*NRPyLeakage_WM_ga*NRPyLeakage_WM_ga)*q*q*q);
}

/* Positive-half 16-point Gauss-Legendre nodes/weights, used only for the new
 * local correction integrals. Transport, FD fits and source solvers unchanged. */
static const double nrpyl_wm_x[8]={
  .095012509837637440185,.28160355077925891323,.45801677765722738634,
  .61787624440264374845,.75540440835500303390,.86563120238783174388,
  .94457502307323257608,.98940093499164993260};
static const double nrpyl_wm_w[8]={
  .18945061045506849629,.18260341504492358887,.16915651939500253819,
  .14959598881657673208,.12462897125553387205,.095158511682492784810,
  .062253523938647892863,.027152459411754094852};

/**
 * nuX_NuRates WMScatt treatment: energy-dependent nucleon form factors and
 * quadratic tensor terms in the zeroth/first Legendre coefficients. Combine
 * these as (h0 R0 - h1 R1/3)/(h0 - h1/3) for the transport correction.
 * This reduced prescription does not include the full Horowitz Eq.12 recoil
 * or sign-dependent interference terms. It is identical for nu and antinu;
 * sign remains validated for API compatibility, including grouped nux (0).
 * target=1 proton, 2 neutron. This is not recoil energy redistribution.
 */
static inline double nrpyl_wm_scattering(const double E,const int sign,const int target) {
  if(!robust_isfinite(E) || E<0.0 || sign < -1 || sign>1 || (target!=1 && target!=2)) return NAN;
  double v,a,f,v0,a0,f0;
  nrpyl_wm_form_factors(E,target,&v,&a,&f);
  nrpyl_wm_form_factors(0.0,target,&v0,&a0,&f0);
  const double e=E/NRPyLeakage_WM_mass_MeV;
  const double h0=v0*v0+3.0*a0*a0, h1=v0*v0-a0*a0;
  /* Keep the weighted numerators directly to avoid dividing by h1, which
   * may vanish for configurable couplings. This is algebraically the same
   * transport combination as nuX's two Legendre correction factors. */
  const double p0=v*v+3.0*a*a+1.5*(e*f)*(e*f)+2.0*e*e*v*f;
  const double p1=v*v-a*a-2.0*(e*f)*(e*f)-4.0*e*e*v*f;
  return (p0-p1/3.0)/(h0-h1/3.0);
}

/* Shared normalized correction moments. Panels resolve FD edges independently
 * of degeneracy. A common exp(eta) is cancelled in dilute tails before any
 * arithmetic, so finite grey ratios survive emissivity underflow. No moments
 * or blocking factors from the old model are recomputed or replaced here. */
static inline int nrpyl_wm_integrate_factors(
      const double T,const double a,const double b,const double eta,
      const int sign,const int target,double *N,double *Q) {
  if(!robust_isfinite(T) || !(T>0.0) || !robust_isfinite(a) || a<0.0 || !robust_isfinite(b) || b<0.0
     || !robust_isfinite(eta) || sign < -1 || sign>1
     || target<1 || target>3 || (target==3 && sign==0)) return 1;
  /* Above the ordinary panel range, double the panel widths in the occupied
   * bulk, then resolve the Fermi edge on the original thermal scale. Work is
   * logarithmic in eta, rather than rejecting otherwise valid cold states.
   * Normalize common powers before accumulation to avoid eta^5 overflow.
   * Keep the ordinary branch's arithmetic unchanged. */
  const int degenerate=eta>1.e4;
  const double scale=degenerate ? fmax(eta,fmax(a,b)) : 1.0;
  const double edge=eta-48.0;
  const double xmax=fmax(48.0,eta+48.0);
  const int panels=degenerate ? 0 : (int)ceil(xmax/4.0);
  double denN=0.0,denQ=0.0,numN=0.0,numQ=0.0;
  double next=0.0;
  for(int p=0;degenerate ? next<xmax : p<panels;++p) {
    const double lo=degenerate ? next : xmax*p/panels;
    const double hi=degenerate
        ? (lo<edge ? lo+fmin(fmax(4.0,lo),edge-lo)
                   : fmin(xmax,lo+4.0))
        : xmax*(p+1)/panels;
    /* At extreme eta, a thermal-width step can round back to lo. The whole
     * remaining edge is then below double relative resolution. */
    if(!(hi>lo)) break;
    const double half=0.5*(hi-lo);
    const double mid=degenerate ? lo+half : 0.5*(hi+lo);
    next=hi;
    for(int i=0;i<8;++i) for(int side=-1;side<=1;side+=2) {
      const double x=mid+side*half*nrpyl_wm_x[i];
      const double z=x-eta;
      const double fd=eta < -500.0 ? exp(-x)
          : exp(-fmax(z,0.0))/(1.0+exp(-fabs(z)));
      const double y=degenerate ? x/scale : x;
      const double energy_over_T=degenerate ? y+a/scale : x+a;
      const double shifted=degenerate ? energy_over_T+b/scale : x+a+b;
      const double polynomial=target==3 ? y*y*shifted*shifted : y*y*y*y;
      const double weight=(degenerate ? half/eta : half)*nrpyl_wm_w[i]*fd*polynomial;
      const double energy=degenerate ? T*x+T*a : T*energy_over_T;
      const double factor=target==3 ? nrpyl_wm_absorption(energy,sign)
                                    : nrpyl_wm_scattering(T*x,sign,target);
      denN+=weight; denQ+=weight*energy_over_T;
      numN+=weight*factor; numQ+=weight*energy_over_T*factor;
    }
  }
  *N=numN/denN; *Q=numQ/denQ;
  return !robust_isfinite(*N) || !robust_isfinite(*Q) || *N<0.0 || *Q<0.0;
}

/** Ratios for beta x²(x+a+b)² FD(x,eta) moments; extra (x+a) for energy. */
static inline int nrpyl_wm_beta_factors(
      double T,double a,double b,double eta,int sign,double *N,double *Q) {
  return nrpyl_wm_integrate_factors(T,a,b,eta,sign,3,N,Q);
}

/** Ratios for scattering FD x^4 (number) and x^5 (energy) moments. */
static inline int nrpyl_wm_scattering_factors(
      double T,double eta,int sign,int target,double *N,double *Q) {
  return nrpyl_wm_integrate_factors(T,0.0,0.0,eta,sign,target,N,Q);
}

/* Local table [species][number/energy][proton/neutron]. The macro retains
 * exactly the old expression when disabled, including its evaluation order. */
#if NRPyLeakage_enable_weak_magnetism_sc
#define NRPYL_WM_SCATTER(value,s,m,t) ((value)*wm_sc[(s)][(m)][(t)])
static inline int nrpyl_wm_scattering_table(
      double T,double eta_nue,double eta_anue,double wm_sc[3][2][2]) {
  const double eta[3]={eta_nue,eta_anue,0.0};
  for(int s=0;s<3;++s) for(int t=0;t<2;++t)
    if(nrpyl_wm_scattering_factors(T,eta[s],s==0?1:(s==1?-1:0),t+1,
                                 &wm_sc[s][0][t],&wm_sc[s][1][t])) return 1;
  return 0;
}
#else
#define NRPYL_WM_SCATTER(value,s,m,t) (value)
#endif

#endif
