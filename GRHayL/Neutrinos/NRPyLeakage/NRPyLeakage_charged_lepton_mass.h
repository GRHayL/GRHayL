#ifndef NRPYLEAKAGE_CHARGED_LEPTON_MASS_H_
#define NRPYLEAKAGE_CHARGED_LEPTON_MASS_H_

#include <limits.h>

#include <ghl_build_config.h>
#include "ghl_nrpyleakage.h"
#include "ghl_nrpyleakage_weak_magnetism.h"

/* Opt-in; configured public headers and library sources share this value. */
#ifndef NRPyLeakage_enable_charged_lepton_mass
#define NRPyLeakage_enable_charged_lepton_mass 0
#endif
/* Static-nucleon thermal rates by default (Bruenn/nuX convention).
 * The optional cold-target phase-space model uses exact two-body thresholds,
 * but retains static energies in occupations: NOT a recoil redistribution. */
#ifndef NRPyLeakage_cc_free_nucleon_kinematics
#define NRPyLeakage_cc_free_nucleon_kinematics 0
#endif
#if NRPyLeakage_enable_charged_lepton_mass && NRPyLeakage_cc_free_nucleon_kinematics && NRPyLeakage_enable_weak_magnetism_ab
#error "CM phase space and charged-current weak magnetism both contain recoil; select one"
#endif
#ifndef NRPyLeakage_cc_quadrature_step
#define NRPyLeakage_cc_quadrature_step 2.0
#endif

/* Masses in MeV; use the actual proton mass, not the mean nucleon mass. */
#define NRPYL_CC_PROTON_MASS 938.27208816
#define NRPYL_CC_NEUTRON_MASS 939.56542052

static inline double nrpyl_cc_vacancy(const double z) {
  if(z > 0.0) { const double e = exp(-z); return e/(1.0+e); }
  return 1.0/(1.0+exp(z));
}

static inline double nrpyl_cc_log_vacancy(const double z) {
  return z > 0.0 ? -z-log1p(exp(-z)) : -log1p(exp(z));
}

static inline double nrpyl_cc_log_add(const double a, const double b) {
  if(a == -INFINITY) return b;
  return fmax(a,b)+log1p(exp(-fabs(a-b)));
}

/* E_l p_l, with a factored radicand to avoid threshold cancellation. */
static inline double nrpyl_cc_lepton_phase(const double energy, const double mass) {
  if(energy <= mass) return 0.0;
  return energy*sqrt((energy-mass)*(energy+mass));
}

/* Exact invariant threshold for a massless projectile on a stationary target.
 * Factored expression avoids subtracting squared nucleon rest masses. */
static inline double nrpyl_cc_two_body_threshold(
    const double initial_mass, const double final_mass, const double lepton_mass) {
  const double gap = final_mass-initial_mass+lepton_mass;
  return fmax(0.0, gap*(1.0+gap/(2.0*initial_mass)));
}

static inline double nrpyl_cc_threshold(const int sign, const double q,
                                       const double mass, const int free_target) {
  if(!free_target) return fmax(0.0,mass-sign*q);
  const double initial = sign > 0 ? NRPYL_CC_NEUTRON_MASS : NRPYL_CC_PROTON_MASS;
  return nrpyl_cc_two_body_threshold(initial,initial-sign*q,mass);
}

/* The common phase factor must be used in BOTH inverse reactions. The thermal
 * default has E_l=E_nu+sign*q. Optional cold-target kinematics replace only
 * phase space by E_l* p_l* in the CM frame, giving the exact threshold and
 * square-root onset. It is not an exact finite-temperature nucleon response.
 * q remains the existing EOS/kinetic-population reconciliation; no new mean
 * field, effective-mass input, or absolute chemical-potential offset is added. */
static inline double nrpyl_cc_phase(const double energy, const int sign,
    const double q, const double mass, const int free_target) {
  const double threshold = nrpyl_cc_threshold(sign,q,mass,free_target);
  if(energy < threshold) return 0.0;
  if(!free_target) return nrpyl_cc_lepton_phase(energy+sign*q,mass);
  const double initial = sign > 0 ? NRPYL_CC_NEUTRON_MASS : NRPYL_CC_PROTON_MASS;
  const double root_s = sqrt(initial*(initial+2.0*energy));
  /* E_l* - m_l from the invariant distance to threshold, without cancellation. */
  const double gap = mass-sign*q;
  const double raw_threshold = gap*(1.0+gap/(2.0*initial));
  const double final = initial-sign*q;
  const double excess_s = 2.0*initial*(energy-raw_threshold);
  const double el_minus_m = excess_s*(root_s+final-mass)
                         /(2.0*root_s*(root_s+final+mass));
  return nrpyl_cc_lepton_phase(mass+fmax(0.0,el_minus_m),mass);
}

/* mode=0: material emission; mode=1: emission with neutrino blocking;
 * mode=2: ordinary absorption averaged over FD neutrinos, NOT stimulated.
 * Number and energy moments are dimensionless (T^5/T^6 emission, T^2 opacity
 * factors supplied by existing callers). GL8 on squared local coordinates
 * resolves the threshold root; panels are at most step*T wide. */
static inline ghl_error_codes_t nrpyl_cc_massive_moments(
    const double T, const double mu_e, const double eta_nu, const int sign,
    const double q, const int mode, double *number, double *energy) {
  const double step = NRPyLeakage_cc_quadrature_step;
  if(!(T > 0.0) || !isfinite(T) || !isfinite(mu_e) || !isfinite(eta_nu)
     || !isfinite(q) || (sign != 1 && sign != -1) || mode < 0 || mode > 2
     || !robust_isfinite(step) || !(step > 0.0))
    return ghl_error_nrpyleakage_blocking;
  const double mass = NRPyLeakage_m_e_c2;
  const int free_target = NRPyLeakage_cc_free_nucleon_kinematics;
  if(free_target && !((sign > 0 ? NRPYL_CC_NEUTRON_MASS : NRPYL_CC_PROTON_MASS)-sign*q > 0.0))
    return ghl_error_nrpyleakage_blocking;
  const double lo = nrpyl_cc_threshold(sign,q,mass,free_target)/T;
  const double shift = sign*q/T;
  const double eta_e = sign*mu_e/T;
  /* With blocking, opposite exponential tails can cancel up to the larger
   * Fermi surface. Include BOTH surfaces even when emission is very small. */
  const double populated = mode == 0 ? eta_e-shift : fmax(eta_nu,eta_e-shift);
  const double hi = fmax(lo,fmax(0.0,populated))+48.0;
  if(!isfinite(hi) || !(hi > lo) || hi-lo > 1.e6) return ghl_error_nrpyleakage_blocking;
  /* Validate before narrowing to int or dividing by the count. Invalid
   * convergence settings must not skip integration and publish zero rates. */
  const double panel_count = ceil((hi-lo)/step);
  if(!robust_isfinite(panel_count) || panel_count < 1.0 || panel_count > INT_MAX)
    return ghl_error_nrpyleakage_blocking;
  const int panels = (int)panel_count;
  const double width = (hi-lo)/panels;
  const double nodes[8] = { .0198550717512319,.101666761293187,.237233795041836,
    .408282678752175,.591717321247825,.762766204958164,.898333238706813,.980144928248768 };
  const double weights[8] = { .0506142681451881,.111190517226687,.156853322938944,
    .181341891689181,.181341891689181,.156853322938944,.111190517226687,.0506142681451881 };
  double N=0.0, E=0.0, log_N=-INFINITY, log_E=-INFINITY;
  /* Factor out exp(eta_nu) in dilute absorption before normalization. */
  const int dilute = mode == 2 && eta_nu < -40.0;
  for(int panel=0;panel<panels;++panel) {
    const double left=lo+panel*width;
    for(int i=0;i<8;++i) {
      const double u=nodes[i], x=left+width*u*u;
      const double phase=nrpyl_cc_phase(T*x,sign,q,mass,free_target)/(T*T);
      double occupation;
      if(mode == 2) {
        const double fnu = dilute ? exp(-x) : nrpyl_cc_vacancy(x-eta_nu);
        occupation=fnu*nrpyl_cc_vacancy(eta_e-x-shift);
      } else {
        occupation=nrpyl_cc_vacancy(x+shift-eta_e);
        if(mode == 1) occupation*=nrpyl_cc_vacancy(eta_nu-x);
      }
      const double prefactor=weights[i]*2.0*width*u*x*x*phase;
      double value=prefactor*occupation;
      /* A tiny occupation can underflow before its large energy polynomial
       * lifts the physical integrand into the representable range. */
      if(occupation < 1.e-250 && prefactor > 0.0) {
        double log_occupation;
        if(mode == 2)
          log_occupation=(dilute ? -x : nrpyl_cc_log_vacancy(x-eta_nu))
                        +nrpyl_cc_log_vacancy(eta_e-x-shift);
        else {
          log_occupation=nrpyl_cc_log_vacancy(x+shift-eta_e);
          if(mode == 1) log_occupation+=nrpyl_cc_log_vacancy(eta_nu-x);
        }
        double log_value=log(prefactor)+log_occupation;
#if NRPyLeakage_enable_weak_magnetism_ab
        log_value+=log(nrpyl_wm_absorption(T*x,sign));
#endif
        /* Sum tiny contributions before rounding to double, independently
         * for number and energy: N may underflow while E is representable. */
        log_N=nrpyl_cc_log_add(log_N,log_value);
        log_E=nrpyl_cc_log_add(log_E,log_value+log(x));
        continue;
      }
#if NRPyLeakage_enable_weak_magnetism_ab
      value *= nrpyl_wm_absorption(T*x,sign);
#endif
      N+=value; E+=value*x;
    }
  }
  if(mode == 2) {
    double F2=2.0,F3=6.0;
    if(!dilute) {
      (void)NRPyLeakage_Fermi_Dirac_integrals(2,eta_nu,&F2);
      (void)NRPyLeakage_Fermi_Dirac_integrals(3,eta_nu,&F3);
    }
    N/=F2; E/=F3;
    log_N-=log(F2); log_E-=log(F3);
  }
  N+=exp(log_N); E+=exp(log_E);
  if(!isfinite(N) || !isfinite(E) || N<0.0 || E<0.0)
    return ghl_error_nrpyleakage_blocking;
  *number=N; *energy=E;
  return ghl_success;
}
#endif
