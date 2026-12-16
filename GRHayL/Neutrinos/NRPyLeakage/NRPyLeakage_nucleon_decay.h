#ifndef NRPYLEAKAGE_NUCLEON_DECAY_H_
#define NRPYLEAKAGE_NUCLEON_DECAY_H_

#include "NRPyLeakage_nucleon_blocking.h"
#include <limits.h>

#ifndef NRPyLeakage_cc_quadrature_step
#define NRPyLeakage_cc_quadrature_step 2.0
#endif

static inline ghl_error_codes_t nrpyl_cc_decay_window(
      const double T,
      const double mu_e,
      const double eta_nu,
      const int sign,
      const double q,
      const double step,
      double *hi,
      int *panels) {
  if(!(T > 0.0) || !robust_isfinite(T) || !robust_isfinite(mu_e)
     || !robust_isfinite(eta_nu) || !robust_isfinite(q) || (sign != 1 && sign != -1)
     || !(step > 0.0) || !robust_isfinite(step)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *hi = (-sign * q - NRPyLeakage_m_e_c2) / T;
  *panels = 0;
  if(*hi <= 0.0) {
    return ghl_success;
  }
  /* The positive bounds also reject an infinite window or panel count. */
  const double count = ceil(*hi / step);
  if(*hi > 1.e6 || !(count >= 1. && count <= INT_MAX)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *panels = (int)count;
  return ghl_success;
}

typedef enum {
  nrpyl_cc_decay_material_emission = 0,
  nrpyl_cc_decay_blocked_emission = 1,
  nrpyl_cc_decay_inverse_absorption = 2
} nrpyl_cc_decay_mode;

/* All quadrature weights and occupations are nonnegative. Check both
 * moments before publishing either one, including on the vector path. */
static inline ghl_error_codes_t nrpyl_decay_publish(
      double en,
      double ee,
      double in,
      double ie,
      double mn,
      double me,
      double emission[2],
      double inverse[2],
      double material[2]) {
  const double moments[] = { en, ee, in, ie, mn, me };
  for(size_t i = 0; i < sizeof moments / sizeof *moments; ++i) {
    if(!robust_isfinite(moments[i]) || moments[i] < 0.) {
      return ghl_error_nrpyleakage_medium_invalid;
    }
  }
  if(emission != NULL) {
    emission[0] = en;
    emission[1] = ee;
  }
  inverse[0] = in;
  inverse[1] = ie;
  if(material != NULL) {
    material[0] = mn;
    material[1] = me;
  }
  return ghl_success;
}

static inline ghl_error_codes_t nrpyl_decay_publish_pair(
      double n,
      double e,
      double log_n,
      double log_e,
      double *number,
      double *energy,
      double logs[2]) {
  if(logs != NULL) {
    if((!robust_isfinite(log_n) && log_n != -INFINITY)
       || (!robust_isfinite(log_e) && log_e != -INFINITY)) {
      return ghl_error_nrpyleakage_medium_invalid;
    }
    logs[0] = log_n;
    logs[1] = log_e;
    *number = *energy = 0.;
    return ghl_success;
  }
  n += exp(log_n);
  e += exp(log_e);
  if(!robust_isfinite(n) || !robust_isfinite(e) || n < 0. || e < 0.) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *number = n;
  *energy = e;
  return ghl_success;
}

static inline bool nrpyl_decay_positive(double value) {
  return value > 0. && robust_isfinite(value);
}

/* Orders two and three are fixed valid keys. The fits can overflow at
 * large degeneracy, so validate their values before division. */
static inline bool nrpyl_decay_normalization(double eta, double *F2, double *F3) {
  NRPyLeakage_Fermi_Dirac_integrals(2, eta, F2);
  NRPyLeakage_Fermi_Dirac_integrals(3, eta, F3);
  return nrpyl_decay_positive(*F2) && nrpyl_decay_positive(*F3);
}

static inline bool nrpyl_decay_vector_window(double z0, double hi, bool avx2) {
  return fabs(z0) <= 256.0 && fabs(z0 + hi) <= 256.0 && avx2;
}

/* logs[weight][mode] contains the dimensional-scale-free logarithms.
 * Supplying only logs requests all three modes on the scalar path. */
ghl_error_codes_t nrpyl_cc_decay_integrate(
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      double emission[2],
      double inverse[2],
      double material[2],
      double logs[2][3]);

static inline ghl_error_codes_t nrpyl_cc_decay_joint_moments(
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      double emission[2],
      double inverse[2],
      double material[2]) {
  return nrpyl_cc_decay_integrate(
        T, mu_e, eta, sign, q, emission, inverse, material, NULL);
}

/* Nucleon beta decay and the inverse reactions.
 * sign=+1 gives p -> n + e+ + nu_e, sign=-1 gives n -> p + e- + anti-nu_e.
 * L=-E-sign*q > m_e. The selected mode gives a dimensionless moment.
 * Nucleon response factors and weak normalization belong to the caller.
 * The weak-magnetism and recoil corrections for capture do not apply here.
 */
static inline ghl_error_codes_t nrpyl_cc_decay_moments_with_logs(
      const double T,
      const double mu_e,
      const double eta_nu,
      const int sign,
      const double q,
      const nrpyl_cc_decay_mode mode,
      double *number,
      double *energy,
      double logs[2]) {
  if((unsigned)mode > nrpyl_cc_decay_inverse_absorption) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  double moments[2][3];
  const ghl_error_codes_t error
        = nrpyl_cc_decay_integrate(T, mu_e, eta_nu, sign, q, NULL, NULL, NULL, moments);
  if(error != ghl_success) {
    return error;
  }
  return nrpyl_decay_publish_pair(
        0., 0., moments[0][mode], moments[1][mode], number, energy, logs);
}

static inline ghl_error_codes_t nrpyl_cc_decay_moments(
      double T,
      double mu_e,
      double eta_nu,
      int sign,
      double q,
      nrpyl_cc_decay_mode mode,
      double *number,
      double *energy) {
  return nrpyl_cc_decay_moments_with_logs(
        T, mu_e, eta_nu, sign, q, mode, number, energy, NULL);
}

#endif // NRPYLEAKAGE_NUCLEON_DECAY_H_
