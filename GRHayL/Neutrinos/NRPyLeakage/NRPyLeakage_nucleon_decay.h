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
  if(!nrpyl_valid_beta_inputs(T, mu_e, eta_nu, sign, q) || !robust_isfinite(step)
     || !(step > 0.0)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *hi = (-sign * q - NRPyLeakage_m_e_c2) / T;
  *panels = 0;
  if(*hi <= 0.0) {
    return ghl_success;
  }
  // The positive bounds also reject an infinite window or panel count.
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

/**
 * All quadrature weights and occupations are nonnegative. Check the number
 * and energy moments before writing any result.
 */
static inline ghl_error_codes_t nrpyl_decay_publish(
      double en,
      double ee,
      double in,
      double ie,
      double emission[2],
      double inverse[2]) {
  const double moments[] = { en, ee, in, ie };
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
  return ghl_success;
}

static inline bool nrpyl_decay_positive(double value) {
  return value > 0. && robust_isfinite(value);
}

/**
 * Orders two and three are fixed valid keys. The fits can overflow at
 * large degeneracy, so validate their values before division.
 */
static inline bool nrpyl_decay_normalization(double eta, double *F2, double *F3) {
  NRPyLeakage_Fermi_Dirac_integrals(2, eta, F2);
  NRPyLeakage_Fermi_Dirac_integrals(3, eta, F3);
  return nrpyl_decay_positive(*F2) && nrpyl_decay_positive(*F3);
}

/**
 * sign=+1 gives p -> n + e+ + nu_e, sign=-1 gives n -> p + e- + anti-nu_e.
 * Supply logs[weight][mode] for the dimensionless moments. With inverse
 * output, compute the blocked and inverse modes and return rates in linear units.
 * With inverse == NULL, return all three modes in logs only.
 */
ghl_error_codes_t nrpyl_cc_decay_integrate(
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      double emission[2],
      double inverse[2],
      double logs[2][3]);

#endif // NRPYLEAKAGE_NUCLEON_DECAY_H_
