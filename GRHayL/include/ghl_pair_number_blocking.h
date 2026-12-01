#ifndef GHL_PAIR_NUMBER_BLOCKING_H
#define GHL_PAIR_NUMBER_BLOCKING_H

#include "ghl.h"
#include "ghl_nrpyleakage_medium.h"
#include "ghl_scaled_positive.h"
#include <stdbool.h>

/* Grey interpolation for final-state electron/positron blocking. Write P
 * for the product of the two mean energies relative to their LTE values.
 * The squared weight keeps both the value and slope at the LTE anchor.
 * For hard spectra it recovers the isotropic unblocked inverse number rate
 * (beta*C/9)*J_e*J_a. Only a positive unblocking increment is admitted. */
static inline double ghl_pair_number_unblocking_excess(double unblocked, double anchor) {
  /* The material builder routes zero anchors and out-of-range ratios to
   * the absolute inverse coefficient before requesting this interpolation. */
  return unblocked > anchor ? (unblocked - anchor) / anchor : 0.0;
}

static inline double
ghl_pair_hard_fraction(double number_product, double energy_product) {
  return energy_product > number_product ? 1.0 - number_product / energy_product : 0.0;
}

static inline double ghl_pair_scaled_hard_fraction(ghl_scaled_positive mean_product) {
  return mean_product.exponent > 0
               ? 1.0 - scalbn(1.0 / mean_product.mantissa, -mean_product.exponent)
               : 0.0;
}

/* An active inverse number reaction with positive unblocking needs the
 * corresponding material scale. */
static inline bool ghl_pair_number_blocking_scale_missing(
      double number_emissivity,
      double excess,
      double scale) {
  return number_emissivity > 0.0 && excess > 0.0 && scale == 0.0;
}

/* For f_s(E) <= p_s, the zeroth spectral moment satisfies
 * M0_s <= cbrt(3 M2_s p_s^2). The isotropic massless kernel then bounds
 * the fractional suppression of inverse number loss by
 * scale^4 * sum_s(n_s*cbrt(n_partner*p_partner^2)) / (J_e*J_a).
 * See docs/raw/NRPyLeakage_pair_rates.md for the normalization. */
double ghl_pair_number_blocking_scale_cgs(double T, double mu_e);

typedef struct {
  double factor, term[2];
  bool limited, kink;
} ghl_pair_inverse_bound;

/* Extended-range path for a single nonnegative term of the suppression.
 * Any term >= 1 makes the physical lower bound on loss vacuous. */
static inline double ghl_pair_blocking_term_scaled(
      double scale,
      double n,
      double partner_n,
      double peak,
      const double J[2]) {
  const ghl_scaled_positive a = ghl_scaled_positive_from_double(scale);
  const ghl_scaled_positive a2 = ghl_scaled_positive_multiply(a, a);
  const ghl_scaled_positive p = ghl_scaled_positive_from_double(peak);
  const ghl_scaled_positive arg = ghl_scaled_positive_multiply(
        ghl_scaled_positive_from_double(partner_n), ghl_scaled_positive_multiply(p, p));
  ghl_scaled_positive root
        = ghl_scaled_positive_from_double(cbrt(scalbn(arg.mantissa, arg.exponent % 3)));
  root.exponent += arg.exponent / 3;
  const ghl_scaled_positive numerator = ghl_scaled_positive_multiply(
        ghl_scaled_positive_multiply(a2, a2),
        ghl_scaled_positive_multiply(ghl_scaled_positive_from_double(n), root));
  const ghl_scaled_positive denominator = ghl_scaled_positive_multiply(
        ghl_scaled_positive_from_double(J[0]), ghl_scaled_positive_from_double(J[1]));
  const ghl_scaled_positive term = ghl_scaled_positive_ratio(numerator, denominator);
  return term.exponent > 0 ? 1.0 : scalbn(term.mantissa, term.exponent);
}

static inline ghl_pair_inverse_bound ghl_pair_inverse_number_floor(
      double scale,
      const double n[2],
      const double J[2],
      const double peak[2],
      double proposed,
      double free_factor) {
  ghl_pair_inverse_bound bound = { .factor = proposed };
  if(bound.factor >= free_factor || n[0] == 0.0 || n[1] == 0.0) {
    return bound;
  }
  const double remaining = (free_factor - bound.factor) / free_factor;
  const double scale2 = scale * scale;
  const double scale4 = scale2 * scale2, energy = J[0] * J[1];
  const double common = scale4 / energy;
  const double p[2] = { peak[0] > 0.0 ? peak[0] : 1.0, peak[1] > 0.0 ? peak[1] : 1.0 };
  const double arg[2] = { (n[1] * p[1]) * p[1], (n[0] * p[0]) * p[0] };
  const double w[2] = { common * n[0], common * n[1] };
  if(isnormal(scale4) && isnormal(energy) && isnormal(common) && isnormal(arg[0])
     && isnormal(arg[1]) && isnormal(w[0]) && isnormal(w[1])) {
    /* Positive terms: if either alone exceeds the allowed suppression, the
     * lower bound cannot change the rate. Compare cubes before taking roots. */
    const double threshold = remaining * remaining * remaining;
    for(int s = 0; s < 2; ++s) {
      if(w[s] * (w[s] * (w[s] * arg[s])) > threshold) {
        return bound;
      }
    }
    for(int s = 0; s < 2; ++s) {
      bound.term[s] = w[s] * cbrt(arg[s]);
    }
  }
  else {
    for(int s = 0; s < 2; ++s) {
      bound.term[s] = ghl_pair_blocking_term_scaled(scale, n[s], n[1 - s], p[1 - s], J);
    }
  }
  const double floor = free_factor * (1.0 - (bound.term[0] + bound.term[1]));
  bound.kink = floor == bound.factor;
  bound.limited = floor > bound.factor;
  if(bound.limited) {
    bound.factor = floor;
  }
  return bound;
}

static inline ghl_pair_inverse_bound ghl_pair_inverse_number_bound(
      double scale,
      const double n[2],
      const double J[2],
      const double peak[2],
      double excess,
      double hard) {
  return ghl_pair_inverse_number_floor(
        scale, n, J, peak, 1.0 + excess * hard * hard, 1.0 + excess);
}

/* All arguments use the caller's number, energy and time units. */
ghl_pair_inverse_material ghl_pair_prepare_inverse_material(
      double T,
      double mu_e,
      double free_number,
      double number_anchor);
/* Derivatives for unsupplied widths. Number entries include the derivative
 * of J_e J_a; energy entries differentiate the coefficient with respect to
 * each log mean energy, before applying the external moment factors. */
typedef struct {
  double number_J[2], number_n[2], energy[2][2];
  bool kink;
} ghl_pair_inverse_slopes;

ghl_error_codes_t ghl_pair_inverse_coefficients(
      const ghl_pair_inverse_material *material,
      double blocking_scale,
      const double n[2],
      const double J[2],
      const double n_eq[2],
      const double J_eq[2],
      const double peak[2],
      const double width[2],
      const double lte_width[2],
      const double anchor[3],
      double inverse[3],
      ghl_pair_inverse_slopes *slopes);

#endif
