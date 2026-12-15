#ifndef GHL_SCALED_POSITIVE_H_
#define GHL_SCALED_POSITIVE_H_

#include <math.h>

/*
 * Private arithmetic for validated nonnegative inputs. Keeping the exponent
 * separate extends the intermediate range without changing the significand
 * precision. Nonzero mantissas have magnitude in [0.5, 1). Sums and
 * differences may carry a signed intermediate through cancellation.
 */
typedef struct {
  double mantissa;
  int exponent;
} ghl_scaled_positive;

static inline ghl_scaled_positive ghl_scaled_positive_from_double(const double value) {
  if(value == 0.0) {
    const ghl_scaled_positive zero = { 0.0, 0 };
    return zero;
  }
  ghl_scaled_positive result;
  result.mantissa = frexp(value, &result.exponent);
  return result;
}

static inline ghl_scaled_positive ghl_scaled_positive_multiply(
      const ghl_scaled_positive left,
      const ghl_scaled_positive right) {
  if(left.mantissa == 0.0 || right.mantissa == 0.0) {
    const ghl_scaled_positive zero = { 0.0, 0 };
    return zero;
  }
  int normalization;
  const double mantissa = frexp(left.mantissa * right.mantissa, &normalization);
  const ghl_scaled_positive result
        = { mantissa, left.exponent + right.exponent + normalization };
  return result;
}

/* A signed mantissa represents a loss when accumulating net sources. */
static inline ghl_scaled_positive ghl_scaled_positive_add(
      const ghl_scaled_positive left,
      const ghl_scaled_positive right) {
  if(left.mantissa == 0.0) {
    return right;
  }
  if(right.mantissa == 0.0) {
    return left;
  }
  const ghl_scaled_positive *larger = &left, *smaller = &right;
  if(right.exponent > left.exponent) {
    larger = &right;
    smaller = &left;
  }
  const double mantissa
        = larger->mantissa
          + scalbn(smaller->mantissa, smaller->exponent - larger->exponent);
  int normalization;
  const double normalized = frexp(mantissa, &normalization);
  const ghl_scaled_positive result = { normalized, larger->exponent + normalization };
  return result;
}

/* The denominator must be strictly positive. */
static inline ghl_scaled_positive ghl_scaled_positive_ratio(
      const ghl_scaled_positive numerator,
      const ghl_scaled_positive denominator) {
  if(numerator.mantissa == 0.0) {
    const ghl_scaled_positive zero = { 0.0, 0 };
    return zero;
  }
  int normalization;
  const double mantissa
        = frexp(numerator.mantissa / denominator.mantissa, &normalization);
  const ghl_scaled_positive result
        = { mantissa, numerator.exponent - denominator.exponent + normalization };
  return result;
}

/*
 * Refine 1 - (a * b) / (c * d) near unity. The approximate balance also
 * screens out zero products and ratios whose exponents are far apart.
 * Align the product exponents, then keep the rounding error of the
 * numerator product when subtracting it from the denominator product.
 */
static inline double ghl_scaled_product_balance(
      const double balance,
      const double a,
      const double b,
      const double c,
      const double d) {
  if(fabs(balance) <= 0.125) {
    int a_exp, b_exp, c_exp, d_exp;
    const double a_mantissa = frexp(a, &a_exp);
    const double b_mantissa = frexp(b, &b_exp);
    const double c_mantissa = frexp(c, &c_exp);
    const double d_mantissa = frexp(d, &d_exp);
    const double aligned_a = scalbn(a_mantissa, a_exp + b_exp - c_exp - d_exp);
    const double numerator = aligned_a * b_mantissa;
    const double correction = fma(-aligned_a, b_mantissa, numerator);
    const double difference = fma(c_mantissa, d_mantissa, -numerator) + correction;
    return difference / (c_mantissa * d_mantissa);
  }
  return balance;
}

/*
 * Convert a signed significand and binary exponent with a positive scale.
 * Split a nonnormal scale before multiplying so the intermediate retains
 * its precision even if the final result is normal.
 */
static inline double ghl_scaled_to_double_times(
      const double mantissa,
      const int exponent,
      const double scale) {
  if(scale == 1.0) {
    return scalbn(mantissa, exponent);
  }
  int scale_exponent;
  const double scale_mantissa = frexp(scale, &scale_exponent);
  return scalbn(scale_mantissa * mantissa, exponent + scale_exponent);
}

/* Align before subtracting so cancellation can yield a representable result. */
static inline double ghl_scaled_positive_difference_times(
      const ghl_scaled_positive left,
      const ghl_scaled_positive right,
      const double scale) {
  /*
   * An exact zero has no meaningful exponent. Aligning a tiny nonzero
   * operand with the zero sentinel can underflow before scaling.
   */
  if(right.mantissa == 0.0) {
    return ghl_scaled_to_double_times(left.mantissa, left.exponent, scale);
  }
  if(left.mantissa == 0.0) {
    return -ghl_scaled_to_double_times(right.mantissa, right.exponent, scale);
  }
  const int exponent = left.exponent > right.exponent ? left.exponent : right.exponent;
  const double difference = scalbn(left.mantissa, left.exponent - exponent)
                            - scalbn(right.mantissa, right.exponent - exponent);
  return ghl_scaled_to_double_times(difference, exponent, scale);
}
static inline double ghl_scaled_positive_difference(
      const ghl_scaled_positive left,
      const ghl_scaled_positive right) {
  return ghl_scaled_positive_difference_times(left, right, 1.0);
}
#endif // GHL_SCALED_POSITIVE_H_
