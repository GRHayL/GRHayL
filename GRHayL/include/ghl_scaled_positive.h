#ifndef GHL_SCALED_POSITIVE_H_
#define GHL_SCALED_POSITIVE_H_

#include <math.h>

/* Private arithmetic for validated nonnegative inputs. Keeping the exponent
 * separate extends the intermediate range without changing the significand
 * precision. Nonzero mantissas are normalized to [0.5, 1). */
typedef struct {
  double mantissa;
  int exponent;
} ghl_scaled_positive;

static inline ghl_scaled_positive ghl_scaled_positive_from_double(const double value) {
  if(value == 0.0) {
    return (ghl_scaled_positive){ 0.0, 0 };
  }
  ghl_scaled_positive result;
  result.mantissa = frexp(value, &result.exponent);
  return result;
}

static inline ghl_scaled_positive ghl_scaled_positive_multiply(
      const ghl_scaled_positive left,
      const ghl_scaled_positive right) {
  if(left.mantissa == 0.0 || right.mantissa == 0.0) {
    return (ghl_scaled_positive){ 0.0, 0 };
  }
  int normalization;
  const double mantissa = frexp(left.mantissa * right.mantissa, &normalization);
  return (ghl_scaled_positive){ mantissa,
                                left.exponent + right.exponent + normalization };
}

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
  return (ghl_scaled_positive){ normalized, larger->exponent + normalization };
}

/* The denominator must be strictly positive. */
static inline ghl_scaled_positive ghl_scaled_positive_ratio(
      const ghl_scaled_positive numerator,
      const ghl_scaled_positive denominator) {
  if(numerator.mantissa == 0.0) {
    return (ghl_scaled_positive){ 0.0, 0 };
  }
  int normalization;
  const double mantissa
        = frexp(numerator.mantissa / denominator.mantissa, &normalization);
  return (ghl_scaled_positive){ mantissa, numerator.exponent - denominator.exponent
                                                + normalization };
}

/* Align before subtracting so cancellation can yield a representable result. */
static inline double ghl_scaled_positive_difference(
      const ghl_scaled_positive left,
      const ghl_scaled_positive right) {
  const int exponent = left.exponent > right.exponent ? left.exponent : right.exponent;
  const double difference = scalbn(left.mantissa, left.exponent - exponent)
                            - scalbn(right.mantissa, right.exponent - exponent);
  return scalbn(difference, exponent);
}
#endif // GHL_SCALED_POSITIVE_H_
