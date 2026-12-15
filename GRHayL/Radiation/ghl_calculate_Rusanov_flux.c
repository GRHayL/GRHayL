#include "ghl_m1_rusanov_private.h"
#include "ghl_m1_utils.h"

#include <math.h>

double ghl_rusanov_average_finite(const double left, const double right) {
  const double sum = left + right;
  /* Preserve the usual rounding unless the sum overflows before halving. */
  return isfinite(sum) ? 0.5 * sum : 0.5 * left + 0.5 * right;
}

/* The two-state M1/number wrappers and the canonical four-point face core
 * share this scalar kernel, including volume-prepared operands. Their finite
 * input contract does not bound magnitudes below double range. Retry a
 * nonfinite candidate at half scale: the low parts retain cancellation that
 * a rounded physical-flux average can lose at the range boundary. This is
 * needed for the finite endpoints in unit_test_rusanov_flux; rejecting the
 * intermediate instead would change the supported public behavior. */
static double rusanov_half_scaled_candidate(
      const double physical_flux_L,
      const double physical_flux_R,
      const double speed,
      const double jump,
      const double jump_low,
      const bool jump_is_half) {
  const double quarter_L = 0.25 * physical_flux_L;
  const double quarter_R = 0.25 * physical_flux_R;
  const double half_average = quarter_L + quarter_R;
  const double average_part = half_average - quarter_L;
  const double average_low
        = (quarter_L - (half_average - average_part)) + (quarter_R - average_part);

  const double coefficient = jump_is_half ? -0.5 * speed : -0.25 * speed;
  const double half_product = coefficient * jump;
  if(!isfinite(half_product)) {
    return half_product;
  }
  const double product_low = fma(coefficient, jump, -half_product);
  const double half_sum = half_product + half_average;
  const double sum_part = half_sum - half_product;
  const double sum_low
        = (half_product - (half_sum - sum_part)) + (half_average - sum_part);
  const double jump_low_product = coefficient * jump_low;
  return 2.0 * (half_sum + (((sum_low + average_low) + product_low) + jump_low_product));
}

double ghl_rusanov_candidate_finite(
      const double state_L,
      const double state_R,
      const double physical_flux_L,
      const double physical_flux_R,
      const double speed) {
  const double average = ghl_rusanov_average_finite(physical_flux_L, physical_flux_R);
  const double jump = state_R - state_L;
  if(isfinite(jump)) {
    /* If both halves are tiny, combine them at a common binary scale
     * before rounding once to the subnormal range. Scale the smaller
     * factor of the dissipation product to avoid overflow. */
    if(fabs(average) < DBL_MIN && fabsl((long double)speed * jump) < 2.0L * DBL_MIN) {
      const double sum = scalbn(physical_flux_L + physical_flux_R, DBL_MANT_DIG);
      const double product = speed < 1.0 ? scalbn(speed, DBL_MANT_DIG) * jump
                                         : speed * scalbn(jump, DBL_MANT_DIG);
      return scalbn(sum - product, -DBL_MANT_DIG - 1);
    }
    /* Halving a speed below twice DBL_MIN can lose a significant bit
     * even when the rounded half remains nonzero. */
    const double candidate = speed > 0.0 && speed < 2.0 * DBL_MIN
                                   ? fma(-speed, 0.5 * jump, average)
                                   : average - 0.5 * speed * jump;
    if(isfinite(candidate)) {
      /* Near cancellation, recover the rounding errors of both the flux
       * sum and the state jump. An FMA on the rounded jump alone can lose
       * the entire upwind flux across a large contrast. */
      if(fabs(candidate) < 0.5 * fabs(average)) {
        const ghl_m1_compensated_pair delta = ghl_m1_compensated_sum(state_R, -state_L);
        /* Halving a subnormal flux or jump remainder can erase the
         * entire upwind state. Combine both remainders before halving. */
        if(isfinite(physical_flux_L + physical_flux_R)) {
          const ghl_m1_compensated_pair full
                = ghl_m1_compensated_sum(physical_flux_L, physical_flux_R);
          return 0.5 * (fma(-speed, delta.hi, full.hi) + fma(-speed, delta.lo, full.lo));
        }
        const ghl_m1_compensated_pair sum
              = ghl_m1_compensated_sum(0.5 * physical_flux_L, 0.5 * physical_flux_R);
        return fma(-0.5 * speed, delta.hi, sum.hi)
               + fma(-0.5 * speed, delta.lo, sum.lo);
      }
      return candidate;
    }
    /* The product may overflow while its difference from the flux
     * average is small. Preserve the low parts of both operands. */
    const ghl_m1_compensated_pair delta = ghl_m1_compensated_sum(state_R, -state_L);
    return rusanov_half_scaled_candidate(
          physical_flux_L, physical_flux_R, speed, delta.hi, delta.lo, false);
  }
  /* The jump alone overflows; its half and the rounding error of that half
   * are both representable. Keep the low part for cancellation against the
   * physical-flux average. */
  const ghl_m1_compensated_pair delta
        = ghl_m1_compensated_sum(0.5 * state_R, -0.5 * state_L);
  const ghl_m1_compensated_pair sum
        = ghl_m1_compensated_sum(0.5 * physical_flux_L, 0.5 * physical_flux_R);
  const double corrected = fma(-speed, delta.hi, sum.hi) + fma(-speed, delta.lo, sum.lo);
  if(isfinite(corrected)) {
    return corrected;
  }
  /* The first fused result or the rounded average may overflow despite a
   * finite exact result. Retry the complete expression at half scale. */
  return rusanov_half_scaled_candidate(
        physical_flux_L, physical_flux_R, speed, delta.hi, delta.lo, true);
}

ghl_error_codes_t ghl_calculate_Rusanov_flux(
      const double *restrict state_L,
      const double *restrict state_R,
      const double *restrict physical_flux_L,
      const double *restrict physical_flux_R,
      const int component_count,
      const double speed,
      double *restrict flux) {
  if(state_L == NULL || state_R == NULL || physical_flux_L == NULL
     || physical_flux_R == NULL || flux == NULL || component_count <= 0
     || !isfinite(speed) || speed < 0.0) {
    return ghl_error_flux_source_invalid_input;
  }

  /* Validate and evaluate every candidate before publishing any component. */
  for(int component = 0; component < component_count; ++component) {
    if(!isfinite(state_L[component]) || !isfinite(state_R[component])
       || !isfinite(physical_flux_L[component])
       || !isfinite(physical_flux_R[component])) {
      return ghl_error_flux_source_invalid_input;
    }

    const double candidate = ghl_rusanov_candidate_finite(
          state_L[component], state_R[component], physical_flux_L[component],
          physical_flux_R[component], speed);
    if(!isfinite(candidate)) {
      return ghl_error_flux_source_invalid_input;
    }
  }

  for(int component = 0; component < component_count; ++component) {
    flux[component] = ghl_rusanov_candidate_finite(
          state_L[component], state_R[component], physical_flux_L[component],
          physical_flux_R[component], speed);
  }
  return ghl_success;
}
