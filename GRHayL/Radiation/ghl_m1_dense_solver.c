#include "ghl_m1_dense_solver.h"

#include <float.h>
#include <math.h>

/* Keep ROS2 LU updates free of fused multiply-add contraction on Clang. */
static inline double lu_subtract_product(double a, double b, double c) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
  return a - b * c;
}

/* Form 2^shift * multiplier * numerator / pivot without rounding an
 * intermediate quotient into the subnormal range. */
static double
scaled_quotient(double multiplier, double numerator, double pivot, int shift) {
  if(!isfinite(numerator)) {
    return numerator;
  }
  if(!isfinite(multiplier)) {
    return multiplier;
  }
  int em, en, ep;
  const double m = frexp(multiplier, &em);
  const double n = frexp(numerator, &en);
  const double p = frexp(pivot, &ep);
  return scalbn(m * n / p, em + en - ep + shift);
}

/* A subnormal update cannot affect a row whose ulp exceeds twice
 * DBL_MIN. Ignore such rows when deciding whether to scale the RHS. */
static double smallest_coupling(
      size_t n,
      const double matrix[],
      const double b[],
      size_t column,
      size_t first,
      size_t end) {
  double smallest = DBL_MAX;
  for(size_t i = first; i < end; ++i) {
    const double entry = fabs(matrix[i * n + column]);
    if(fabs(b[i]) <= 4.0 * DBL_MIN / DBL_EPSILON && entry > 0.0) {
      smallest = fmin(smallest, entry);
    }
  }
  return smallest;
}

/* A tiny RHS update can become a leading term after division by a
 * later pivot. Keep the pending rows in common binary units during
 * both elimination and back substitution. */
static bool scale_rhs_for_column(
      size_t n,
      double b[],
      double numerator,
      double pivot,
      double smallest,
      int *shift) {
  if(numerator == 0.0 || !isfinite(numerator) || smallest == DBL_MAX) {
    return true;
  }
  /* Find the minimum shift that normalizes the smallest update. Computing
   * its mantissa separately avoids underflow in the range check itself. */
  int es, en, ep;
  const double ms = frexp(smallest, &es);
  const double mn = frexp(fabs(numerator), &en);
  const double mp = frexp(fabs(pivot), &ep);
  const int extra = DBL_MIN_EXP - 1 - (es + en - ep + ilogb(ms * mn / mp));
  if(extra <= 0) {
    return true;
  }
  for(size_t i = 0; i < n; ++i) {
    b[i] = scalbn(b[i], extra);
    if(!isfinite(b[i])) {
      return false;
    }
  }
  *shift += extra;
  return true;
}

/* In a one-shot solve, eliminate b along with the matrix. For reusable LU,
 * keep the lower triangle and apply the row swaps to earlier columns too. */
static ghl_error_codes_t dense_eliminate(
      const size_t n,
      double matrix[],
      size_t pivots[],
      double b[],
      int *shift) {
  double (*const a)[n] = (double (*)[n])matrix;
  for(size_t k = 0; k < n; ++k) {
    size_t pivot_row = k;
    double pivot_size = fabs(a[k][k]);
    double smallest = pivot_size > 0.0 ? pivot_size : DBL_MAX;
    for(size_t i = k + 1; i < n; ++i) {
      const double size = fabs(a[i][k]);
      if(size > 0.0 && size < smallest) {
        smallest = size;
      }
      if(size > pivot_size) {
        pivot_size = size;
        pivot_row = i;
      }
    }
    if(!isfinite(pivot_size) || pivot_size <= DBL_MIN) {
      return ghl_error_m1_dense_singular_pivot;
    }
    /* A subnormal multiplier can lose significant bits or vanish.
     * For reusable LU retain the entire unnormalized lower column in
     * that case. Complement the pivot index to mark deferred division. */
    const bool deferred = pivots != NULL && smallest / pivot_size < DBL_MIN;
    if(pivots != NULL) {
      pivots[k] = deferred ? ~pivot_row : pivot_row;
    }
    if(pivot_row != k) {
      for(size_t j = pivots != NULL ? 0 : k; j < n; ++j) {
        const double temporary = a[k][j];
        a[k][j] = a[pivot_row][j];
        a[pivot_row][j] = temporary;
      }
      if(b != NULL) {
        const double temporary = b[k];
        b[k] = b[pivot_row];
        b[pivot_row] = temporary;
      }
    }
    if(shift != NULL && k + 1 < n) {
      smallest = smallest_coupling(n, matrix, b, k, k + 1, n);
      if(!scale_rhs_for_column(n, b, b[k], pivot_size, smallest, shift)) {
        return ghl_error_m1_dense_scaling_underflow;
      }
    }
    for(size_t i = k + 1; i < n; ++i) {
      const double entry = a[i][k];
      const double factor = entry / a[k][k];
      if(!isfinite(factor)) {
        return ghl_error_m1_dense_nonfinite_factor;
      }
      if(!deferred) {
        a[i][k] = pivots != NULL ? factor : 0.0;
      }
      const bool tiny_factor = entry != 0.0 && fabs(factor) < DBL_MIN;
      for(size_t j = k + 1; j < n; ++j) {
        const double old = a[i][j], upper = a[k][j];
        if(tiny_factor) {
          a[i][j] -= scaled_quotient(upper, entry, a[k][k], 0);
        }
        else {
          a[i][j] = pivots != NULL ? lu_subtract_product(old, factor, upper)
                                   : old - factor * upper;
        }
        /* A later large unknown can amplify a lost Schur complement entry.
         * Check small differences in units where even the least subnormal
         * is normal. The LU buffers cannot store a separate exponent. */
        if(fabs(old) < DBL_MIN && fabs(a[i][j]) < DBL_MIN && entry != 0.0
           && upper != 0.0) {
          const double product
                = tiny_factor ? scaled_quotient(upper, entry, a[k][k], DBL_MANT_DIG)
                              : scalbn(factor, DBL_MANT_DIG) * upper;
          if(product == 0.0
             || scalbn(old, DBL_MANT_DIG) - product != scalbn(a[i][j], DBL_MANT_DIG)) {
            return ghl_error_m1_dense_scaling_underflow;
          }
        }
      }
      if(b != NULL) {
        if(tiny_factor) {
          b[i] -= scaled_quotient(b[k], entry, a[k][k], 0);
        }
        else {
          b[i] -= factor * b[k];
        }
      }
    }
  }
  return ghl_success;
}

/* Subtract the larger magnitude from DBL_MAX so the available range
 * is exact near overflow. An increment below half an ulp cannot overflow
 * even when the larger operand equals DBL_MAX. */
static bool difference_overflows(double rhs, double update) {
  if(!isfinite(update)) {
    return true;
  }
  if(signbit(rhs) == signbit(update)) {
    return false;
  }
  const double small = fmin(fabs(rhs), fabs(update));
  const double large = fmax(fabs(rhs), fabs(update));
  const double half_ulp = scalbn(1.0, DBL_MAX_EXP - DBL_MANT_DIG - 1);
  return small >= half_ulp && small > DBL_MAX - large;
}

static ghl_error_codes_t dense_back_substitute(
      size_t n,
      const double matrix[],
      double b[],
      double result[],
      const double scale[],
      int shift,
      bool reusable_lu) {
  const double (*const a)[n] = (const double (*)[n])matrix;
  /* Halving cannot bring a nonfinite pending row into range. */
  for(size_t i = 0; i < n; ++i) {
    if(!isfinite(b[i])) {
      return ghl_error_m1_dense_nonfinite_solution;
    }
  }
  /* Substitute by column so each quotient can be applied to every
   * remaining row and restored to physical units before storing it. */
  for(size_t i = n; i-- > 0;) {
    const double numerator = b[i];
    const double pivot = a[i][i];
    const double z = numerator / pivot;
    const bool rescale = numerator != 0.0 && (fabs(z) < DBL_MIN || !isfinite(z));
    const double unit = scale ? scale[i] : 1.0;
    result[i] = (rescale || shift) ? scaled_quotient(unit, numerator, pivot, -shift)
                                   : unit * z;
    if(numerator != 0.0 && result[i] == 0.0) {
      return ghl_error_m1_dense_scaling_underflow;
    }
    if(!isfinite(result[i])) {
      return ghl_error_m1_dense_nonfinite_solution;
    }
    const double smallest = smallest_coupling(n, matrix, b, i, 0, i);
    const int previous_shift = shift;
    if(!scale_rhs_for_column(i, b, numerator, pivot, smallest, &shift)) {
      return ghl_error_m1_dense_scaling_underflow;
    }
    const int column_shift = shift;
    for(size_t j = 0; j < i; ++j) {
      int extra = shift - previous_shift;
      double update = (rescale || extra)
                            ? scaled_quotient(a[j][i], numerator, pivot, extra)
                            : a[j][i] * z;
      /* A product can overflow even when subtraction cancels it. Reduce
       * the common exponent until both product and difference fit. */
      while(difference_overflows(b[j], update)) {
        if(!isfinite(a[j][i])) {
          return ghl_error_m1_dense_nonfinite_solution;
        }
        for(size_t k = 0; k < i; ++k) {
          const double half = 0.5 * b[k];
          if(2.0 * half != b[k]) {
            return ghl_error_m1_dense_scaling_underflow;
          }
          b[k] = half;
        }
        --shift;
        --extra;
        update = scaled_quotient(a[j][i], numerator, pivot, extra);
      }
      /* Earlier rows may have forced a smaller exponent after the
       * normalization above. Check that this product still fits exactly. */
      if(shift < column_shift && fabs(update) < DBL_MIN
         && scalbn(update, column_shift - shift)
                  != scaled_quotient(
                        a[j][i], numerator, pivot, column_shift - previous_shift)) {
        return ghl_error_m1_dense_scaling_underflow;
      }
      if(rescale || extra) {
        b[j] -= update;
      }
      else {
        b[j] = reusable_lu ? lu_subtract_product(b[j], a[j][i], z) : b[j] - a[j][i] * z;
      }
    }
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_dense_linear_solve_checked(
      const size_t n,
      double matrix[],
      double b[],
      double result[]) {
  if(matrix == NULL || b == NULL || result == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(n == 0) {
    return ghl_error_m1_dense_invalid_dimension;
  }
  int shift = 0;
  const ghl_error_codes_t error = dense_eliminate(n, matrix, NULL, b, &shift);
  if(error != ghl_success) {
    return error;
  }
  return dense_back_substitute(n, matrix, b, result, NULL, shift, false);
}

ghl_error_codes_t
ghl_m1_dense_lu_factor_checked(const size_t n, double matrix[], size_t pivots[]) {
  if(matrix == NULL || pivots == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(n == 0) {
    return ghl_error_m1_dense_invalid_dimension;
  }
  return dense_eliminate(n, matrix, pivots, NULL, NULL);
}

ghl_error_codes_t ghl_m1_dense_lu_solve_checked(
      const size_t n,
      const double matrix[],
      const size_t pivots[],
      double b[]) {
  if(matrix == NULL || pivots == NULL || b == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(n == 0) {
    return ghl_error_m1_dense_invalid_dimension;
  }
  const double (*const a)[n] = (const double (*)[n])matrix;
  for(size_t k = 0; k < n; ++k) {
    const size_t p = pivots[k] < n ? pivots[k] : ~pivots[k];
    if(p >= n || p < k || (pivots[k] >= n && k == n - 1)) {
      return ghl_error_m1_dense_invalid_pivot;
    }
    const double temporary = b[k];
    b[k] = b[p];
    b[p] = temporary;
  }
  /* Apply L by columns, preserving the right-hand side in shared units.
   * An ordinary multiplier can still produce a subnormal update. */
  int shift = 0;
  for(size_t j = 0; j + 1 < n; ++j) {
    const bool deferred = pivots[j] >= n;
    const double pivot = deferred ? a[j][j] : 1.0;
    const double smallest = smallest_coupling(n, matrix, b, j, j + 1, n);
    if(!scale_rhs_for_column(n, b, b[j], pivot, smallest, &shift)) {
      return ghl_error_m1_dense_scaling_underflow;
    }
    for(size_t i = j + 1; i < n; ++i) {
      const double factor = a[i][j] / pivot;
      if(deferred && fabs(factor) < DBL_MIN) {
        b[i] -= scaled_quotient(b[j], a[i][j], pivot, 0);
      }
      else {
        b[i] = lu_subtract_product(b[i], factor, b[j]);
      }
    }
  }
  return dense_back_substitute(n, matrix, b, b, NULL, shift, true);
}

ghl_error_codes_t ghl_m1_dense_linear_solve_equilibrated_checked(
      const size_t n,
      double matrix[],
      double b[],
      double result[],
      const double scale[]) {
  if(matrix == NULL || b == NULL || result == NULL || scale == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(n == 0) {
    return ghl_error_m1_dense_invalid_dimension;
  }
  double (*const a)[n] = (double (*)[n])matrix;
  for(size_t i = 0; i < n; ++i) {
    if(!isfinite(scale[i]) || scale[i] <= 0.0) {
      return ghl_error_m1_dense_invalid_scale;
    }
  }
  /* Multiply the entire scaled RHS by 2^shift if any quotient could
   * be subnormal. A common factor preserves the equations and pivoting. */
  int shift = 0;
  for(size_t i = 0; i < n; ++i) {
    if(b[i] != 0.0 && isfinite(b[i])) {
      int eb, es;
      const double mb = frexp(fabs(b[i]), &eb);
      const double ms = frexp(scale[i], &es);
      const int needed = DBL_MIN_EXP - (eb - es + (mb >= ms));
      if(needed > shift) {
        shift = needed;
      }
    }
  }
  for(size_t i = 0; i < n; ++i) {
    const double rhs = b[i];
    b[i] = shift ? scaled_quotient(1.0, rhs, scale[i], shift) : rhs / scale[i];
    if(shift && !isfinite(b[i]) && isfinite(rhs / scale[i])) {
      return ghl_error_m1_dense_scaling_underflow;
    }
    if(!isfinite(b[i])) {
      return ghl_error_m1_dense_nonfinite_scaled_entry;
    }
    for(size_t j = 0; j < n; ++j) {
      /* Extended intermediates avoid avoidable overflow in the unit
       * conversion; the actual LU remains the same binary64 algorithm. */
      const double entry = a[i][j];
      if(scale[j] != scale[i]) {
        const long double scaled = (long double)entry * scale[j] / scale[i];
        a[i][j] = (double)scaled;
        if(entry != 0.0
           && (a[i][j] == 0.0 || (fabs(a[i][j]) < DBL_MIN && a[i][j] != scaled))) {
          return ghl_error_m1_dense_scaling_underflow;
        }
      }
      if(!isfinite(a[i][j])) {
        return ghl_error_m1_dense_nonfinite_scaled_entry;
      }
    }
  }
  const ghl_error_codes_t error = dense_eliminate(n, matrix, NULL, b, &shift);
  if(error != ghl_success) {
    return error;
  }

  return dense_back_substitute(n, matrix, b, result, scale, shift, false);
}

int ghl_m1_dense_linear_solve(
      const size_t n,
      void *matrix,
      double b[],
      double result[]) {
  return ghl_m1_dense_linear_solve_checked(n, matrix, b, result) == ghl_success;
}
