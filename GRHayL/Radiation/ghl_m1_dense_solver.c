#include "ghl_m1_dense_solver.h"

#include <float.h>
#include <math.h>

/* ROS2 previously lived under the private M1 header's Clang contraction-off
 * policy; the historical one-shot dense solve did not. Retain that distinction
 * without duplicating either elimination or back substitution. GCC keeps its
 * established contraction policy in both paths. */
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

/* A tiny RHS update can become a leading term after division by a
 * later pivot. Keep the pending rows in common binary units during
 * both elimination and back substitution. */
static bool scale_rhs_for_column(
      size_t n, double b[], double numerator, double pivot, double smallest,
      int *shift) {
  if(numerator == 0.0 || !isfinite(numerator) || smallest == DBL_MAX
     || (long double)smallest * fabs(numerator) / fabs(pivot) >= DBL_MIN) {
    return true;
  }
  const int extra = DBL_MIN_EXP - ilogb(smallest) - ilogb(fabs(numerator))
                    + ilogb(fabs(pivot));
  if(extra > 0) {
    for(size_t i = 0; i < n; ++i) {
      b[i] = scalbn(b[i], extra);
      if(!isfinite(b[i])) {
        return false;
      }
    }
    *shift += extra;
  }
  return true;
}

/* One elimination kernel, two storage policies. The historical one-shot
 * solve updates b during elimination and zeros the lower triangle, preserving
 * its arithmetic order. Reusable LU instead retains multipliers/pivots and
 * swaps their already-built lower-triangle prefixes with the full rows. */
static ghl_error_codes_t
dense_eliminate(const size_t n, double matrix[], size_t pivots[], double b[], int *shift) {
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
      /* Subnormal updates cannot affect rows whose ulp exceeds twice
       * DBL_MIN. Scaling these can overflow an unrelated large RHS. */
      smallest = DBL_MAX;
      for(size_t i = k + 1; i < n; ++i) {
        if(fabs(b[i]) <= 4.0 * DBL_MIN / DBL_EPSILON && a[i][k] != 0.0) {
          smallest = fmin(smallest, fabs(a[i][k]));
        }
      }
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
      if(entry != 0.0 && fabs(factor) < DBL_MIN) {
        for(size_t j = k + 1; j < n; ++j) {
          a[i][j] -= scaled_quotient(a[k][j], entry, a[k][k], 0);
        }
        if(b != NULL) {
          b[i] -= scaled_quotient(b[k], entry, a[k][k], 0);
        }
        continue;
      }
      for(size_t j = k + 1; j < n; ++j) {
        a[i][j] = pivots != NULL ? lu_subtract_product(a[i][j], factor, a[k][j])
                                 : a[i][j] - factor * a[k][j];
      }
      if(b != NULL) {
        b[i] -= factor * b[k];
      }
    }
  }
  return ghl_success;
}

static ghl_error_codes_t dense_back_substitute(
      const size_t n,
      const double matrix[],
      const double b[],
      double result[],
      const bool reusable_lu) {
  const double (*const a)[n] = (const double (*)[n])matrix;
  /* Back substitution; index order mirrors the historical signed loop. */
  for(ptrdiff_t i = (ptrdiff_t)n - 1; i >= 0; --i) {
    double numerator = b[i];
    for(size_t j = (size_t)i + 1; j < n; ++j) {
      numerator = reusable_lu
                        ? lu_subtract_product(numerator, a[i][j], result[j])
                        : numerator - a[i][j] * result[j];
    }
    result[i] = numerator / a[i][i];
    if(!isfinite(result[i])) {
      return ghl_error_m1_dense_nonfinite_solution;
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
  const ghl_error_codes_t error = dense_eliminate(n, matrix, NULL, b, NULL);
  if(error != ghl_success) {
    return error;
  }
  return dense_back_substitute(n, matrix, b, result, false);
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
  for(size_t i = 0; i < n; ++i) {
    for(size_t j = 0; j < i; ++j) {
      if(pivots[j] >= n) {
        const double factor = a[i][j] / a[j][j];
        if(a[i][j] != 0.0 && fabs(factor) < DBL_MIN) {
          b[i] -= scaled_quotient(b[j], a[i][j], a[j][j], 0);
          continue;
        }
        b[i] = lu_subtract_product(b[i], factor, b[j]);
      }
      else {
        b[i] = lu_subtract_product(b[i], a[i][j], b[j]);
      }
    }
  }
  return dense_back_substitute(n, matrix, b, b, true);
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

  /* Substitute by column so each quotient can be applied to every
   * remaining row and restored to physical units before storing it. */
  for(size_t i = n; i-- > 0;) {
    const double numerator = b[i];
    const double pivot = a[i][i];
    if(!isfinite(numerator)) {
      return ghl_error_m1_dense_nonfinite_solution;
    }
    const double z = numerator / pivot;
    const bool rescale = numerator != 0.0 && (fabs(z) < DBL_MIN || !isfinite(z));
    result[i] = (rescale || shift) ? scaled_quotient(scale[i], numerator, pivot, -shift)
                                   : scale[i] * z;
    if(numerator != 0.0 && result[i] == 0.0) {
      return ghl_error_m1_dense_scaling_underflow;
    }
    if(!isfinite(result[i])) {
      return ghl_error_m1_dense_nonfinite_solution;
    }
    double smallest = DBL_MAX;
    for(size_t j = 0; j < i; ++j) {
      const double entry = fabs(a[j][i]);
      if(fabs(b[j]) <= 4.0 * DBL_MIN / DBL_EPSILON && entry > 0.0 && entry < smallest) {
        smallest = entry;
      }
    }
    const int previous_shift = shift;
    if(!scale_rhs_for_column(i, b, numerator, pivot, smallest, &shift)) {
      return ghl_error_m1_dense_scaling_underflow;
    }
    const int extra = shift - previous_shift;
    for(size_t j = 0; j < i; ++j) {
      b[j] -= rescale || extra ? scaled_quotient(a[j][i], numerator, pivot, extra)
                              : a[j][i] * z;
    }
  }
  return ghl_success;
}

int ghl_m1_dense_linear_solve(
      const size_t n,
      void *matrix,
      double b[],
      double result[]) {
  return ghl_m1_dense_linear_solve_checked(n, matrix, b, result) == ghl_success;
}

int ghl_m1_dense_lu_factor(const size_t n, void *matrix, size_t pivots[]) {
  return ghl_m1_dense_lu_factor_checked(n, matrix, pivots) == ghl_success;
}

int ghl_m1_dense_lu_solve(
      const size_t n,
      const void *matrix,
      const size_t pivots[],
      double b[]) {
  return ghl_m1_dense_lu_solve_checked(n, matrix, pivots, b) == ghl_success;
}

int ghl_m1_dense_linear_solve_equilibrated(
      const size_t n,
      void *matrix,
      double b[],
      double result[],
      const double scale[]) {
  return ghl_m1_dense_linear_solve_equilibrated_checked(n, matrix, b, result, scale)
         == ghl_success;
}
