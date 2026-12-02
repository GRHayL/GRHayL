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

/* One elimination kernel, two storage policies. The historical one-shot
 * solve updates b during elimination and zeros the lower triangle, preserving
 * its arithmetic order. Reusable LU instead retains multipliers/pivots and
 * swaps their already-built lower-triangle prefixes with the full rows. */
static ghl_error_codes_t
dense_eliminate(const size_t n, double matrix[], size_t pivots[], double b[]) {
  double (*const a)[n] = (double (*)[n])matrix;
  for(size_t k = 0; k < n; ++k) {
    size_t pivot_row = k;
    double pivot_size = fabs(a[k][k]);
    for(size_t i = k + 1; i < n; ++i) {
      const double size = fabs(a[i][k]);
      if(size > pivot_size) {
        pivot_size = size;
        pivot_row = i;
      }
    }
    if(!isfinite(pivot_size) || pivot_size <= DBL_MIN) {
      return ghl_error_m1_dense_singular_pivot;
    }
    if(pivots != NULL) {
      pivots[k] = pivot_row;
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
    for(size_t i = k + 1; i < n; ++i) {
      const double factor = a[i][k] / a[k][k];
      if(!isfinite(factor)) {
        return ghl_error_m1_dense_nonfinite_factor;
      }
      a[i][k] = pivots != NULL ? factor : 0.0;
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
      numerator = reusable_lu ? lu_subtract_product(numerator, a[i][j], result[j])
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
  const ghl_error_codes_t error = dense_eliminate(n, matrix, NULL, b);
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
  return dense_eliminate(n, matrix, pivots, NULL);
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
    const size_t p = pivots[k];
    if(p >= n) {
      return ghl_error_m1_dense_invalid_pivot;
    }
    const double temporary = b[k];
    b[k] = b[p];
    b[p] = temporary;
  }
  for(size_t i = 0; i < n; ++i) {
    for(size_t j = 0; j < i; ++j) {
      b[i] = lu_subtract_product(b[i], a[i][j], b[j]);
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
  for(size_t i = 0; i < n; ++i) {
    b[i] /= scale[i];
    if(!isfinite(b[i])) {
      return ghl_error_m1_dense_nonfinite_scaled_entry;
    }
    for(size_t j = 0; j < n; ++j) {
      /* Extended intermediates avoid avoidable overflow in the unit
       * conversion; the actual LU remains the same binary64 algorithm. */
      a[i][j] = (double)((long double)a[i][j] * scale[j] / scale[i]);
      if(!isfinite(a[i][j])) {
        return ghl_error_m1_dense_nonfinite_scaled_entry;
      }
    }
  }
  const ghl_error_codes_t error
        = ghl_m1_dense_linear_solve_checked(n, matrix, b, result);
  if(error != ghl_success) {
    return error;
  }
  for(size_t i = 0; i < n; ++i) {
    result[i] *= scale[i];
    if(!isfinite(result[i])) {
      return ghl_error_m1_dense_nonfinite_solution;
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
