#ifndef GHL_M1_DENSE_SOLVER_H_
#define GHL_M1_DENSE_SOLVER_H_

#include "ghl.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @file ghl_m1_dense_solver.h
 * @ingroup m1_solver
 * @brief Gaussian elimination with partial pivoting on a caller-owned matrix.
 *
 * All solves rescale pending right-hand sides by powers of two to preserve
 * small updates until division by later pivots. If scaling overflows or
 * restoring a nonzero solution rounds it to zero, the solve returns
 * ghl_error_m1_dense_scaling_underflow. Elimination and reusable LU
 * factorization also return this error if underflow erases a new matrix
 * coupling or loses precision in a subnormal update to a zero or subnormal
 * entry. Back substitution rescales unsolved rows together when a product
 * or difference would overflow. Equilibration also changes the
 * units of the matrix and unknowns. Reusable LU retains the multipliers
 * and permutations for subsequent right-hand sides.
 */

/**
 * @ingroup m1_solver
 * @brief Solve the n x n dense system a x = b by Gaussian elimination with partial
 * pivoting and back substitution.
 *
 * matrix is the caller's contiguous row-major n x n coefficient buffer,
 * pointing at the initial element a[0][0]; row i is the n consecutive
 * elements starting at matrix[i * n]. The system dimension n must be
 * positive.
 *
 * On entry the buffer holds the coefficient matrix and b the right-hand
 * side; both are modified in place (upper triangle and transformed right-hand side).
 * On success result holds the solution and the function returns ghl_success. On failure,
 * the result and post-call buffer contents are unspecified. The solve fails when any
 * pivot candidate column has no finite entry larger than DBL_MIN, when an elimination
 * factor is not finite, or when a back-substitution component is not finite; no
 * singularity tolerance beyond those checks is applied.
 *
 * All pointer arguments must be non-NULL.
 *
 * @param n Dimension of the system (n > 0).
 * @param matrix In/out contiguous row-major n x n coefficient buffer.
 * @param b In/out right-hand side of length n.
 * @param result Output solution of length n.
 * @return ghl_success or a specific M1 dense-solver error code.
 */
ghl_error_codes_t ghl_m1_dense_linear_solve_checked(
      size_t n,
      double matrix[],
      double b[],
      double result[]);

/**
 * @ingroup m1_solver
 * @brief Factor a contiguous row-major n x n matrix for repeated right-hand sides.
 * n must be positive, matrix and pivots non-NULL, and pivots must have n
 * entries.
 *
 * Partial pivoting and pivot/factor failure checks are the same as
 * the one-shot solve. On success matrix stores unit-lower/upper LU factors
 * (the lower diagonal is implicit), and pivots stores the row swap at each
 * elimination step. If a lower multiplier would underflow, pivots[k] holds
 * the bitwise complement of the swap index and the strict lower column k
 * stores L[i][k] times U[k][k]. Pass both buffers unchanged to the LU
 * solve, which applies the division when updating each right-hand side.
 * Returns ghl_success on success. The buffers are unspecified on failure.
 */
ghl_error_codes_t
ghl_m1_dense_lu_factor_checked(size_t n, double matrix[], size_t pivots[]);

/**
 * @ingroup m1_solver
 * @brief Solve using a successful ghl_m1_dense_lu_factor_checked result at the SAME n.
 * matrix and pivots are retained unchanged; b is replaced with the solution.
 *
 * All pointers must be non-NULL; b must not overlap the factor/pivot buffers.
 * Returns ghl_success on success or an error code for invalid arguments or a non-finite
 * solution. b is unspecified on failure. Factors may be reused for subsequent solves.
 */
ghl_error_codes_t ghl_m1_dense_lu_solve_checked(
      size_t n,
      const double matrix[],
      const size_t pivots[],
      double b[]);

/**
 * @ingroup m1_solver
 * @brief Solve a x = b after the equilibration
 *
 *     (D^-1 a D) z = D^-1 b,   x = D z,   D = diag(scale),
 *
 * which changes linear-system units only, never the system being solved.
 *
 * Every scale entry must be finite and positive, otherwise the function
 * returns ghl_error_m1_dense_invalid_scale and leaves the buffer, b, and result
 * unchanged. Row scaling of b and the combined row/column scaling of a are performed
 * before elimination, with extended-range intermediates for the a conversion to avoid
 * avoidable overflow. Elimination uses the same kernel as the one-shot solve. The
 * matrix buffer and right-hand side are modified in place as for the raw solve, result's
 * pre-scaling is undone by scale on success, and failure also occurs if a scaled entry
 * is non-finite. The function returns ghl_error_m1_dense_scaling_underflow
 * if a common binary shift cannot keep the scaled RHS in normal range,
 * a scaled matrix entry loses precision through underflow, or restoring
 * a nonzero solution to physical units rounds it to zero. Back substitution
 * combines exponents when the intermediate quotient would be subnormal.
 *
 * The same layout and argument requirements as ghl_m1_dense_linear_solve_checked
 * apply.
 *
 * @param n Dimension of the system (n > 0).
 * @param matrix In/out contiguous row-major n x n coefficient buffer.
 * @param b In/out right-hand side of length n.
 * @param result Output solution of length n.
 * @param scale Positive finite equilibration scales of length n.
 * @return ghl_success or a specific M1 dense-solver error code.
 */
ghl_error_codes_t ghl_m1_dense_linear_solve_equilibrated_checked(
      size_t n,
      double matrix[],
      double b[],
      double result[],
      const double scale[]);

/**
 * Compatibility entry point for the GRHayLM1 coupled stage.
 * Accepts a contiguous matrix, including a C two-dimensional array.
 * Returns one on success and zero on failure. Use the checked form for
 * a specific error code (ghl_success is zero).
 */
int ghl_m1_dense_linear_solve(size_t n, void *matrix, double b[], double result[]);

#ifdef __cplusplus
}
#endif

#endif
