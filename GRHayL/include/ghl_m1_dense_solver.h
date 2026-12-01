#ifndef GHL_M1_DENSE_SOLVER_H_
#define GHL_M1_DENSE_SOLVER_H_

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/** @file ghl_m1_dense_solver.h
 * @ingroup m1_solver
 *
 * Dimension-parameterized dense linear solve primitives shared by the local
 * implicit M1 collision stages. These are the state-free numerical core of
 * the dense-local Newton update: Gaussian elimination with partial pivoting
 * on a caller-owned system, plus an optional equilibration (row/column
 * scaling) that changes linear-system units only. They carry no
 * matter/neutrino component layout, no residual or stage policy, and no host
 * state; callers own matrix assembly, convergence criteria, and timestep
 * policy. The one-shot routines retain the loop order, arithmetic, and
 * failure behavior of the historical fixed-dimension implementation at the
 * same dimension. The reusable LU form uses the same partial-pivot policy
 * but retains the multipliers and permutations for subsequent right-hand
 * sides instead of eliminating a right-hand side during factorization.
 */

/** @ingroup m1_solver
 *
 * Solve the n x n dense system a x = b by Gaussian elimination with partial
 * pivoting and back substitution.
 *
 * matrix is the caller's contiguous row-major n x n coefficient buffer,
 * pointing at the initial element a[0][0]; row i is the n consecutive
 * elements starting at matrix[i * n]. The system dimension n must be
 * positive.
 *
 * On entry the buffer holds the coefficient matrix and b the right-hand
 * side; both are modified in place (LU factors and pivoted right-hand side).
 * On success result holds the solution and the function returns 1. The solve
 * fails, returning 0 with result and the post-call buffer contents
 * unspecified, when any pivot candidate column has no finite entry larger
 * than DBL_MIN, when an elimination factor is not finite, or when a
 * back-substitution component is not finite; no singularity tolerance beyond
 * those checks is applied.
 *
 * All pointer arguments must be non-NULL.
 *
 * @param n Dimension of the system (n > 0).
 * @param matrix In/out contiguous row-major n x n coefficient buffer.
 * @param b In/out right-hand side of length n.
 * @param result Output solution of length n.
 * @return 1 on success, 0 on failure.
 */
int ghl_m1_dense_linear_solve(size_t n, void *matrix, double b[], double result[]);

/** @ingroup m1_solver
 * Factor a contiguous row-major n x n matrix for repeated right-hand sides.
 * n must be positive, matrix and pivots non-NULL, and pivots must have n
 * entries. Partial pivoting and pivot/factor failure checks are the same as
 * the one-shot solve. On success matrix stores unit-lower/upper LU factors
 * (the lower diagonal is implicit), and pivots stores the row swap at each
 * elimination step. Return 1 on success; 0 leaves buffers unspecified.
 * No scaling or new singularity tolerance is introduced.
 */
int ghl_m1_dense_lu_factor(size_t n, void *matrix, size_t pivots[]);

/** @ingroup m1_solver
 * Solve using a successful ghl_m1_dense_lu_factor result at the SAME n.
 * matrix and pivots are retained unchanged; b is replaced with the solution.
 * All pointers must be non-NULL; b must not overlap the factor/pivot buffers.
 * Return 1 on success, 0 on invalid arguments or a nonfinite solution.
 * b is unspecified on failure. Factors may be reused for subsequent solves.
 */
int ghl_m1_dense_lu_solve(
      size_t n,
      const void *matrix,
      const size_t pivots[],
      double b[]);

/** @ingroup m1_solver
 *
 * Solve a x = b after the equilibration
 *
 *     (D^-1 a D) z = D^-1 b,   x = D z,   D = diag(scale),
 *
 * which changes linear-system units only, never the system being solved.
 *
 * Every scale entry must be finite and positive, otherwise the function
 * returns 0 without modifying the buffer, b, or result. Row scaling of b and
 * the combined row/column scaling of a are performed before elimination,
 * with extended-range intermediates for the a conversion to avoid avoidable
 * overflow; the elimination itself is ghl_m1_dense_linear_solve unchanged.
 * The matrix buffer and right-hand side are modified in place as for the raw
 * solve, result's pre-scaling is undone by scale on success, and failure
 * returns 0 at the same points as the raw solve plus any non-finite scaled
 * entry.
 *
 * The same layout and argument requirements as ghl_m1_dense_linear_solve
 * apply.
 *
 * @param n Dimension of the system (n > 0).
 * @param matrix In/out contiguous row-major n x n coefficient buffer.
 * @param b In/out right-hand side of length n.
 * @param result Output solution of length n.
 * @param scale Positive finite equilibration scales of length n.
 * @return 1 on success, 0 on failure.
 */
int ghl_m1_dense_linear_solve_equilibrated(
      size_t n,
      void *matrix,
      double b[],
      double result[],
      const double scale[]);

#ifdef __cplusplus
}
#endif

#endif
