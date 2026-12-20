#ifndef ROOTS_H_
#define ROOTS_H_

#include "ghl.h"
#include <float.h>
#include <stdio.h>

#ifndef DBL_EPSILON
#define DBL_EPSILON 2.220446049250313e-16
#endif

typedef enum {
  ghl_palenzuela_energy,
  ghl_palenzuela_entropy,
  ghl_palenzuela_fixed_T
} ghl_palenzuela_closure;

typedef struct fparams_struct {
  ghl_palenzuela_closure closure;
  double q, r, s, t;
  double W, temperature_seed, Y_e;
  // Retain only the projection and target of the last evaluated trial.
  bool projected;
  double target;
  ghl_error_codes_t eos_error;
  void (*thermodynamics)(
        double,
        const ghl_eos_parameters *,
        const ghl_conservative_quantities *,
        struct fparams_struct *,
        ghl_primitive_quantities *);
} fparams_struct;

/**
 * @ingroup c2p_internal
 * @brief Parameters for Brent root-finding routine
 *
 * @todo
 * Several of these are included in ghl_parameters and ghl_con2prim_diagnostics.
 * These duplications should be reduced as much as possible.
 */
typedef struct roots_params {
  char routine_name[256];
  unsigned n_iters, max_iters;
  double a, b, root, residual, tol;
} roots_params;

/**
 * @ingroup c2p_internal
 * @brief Swaps the value of two doubles
 *
 * @param[in,out] a first number
 * @param[in,out] b second number
 */
static inline void
swap(
    double *restrict a,
    double *restrict b) {

  const double c = *a;
  *a = *b;
  *b = c;
}

/**
 * @ingroup c2p_internal
 * @brief Returns the sign of a double
 *
 * @param[in] x value
 *
 * @returns +1 if x > 0, -1 if x < 0, and 0 if x == 0
 */
static inline int
sign(const double x) {

  return (x>0) - (x<0);
}

/*
 * Function prototypes
 */
ghl_error_codes_t ghl_brent(
      double f(
            const double x,
            const ghl_parameters *restrict params,
            const ghl_eos_parameters *restrict eos,
            const ghl_conservative_quantities *restrict cons_undens,
            fparams_struct *restrict fparams,
            ghl_primitive_quantities *restrict prims),
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_conservative_quantities *restrict cons_undens,
      fparams_struct *restrict fparams,
      ghl_primitive_quantities *restrict prims,
      double a,
      double b,
      roots_params *restrict r);

#endif // ROOTS_H_
