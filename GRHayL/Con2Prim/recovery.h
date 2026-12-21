#ifndef GHL_RECOVERY_H
#define GHL_RECOVERY_H

#include "ghl_con2prim.h"
#include <float.h>

// Underflow of individual products can give either sign for a tiny squared norm.
// Callers must reject a nonfinite result, which any nonfinite component gives.
static inline double recovery_norm_squared(const double gamma[][3], const double v[3]) {
  const double m = ghl_compute_vec2_from_vec3D(gamma, v);
  if(fabs(m) < DBL_MIN && (v[0] != 0.0 || v[1] != 0.0 || v[2] != 0.0)) {
    // Rescale by a power of two to distinguish underflow from a null direction.
    const int e = ilogb(fmax(fabs(v[0]), fmax(fabs(v[1]), fabs(v[2]))));
    const double u[3] = { scalbn(v[0], -e), scalbn(v[1], -e), scalbn(v[2], -e) };
    const double norm2 = ghl_compute_vec2_from_vec3D(gamma, u);
    return norm2 > 0.0 && isfinite(norm2) ? scalbn(norm2, 2 * e) : NAN;
  }
  return m < 0.0 ? NAN : m;
}

// Compare lengths before applying the safety factor. Equality is admissible.
static inline bool limit_total_momentum(
      const ghl_metric_quantities *metric,
      const double E,
      const double safety,
      double SD[3],
      double *S2) {

  const double norm = sqrt(*S2);
  if(norm <= E) {
    return true;
  }
  const double factor = sqrt(safety) * (E / norm);
  if(!(factor > 0.0 && factor <= 1.0)) {
    return false;
  }
  for(int i = 0; i < 3; ++i) {
    SD[i] *= factor;
  }
  *S2 = recovery_norm_squared(metric->gammaUU, SD);
  return sqrt(*S2) <= E;
}

// The entropy form of Newman needs none of these normalizations.
static inline bool normalize_recovery(
      const ghl_conservative_quantities *cons,
      const bool palenzuela,
      ghl_tabulated_primitive_guess_aux *aux) {

  const double invD = 1.0 / cons->rho;
  const double D32 = cons->rho * sqrt(cons->rho);
  if(!isfinite(invD) || invD <= 0.0 || !isfinite(D32) || D32 <= 0.0) {
    return false;
  }
  aux->q = cons->tau * invD;
  aux->s = aux->B_squared * invD;
  if(palenzuela) {
    aux->r = aux->S_squared * invD * invD;
    if(!isfinite(aux->r)) {
      return false;
    }
  }
  aux->t = aux->s == 0.0 || (palenzuela && aux->r == 0.0) ? 0.0 : aux->BdotS / D32;
  return isfinite(aux->q) && isfinite(aux->s) && isfinite(aux->t);
}

ghl_error_codes_t ghl_prepare_1D_recovery(
      ghl_con2prim_id_t method,
      const ghl_parameters *params,
      const ghl_eos_parameters *eos,
      const ghl_metric_quantities *metric,
      const ghl_conservative_quantities *raw,
      const ghl_primitive_quantities *prims,
      ghl_conservative_quantities *local,
      ghl_tabulated_primitive_guess_aux *aux,
      ghl_con2prim_diagnostics *diagnostics);

#endif
