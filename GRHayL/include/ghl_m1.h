#ifndef GHL_M1_H_
#define GHL_M1_H_

// Include the complete M1 interface and the neutrino wrappers below.
#include "ghl_m1_collision.h"
#include "ghl_m1_core.h"
#include "ghl_m1_flux.h"
#include "ghl_m1_neutrino.h"
#include "ghl_m1_source.h"

/* These flags describe configurable parameters. The closure checks the
 * covariance matrix even though it has no adjustable covariance limit. */
#define GHL_M1_HAS_HR98             0
#define GHL_M1_HAS_COVARIANCE_LIMIT 0
#define GHL_M1_HAS_AXIAL_FLUX       1

#ifdef __cplusplus
extern "C" {
#endif

/** @addtogroup Radiation
 *  @{ */

/** @ingroup m1_sources */
static inline ghl_m1_rad_state
ghl_m1_neutrino_project_rad_state(const ghl_m1_neutrino_state *restrict state) {
  ghl_m1_rad_state rad_state;
  rad_state.E = state->E;
  rad_state.F[0] = state->F[0];
  rad_state.F[1] = state->F[1];
  rad_state.F[2] = state->F[2];
  return rad_state;
}

/** @ingroup m1_transport */
static inline ghl_error_codes_t ghl_m1_compute_neutrino_Jthick(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      double *restrict Jthick,
      bool *restrict Jthick_is_valid) {
  if(state == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(state);
  return ghl_m1_compute_Jthick(
        m1_params, metric, prims, &rad_state, Jthick, Jthick_is_valid);
}

/** @ingroup m1_closure */
static inline ghl_error_codes_t ghl_m1_compute_neutrino_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      ghl_m1_closure *restrict closure) {
  if(state == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(state);
  return ghl_m1_compute_closure_with_primitives(
        m1_params, metric, prims, &rad_state, closure);
}

/** @ingroup m1_closure */
static inline ghl_error_codes_t ghl_m1_compute_neutrino_comoving_moments(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving) {
  if(state == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(state);
  return ghl_m1_compute_comoving_moments(
        m1_params, metric, prims, &rad_state, closure, comoving);
}

/** @ingroup m1_closure */
static inline ghl_error_codes_t ghl_m1_compute_neutrino_stress_energy(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      ghl_stress_energy *restrict Rmunu) {
  if(state == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(state);
  return ghl_m1_compute_stress_energy(m1_params, metric, &rad_state, closure, Rmunu);
}

/** @ingroup m1_sources */
static inline ghl_error_codes_t ghl_m1_compute_neutrino_geometry_sources(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_metric_quantities *restrict metric_derivs_x,
      const ghl_metric_quantities *restrict metric_derivs_y,
      const ghl_metric_quantities *restrict metric_derivs_z,
      const ghl_extrinsic_curvature *restrict curv,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_sources *restrict geometry_sources) {
  if(state == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(state);
  return ghl_m1_compute_geometry_sources(
        m1_params, metric, metric_derivs_x, metric_derivs_y, metric_derivs_z, curv,
        &rad_state, closure, geometry_sources);
}

/** @ingroup m1_sources */
static inline ghl_error_codes_t ghl_m1_compute_neutrino_diagnostics(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_diagnostics *restrict diagnostics) {
  if(state == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(state);
  return ghl_m1_compute_diagnostics(m1_params, metric, &rad_state, closure, diagnostics);
}

#ifdef __cplusplus
}
#endif

/** @} */

#endif // GHL_M1_H_
