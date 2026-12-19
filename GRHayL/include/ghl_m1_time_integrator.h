#ifndef GHL_M1_TIME_INTEGRATOR_H_
#define GHL_M1_TIME_INTEGRATOR_H_
#include "ghl_m1.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  ghl_m1_time_integrator_backward_euler = 0,
  ghl_m1_time_integrator_sdirk2 = 1
} ghl_m1_time_integrator_method_t;

/* Compatibility name for callers of the existing API. */
typedef ghl_m1_time_integrator_method_t ghl_m1_time_integrator_method;

/** Explicit caller controls; no defaults or changes to the existing BE API. */
typedef struct ghl_m1_time_integrator_controls {
  ghl_m1_time_integrator_method_t method;
  double relative_tolerance;   /**< Finite and positive. */
  double absolute_tolerance;   /**< Finite, nonnegative; densitized E/F units. */
  double min_substep_fraction; /**< Smallest attempted h/dt, in (0,1]. */
  /**
   * Positive outer trial budget. One trial compares one full method step
   * with two half method steps: up to three BE or six SDIRK Newton solves.
   */
  unsigned int max_step_attempts;
} ghl_m1_time_integrator_controls;

typedef struct ghl_m1_time_integrator_diagnostics {
  unsigned int attempted_steps, accepted_steps, rejected_steps;
  unsigned long long newton_iterations;
  double largest_accepted_error;  /**< Max accepted normalized local estimate. */
  double smallest_accepted_step;  /**< h/dt; zero when nothing accepted. */
  bool closure_fallback_observed; /**< Includes rejected stages/trials. */
  bool projection_observed;       /**< Newton trials only, not endpoint repair. */
} ghl_m1_time_integrator_diagnostics;

/**
 * @ingroup m1_solver
 * @brief Optional frozen-background, constant-grey-rate E/F-only integration.
 *
 * U={sqrt(gamma)*E,sqrt(gamma)*F_i}; dt is coordinate time. BE or L-stable
 * Alexander SDIRK2 (gamma=1-1/sqrt(2)) advances with step doubling. Accept the
 * TWO-HALF-STEP solution, not extrapolation. Estimate |fine-coarse|/(2^p-1),
 * normalized by atol+rtol*max(|old|,|fine|) per component; accept iff max<=1.
 * Rejection halves h; successful steps retain h (no growth heuristic).
 *
 * This controls an asymptotic LOCAL truncation estimate, not certified global
 * error. Callers must resolve nonlinear/closure solves more accurately than
 * the requested time error. Shared error/roundoff can escape step doubling.
 * Existing Newton controls are neither tightened nor replaced here.
 *
 * Every stage and shifted SDIRK base must be admissible. L-stability does NOT
 * imply positivity: stiff stages may be rejected and halved. Any observed
 * closure fallback is a hard error, even during rejected Newton trials.
 * Projection during iteration is reported; accepted endpoints satisfy the
 * original residual and are not repaired afterward.
 *
 * No spectral evolution, pair channels, N update, or matter exchange is
 * supplied. Nonzero pair emissivities are rejected. Spectral descriptors in
 * rates are not activated: only frozen GREY coefficients are used. Hosts must
 * integrate N/matter separately. Calling the public source-update wrapper
 * afterward would evolve E/F again and is NOT the prescribed coupling.
 *
 * Zero duration still validates the initial state, rates and closure; it is
 * a successful no-op only when those checks pass. All pointers required.
 * U_out is unchanged on failure, even after accepted
 * partial steps. Diagnostics report attempted work on failure. Arrays may
 * alias. Resource exhaustion returns implicit_solve_failure; inadmissible
 * stages at the minimum step return implicit_admissibility. Original BE
 * solver and comparison tracks are unchanged.
 */
ghl_error_codes_t ghl_m1_time_integrator_evolve_EF(
      const ghl_m1_parameters *m1_params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims_frozen,
      const ghl_m1_neutrino_rates *rates,
      double dt,
      const double U_in[4],
      double U_out[4],
      const ghl_m1_time_integrator_controls *controls,
      ghl_m1_time_integrator_diagnostics *diagnostics);

/**
 * Complete-source controls. All components use time.relative_tolerance;
 * E/F absolute scales are densitized, number/lepton scales undensitized.
 * Absolute tolerances must be finite and nonnegative. No implicit defaults.
 */
typedef struct ghl_m1_source_integrator_controls {
  ghl_m1_time_integrator_controls time;
  double number_absolute_tolerance;
  double lepton_absolute_tolerance;
} ghl_m1_source_integrator_controls;

/**
 * @ingroup m1_solver
 * @brief Optional complete frozen-background, constant-grey-rate source integration.
 *
 * Advances undensitized {E,F_i,N}, using BE or SDIRK2 stages and step doubling
 * for ALL state components and the signed charged-current lepton increment.
 * N uses each E/F stage's Gamma_N, not a final full-step BE correction.
 * Exchange uses the same accepted stages; matter E/F exchange is the negative
 * densitized radiation change. Numerical floors are never physical sources:
 * every stage must meet configured floors and endpoint bounds, with no repair.
 *
 * Only validated single-species rates are supported. Pair channels and
 * nu_params->transported_spectrum are rejected; spectral descriptors in rates
 * do not activate spectral evolution. Kirchhoff validation remains mandatory.
 * Any observed closure fallback is a hard error, including rejected trials.
 *
 * Lepton local-error scaling uses the increment on the CURRENT trial interval,
 * not the large endpoint number or previously accumulated exchange. Near zero
 * exchange requires a caller-supplied nonzero lepton absolute tolerance.
 * Tolerances estimate asymptotic local time error, not certified global error;
 * nonlinear/closure controls must resolve the requested temporal accuracy.
 * The diagnostics' largest_accepted_error includes E/F, N and lepton error.
 *
 * All pointers are required. n_b_cons is positive, dt is coordinate time and
 * nonnegative. Zero dt still validates inputs/current/bounds. State and exchange
 * change together only on success. Both remain unchanged on failure,
 * even after partial advancement. Diagnostics report attempted work. Input and
 * output state may alias. Existing BE APIs/defaults and host IMEX stages are
 * unchanged; do not apply another source update to this result.
 */
ghl_error_codes_t ghl_m1_time_integrator_evolve_source(
      const ghl_m1_parameters *m1_params,
      const ghl_m1_neutrino_parameters *nu_params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims_frozen,
      const ghl_m1_neutrino_rates *rates,
      double dt,
      double n_b_cons,
      const ghl_m1_neutrino_state *state_in,
      ghl_m1_neutrino_state *state_out,
      ghl_m1_neutrino_exchange *exchange,
      const ghl_m1_source_integrator_controls *controls,
      ghl_m1_time_integrator_diagnostics *diagnostics);
/**
 * @ingroup m1_solver
 * @brief Fixed-work alternative to evolve_source: exactly two ROS2-W half-steps.
 *
 * Each substep freezes an analytic approximate source Jacobian, factors
 * I-c*h*A once and solves two stages (c=1+1/sqrt(2)). Closure and number-current
 * normalization are refreshed at actual stages and endpoints. No Newton,
 * finite differences, error estimator, adaptation or endpoint repair is used.
 * This is second-order for smooth admissible sources, not a guarantee of
 * accuracy, positivity or nonlinear stiff stability. An inadmissible stage
 * fails atomically; the caller must choose an appropriate interval.
 *
 * The frozen-grey/single-species restrictions, input validation, exchange,
 * aliasing and output rules of evolve_source apply. Existing solver
 * defaults and host IMEX stages are unchanged. Diagnostics count substeps;
 * newton_iterations and largest_accepted_error remain zero (no estimate).
 */
ghl_error_codes_t ghl_m1_time_integrator_evolve_source_ros2(
      const ghl_m1_parameters *m1_params,
      const ghl_m1_neutrino_parameters *nu_params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims_frozen,
      const ghl_m1_neutrino_rates *rates,
      double dt,
      double n_b_cons,
      const ghl_m1_neutrino_state *state_in,
      ghl_m1_neutrino_state *state_out,
      ghl_m1_neutrino_exchange *exchange,
      ghl_m1_time_integrator_diagnostics *diagnostics);
#ifdef __cplusplus
}
#endif
#endif
