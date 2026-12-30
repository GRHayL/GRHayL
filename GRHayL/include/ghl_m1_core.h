#ifndef GHL_M1_CORE_H_
#define GHL_M1_CORE_H_

#include "ghl.h"
#include "ghl_nrpyleakage_medium.h"
#include <limits.h>

#ifdef __cplusplus
extern "C" {
#endif

/** @addtogroup Radiation
 *  @{ */

/**
 * Undensitized Eulerian radiation moments. E is energy density and F_i is
 * covariant spatial flux; spatial indices 0, 1, 2 denote x, y, z.
 */
typedef struct ghl_m1_rad_state {
  double E;
  double F[3];
} ghl_m1_rad_state;

typedef enum {
  ghl_m1_closure_solve_converged = 0,
  ghl_m1_closure_solve_endpoint_fallback,
  ghl_m1_closure_solve_iteration_exhausted,
  ghl_m1_closure_solve_invalid
} ghl_m1_closure_solve_status_t;

/** @ingroup m1_closure */
typedef struct ghl_m1_closure {
  /** Contravariant spatial pressure P^{ij}; indices 0, 1, 2 denote x, y, z. */
  double P[3][3];
  /** Eddington factor. */
  double chi;
  /** Comoving reduced-flux magnitude sqrt(H_mu H^mu)/J. */
  double xi;
  /**
   * Absolute residual of xi^2 = H_mu H^mu/J^2 in the fluid-frame solve.
   * The original interpolation normalizes by the closure residual scale
   * and reports zero for its Eulerian fallback.
   */
  double root_residual;
  /**
   * Number of scalar-root iterations; zero for an endpoint or admissibility
   * fallback.
   */
  int root_iterations;
  ghl_m1_closure_solve_status_t solve_status;
  /**
   * True for fluid-frame Minerbo and the original interpolation.
   * False only for the Eulerian fallback of the original interpolation.
   *
   * When it is false, @c chi is the Eulerian Minerbo Eddington factor built
   * from the Eulerian flux factor sqrt(gamma^ij F_i F_j)/E, while @c xi
   * remains the comoving reduced-flux magnitude of the returned tensor. The
   * two are independent reported quantities on this path and are not related
   * by the Minerbo chi(xi) relation that holds for the primary construction.
   * @c root_residual is zero because no scalar four-dimensional root was
   * solved, not because a solved root converged exactly.
   *
   * The original interpolation can reach this path in two cases.
   *
   * - An exact-zero Eulerian flux with a moving fluid. The covariant thin
   *   dyad vanishes identically, so the primary candidate can fail the
   *   pressure-trace invariant while the Eulerian tensor remains admissible.
   * - A finite-flux candidate rejected by pressure or Eulerian covariance
   *   positivity. Radiation moments require C^{ij} = P^{ij} - F^i F^j/E to
   *   be positive semidefinite, where F^i is the raised stored covariant flux.
   *   Pressure positivity alone does not ensure this condition. Moving-fluid
   *   transverse radiation can require this fallback without a universal
   *   fluid-speed cutoff. Hosts requiring the primary construction should
   *   monitor this field.
   */
  bool four_point_compatibility;
  /** The anisotropic pressure follows the comoving flux. */
  bool comoving_minerbo;
} ghl_m1_closure;

/** @ingroup m1_closure */
typedef struct ghl_m1_closure_decomposition_diagnostic {
  /** Covariant spatial thin pressure Pthin_ij, indexed x, y, z. */
  double Pthin_DD[3][3];
  /** Covariant spatial thick pressure Pthick_ij, indexed x, y, z. */
  double Pthick_DD[3][3];
  double chi_minerbo_xi;
  double xi_HaHa_over_J2;
  double dthin_scalar;
  double dthick_scalar;
  /** Diagonal Pthick_ii - Pthin_ii, no sum, indexed x, y, z. */
  double Pthick_minus_Pthin_DD[3];
  /** Spatial contraction gamma^{ij} Pthick_ij / 3. */
  double Pthick_trace_over_3;
  /** First spatial diagonal component Pthick_xx. */
  double Pthick_xx;
} ghl_m1_closure_decomposition_diagnostic;

typedef struct ghl_m1_parameters ghl_m1_parameters;

typedef struct ghl_m1_comoving {
  double J;
  double HU[3];
  double HD[3];
  double Hn;
} ghl_m1_comoving;

typedef struct ghl_m1_sources {
  double S_E;
  double S[3];
} ghl_m1_sources;

typedef struct ghl_m1_diagnostics {
  double closure_xi;
  double closure_root_residual;
  int closure_root_iterations;
  ghl_m1_closure_solve_status_t closure_solve_status;
  /** Eulerian squared flux factor. */
  double r;
  /** Minerbo Eddington factor. */
  double chi_eddington;
  bool realizability_repaired;
  double Jthick;
  bool Jthick_is_valid;
  double diffusion_blend_factor[2][3];
} ghl_m1_diagnostics;

typedef struct ghl_m1_implicit_solve_diagnostics {
  int newton_iterations;
  int line_search_backtracks;
  int fallback_substeps;
  bool used_fallback_substepping;
  double residual_max_norm;
  /**
   * Mixed absolute/relative weighted residual merit Phi. Success implies
   * residual_scaled_norm <= 1. A branched source path that performs no Newton
   * iteration (thin, thick-equilibrium, scattering-dominated) reports zero
   * residuals and zero newton_iterations; ghl_m1_neutrino_source_diagnostics
   * path identifies the branch that produced the endpoint.
   */
  double residual_scaled_norm;
  /** Bitwise OR of ghl_m1_solution_path_flag_t values. */
  unsigned int solution_path_flags;
} ghl_m1_implicit_solve_diagnostics;

/**
 * @ingroup m1_solver
 * @brief Observable stages of the shared four-variable Newton driver.
 *
 * The driver reports only its own steps. Residual events include the initial
 * iterate and every line-search trial evaluation, including a re-evaluation
 * after admissibility projection. Domain-specific callbacks remain responsible
 * for exposing trial-state construction, closure evaluation, rate/opacity
 * snapshots, and residual assembly. A solve that begins iteration emits a
 * completed-solve event on both success and failure. On iteration exhaustion,
 * that event carries the current iterate; its residual argument may be NULL
 * for that final event.
 */
typedef enum {
  ghl_m1_solver_stage_residual = 0,
  ghl_m1_solver_stage_jacobian,
  ghl_m1_solver_stage_newton_step,
  ghl_m1_solver_stage_completed_solve
} ghl_m1_solver_stage_t;

/** @ingroup m1_solver */
typedef struct ghl_m1_newton_diagnostics {
  int iterations;
  int backtracks;
  bool used_projection;
  double residual_max_norm;
  /**
   * Weighted residual merit at the current or final iterate. A
   * successful solve reports a value no greater than one.
   */
  double residual_weighted_merit;
} ghl_m1_newton_diagnostics;

/**
 * @ingroup m1_solver
 * @brief Report a Newton iteration to the diagnostic callback.
 *
 * The callback is diagnostic-only and must not modify @p U, @p residual, or
 * @p diagnostics. @p residual is non-NULL for residual, Jacobian, and accepted
 * step events. It may be NULL only on the completed-solve event reported after
 * the iteration budget is exhausted. A completed-solve event is emitted for a
 * solve that entered iteration, including terminal callback or solve failure;
 * its @p U argument is the final accepted/current iterate.
 *
 * @param observer_context Opaque caller context supplied in
 *        ghl_m1_newton_callbacks.
 * @param stage Event kind reported by the driver.
 * @param status Callback or solve status associated with the event.
 * @param U Current or completed densitized vector in the ordering
 *        {tilde E, tilde F_x, tilde F_y, tilde F_z}.
 * @param residual Current four-component residual, or NULL only for the
 *        exhaustion completed-solve event.
 * @param diagnostics Snapshot of driver diagnostics for this event; it may be
 *        NULL when the caller did not request output diagnostics.
 */
typedef void (*ghl_m1_solver_stage_observer)(
      void *restrict observer_context,
      const ghl_m1_solver_stage_t stage,
      const ghl_error_codes_t status,
      const double U[4],
      const double residual[4],
      const ghl_m1_newton_diagnostics *restrict diagnostics);

/**
 * @ingroup m1_solver
 * @brief Evaluate the four-component residual at one densitized iterate.
 *
 * @param context Opaque caller context passed through the Newton driver.
 * @param U Densitized iterate in the ordering {tilde E, tilde F_x, tilde F_y,
 *        tilde F_z}; the callback must not modify it.
 * @param residual Output residual in the same four-component ordering.
 * @return Status used to decide whether to accept the iterate or retry.
 *         @c ghl_success returns a residual, while
 *         @c ghl_error_m1_implicit_admissibility permits the driver's
 *         admissibility projection during a line search.
 */
typedef ghl_error_codes_t (*ghl_m1_newton_residual_callback)(
      const void *restrict context,
      const double U[4],
      double residual[4]);

/**
 * @ingroup m1_solver
 * @brief Evaluate the 4x4 Jacobian at one densitized iterate.
 *
 * @param context Opaque caller context passed through the Newton driver.
 * @param U Densitized iterate in the ordering {tilde E, tilde F_x, tilde F_y,
 *        tilde F_z}; the callback must not modify it.
 * @param residual Residual at @p U, supplied by the driver and read-only.
 * @param jacobian Output Jacobian with row/column order matching @p U.
 * @return @c ghl_success when @p jacobian is valid; otherwise the driver
 *         reports the callback error and terminates the solve.
 */
typedef ghl_error_codes_t (*ghl_m1_newton_jacobian_callback)(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]);

/**
 * @ingroup m1_solver
 * @brief Callbacks for the Newton residual, Jacobian and diagnostics.
 *
 * The @c residual and @c jacobian members are required. The @c observer
 * member is optional; when present, it receives the events described by
 * ghl_m1_solver_stage_observer. The driver does not interpret or own
 * @c observer_context.
 */
typedef struct ghl_m1_newton_callbacks {
  ghl_m1_newton_residual_callback residual;
  ghl_m1_newton_jacobian_callback jacobian;
  ghl_m1_solver_stage_observer observer;
  void *observer_context;
} ghl_m1_newton_callbacks;

typedef enum {
  ghl_m1_solution_path_primary_convergence = 1u << 0,
  ghl_m1_solution_path_closure_fallback = 1u << 1,
  ghl_m1_solution_path_projection = 1u << 2,
  ghl_m1_solution_path_line_search_backtracking = 1u << 3,
  ghl_m1_solution_path_substepping = 1u << 4,
  ghl_m1_solution_path_endpoint_acceptance = 1u << 5,
  ghl_m1_solution_path_terminal_failure = 1u << 6
} ghl_m1_solution_path_flag_t;

/**
 * Explicit local neutrino-source route. The zero value preserves the
 * existing GRHayL implicit source behavior.
 */
typedef enum {
  ghl_m1_neutrino_source_grhayl_implicit = 0,
  ghl_m1_neutrino_source_branched_compatibility
} ghl_m1_neutrino_source_policy_t;

/** Choice of neutrino reactions used to update the matter composition. */
typedef enum {
  // Update the electron fraction using charged-current reactions only.
  ghl_m1_neutrino_ye_from_charged_current = 0,
  // Use the signed total-number composition source when requested.
  ghl_m1_neutrino_ye_from_signed_total_number
} ghl_m1_neutrino_ye_policy_t;

/** Source update selected for one neutrino species. */
typedef enum {
  ghl_m1_neutrino_source_path_none = 0,
  ghl_m1_neutrino_source_path_thin_explicit,
  ghl_m1_neutrino_source_path_thick_equilibrium,
  ghl_m1_neutrino_source_path_scattering_dominated,
  ghl_m1_neutrino_source_path_general_implicit,
  ghl_m1_neutrino_source_path_terminal_no_update,
  ghl_m1_neutrino_source_path_hard_failure
} ghl_m1_neutrino_source_path_t;

/**
 * @ingroup m1_sources
 * @brief Host-supplied controls for the opt-in branched source policy.
 *
 * A nonpositive thick or scattering threshold disables that shortcut. For
 * every opt-in branched endpoint-number path (thin, thick, scattering, and the
 * general implicit fallback), a negative thermalized-number threshold disables
 * the optional equilibrium mean-energy number update. A nonnegative threshold
 * selects that projection when dt_alpha*kappa_a_N is at least the threshold;
 * zero therefore invokes it even when the opacity or dt is zero, and may
 * change N. The configured thick/scattering and thermalized-number threshold
 * products are compared in scaled form, so finite inputs are not misclassified
 * solely because a direct product overflows or underflows; a genuinely
 * nonrepresentable final endpoint remains an error. The projection uses the
 * repaired endpoint E/F current and is
 * distinct from both backward-Euler number integration and the N_floor repair,
 * which remains a separate step. The zero-valued Y_e policy preserves
 * the charged-current contribution alone. The signed-total option is available
 * when the matter update uses the signed total change in neutrino number.
 */
typedef struct ghl_m1_neutrino_source_options {
  ghl_m1_neutrino_source_policy_t policy;
  double thick_equilibrium_threshold;
  double scattering_threshold;
  /**
   * Number-stiffness threshold for equilibrium mean-energy projection on every
   * opt-in branched endpoint, including the general implicit fallback.
   * Negative disables the projection; a nonnegative value selects it when the
   * dimensionless product dt_alpha*kappa_a_N is at least the threshold. Scaled
   * product comparison avoids overflow or underflow during selection; it does
   * not make a nonrepresentable final endpoint valid.
   */
  double thermalized_number_threshold;
  bool allow_closure_fallback;
  bool interaction_sources_already_applied;
  ghl_m1_neutrino_ye_policy_t ye_policy;
} ghl_m1_neutrino_source_options;

/** @ingroup m1_sources */
typedef struct ghl_m1_neutrino_source_diagnostics {
  ghl_m1_neutrino_source_path_t path;
  bool closure_fallback_used;
  bool terminal_no_update;
  ghl_m1_implicit_solve_diagnostics implicit;
} ghl_m1_neutrino_source_diagnostics;

typedef enum { ghl_m1_dirn0 = 0, ghl_m1_dirn1, ghl_m1_dirn2 } ghl_m1_direction_t;

typedef enum {
  ghl_m1_state_admission_configured_floor = 0,
  ghl_m1_state_admission_positive = 1
} ghl_m1_state_admission_t;

struct ghl_m1_parameters {
  // The admissible squared reduced-flux limit is (F/E)^2 <= 1 - epsilon_c.
  double epsilon_c;
  double E_floor;
  double closure_root_tolerance;
  int closure_root_max_iterations;
  double zeta_min;
  double fd_epsilon_rel;
  double fd_epsilon_abs;
  int newton_max_iterations;
  // Relative Newton tolerance used by the mixed solver.
  double newton_tolerance;
  // Absolute Newton tolerance in undensitized radiation-energy units.
  double newton_absolute_tolerance;
  /** Maximum normalized residual allowed for a closure solution. */
  double closure_root_residual_tolerance;
  // Four-point transport controls.
  /**
   * Four-point limiter parameter in [0, 2]. The initializer uses the
   * default minmod_theta = 1.0. Zero is also allowed and
   * selects phi = 0 for every stencil. The returned flux is then the
   * low-order flux only where the opacity factor A is 1 or the stencil is a
   * sawtooth; an optically thick face with A < 1 still blends toward the
   * high-order flux with weight 1 - A.
   */
  double minmod_theta;
  /**
   * Lower bound for four-point opacity dissipation suppression in [0, 1].
   * The default is mindiss = 0.0.
   */
  double mindiss;
  ghl_m1_state_admission_t state_admission;
  /**
   * Attempt the requested implicit source step once. The host handles timestep
   * retries when this is true. The initializer preserves legacy substepping.
   */
  bool host_owns_source_retries;
  /**
   * Both initializers select fluid-frame Minerbo (true). Set false only
   * to reproduce the original thin/thick interpolation for comparisons.
   * In moving matter that interpolation can give complex or superluminal
   * characteristic speeds and discontinuous pressure. Avoid it for transport.
   */
  bool comoving_minerbo;
};

/**
 * Initialize the M1 runtime parameters used by the radiation routines.
 *
 * Initialize M1 with the default settings, including metric light-cone
 * transport speeds, squared-ratio realizability repair and fluid-frame
 * Minerbo closure.
 */
ghl_error_codes_t ghl_m1_initialize(
      const double epsilon_c,
      const double E_floor,
      const double zeta_min,
      const double fd_epsilon_rel,
      const double fd_epsilon_abs,
      const int newton_max_iterations,
      const double newton_tolerance,
      ghl_m1_parameters *restrict m1_params);

/**
 * Initialize M1 parameters with explicit relative and absolute Newton
 * tolerances. The absolute tolerance is expressed in undensitized radiation
 * energy-density units and is densitized at the solve point.
 */
ghl_error_codes_t ghl_m1_initialize_with_newton_tolerances(
      const double epsilon_c,
      const double E_floor,
      const double zeta_min,
      const double fd_epsilon_rel,
      const double fd_epsilon_abs,
      const int newton_max_iterations,
      const double newton_relative_tolerance,
      const double newton_absolute_tolerance,
      ghl_m1_parameters *restrict m1_params);

/**
 * @ingroup m1_solver
 * @brief Set the mixed Newton tolerances in the initialized M1 parameters.
 */
ghl_error_codes_t ghl_m1_set_newton_tolerances(
      const double newton_relative_tolerance,
      const double newton_absolute_tolerance,
      ghl_m1_parameters *restrict m1_params);

/**
 * @ingroup m1_solver
 * @brief Set the bracketed scalar Minerbo root-solver controls.
 */
ghl_error_codes_t ghl_m1_set_closure_solver_controls(
      const double root_interval_tolerance,
      const int root_max_iterations,
      ghl_m1_parameters *restrict m1_params);

/**
 * @ingroup m1_solver
 * @brief Set the maximum normalized Minerbo consistency residual that may be
 * accepted by the closure solver.
 *
 * If the residual exceeds this bound, leave the output unchanged.
 */
ghl_error_codes_t ghl_m1_set_closure_residual_tolerance(
      const double max_normalized_residual,
      ghl_m1_parameters *restrict m1_params);

/**
 * @ingroup m1_closure
 * @brief Select the allowed energy range in the initialized M1 parameters.
 *
 * The default uses E_floor. Positive mode admits finite positive energies
 * below E_floor and admits zero energy only with exactly zero flux.
 */
ghl_error_codes_t ghl_m1_set_state_admission(
      const ghl_m1_state_admission_t mode,
      ghl_m1_parameters *restrict m1_params);

/**
 * Input checks for the public M1 routines.
 * Initialization and parameter setters validate the parameters. Each routine
 * assumes valid metric and parameter structures and checks the required
 * pointers, direction, scalar inputs and radiation state. Routines that use
 * a closure tensor also check its finiteness, pressure trace and symmetry.
 * Private functions with the _validated suffix reuse these checks.
 */

/**
 * @ingroup m1_closure
 * @brief Apply only the scalar radiation-energy floor, without flux repair.
 * floor_applied may be NULL.
 *
 * Outputs are unchanged on error.
 */
ghl_error_codes_t ghl_m1_apply_energy_floor(
      const ghl_m1_parameters *restrict m1_params,
      const double E_in,
      double *restrict E_out,
      bool *restrict floor_applied);

/**
 * @ingroup m1_closure
 * @brief Repair the radiation state by rescaling the flux using the squared ratio.
 */
ghl_error_codes_t ghl_m1_realizability_repair(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      ghl_m1_rad_state *restrict rad_state);

/**
 * @ingroup m1_transport
 * @brief Compute sqrt(gammaUU[i][j] F_i F_j) with the shared scaled metric norm.
 *
 * The inverse metric is checked for finiteness, symmetry and positive
 * definiteness even for zero F. The identity metric retains the transport
 * limiter's hypot evaluation order. The output is unchanged on error.
 */
ghl_error_codes_t ghl_m1_compute_covariant_flux_norm(
      const ghl_metric_quantities *restrict metric,
      const double F[3],
      double *restrict norm);

/**
 * @ingroup m1_closure
 * @brief Test the radiation energy floor and metric realizability cone without
 * repairing the state. tolerance_factor is a finite nonnegative multiplier
 * of DBL_EPSILON in the reduced-flux comparison; 128 matches the closure
 * input allowance and zero selects the strict comparison.
 *
 * Positive admission
 * also permits the exact zero-energy, zero-flux state.
 * A densitized state is allowed if E_floor has the same densitization.
 * Parameters and the finite SPD spatial metric must satisfy the requirements above.
 */
ghl_error_codes_t ghl_m1_validate_realizability(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      double tolerance_factor);

/**
 * @ingroup m1_closure
 * @brief Convert coordinate velocity to Eulerian V^i, optional V_i, and Lorentz W.
 *
 * VD may be NULL; all other pointers are required. Outputs are unchanged
 * on error. The metric must satisfy the requirements above.
 */
ghl_error_codes_t ghl_m1_compute_eulerian_velocity(
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      double VU[3],
      double VD[3],
      double *restrict W_out);

/**
 * @ingroup m1_closure
 * @brief Compute the relativistic Minerbo closure using fluid primitives.
 *
 * By default the pressure axis is parallel to the fluid-frame
 * flux. In that frame L/J = (1-b*x^2)I/3 + b*h*h, with h = H/J,
 * x = |h| and b = (3-x+3*x^2)/5. The solver brackets 1-x and rejects
 * failed pressure or covariance checks without switching frames.
 */
ghl_error_codes_t ghl_m1_compute_closure_with_primitives(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure *restrict closure);

/**
 * @ingroup m1_closure
 * @brief Compute diagnostic closure-decomposition fields from the public closure path.
 *
 * The covariant basis and weights correspond to the returned pressure.
 * The admissibility fallback uses the Eulerian isotropic thick basis.
 * The squared reduced flux is always measured in the fluid frame.
 */
ghl_error_codes_t ghl_m1_compute_closure_decomposition_diagnostic(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure_decomposition_diagnostic *restrict diagnostic);

/**
 * @ingroup m1_closure
 * @brief Compute comoving-frame radiation moments from the Eulerian state and closure.
 */
ghl_error_codes_t ghl_m1_compute_comoving_moments(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving);

/**
 * @ingroup m1_sources
 * @brief Compute geometric source terms for the M1 evolution equations.
 *
 * The directional metric derivatives are packed in ghl_metric_quantities as
 * lapse -> d_i(alpha), betaU[j] -> d_i(beta^j), and gammaDD[j][k] -> d_i(gamma_jk).
 */
ghl_error_codes_t ghl_m1_compute_geometry_sources(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_metric_quantities *restrict metric_derivs_x,
      const ghl_metric_quantities *restrict metric_derivs_y,
      const ghl_metric_quantities *restrict metric_derivs_z,
      const ghl_extrinsic_curvature *restrict curv,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_sources *restrict geometry_sources);

/**
 * @ingroup m1_sources
 * @brief Convert undensitized radiation interaction sources into equal-and-opposite
 * matter conservative RHS contributions.
 *
 * If the radiation equations receive
 *   + alpha * sqrt(gamma) * (S_E, S_i),
 * this routine returns the matching matter contributions
 *   - alpha * sqrt(gamma) * (S_E, S_i)
 * for the matter energy and covariant momentum conservative equations.
 */
ghl_error_codes_t ghl_m1_compute_matter_coupling_sources(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_sources *restrict interaction_sources,
      double *restrict source_tildetau,
      double source_tildeS[3]);

/**
 * @ingroup m1_solver
 * @brief Run one host-independent four-variable Newton solve through the shared
 * callback boundary.
 *
 * U_base and U_out use the densitized ordering (tilde E, tilde F_i). The
 * optional observer receives every residual evaluation (initial and trial),
 * Jacobian, accepted-step, and completed-solve events. A residual pointer is
 * non-NULL for all normal events; it may be NULL only for terminal failure
 * after the final iteration. The observer is diagnostic-only: it cannot alter
 * a trial state, status, fallback policy, or solver result.
 *
 * Convergence requires an admissible iterate whose weighted residual merit is
 * no greater than one. A small Newton correction alone does not satisfy the
 * convergence criterion.
 */
ghl_error_codes_t ghl_m1_newton_solve_4d(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_newton_callbacks *restrict callbacks,
      const void *restrict context,
      const double U_base[4],
      double U_out[4],
      ghl_m1_newton_diagnostics *restrict diagnostics);

/**
 * @ingroup m1_solver
 * @brief Evaluate the shared mixed absolute/relative Newton merit.
 */
double ghl_m1_newton_weighted_merit(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const double U[4],
      const double U_base[4],
      const double residual[4]);

/**
 * @ingroup m1_solver
 * @brief Project a densitized E/F_i vector into the configured admissible domain.
 *
 * @param m1_params M1 parameters; required.
 * @param metric Metric quantities with a positive finite sqrt_detgamma;
 *        required.
 * @param U Densitized E/F_i vector in {tilde E, tilde F_i} order; required.
 * @return @c ghl_success after writing the result, or
 *         @c ghl_error_m1_null_pointer when a required pointer is NULL.
 *         On every error, @p U is unchanged.
 */
ghl_error_codes_t ghl_m1_newton_project_admissible(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      double U[4]);

/**
 * @ingroup m1_closure
 * @brief Build the radiation stress-energy tensor from a state and its closure.
 *
 * The output is contravariant R^{mu nu} in ghl_stress_energy::T4, with
 * spacetime indices 0 through 3. This E/F-only kernel validates non-NULL
 * inputs, the metric, finite E/F_i,
 * m1_params->E_floor, the shared M1 realizability cone, and the locally
 * observable supplied-closure tensor properties. It does not inspect a
 * neutrino number density or N_floor. On every error Rmunu is unchanged.
 */
ghl_error_codes_t ghl_m1_compute_stress_energy(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_stress_energy *restrict Rmunu);

/**
 * Compute diagnostic quantities associated with an M1 state and closure.
 *
 * The diagnostic r is reconstructed from the supplied state's scaled
 * covector norm, r = (sqrt(gamma^ij F_i F_j) / E)^2, then clamped to
 * [0, 1 - epsilon_c] before chi_eddington is reported from the supplied
 * closure.
 */
ghl_error_codes_t ghl_m1_compute_diagnostics(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_diagnostics *restrict diagnostics);

#ifdef __cplusplus
}
#endif

/** @} */

#endif // GHL_M1_CORE_H_
