#ifndef GHL_M1_H_
#define GHL_M1_H_

#include "ghl.h"
#include "ghl_nrpyleakage_medium.h"
#include <limits.h>

/* Capabilities of the public M1 parameter and rate structures. */
#define GHL_M1_HAS_HR98 0
#define GHL_M1_HAS_COVARIANCE_LIMIT 0
#define GHL_M1_HAS_AXIAL_FLUX 1

#ifdef __cplusplus
extern "C" {
#endif

/** @addtogroup Radiation
 *  @{ */

/** Undensitized Eulerian radiation moments. E is energy density and F_i is
 * covariant spatial flux; spatial indices 0, 1, 2 denote x, y, z. */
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
  /** |J^2 xi^2 - H_mu H^mu| divided by the closure residual scale; zero for
   * the admissibility fallback. */
  double root_residual;
  /** Number of scalar-root iterations; zero for an endpoint or admissibility
   * fallback. */
  int root_iterations;
  ghl_m1_closure_solve_status_t solve_status;
  /**
   * True when the published tensor uses the primary full-four-dimensional
   * construction. False denotes the exceptional Eulerian admissibility
   * fallback. This field is diagnostic only and is not a runtime selector.
   *
   * When it is false, @c chi is the Eulerian Minerbo Eddington factor built
   * from the Eulerian flux factor sqrt(gamma^ij F_i F_j)/E, while @c xi
   * remains the comoving reduced-flux magnitude of the published tensor. The
   * two are independent reported quantities on this path and are not related
   * by the Minerbo chi(xi) relation that holds for the primary construction.
   * @c root_residual is zero because no scalar four-dimensional root was
   * solved, not because a solved root converged exactly.
   *
   * Two distinct states reach this path:
   *
   * - An exact-zero Eulerian flux with a moving fluid. The covariant thin
   *   dyad vanishes identically, so the primary candidate can fail the
   *   pressure-trace invariant while the Eulerian tensor remains admissible.
   *   This is expected and carries no admissibility concern.
   * - A finite-flux candidate rejected by pressure or Eulerian covariance
   *   positivity. Radiation moments require C^{ij} = P^{ij} - F^i F^j/E to
   *   be positive semidefinite, where F^i is the raised stored covariant flux.
   *   Pressure positivity alone does not ensure this condition. Moving-fluid
   *   transverse radiation can require this fallback without a universal
   *   fluid-speed cutoff. Hosts requiring the primary construction should
   *   monitor this field.
   */
  bool four_point_compatibility;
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
  /** Mixed absolute/relative weighted residual merit Phi. Success implies
   * residual_scaled_norm <= 1. A branched source path that performs no Newton
   * iteration (thin, thick-equilibrium, scattering-dominated) reports zero
   * residuals and zero newton_iterations; ghl_m1_neutrino_source_diagnostics
   * path identifies the branch that produced the endpoint. */
  double residual_scaled_norm;
  /** Bitwise OR of ghl_m1_solution_path_flag_t values. */
  unsigned int solution_path_flags;
} ghl_m1_implicit_solve_diagnostics;

/** @ingroup m1_solver
 *
 * Observable stages of the shared four-variable Newton driver.
 *
 * The driver reports only stages it owns. Residual events include the initial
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
  /** Weighted residual merit at the current or published iterate. A
   * successful solve reports a value no greater than one. */
  double residual_weighted_merit;
} ghl_m1_newton_diagnostics;

/** @ingroup m1_solver
 *
 * Observer used by the public structured Newton diagnostic boundary.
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

/** @ingroup m1_solver
 *
 * Evaluate the four-component residual at one densitized iterate.
 *
 * @param context Opaque caller context passed through the Newton driver.
 * @param U Densitized iterate in the ordering {tilde E, tilde F_x, tilde F_y,
 *        tilde F_z}; the callback must not modify it.
 * @param residual Output residual in the same four-component ordering.
 * @return Status consumed by the driver's admissibility and retry policy;
 *         @c ghl_success publishes a residual, while
 *         @c ghl_error_m1_implicit_admissibility permits the driver's
 *         admissibility projection during a line search.
 */
typedef ghl_error_codes_t (*ghl_m1_newton_residual_callback)(
      const void *restrict context,
      const double U[4],
      double residual[4]);

/** @ingroup m1_solver
 *
 * Evaluate the 4x4 Jacobian at one densitized iterate.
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

/** @ingroup m1_solver
 *
 * Callback bundle for the public structured Newton diagnostic boundary.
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

/** Explicit local neutrino-source route. The zero value preserves the
 * existing GRHayL implicit source behavior. */
typedef enum {
  ghl_m1_neutrino_source_grhayl_implicit = 0,
  ghl_m1_neutrino_source_branched_compatibility
} ghl_m1_neutrino_source_policy_t;

/** Matter-composition bookkeeping used by the source-policy dispatcher. */
typedef enum {
  /* Preserve GRHayL's established charged-current-only composition contract. */
  ghl_m1_neutrino_ye_from_charged_current = 0,
  /* Use the signed total-number composition source when requested. */
  ghl_m1_neutrino_ye_from_signed_total_number
} ghl_m1_neutrino_ye_policy_t;

/** Selected branch of the transactional local neutrino source update. */
typedef enum {
  ghl_m1_neutrino_source_path_none = 0,
  ghl_m1_neutrino_source_path_thin_explicit,
  ghl_m1_neutrino_source_path_thick_equilibrium,
  ghl_m1_neutrino_source_path_scattering_dominated,
  ghl_m1_neutrino_source_path_general_implicit,
  ghl_m1_neutrino_source_path_terminal_no_update,
  ghl_m1_neutrino_source_path_hard_failure
} ghl_m1_neutrino_source_path_t;

/** @ingroup m1_sources
 * Host-supplied controls for the opt-in branched source policy.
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
 * GRHayL's charged-current-only contract; the signed-total option is available
 * when signed-total composition bookkeeping is required. */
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
  /* The admissible squared reduced-flux limit is (F/E)^2 <= 1 - epsilon_c. */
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
  /** Maximum normalized consistency residual accepted for publication. */
  double closure_root_residual_tolerance;
  /* Four-point transport controls. */
  /**
   * Four-point limiter parameter in [0, 2]. The initializer uses the
   * canonical value minmod_theta = 1.0. The value zero is in range and
   * selects phi = 0 for every stencil. The published flux is then the
   * low-order flux only where the opacity factor A is 1 or the stencil is a
   * sawtooth; an optically thick face with A < 1 still blends toward the
   * high-order flux with weight 1 - A.
   */
  double minmod_theta;
  /**
   * Lower bound for four-point opacity dissipation suppression in [0, 1].
   * The initializer uses the canonical value mindiss = 0.0.
   */
  double mindiss;
  ghl_m1_state_admission_t state_admission;
  /** Attempt the requested implicit source stage once. The host owns timestep
   * retries when this is true. The initializer preserves legacy substepping. */
  bool host_owns_source_retries;
};

/**
 * Initialize the M1 runtime parameters used by the radiation routines.
 *
 * This routine initializes the canonical M1 method: metric light-cone
 * transport speeds, squared-ratio realizability repair, and the primary full
 * four-dimensional closure with its flagged pressure/covariance admissibility
 * fallback.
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

/** Initialize M1 parameters with explicit relative and absolute Newton
 * tolerances. The absolute tolerance is expressed in undensitized radiation
 * energy-density units and is densitized at the solve point. */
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

/** @ingroup m1_solver
 * Update the mixed Newton tolerances on an initialized parameter bundle. */
ghl_error_codes_t ghl_m1_set_newton_tolerances(
      const double newton_relative_tolerance,
      const double newton_absolute_tolerance,
      ghl_m1_parameters *restrict m1_params);

/** @ingroup m1_solver
 * Set the bracketed scalar Minerbo root-solver controls. */
ghl_error_codes_t ghl_m1_set_closure_solver_controls(
      const double root_interval_tolerance,
      const int root_max_iterations,
      ghl_m1_parameters *restrict m1_params);

/** @ingroup m1_solver
 * Set the maximum normalized Minerbo consistency residual that may be
 * published. Finite candidates above this bound fail transactionally. */
ghl_error_codes_t ghl_m1_set_closure_residual_tolerance(
      const double max_normalized_residual,
      ghl_m1_parameters *restrict m1_params);

/** @ingroup m1_closure
 * Select the energy admission policy on an initialized parameter bundle.
 * The default uses E_floor. Positive mode admits finite positive energies
 * below E_floor and admits zero energy only with exactly zero flux.
 */
ghl_error_codes_t ghl_m1_set_state_admission(
      const ghl_m1_state_admission_t mode,
      ghl_m1_parameters *restrict m1_params);

/**
 * Runtime contract for public M1 compute kernels:
 *
 * - Initialization and the M1 parameter setters validate the parameter
 *   values. The metric and parameter structs are then trusted: kernels do
 *   not re-validate them on every call.
 * - Every public runtime kernel validates its own required pointers, its
 *   direction argument where it takes one, and the scalar inputs and radiation
 *   state it consumes. A kernel that consumes a closure tensor checks its
 *   finiteness, pressure trace and symmetry.
 * - Radiation-private `_validated` variants are not part of the installed
 *   surface; they reuse an already-checked state or closure across several
 *   internal evaluations.
 */

/** @ingroup m1_closure
 *
 * Apply only the scalar radiation-energy floor, without flux repair.
 * floor_applied may be NULL. Outputs are unchanged on error.
 */
ghl_error_codes_t ghl_m1_apply_energy_floor(
      const ghl_m1_parameters *restrict m1_params,
      const double E_in,
      double *restrict E_out,
      bool *restrict floor_applied);

/** @ingroup m1_closure
 * Repair a radiation state using the canonical squared-ratio flux rescale. */
ghl_error_codes_t ghl_m1_realizability_repair(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      ghl_m1_rad_state *restrict rad_state);

/** @ingroup m1_transport
 * Compute sqrt(gammaUU[i][j] F_i F_j) with the shared scaled metric norm.
 * The inverse metric is checked for finiteness, symmetry and positive
 * definiteness even for zero F. The identity metric retains the transport
 * limiter's hypot evaluation order. The output is unchanged on error.
 */
ghl_error_codes_t ghl_m1_compute_covariant_flux_norm(
      const ghl_metric_quantities *restrict metric,
      const double F[3],
      double *restrict norm);

/** @ingroup m1_closure
 * Test the radiation energy floor and metric realizability cone without
 * repairing the state. tolerance_factor is a finite nonnegative multiplier
 * of DBL_EPSILON in the reduced-flux comparison; 128 matches the closure
 * input allowance and zero selects the strict comparison. Positive admission
 * also permits the exact zero-energy, zero-flux state.
 * A densitized state is allowed if E_floor has the same densitization.
 * Parameters and the finite SPD spatial metric follow the runtime contract.
 */
ghl_error_codes_t ghl_m1_validate_realizability(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      double tolerance_factor);

/** @ingroup m1_closure
 * Convert coordinate velocity to Eulerian V^i, optional V_i, and Lorentz W.
 * VD may be NULL; all other pointers are required. Outputs are unchanged
 * on error. The metric follows the runtime contract above.
 */
ghl_error_codes_t ghl_m1_compute_eulerian_velocity(
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      double VU[3],
      double VD[3],
      double *restrict W_out);

/** @ingroup m1_closure
 * Compute the relativistic Minerbo closure using fluid primitives. This is
 * the public closure entry point; the Minerbo implementation is private. */
ghl_error_codes_t ghl_m1_compute_closure_with_primitives(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure *restrict closure);

/** @ingroup m1_closure
 *
 * Compute diagnostic closure-decomposition fields from the public closure path.
 *
 * The covariant basis and weights correspond to the published pressure.
 * The admissibility fallback uses the Eulerian isotropic thick basis.
 * The squared reduced flux is always measured in the fluid frame.
 */
ghl_error_codes_t ghl_m1_compute_closure_decomposition_diagnostic(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure_decomposition_diagnostic *restrict diagnostic);

/** @ingroup m1_closure
 *
 * Compute comoving-frame radiation moments from the Eulerian state and closure.
 */
ghl_error_codes_t ghl_m1_compute_comoving_moments(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving);

/** @ingroup m1_sources
 *
 * Compute geometric source terms for the M1 evolution equations.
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

/** @ingroup m1_sources
 *
 * Convert undensitized radiation interaction sources into equal-and-opposite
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

/** @ingroup m1_transport
 *
 * Compute the characteristic wavespeeds used by the M1 transport flux.
 *
 * This routine returns the canonical conservative light-cone speed estimates,
 * -beta^d +/- alpha sqrt(gamma^{dd}). It does not compute closure-dependent
 * M1 eigenvalue estimates or apply an optical-depth cap.
 *
 * metric_face must provide a coherent face metric with SPD and
 * inverse-consistent gammaDD and gammaUU tensors.
 */
ghl_error_codes_t ghl_m1_compute_raw_lightcone_speeds(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      double *restrict s_minus_raw,
      double *restrict s_plus_raw);

/** @ingroup m1_transport
 * Compute a thin-limit estimate of the M1 signal speed along a coordinate
 * direction d. For unit flux direction n, the estimate is the larger
 * of |+alpha n^d - beta^d| and |-alpha n^d - beta^d|, capped by the local
 * light-cone speed. It vanishes transverse to a beam in flat space with
 * zero shift.
 *
 * Callers must establish collimation before using this Rusanov dissipation
 * cap. Even a small nonzero flux can define a direction. Zero flux or an
 * unusable direction gives the full light-cone speed. */
ghl_error_codes_t ghl_m1_compute_thin_limit_characteristic_speed(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_direction_t direction,
      double *restrict signal_speed);

/** @ingroup m1_transport */
ghl_error_codes_t ghl_m1_clip_hll_speeds(
      const double s_minus_raw,
      const double s_plus_raw,
      double *restrict s_minus,
      double *restrict s_plus);

/** @ingroup m1_transport */
ghl_error_codes_t ghl_m1_compute_wavespeeds(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      double *restrict s_minus,
      double *restrict s_plus);

/** @ingroup m1_transport
 * Undensitized pointwise physical E/F_i flux in one coordinate direction. */
ghl_error_codes_t ghl_m1_compute_physical_flux(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      double *restrict flux_E,
      double flux_F[3]);

/** @ingroup m1_transport
 * Symmetric M1 Rusanov E/F_i flux from caller-supplied physical fluxes. */
ghl_error_codes_t ghl_m1_compute_rusanov_flux(
      const ghl_m1_rad_state *restrict state_L,
      const ghl_m1_rad_state *restrict state_R,
      const double physical_flux_E_L,
      const double physical_flux_F_L[3],
      const double physical_flux_E_R,
      const double physical_flux_F_R[3],
      const double speed,
      double *restrict flux_E,
      double flux_F[3]);

/** @ingroup m1_transport
 *
 * Compute a component-wise symmetric Rusanov interface flux.
 *
 * The component arrays contain undensitized conserved quantities and their
 * corresponding physical fluxes on the left and right sides. The same
 * nonnegative speed is applied to every component. Inputs and candidates are
 * validated before publication, so an error leaves the output buffer
 * unchanged.
 *
 * @param state_L Undensitized left state with @p component_count components.
 * @param state_R Undensitized right state with @p component_count components.
 * @param physical_flux_L Undensitized physical flux corresponding to
 *        @p state_L.
 * @param physical_flux_R Undensitized physical flux corresponding to
 *        @p state_R.
 * @param component_count Positive number of components in each array.
 * @param speed Nonnegative interface speed applied componentwise.
 * @param flux Output numerical flux with @p component_count components. It is
 *        not densitized by this helper.
 * @return @c ghl_success on publication; otherwise @p flux is unchanged.
 */
ghl_error_codes_t ghl_calculate_Rusanov_flux(
      const double *restrict state_L,
      const double *restrict state_R,
      const double *restrict physical_flux_L,
      const double *restrict physical_flux_R,
      const int component_count,
      const double speed,
      double *restrict flux);

/** @ingroup m1_transport
 * Scalar symmetric Rusanov flux, used by neutrino number transport. */
ghl_error_codes_t ghl_m1_compute_number_rusanov_flux(
      const double N_L,
      const double N_R,
      const double physical_flux_L,
      const double physical_flux_R,
      const double speed,
      double *restrict number_flux);

/** @ingroup m1_transport
 * GRHayL ordering for the five grey-neutrino transport components. */
typedef enum {
  ghl_m1_neutrino_transport_N = 0,
  ghl_m1_neutrino_transport_E,
  ghl_m1_neutrino_transport_Fx,
  ghl_m1_neutrino_transport_Fy,
  ghl_m1_neutrino_transport_Fz,
  ghl_m1_neutrino_transport_component_count
} ghl_m1_neutrino_transport_component_t;

/** @ingroup m1_transport */
typedef struct ghl_m1_four_point_transport_diagnostics {
  double phi[ghl_m1_neutrino_transport_component_count];
  bool sawtooth[ghl_m1_neutrino_transport_component_count];
  double opacity_suppression;
  double face_speed;
} ghl_m1_four_point_transport_diagnostics;

/** @ingroup m1_transport
 * Evaluate one canonical four-point blended face flux.
 *
 * State and physical-flux inputs are undensitized and use
 * {N,E,Fx,Fy,Fz}. The stencil is {j-1,j,j+1,j+2}; physical_flux_L/R and
 * speed_L/R belong to j and j+1. delta_x is coordinate spacing, not proper
 * face-normal thickness. The returned flux is multiplied by the face
 * sqrt(det(gamma)) exactly once. The canonical caller supplies uncapped
 * light-cone speeds. The separate diffusion correction is not part of this
 * operator.
 *
 * @param m1_params Initialized M1 limiter parameters. The canonical
 *        four-point controls are read from this bundle.
 * @param metric_face Coherent face metric, including a positive
 *        @c sqrt_detgamma used for the single output densitization.
 * @param state_stencil Four states in stencil order {j-1,j,j+1,j+2}; each
 *        row uses the component order {N,E,Fx,Fy,Fz}.
 * @param physical_flux_L Undensitized physical flux at cell j, in the same
 *        five-component order.
 * @param physical_flux_R Undensitized physical flux at cell j+1, in the same
 *        five-component order.
 * @param speed_L Uncapped light-cone speed associated with cell j.
 * @param speed_R Uncapped light-cone speed associated with cell j+1.
 * @param kappa_face Face transport opacity in code inverse-length units,
 *        consistent with @p delta_x.
 * @param delta_x Coordinate spacing in the selected direction. This is not
 *        proper normal spacing.
 * @param flux_tilde Output densitized face flux in {N,E,Fx,Fy,Fz} order.
 * @param diagnostics Optional output diagnostics. Pass NULL when they are not
 *        needed.
 * @return @c ghl_success on publication; otherwise the output flux and
 *         diagnostics remain unchanged.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_four_point_transport_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/** @ingroup m1_transport
 * Evaluate a four-point blended face flux from volume-weighted operands.
 *
 * The caller must supply the four stencil states after applying the desired
 * cell-volume factors and both physical face fluxes after applying the
 * desired face-volume factor. The stencil is {j-1,j,j+1,j+2}; the prepared
 * physical_flux_L/R and speed_L/R belong to j and j+1. The function applies
 * the same Rusanov flux, componentwise limiter, opacity suppression, and
 * high/low blend as
 * @c ghl_m1_compute_neutrino_four_point_transport_flux, but does not inspect
 * or multiply by a face metric. The returned flux is therefore already
 * weighted according to the caller's volume-weighted operands. The opacity
 * and coordinate-spacing controls retain the same units and meaning as in
 * the pointwise API. The canonical caller supplies uncapped light-cone
 * speeds. The separate diffusion correction is not part of this operator.
 *
 * This entry point is intentionally separate from the pointwise API: do not
 * pass volume-weighted operands to the pointwise function, which applies its
 * one face-metric densitization factor.
 *
 * @param m1_params Initialized M1 limiter parameters. The canonical
 *        four-point controls are read from this bundle.
 * @param state_stencil Four already volume-weighted states in stencil order
 *        {j-1,j,j+1,j+2}; each row uses {N,E,Fx,Fy,Fz}.
 * @param physical_flux_L Volume-weighted physical flux at cell j.
 * @param physical_flux_R Volume-weighted physical flux at cell j+1.
 * @param speed_L Uncapped light-cone speed associated with cell j.
 * @param speed_R Uncapped light-cone speed associated with cell j+1.
 * @param kappa_face Face transport opacity in code inverse-length units,
 *        consistent with @p delta_x.
 * @param delta_x Coordinate spacing in the selected direction. This is not
 *        proper normal spacing.
 * @param flux_tilde Output volume-weighted face flux in {N,E,Fx,Fy,Fz} order.
 * @param diagnostics Optional output diagnostics. Pass NULL when they are not
 *        needed.
 * @return @c ghl_success on publication; otherwise the output flux and
 *         diagnostics remain unchanged.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux(
      const ghl_m1_parameters *restrict m1_params,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/** @ingroup m1_transport
 * Compute the canonical candidate and its full scalar-Rusanov anchor together.
 * Operands and densitization match ghl_m1_compute_neutrino_four_point_transport_flux.
 * Both five-component outputs are required and must be disjoint; neither
 * output nor optional diagnostics changes on error. The anchor uses the same
 * uncapped face speed and physical operands as the candidate, with no opacity
 * suppression or high-order correction. The host owns common-factor blending,
 * actual-face divergence, domain validation and conservative publication.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_four_point_transport_flux_pair(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      double rusanov_flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/** @ingroup m1_transport
 * Paired candidate/anchor variant for already volume-weighted operands.
 * The operand contract is that of
 * ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux; no
 * additional metric or volume factor is applied. Output disjointness and
 * transactional publication match the pointwise paired variant.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux_pair(
      const ghl_m1_parameters *restrict m1_params,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      double rusanov_flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/** @ingroup m1_transport
 * Componentwise stage of the four-point blended operator, published so a
 * caller can inspect the limiter decision independently of the full flux
 * update. */
ghl_error_codes_t ghl_m1_compute_four_point_flux_limiter(
      const ghl_m1_parameters *restrict m1_params,
      const double dum,
      const double duc,
      const double dup,
      double *restrict phi,
      bool *restrict sawtooth);

/** @ingroup m1_transport */
ghl_error_codes_t ghl_m1_compute_four_point_opacity_suppression(
      const ghl_m1_parameters *restrict m1_params,
      const double kappa_face,
      const double delta_x,
      double *restrict A);

/** @ingroup m1_transport */
ghl_error_codes_t ghl_m1_compute_four_point_blended_flux(
      const double flux_high,
      const double flux_low,
      const double phi,
      const bool sawtooth,
      const double A,
      double *restrict flux_num);

/** @ingroup m1_transport
 *
 * Compute the proper face-normal thickness for a coordinate-direction face.
 *
 * For a face normal to x^d, this returns
 * delta_l = delta_x^d / sqrt(gamma^{dd}) using the supplied face metric.
 */
ghl_error_codes_t ghl_m1_compute_face_normal_delta_l(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double delta_x_d,
      double *restrict delta_l);

/** @ingroup m1_transport
 *
 * Compute the thick-limit comoving radiation energy and validity flag.
 *
 * A return value of @ref ghl_success means that the arithmetic completed;
 * callers must still inspect `Jthick_is_valid`.  The candidate is usable by
 * the optional diffusion correction only when that flag is true, which
 * requires a finite, strictly positive value.  A completed calculation may
 * therefore return `ghl_success` with `*Jthick_is_valid == false`.
 */
ghl_error_codes_t ghl_m1_compute_Jthick(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      double *restrict Jthick,
      bool *restrict Jthick_is_valid);

/** @ingroup m1_transport
 * Compute the harmonic face diffusion coefficient from transport opacities. */
ghl_error_codes_t ghl_m1_compute_harmonic_diffusion_coefficient(
      const double chi_tr_L,
      const double chi_tr_R,
      double *restrict D_face);

/** @ingroup m1_transport
 * Apply the optional Fick diffusion correction to an HLL energy flux.
 * The caller selects this route explicitly; the ordinary public HLL/Rusanov
 * fluxes remain unchanged. On any non-success return, every non-NULL output
 * argument is left unchanged. A successful no-op publishes the input HLL
 * flux and `a_face = 1` when requested; a successful active path publishes
 * the corrected flux and its blend factor. */
ghl_error_codes_t ghl_m1_compute_diffusion_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double hll_flux_tildeE,
      const double E_star,
      const double Jthick_L,
      const bool Jthick_L_is_valid,
      const double Jthick_R,
      const bool Jthick_R_is_valid,
      const double gradJthick_face[3],
      const double W_face,
      const double V_face[3],
      const double chi_tr_face,
      const double D_face,
      const double delta_l,
      double *restrict corrected_flux_tildeE,
      double *restrict a_face);

/** @ingroup m1_solver
 *
 * Run one host-independent four-variable Newton solve through the shared
 * callback boundary.
 *
 * U_base and U_out use the densitized ordering (tilde E, tilde F_i). The
 * optional observer receives every residual evaluation (initial and trial),
 * Jacobian, accepted-step, and completed-solve events. A residual pointer is
 * non-NULL for all normal events; it may be NULL only for terminal failure
 * after the final iteration. The observer is diagnostic-only: it cannot alter
 * a trial state, status, fallback policy, or production result.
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

/** @ingroup m1_solver
 * Evaluate the shared mixed absolute/relative Newton merit. */
double ghl_m1_newton_weighted_merit(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const double U[4],
      const double U_base[4],
      const double residual[4]);

/** @ingroup m1_solver
 *
 * Project a densitized E/F_i vector into the configured admissible domain.
 *
 * @param m1_params M1 parameters; required.
 * @param metric Metric quantities with a positive finite sqrt_detgamma;
 *        required.
 * @param U Densitized E/F_i vector in {tilde E, tilde F_i} order; required.
 * @return @c ghl_success on publication, or
 *         @c ghl_error_m1_null_pointer when a required pointer is NULL.
 *         On every error, @p U is unchanged.
 */
ghl_error_codes_t ghl_m1_newton_project_admissible(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      double U[4]);

/** @ingroup m1_closure
 *
 * Build the radiation stress-energy tensor from a state and its closure.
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

/* ============================================================================
 * Grey three-species neutrino M1 transport (one-group contract)
 *
 * Scope:
 *   - One transported number density N, one energy density E, one covariant
 *     flux F_i per species.
 *   - Three species: nu_e (lepton weight +1), nu_bar_e / anti-nu_e (-1),
 *     nu_x (lumped heavy lepton, 0).
 *   - Grey, one-group only; no group-indexed transport API is provided.
 *   - M1 closure and comoving moments for E/F_i are reused to construct the
 *     grey number current and its E/F-derived transport velocity.
 *   - Source solve uses frozen, provider-supplied neutrino rates
 *     (ghl_m1_neutrino_rates). The provider is responsible for EOS lookup,
 * weak-equilibrium targets, unit conversion, and channel-specific microphysics.
 * ========================================================================== */

/**
 * Neutrino species enumeration for the grey three-species M1 framework.
 *
 * ghl_m1_neutrino_anue is the code-facing electron-antineutrino name;
 * nu_bar_e is the conventional symbol for the same species.
 */
typedef enum {
  ghl_m1_neutrino_nue = 0,
  ghl_m1_neutrino_anue = 1,
  ghl_m1_neutrino_nux = 2,
  ghl_m1_neutrino_species_count = 3
} ghl_m1_neutrino_species_t;

/** Grey pair-production channels carried separately from one-body rates. */
typedef enum {
  ghl_m1_neutrino_pair_process_pair = 0,
  ghl_m1_neutrino_pair_process_plasmon,
  ghl_m1_neutrino_pair_process_bremsstrahlung,
  ghl_m1_neutrino_pair_process_count
} ghl_m1_neutrino_pair_process_t;

/** @ingroup m1_sources
 *
 * Per-species neutrino state carried through transport and source solves.
 *
 * N is the Eulerian neutrino number density, E is the Eulerian radiation
 * energy density, and F is the covariant Eulerian radiation flux. Densitized
 * host storage (sqrt(gamma) * N, sqrt(gamma) * E, sqrt(gamma) * F_i) must be
 * undensitized by the host with the appropriate cell or face sqrt_detgamma
 * before any Radiation pointwise call.
 */
typedef struct ghl_m1_neutrino_state {
  double N;
  double E;
  double F[3];
} ghl_m1_neutrino_state;

/** @ingroup m1_sources
 *
 * Per-species neutrino runtime parameters.
 *
 * Zero initialization permits N == 0, selects strict J > 0, uses
 * 64*DBL_EPSILON for the Gamma_N floor, disables optional comoving-mean-energy
 * bounds. The terminal fallback is always the transactional no-update policy. When
 * enforce_mean_energy_bounds is nonzero, each positive bound is checked
 * independently against the final repaired endpoint mean energy
 * J*Gamma_N/N in the same code energy-per-number units as
 * ghl_m1_neutrino_rates::mean_energy. A nonpositive lower or upper bound
 * disables that bound. Out-of-bounds endpoints are rejected with no clamp;
 * N == 0 retains the existing skip of this ratio check. The check applies to
 * the ordinary implicit update, the thin/thick/scattering source paths, and
 * the public thin-update wrappers.
 */
typedef struct ghl_m1_neutrino_parameters {
  /** Nonnegative neutrino-number floor used by state repair. */
  double N_floor;
  /** Positive lower mean-energy bound; nonpositive disables this bound. */
  double mean_energy_min;
  /** Positive upper mean-energy bound; nonpositive disables this bound. */
  double mean_energy_max;
  /** Nonzero enables validation of the positive mean-energy bounds. */
  int enforce_mean_energy_bounds;
  double J_floor;
  double Gamma_N_floor;
  /** Opt-in transported mean-energy-squared opacity closure (r^2).
   * Zero preserves the stored grey coefficients. No spectral quadrature is
   * evaluated; all stage/trial calls must carry the same setting. */
  bool transported_spectrum;
  /** Optional upper bound on this species' occupation over energy, in (0,1].
   * It must apply throughout the source call. Zero means unavailable. */
  double pair_max_occupation;
} ghl_m1_neutrino_parameters;

/** Logarithms of the unblocked pair emissivities and LTE blocking odds. */
typedef struct {
  bool active, use_trial_vacancy;
  double log_number, log_energy, log_odds[2];
} ghl_m1_neutrino_log_annihilation;

/** Material-kernel metadata retained with the provider's LTE rate packet.
 * Energies are MeV. eta is the equilibrium neutrino degeneracy.
 * Zero initialization marks absent material metadata. */
typedef struct ghl_m1_neutrino_spectral_data {
  bool available;
  double temperature_MeV;
  double mu_e_MeV;
  double eta;
  int sign;
  /** True when the material charged-current rates include scalar decay. */
  bool use_decay;
} ghl_m1_neutrino_spectral_data;

/** @ingroup m1_rates
 *
 * Provider-supplied frozen neutrino rate bundle for a single cell and species.
 *
 * The provider computes this bundle from EOS state, composition, blocking,
 * degeneracy, weak equilibrium, and channel-specific microphysics. Radiation
 * consumes the bundle without performing EOS lookup. Optional transported
 * opacity completion scales contributions with a known energy-squared kernel.
 * Field semantics:
 *   - eta_N, eta_E     : scalar grey number and energy emissivities (>= 0);
 *                        electron flavors contain charged-current-only
 *                        emission,
 *                        while nu_x contains the enabled aggregate
 *                        pair/plasmon/bremsstrahlung emission.
 *   - kappa_a_N,
 *     kappa_a_E        : scalar grey number and energy effective extinction
 *                        coefficients (>= 0), in inverse code-time units;
 *                        electron flavors contain charged-current-only
 *                        extinction. The physical provider defaults to stimulated
 *                        absorption and can select ordinary absorption.
 *                        For nu_x, the scalar
 *                        coefficients include enabled pair, plasmon, and
 *                        bremsstrahlung contributions.
 *   - kappa_s          : separate isoenergetic scattering opacity (>= 0)
 *   - kappa_tr         : transport opacity, kappa_a_E + kappa_s
 *   - n_eq, J_eq       : grey comoving-frame equilibrium number and energy
 *                        density targets (>= 0); the provider supplies
 *                        neutrino weak-equilibrium targets with
 *                        J_eq = n_eq*mean_energy.
 *   - mean_energy      : positive grey mean neutrino energy used in provider
 *                        construction and diagnostics, in equilibrium
 *                        validation through J_eq = n_eq*mean_energy, and by
 *                        the optional stiff endpoint-number projection and
 *                        transported spectral temperature; it
 *                        is not used to construct the number current.
 *   - lepton_weight    : species lepton weight (+1, -1, or 0).
 *   - eta_N_cc, kappa_a_N_cc: charged-current subset used exclusively for
 *                        electron-lepton exchange; both are zero for nu_x.
 *   - eta_N_pair, eta_E_pair: pair, plasmon, and bremsstrahlung emissivities,
 *                        indexed by ghl_m1_neutrino_pair_process_t; number
 *                        emissivities are shared by the electron pair and
 *                        energy emissivities retain each raw spectrum.
 * For nu_x, the scalar coefficients retain the aggregate approximation and
 * the pair arrays are zero; its four-flavor multiplicity is already applied.
 * Initialize the complete struct, including absent process arrays. Electron
 * pair channels require ghl_m1_solve_neutrino_pair_source_update; single-species
 * source operations reject them and legacy non-CC electron number rates.
 * Electron transport opacity includes the partner-dependent inverse pair
 * energy opacity in addition to scalar kappa_tr
 * (docs/raw/Radiation_pair_source_model.md).
 * Validation enforces aggregate and charged-current Kirchhoff identities,
 * J_eq = n_eq*mean_energy, and exact species/lepton-weight consistency.
 * The physical provider retains matter-LTE spectral weighting; these identities
 * alone do not establish accuracy for arbitrary nonequilibrium spectra.
 * See docs/raw/Radiation_charged_current_model.md for the spectral operator.
 */
typedef struct ghl_m1_neutrino_rates {
  ghl_m1_neutrino_species_t species;
  double eta_N;
  double eta_E;
  double kappa_a_N;
  double kappa_a_E;
  double kappa_s;
  double kappa_tr;
  double n_eq;
  double J_eq;
  double mean_energy;
  double lepton_weight;
  double eta_N_cc;
  double kappa_a_N_cc;
  /** Number emissivity for each shared electron-flavor pair process. */
  double eta_N_pair[ghl_m1_neutrino_pair_process_count];
  /** Raw energy emissivity for each electron-flavor pair process. */
  double eta_E_pair[ghl_m1_neutrino_pair_process_count];
  /** Optional, matter-only spectral kernel; never contains transported moments. */
  ghl_m1_neutrino_spectral_data spectral;
  /** Optional inelastic scattering on electrons and positrons for this
   * species. Requires material T and mu_e in spectral. The aggregate
   * heavy-lepton closure assumes equal spectra for all four heavy species. */
  bool inelastic_scattering;
  /** Material vacuum correction for weighted electron pair emission. */
  ghl_nrpyleakage_pair_vacuum annihilation_vacuum;
  ghl_m1_neutrino_log_annihilation log_annihilation;
  /** Scale FD lookup units to the provider LTE moments. Zero uses unity. */
  double inelastic_number_scale, inelastic_energy_scale;
  /** Omit heavy scattering for a radiation state outside the lookup domain. */
  bool omit_inelastic_outside_radiation_domain;
  /** The inverse plasmon and bremsstrahlung selections must match for both electron
   * flavors. */
  unsigned int pair_inverse;
  /** For dilute electron flavors the projected LTE products can vanish.
   * The reciprocal coefficients multiply the partner number and either
   * the local number or energy. They already include the inverse mask. */
  bool dilute_lte;
  /** Inverse selection used to assemble the normalized dilute coefficients.
   * Recompute the packet when changing this selection. */
  unsigned int dilute_pair_inverse;
  double inverse_number, inverse_energy;
  /** For caller-supplied rates with an E^2 kernel for every nonzero scalar
   * opacity. In this case both scattering components below must be zero. */
  bool opacities_are_energy_squared;
  /** Material scattering split for transported-spectrum weighting. Their
   * sum must equal kappa_s when either component is supplied. Two zeros
   * leave kappa_s at its material value. Keeping both components preserves
   * small targets when the rounded total is dominated by the other one. */
  double kappa_s_energy_squared, kappa_s_fixed;
} ghl_m1_neutrino_rates;

/** Fixed-number thermalization and l=0 stimulated flux drag, inverse code
 * time. This grey FD closure neglects finite electron mass.
 * See docs/raw/Radiation_heavy_inelastic_scattering.md. */
typedef struct ghl_m1_neutrino_inelastic_coefficients {
  double J_eq_number;
  double energy_relaxation;
  double momentum_relaxation;
  double energy_source;
  double temperature_ratio;
  double eta_number_equilibrium;
  bool momentum_bound_applied;
  /** The default heavy channel supplied zero exchange outside its radiation domain. */
  bool omitted_outside_radiation_domain;
} ghl_m1_neutrino_inelastic_coefficients;

/** Evaluate the species scattering map from comoving energy and literal number.
 * An out-of-domain state skips the channel when omission is enabled in the
 * rate packet. Strict lookup errors and invalid requests leave output unchanged.
 * Exact vacuum
 * returns zero; the disabled channel returns zero without reconstruction.
 * Does not query the EOS or perform runtime two-energy quadrature. */
ghl_error_codes_t ghl_m1_compute_neutrino_inelastic_coefficients(
      const ghl_m1_neutrino_rates *restrict rates,
      double J,
      double n_com,
      ghl_m1_neutrino_inelastic_coefficients *restrict coefficients);

/** Radiation-dependent extinction, distinct from a cached LTE rate bundle.
 * Units are inverse code time. Number and energy weights remain distinct. */
typedef struct ghl_m1_neutrino_opacities {
  double kappa_a_N, kappa_a_E, kappa_s, kappa_tr;
  /** Transported-to-equilibrium mean-energy ratio (diagnostic only). */
  double mean_energy_ratio;
  /** Effective-to-material opacity ratios (one for a fixed or absent coefficient).
   * Factors saturate at DBL_MAX when needed; physical opacities are evaluated
   * independently of the diagnostic factors. */
  double absorption_number_factor, absorption_energy_factor, scattering_factor;
} ghl_m1_neutrino_opacities;

/** Apply the transported grey opacity closure using comoving J and n_com.
 * With transported_spectrum enabled, multiply the declared E^2 contributions
 * by r^2, r=(J/n_com)/mean_energy, and rebuild kappa_tr. The physical provider
 * identifies coherent targets and recoil-free elastic nucleons. Capture,
 * heavy thermal absorption and recoil-corrected nucleons use material rates.
 * NEPS drag is separate: use the transport-from-states helper to include it.
 * No spectral quadrature, microscopic-response fallback or extra EOS call is
 * performed. The scaling assumes a dilation at fixed spectral shape.
 * Emissivities and equilibrium targets stay unchanged. Exact LTE anchors and
 * the empty spectrum retain baseline coefficients; mismatched zero moments
 * and unrepresentable final opacities fail without publishing outputs.
 * A zero baseline coefficient stays zero. Inputs/outputs are code units. */
ghl_error_codes_t ghl_m1_compute_neutrino_spectral_opacities(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      double J,
      double n_com,
      ghl_m1_neutrino_opacities *restrict opacities);

/** @ingroup m1_transport
 * State-aware transport opacity at a cell/face endpoint. Recompute from
 * each current IMEX stage endpoint; never cache this result with a matter-only
 * key. Includes the existing partner-dependent pair extinction. */
ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities_from_states(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double opacity[ghl_m1_neutrino_species_count]);

/** @ingroup m1_transport
 * State-aware endpoint opacity using closures computed from the same
 * metric, fluid primitives and radiation states passed here. */
ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities_from_closures(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_closure closure[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double opacity[ghl_m1_neutrino_species_count]);

/** @ingroup m1_transport
 * Transport opacities for one face endpoint over the three M1 species.
 *
 * Each opacity[s] is the endpoint's scalar kappa_tr plus the electron
 * flavor's plasmon and bremsstrahlung extinction. partner_n_com[s] is the
 * endpoint comoving density of the partner of transported species s.
 * nux uses its aggregate kappa_tr. Annihilation adds zero extinction,
 * including for an occupied partner. Use the state-aware interface for
 * transported-spectrum opacities or inelastic scattering.
 *
 * This is the per-endpoint pointwise completion only: the caller combines
 * face endpoints, chooses any nonzero requirement, and manages rate
 * freshness and caching.
 *
 * Returns:
 *   - ghl_success with opacity[s] published on success;
 *   - ghl_error_m1_null_pointer if rates, partner_n_com, or opacity is NULL;
 *   - ghl_error_m1_microphysics_failure if species identity tags mismatch or
 *     if inelastic scattering is active or the completed opacity is invalid.
 *   - ghl_error_m1_invalid_state for invalid pair inputs or incompatible inverse
 * selections. opacity[] is unchanged on every error return.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities(
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      const double partner_n_com[ghl_m1_neutrino_species_count],
      double opacity[ghl_m1_neutrino_species_count]);

/** @ingroup m1_sources
 *
 * Undensitized instantaneous collision sources for one species and its
 * equal-and-opposite matter exchange. No timestep, lapse, volume factor, or
 * baryon normalization is applied. L_rad_cc_rhs contains only the signed
 * charged-current lepton source; pair reactions do not change electron lepton
 * number. Matter entries are arithmetic negatives of the radiation entries.
 */
typedef struct ghl_m1_neutrino_collision_rhs {
  double N_rad_rhs;
  double E_rad_rhs;
  double F_rad_rhs[3];
  double L_rad_cc_rhs;
  double E_matter_rhs;
  double S_matter_rhs[3];
  double L_matter_cc_rhs;
} ghl_m1_neutrino_collision_rhs;

/** @ingroup m1_sources
 *
 * Coupled radiation-matter exchange increments reported by the local
 * homogeneous implicit neutrino update.
 *
 * dN_rad_total, dE_rad, and dF_rad are the radiation increments. dL_rad_cc is
 * the charged-current radiation lepton-number increment retained for
 * diagnostics. The source-policy dispatcher normally uses it to compute
 * dYe_matter; its optional signed-total mode instead uses the signed total
 * number increment and species lepton weight. dTau_matter and dS_matter are
 * the equal-and-opposite densitized matter conservative
 * increments (radiation gets + alpha*sqrt(gamma)*(S_E,S_i); matter gets the
 * negation). dYe_matter is the host-applied Delta Y_e recommendation
 * computed via ghl_m1_compute_neutrino_lepton_increment. The host applies
 * one coupled limiter scalar theta to all exchange increments together. This
 * preserves the already-balanced energy and momentum increments. Electron-
 * lepton balance also requires the matter dYe_matter to match the radiation
 * dN_rad_total times the species lepton weight under the same baryon
 * normalization. Under thermalized-number projection, the default
 * charged-current Y_e policy derives dYe_matter from dL_rad_cc, which can
 * differ from the actual number change; a common limiter does not remove
 * the difference. Hosts requiring endpoint-balanced
 * bookkeeping can select ghl_m1_neutrino_ye_from_signed_total_number, while
 * dL_rad_cc retains its distinct charged-current diagnostic meaning.
 */
typedef struct ghl_m1_neutrino_exchange {
  double dN_rad_total;
  double dL_rad_cc;
  double dE_rad;
  double dF_rad[3];
  double dTau_matter;
  double dS_matter[3];
  double dYe_matter;
} ghl_m1_neutrino_exchange;

/** @ingroup m1_sources
 * Named values for the caller-supplied repair_stage diagnostic field. */
typedef enum {
  ghl_m1_neutrino_repair_stage_unknown = 0,
  ghl_m1_neutrino_repair_stage_post_transport = 1,
  ghl_m1_neutrino_repair_stage_post_source = 2,
  ghl_m1_neutrino_repair_stage_face_state = 3
} ghl_m1_neutrino_repair_stage_t;

/** @ingroup m1_sources
 *
 * Local neutrino diagnostics counters.
 *
 * The comoving mean-energy fields report, per solve, whether
 * J_out * Gamma_N,out / N_out is consistent with the
 * provider-supplied rates->mean_energy and the equilibrium ratio
 * J_eq / n_eq, and whether the mean-energy diagnostic is invalid
 * because N_out is at or below the N floor. These diagnostics are
 * post-hoc and do not change the update; they are populated by
 * ghl_m1_solve_neutrino_implicit_homogeneous_update in both the
 * success and the terminal-fallback paths.
 *
 * The repair-budget fields accumulate, per species and over a
 * run, the absolute, component-wise magnitudes of state mutations introduced
 * by the N-floor and E/F_i realizability repairs. The historical repair_d*
 * field names are retained for source compatibility; these fields are not
 * signed conservation deltas and opposite-signed mutations do not cancel.
 * The host sets repair_stage and repair_lepton_weight as transient inputs to
 * each call of ghl_m1_repair_neutrino_state; repair_dL_e accumulates the
 * absolute magnitude of the corresponding weighted number mutation. The
 * Conservation accounting uses these budgets to ensure that repair leakage is
 * included in the total accounting.
 */
typedef struct ghl_m1_neutrino_diagnostics {
  int provider_validation_failures;
  int source_converged;
  int source_terminal_fallbacks;
  int source_failures;
  int N_floor_repairs;
  int EF_repairs;
  int limiter_reductions;
  /* Comoving mean-energy diagnostics (post-update). The consistency and
   * invalid flags publish 0 or 1; int storage preserves rollback sentinels. */
  double mean_energy_diag;
  int mean_energy_consistent;
  int Jeq_over_neq_consistent;
  int mean_energy_diag_invalid;
  /* Repair-budget accounting (accumulated over a run). */
  double repair_dN;
  double repair_dE;
  double repair_dF[3];
  double repair_dL_e;
  /* Transient inputs set by the host before each repair call.
   * repair_stage is caller-supplied metadata, not a physics selector.
   * repair_lepton_weight is the species lepton weight used to compute the
   * repair_dL_e magnitude. */
  ghl_m1_neutrino_repair_stage_t repair_stage;
  double repair_lepton_weight;
  /* Accepted positive rate-product identities that rounded to exact zero. */
  int rate_product_underflows;
} ghl_m1_neutrino_diagnostics;

/** @ingroup m1_sources
 *
 * Initialize neutrino diagnostics before their first use.
 *
 * Clears all counters, accumulated repair magnitudes, and transient repair
 * metadata. Passing NULL is a no-op. Value-initializing the struct to zero is
 * equivalent, but this function gives callers a stable public API for that
 * requirement.
 */
void ghl_m1_neutrino_diagnostics_initialize(
      ghl_m1_neutrino_diagnostics *restrict diagnostics);

/**
 * Apply only the scalar neutrino-number floor, without E/F_i repair.
 *
 * @param nu_params Neutrino parameters containing the nonnegative
 *        @c N_floor.
 * @param N_in Undensitized input number density.
 * @param N_out Output number density; unchanged on error.
 * @param floor_applied Optional flag set true when the floor changes the
 *        value; NULL is allowed.
 * @return @c ghl_success or an M1 validation error. A NULL required pointer
 *         returns @c ghl_error_m1_null_pointer.
 */
ghl_error_codes_t ghl_m1_apply_neutrino_number_floor(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const double N_in,
      double *restrict N_out,
      bool *restrict floor_applied);

/** @ingroup m1_rates
 *
 * Validate a provider-supplied ghl_m1_neutrino_rates bundle.
 *
 * Checks species range, lepton weight matching the species, finiteness and
 * nonnegativity of all emissivities, opacities, equilibrium targets, mean
 * energy > 0, and kappa_tr >= 0. Increments
 * diagnostics->provider_validation_failures when diagnostics is non-NULL and
 * a validation rule fails. Accepted positive products that round to exact
 * zero increment diagnostics->rate_product_underflows. The bundle is
 * intentionally not modified.
 *
 * @param rates Provider-supplied rate bundle for one species.
 * @param diagnostics Optional diagnostics record. A validation failure is
 *        counted when this pointer is non-NULL.
 * @return @c ghl_success when the bundle satisfies the aggregate and
 *         charged-current identities; otherwise
 *         @c ghl_error_m1_microphysics_failure or
 *         @c ghl_error_m1_null_pointer.
 */
ghl_error_codes_t ghl_m1_validate_neutrino_rates(
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_neutrino_diagnostics *restrict diagnostics);

/** @ingroup m1_sources
 *
 * Repair a single neutrino state so it satisfies the per-species realizability
 * constraints.
 *
 * Applies the N floor (max(N, N_floor)) and delegates E/F_i repair to
 * ghl_m1_realizability_repair. Increments diagnostics counters for each
 * mutation when diagnostics is non-NULL. The repair_dN, repair_dE,
 * repair_dF[i], and repair_dL_e fields accumulate absolute component-wise
 * mutation magnitudes without signed cancellation. Nonfinite input state is
 * rejected.
 *
 * @param m1_params Shared M1 repair parameters.
 * @param nu_params Neutrino number-floor and mean-energy parameters.
 * @param metric Cell metric used by the E/F realizability repair.
 * @param state In/out undensitized state; it is modified only after the full
 *        repair succeeds.
 * @param diagnostics Optional diagnostics accumulator for repair accounting;
 *        NULL suppresses counter updates.
 * @return @c ghl_success on publication; otherwise the state remains
 *         unchanged and the returned error identifies invalid input or
 *         geometry.
 */
ghl_error_codes_t ghl_m1_repair_neutrino_state(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      ghl_m1_neutrino_state *restrict state,
      ghl_m1_neutrino_diagnostics *restrict diagnostics);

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

/** @ingroup m1_transport
 * Neutrino-state wrapper for the optional energy-flux diffusion correction.
 * It has the same output contract as ghl_m1_compute_diffusion_flux: every
 * non-NULL output is unchanged on non-success, while successful no-op and
 * active paths publish the corresponding shared-helper results. */
ghl_error_codes_t ghl_m1_compute_neutrino_diffusion_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double hll_flux_tildeE,
      const double E_star,
      const double Jthick_L,
      const bool Jthick_L_is_valid,
      const double Jthick_R,
      const bool Jthick_R_is_valid,
      const double gradJthick_face[3],
      const double W_face,
      const double V_face[3],
      const ghl_m1_neutrino_rates *restrict rates_face,
      const double D_face,
      const double delta_l,
      double *restrict corrected_flux_tildeE,
      double *restrict a_face);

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

/** @ingroup m1_sources
 *
 * Compute the E/F_i and N interaction sources from frozen neutrino rates.
 *
 * EF_sources uses provider-supplied eta_E, kappa_a_E, kappa_s, and a fresh shared
 * comoving moment/current evaluation. The number source is
 * N_source = eta_N - kappa_a_N*N/Gamma_N. The closure is computed freshly.
 * E/F sources and N_source are published
 * transactionally.
 *
 * This is a manual-only explicit interaction operator for hosts that assemble
 * and limit their own source packet. An endpoint-source host updates nue and
 * anue together with ghl_m1_solve_neutrino_pair_source_update when their rates
 * carry separated pair channels, and updates the lumped nux bundle with
 * ghl_m1_solve_neutrino_implicit_homogeneous_update. A host assembling a
 * coupled trial-state IMEX residual uses ghl_m1_compute_neutrino_collision_rhs
 * and must not also apply an endpoint source update in that stage. GRHayL has no
 * global stage tracker because it cannot infer a host MoL schedule.
 *
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number-current parameters.
 * @param metric Frozen cell metric.
 * @param prims Frozen fluid primitives used for closure/current evaluation.
 * @param state Undensitized state in {N,E,Fx,Fy,Fz} order.
 * @param rates Validated frozen rates for one species.
 * @param EF_sources Output undensitized E/F interaction source components.
 * @param N_source Output undensitized number source.
 * @return @c ghl_success on publication; otherwise both output sources remain
 *         unchanged.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_interaction_sources(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_sources *restrict EF_sources,
      double *restrict N_source);

/** @ingroup m1_transport
 * Compute comoving number density using a closure for the exact same metric,
 * primitives and E/F state. Number-current parameters and N are checked on
 * every call, including when the caller reuses the closure after an N update.
 * The output is unchanged on error.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_comoving_number_density_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      double *restrict n_com);

/** @ingroup m1_sources
 * Electron-flavor inverse extinction for the processes determined by partner
 * number density. Plasmon decay and bremsstrahlung contribute
 * (eta_E_pair[c]/J_eq) * (partner_n_com/partner_n_eq) each. A vacant
 * partner gives zero extinction for every channel.
 *
 * For dilute LTE, the precomputed inverse coefficient includes the selection.
 * A changed selection requires reassembly. Stale coefficients and positive
 * extinction values that round to zero return ghl_error_m1_invalid_state.
 * Each disabled inverse process contributes zero. Electron-positron
 * annihilation contributes zero for every selection. Errors preserve the output. */
ghl_error_codes_t ghl_m1_neutrino_pair_energy_extinction(
      const ghl_m1_neutrino_rates *restrict rates,
      const double partner_n_com,
      const double partner_n_eq,
      double *restrict kappa_a_E);

/** @ingroup m1_sources
 *
 * Evaluate ordinary and coupled electron-flavor pair collision sources for
 * a trial state of all three species, ordered {nue, anue, nux}.
 *
 * Both electron flavors receive the same pair number source. Inverse plasmon
 * and bremsstrahlung losses scale with the product of the two number occupancies.
 * Electron-positron annihilation emits both members with optional final-state
 * vacancy factors and an energy split. pair_inverse controls the inverse plasmon
 * and bremsstrahlung reactions. Charged-current lepton exchange uses only
 * eta_N_cc and kappa_a_N_cc with the trial number current. The nux lepton
 * source is zero. Radiation and equal-and-opposite matter sources are
 * evaluated together and published only after every species succeeds.
 *
 * Inputs are frozen at this trial. The host owns nonlinear trial recovery,
 * EOS/rate refresh, timestep and stage integration. Outputs are undensitized:
 * no lapse, spatial-volume factor, timestep or baryon normalization is applied.
 * The host must apply each geometric factor exactly once and convert the matter
 * lepton source to its electron-fraction variable. This operation must not be
 * combined with an endpoint source update for the same collision contribution.
 * Nonrepresentable final sources are errors; rhs is unchanged on any error.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_collision_rhs(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs rhs[ghl_m1_neutrino_species_count]);

/* Value-owned preparation for ONE admitted collision trial. Never retain
 * across changed metric, primitives, state, parameters or rates. Fields are
 * library-produced numerical data; callers must not edit them. */
typedef struct ghl_m1_collision_geometry {
  bool valid, moments_valid;
  double VU[3], VD[3], W, W2;
  double gDD[4][4], nD[4], vD[4];
} ghl_m1_collision_geometry;

typedef struct ghl_m1_collision_species_prepared {
  ghl_m1_closure closure;
  ghl_m1_comoving comoving;
  double Gamma_N, n_com;
  double thinDD[3][3], thickDD[3][3];
} ghl_m1_collision_species_prepared;

typedef struct ghl_m1_neutrino_collision_prepared {
  ghl_m1_collision_geometry geometry;
  ghl_m1_collision_species_prepared species[ghl_m1_neutrino_species_count];
} ghl_m1_neutrino_collision_prepared;

/** @ingroup m1_sources
 * Same checked, transactional RHS as ghl_m1_compute_neutrino_collision_rhs,
 * additionally publishing value-owned preparation for its exact inputs.
 * Both outputs remain unchanged on error. Reuse only while every input is
 * unchanged; number-dependent quantities belong to this exact N as well.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_collision_rhs_prepared(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs rhs[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_prepared *restrict prepared);

enum { ghl_m1_neutrino_radiation_unknown_count = 5 * ghl_m1_neutrino_species_count };

/** @ingroup m1_sources
 * Radiation-column derivatives of the instantaneous coupled collision RHS.
 * Geometry, fluid primitives and provider rates are held fixed; closure and
 * interspecies pair terms are differentiated. Columns use species-major
 * (N,E,Fx,Fy,Fz) order; derivatives[col][species] has the RHS packet layout.
 * A false column_valid entry requests numerical differentiation for a
 * nonsmooth closure branch or nonrepresentable derivative. Its packet must
 * not be consumed. The caller must first admit the state with the collision
 * RHS. Outputs are unchanged on a validation error. This is an analytic
 * linearization of the equations, not of the floating-point iteration trace.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_collision_radiation_jacobian(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs derivatives[ghl_m1_neutrino_radiation_unknown_count]
                                               [ghl_m1_neutrino_species_count],
      bool column_valid[ghl_m1_neutrino_radiation_unknown_count]);

/** @ingroup m1_sources
 * Reuse preparation published by the checked collision RHS for exactly the
 * same inputs. No closure solve or moment/geometry preparation is performed.
 * Availability and validation behavior match the fresh-preparation form.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_collision_prepared *restrict prepared,
      ghl_m1_neutrino_collision_rhs derivatives[ghl_m1_neutrino_radiation_unknown_count]
                                               [ghl_m1_neutrino_species_count],
      bool column_valid[ghl_m1_neutrino_radiation_unknown_count]);

/** @ingroup m1_sources
 * Mixed Jacobian probe for a perturbation of a matter conservative.
 * Supply the exact base preparation at unchanged metric, radiation states
 * and parameters, and recovered primitives and rates at the perturbed point.
 * Only for numerical differentiation. Never use for a residual or update.
 * A false return requires a full collision evaluation at the probe.
 */
bool ghl_m1_neutrino_collision_matter_probe(
      const ghl_m1_parameters *params,
      const ghl_m1_neutrino_parameters nu[3],
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_state state[3],
      const ghl_m1_neutrino_rates rates[3],
      const ghl_m1_neutrino_collision_prepared *base,
      ghl_m1_neutrino_collision_rhs rhs[3]);

/** @ingroup m1_sources
 *
 * Compute and densitize the complete explicit neutrino RHS source packet.
 *
 * This operation combines geometric sources with optional frozen-rate
 * interaction sources and publishes all requested outputs transactionally.
 * Its single-species interaction sources exclude coupled electron-flavor
 * pair channels. A coupled trial-state IMEX host uses
 * ghl_m1_compute_neutrino_collision_rhs and must not also apply an endpoint
 * source update in that stage.
 *
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number-current parameters.
 * @param metric Frozen cell metric.
 * @param metric_derivs_x Frozen x-direction metric derivatives.
 * @param metric_derivs_y Frozen y-direction metric derivatives.
 * @param metric_derivs_z Frozen z-direction metric derivatives.
 * @param curv Frozen extrinsic curvature.
 * @param prims Frozen fluid primitives; required when interaction sources are enabled.
 * @param state Frozen undensitized neutrino state in {N,E,Fx,Fy,Fz} order.
 * @param closure Frozen closure used for geometric source construction.
 * @param include_interaction_sources Whether to add provider-rate interaction sources.
 * @param rates Validated frozen rates; required when interactions are enabled.
 * @param source_tildeE Output densitized energy source, unchanged on error.
 * @param source_tildeF Output densitized covariant flux source, unchanged on error.
 * @param source_tildeN Optional output densitized number source, unchanged on error.
 * @return @c ghl_success on publication or a validation error with outputs unchanged.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_explicit_rhs_sources(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_metric_quantities *restrict metric_derivs_x,
      const ghl_metric_quantities *restrict metric_derivs_y,
      const ghl_metric_quantities *restrict metric_derivs_z,
      const ghl_extrinsic_curvature *restrict curv,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      const bool include_interaction_sources,
      const ghl_m1_neutrino_rates *restrict rates,
      double *restrict source_tildeE,
      double source_tildeF[3],
      double *restrict source_tildeN);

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

/** @ingroup m1_transport
 * Return the comoving number density from the same validated number current
 * used by transport and collisions. This evaluates the closure and enforces
 * the existing number/current floors and causal-current domain. The existing
 * zero-number singular-current branch returns zero. No repair is performed;
 * n_com is unchanged on error. No private current representation is exposed.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_comoving_number_density(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      double *restrict n_com);

/** @ingroup m1_transport
 *
 * Compute the spatial contravariant number flux for one neutrino species.
 *
 * A fresh shared closure/current evaluation forms
 * Gamma_N = W - Hn/J, n_com = N/Gamma_N, and
 * number_flux^i = n_com*(W V^i + H_perp^i/J). The returned transport velocity
 * is number_flux^i/N, evaluated algebraically so it remains finite, causal,
 * and may be nonzero when N == 0. The number flux is exactly zero for N == 0.
 * If N == 0 and Gamma_N is singular, the number current is still returned as
 * zero with zero transport velocity; Gamma_N is undefined when no particles
 * are present. Nonzero-N states retain strict Gamma_N validation.
 * Outputs are meaningful only on success.
 *
 * Rejects invalid metric, invalid Lorentz factor, N < N_floor, E < E_floor,
 * non-realizable E/F_i, or nonfinite output.
 *
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number-current parameters, including N_floor and
 *        Gamma_N_floor.
 * @param metric Cell metric used by the current construction.
 * @param prims Fluid primitives used by the closure and comoving transform.
 * @param state Undensitized state in {N,E,Fx,Fy,Fz} order.
 * @param number_flux Output contravariant spatial number flux [3].
 * @param number_transport_velocity Output contravariant transport velocity
 *        [3]. Both output arrays are unchanged on error.
 * @return @c ghl_success on publication; otherwise an M1 validation error.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_number_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      double number_flux[3],
      double number_transport_velocity[3]);

/** @ingroup m1_transport
 *
 * Compute the spatial number flux from a caller-supplied closure.
 *
 * This is the closure-reuse companion to
 * ghl_m1_compute_neutrino_number_flux. The closure must have been computed
 * from the supplied metric, primitives, and state. This routine never invokes
 * the closure solver. Outputs are meaningful only on success.
 *
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number-current parameters.
 * @param metric Cell metric used by the current construction.
 * @param prims Fluid primitives corresponding to @p closure and @p state.
 * @param state Undensitized state in {N,E,Fx,Fy,Fz} order.
 * @param closure Caller-supplied closure for the same metric, primitives, and
 *        E/F state; it is not recomputed.
 * @param number_flux Output contravariant spatial number flux [3].
 * @param number_transport_velocity Output contravariant transport velocity
 *        [3].
 * @return @c ghl_success on publication; otherwise outputs remain unchanged.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_number_flux_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      double number_flux[3],
      double number_transport_velocity[3]);

/** @ingroup m1_transport
 *
 * Compute the undensitized coordinate physical flux of N in one direction.
 *
 * This is the pointwise transport stage
 *   F_N^d = alpha n^d - beta^d N,
 * where n^i is obtained from the selected primitive-aware closure and number
 * current. It does not densitize the result or apply a numerical flux.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_physical_number_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_direction_t direction,
      double *restrict physical_number_flux);

/** @ingroup m1_transport
 * Closure-reuse companion to
 * ghl_m1_compute_neutrino_physical_number_flux. */
ghl_error_codes_t ghl_m1_compute_neutrino_physical_number_flux_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      const ghl_m1_direction_t direction,
      double *restrict physical_number_flux);

/** @ingroup m1_transport
 *
 * Compute an opt-in combined scalar N and E/F_i symmetric Rusanov flux.
 *
 * The caller supplies one nonnegative, undensitized speed that is applied to
 * all five components in the order {N, E, Fx, Fy, Fz}. The returned fluxes are
 * densitized with metric_face->sqrt_detgamma. No HLL envelope, speed cap, or
 * diffusion intermediate is constructed by this operation.
 *
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number-current parameters used to validate the
 *        number-current inputs.
 * @param metric_face Coherent face metric; its positive sqrt_detgamma is used
 *        for exactly one output densitization.
 * @param direction Coordinate direction of the E/F physical fluxes.
 * @param state_L Undensitized left state in {N,E,Fx,Fy,Fz} order.
 * @param state_R Undensitized right state in {N,E,Fx,Fy,Fz} order.
 * @param closure_L Closure corresponding to @p state_L.
 * @param closure_R Closure corresponding to @p state_R.
 * @param number_flux_L Undensitized contravariant number flux [3] at the left
 *        state.
 * @param number_flux_R Undensitized contravariant number flux [3] at the right
 *        state.
 * @param number_transport_velocity_L Contravariant number transport velocity
 *        [3] at the left state.
 * @param number_transport_velocity_R Contravariant number transport velocity
 *        [3] at the right state.
 * @param speed Nonnegative common Rusanov speed.
 * @param flux_tildeN Output densitized number flux.
 * @param flux_tildeE Output densitized energy flux.
 * @param flux_tildeF Output densitized covariant momentum flux [3].
 * @return @c ghl_success on publication; otherwise all output fluxes remain
 *         unchanged.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_rusanov_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const ghl_m1_neutrino_state *restrict state_L,
      const ghl_m1_neutrino_state *restrict state_R,
      const ghl_m1_closure *restrict closure_L,
      const ghl_m1_closure *restrict closure_R,
      const double number_flux_L[3],
      const double number_flux_R[3],
      const double number_transport_velocity_L[3],
      const double number_transport_velocity_R[3],
      const double speed,
      double *restrict flux_tildeN,
      double *restrict flux_tildeE,
      double flux_tildeF[3]);

/** @ingroup m1_sources
 *
 * Compute frozen-rate interaction sources from a caller-supplied closure.
 *
 * The closure must correspond to the supplied metric, primitives, and state.
 * This routine consumes the closure and never invokes the closure solver.
 * Outputs are published
 * transactionally.
 *
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number-current parameters.
 * @param metric Cell metric used for the comoving moments.
 * @param prims Frozen fluid primitives corresponding to @p state.
 * @param state Undensitized state in {N,E,Fx,Fy,Fz} order.
 * @param closure Caller-supplied closure for the same metric, primitives, and
 *        E/F state; it is not recomputed.
 * @param rates Validated frozen rates for one species.
 * @param EF_sources Output undensitized E/F interaction sources.
 * @param N_source Output undensitized number interaction source.
 * @return @c ghl_success on publication; otherwise both output sources remain
 *         unchanged.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_interaction_sources_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_sources *restrict EF_sources,
      double *restrict N_source);

/** @ingroup m1_sources
 *
 * Closed-form backward-Euler update of the neutrino number density.
 *
 * With an endpoint current normalization Gamma_N, the update is
 *
 *   N_new = (N_old + dt_alpha*eta_N)
 *           / (1 + dt_alpha*kappa_a_N/Gamma_N).
 *
 * Gamma_N is not a fluid Lorentz factor and a valid value may lie below one.
 *
 * Scattering-only (kappa_a_N = 0) leaves N unchanged. Validation
 * rejects dt_alpha < 0, Gamma_N at/below its configured floor, nonfinite
 * inputs, and denominator <= 0. Floors
 * are NOT applied inside the formula; the host should run the repair helper
 * afterward if N_floor is configured.
 *
 * @param nu_params Neutrino number parameters, including N_floor and
 *        Gamma_N_floor.
 * @param rates Validated frozen rates for one species.
 * @param dt_alpha Lapse-weighted coordinate timestep in code-time units.
 * @param Gamma_N Endpoint number-current normalization; it is not a fluid
 *        Lorentz factor.
 * @param N_in Undensitized input number density.
 * @param N_out Output undensitized number density; unchanged on error.
 * @return @c ghl_success on publication; otherwise an M1 validation error.
 */
ghl_error_codes_t ghl_m1_update_neutrino_number_backward_euler(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_alpha,
      const double Gamma_N,
      const double N_in,
      double *restrict N_out);

/** @ingroup m1_sources
 *
 * Try the opt-in thin explicit source update for one neutrino species.
 *
 * This validation-boundary helper is opt-in: it reports
 * `*thin_inequalities_hold = 0` and leaves a transactional no-op output when
 * `dt_alpha*kappa_a_E < 1` or `dt_alpha*kappa_s < 1` is false, where
 * `dt_alpha = metric->lapse * dt`. When both inequalities hold, it applies
 * the explicit E/F interaction source, then performs the backward-Euler N
 * update using the repaired E/F endpoint current, as in the branched source
 * policy's thin path, and assembles one equal-and-opposite exchange packet.
 * This compatibility wrapper intentionally does not report repair
 * diagnostics; use the `_with_diagnostics` variant when repair accounting is
 * required. Hosts remain responsible for their coupled source limiter and
 * stage policy; the ordinary implicit source solver is unchanged. When
 * enforce_mean_energy_bounds is enabled, the final repaired endpoint is
 * checked with the same rejection-only bounds as the other source paths; no
 * bound is clamped and N == 0 retains the existing skip.
 *
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number parameters, including N_floor and optional
 *        final mean-energy bounds.
 * @param metric Cell metric used for lapse weighting and exchange
 *        densitization.
 * @param prims Frozen fluid primitives for closure/current evaluation.
 * @param rates Validated frozen rates for one species.
 * @param dt Coordinate-time timestep in code-time units; the helper forms
 *        dt_alpha = metric->lapse * dt.
 * @param n_b_cons Positive conserved baryon-density normalization.
 * @param state_in Undensitized input state in {N,E,Fx,Fy,Fz} order.
 * @param thin_inequalities_hold Required output flag: zero when the thin
 *        inequalities do not select this branch, one when they do.
 * @param state_out Output state, initialized transactionally from @p state_in.
 * @param exchange Output exchange packet; zero when the branch is not selected
 *        or an error prevents publication.
 * @return @c ghl_success for a successful update or a valid non-selection;
 *         otherwise the output state and exchange remain transactional.
 */
ghl_error_codes_t ghl_m1_try_neutrino_explicit_thin_update(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const ghl_m1_neutrino_state *restrict state_in,
      int *restrict thin_inequalities_hold,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange);

/** @ingroup m1_sources
 *
 * Diagnostics-aware form of ghl_m1_try_neutrino_explicit_thin_update.
 *
 * The optional diagnostics record is updated transactionally with the
 * candidate repair. Pass NULL to obtain the same repair-reporting behavior as
 * the compatibility wrapper. Final repaired endpoint mean-energy bounds have
 * rejection semantics identical to the ordinary wrapper.
 *
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number parameters, including N_floor and optional
 *        final mean-energy bounds.
 * @param metric Cell metric used for lapse weighting and exchange
 *        densitization.
 * @param prims Frozen fluid primitives for closure/current evaluation.
 * @param rates Validated frozen rates for one species.
 * @param dt Coordinate-time timestep in code-time units; the helper forms
 *        dt_alpha = metric->lapse * dt.
 * @param n_b_cons Positive conserved baryon-density normalization.
 * @param state_in Undensitized input state in {N,E,Fx,Fy,Fz} order.
 * @param thin_inequalities_hold Required output flag: zero for a non-selection,
 *        one when the thin inequalities select this branch.
 * @param state_out Output state, initialized from @p state_in.
 * @param exchange Output exchange packet; zero when no update is published.
 * @param diagnostics Optional repair-budget accumulator; NULL is allowed.
 * @return @c ghl_success for a successful update or valid non-selection;
 *         otherwise the output state and exchange remain transactional.
 */
ghl_error_codes_t ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const ghl_m1_neutrino_state *restrict state_in,
      int *restrict thin_inequalities_hold,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_neutrino_diagnostics *restrict diagnostics);

/** @ingroup m1_sources
 * Transactional pointwise source-policy dispatcher.
 *
 * state_input is the pre-transport stage state and state_transport is the
 * source base. Returned radiation increments are always measured from
 * state_transport. Metric, primitives, and rates remain frozen. The caller
 * supplies the coordinate-time stage timestep (the implementation forms
 * `dt_alpha = metric->lapse * dt`) and conserved baryon-number normalization;
 * this operation owns neither stage counters nor matter publication. The
 * source options select whether dYe_matter follows the default charged-current
 * packet or signed total-number bookkeeping. For the opt-in branched policy,
 * thermalized_number_threshold controls the separate endpoint-number
 * projection on every branched endpoint, including the general implicit
 * fallback: negative disables it, while a nonnegative value selects it when
 * dt_alpha*kappa_a_N >= thermalized_number_threshold. The configured product
 * comparison is scaled to avoid overflow or underflow during selection; a
 * genuinely nonrepresentable final endpoint is still rejected. The selected
 * final repaired endpoint is then checked against any enabled mean-energy
 * bounds; violations are rejected rather than clamped.
 *
 * @param options Optional source policy; NULL selects the established implicit
 *        path and its default options.
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number, floor, and mean-energy parameters.
 * @param metric Frozen cell metric.
 * @param prims_frozen Frozen fluid primitives.
 * @param rates Validated frozen rates for one species.
 * @param state_input Pre-transport input state used for public validation.
 * @param state_transport Transport-predicted state used as the source base.
 * @param dt Coordinate-time stage timestep in code-time units.
 * @param n_b_cons Positive conserved baryon-density normalization.
 * @param state_out Output state, initialized from @p state_transport.
 * @param exchange Output radiation/matter exchange packet.
 * @param diagnostics Required branch and implicit-solver diagnostics output.
 * @param neutrino_diagnostics Required caller-owned neutrino diagnostics
 *        accumulator.
 * @return @c ghl_success on publication; otherwise state and exchange remain
 *         at their transactional initialization and the error identifies the
 *         failed validation or source path.
 */
ghl_error_codes_t ghl_m1_solve_neutrino_source_update(
      const ghl_m1_neutrino_source_options *restrict options,
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_input,
      const ghl_m1_neutrino_state *restrict state_transport,
      const double dt,
      const double n_b_cons,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_neutrino_source_diagnostics *restrict diagnostics,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics);

/** @ingroup m1_sources
 *
 * Transactional coupled electron-neutrino pair source update.
 *
 * The two array entries are ordered {ghl_m1_neutrino_nue,
 * ghl_m1_neutrino_anue}. Independent charged-current and scattering sources
 * are advanced first from the immutable state_transport source base (with
 * state_input retained for the ordinary stage validation), then the shared
 * pair reaction is advanced with one common number increment per substep.
 * Pair processes contribute no dYe_matter. The caller supplies n_b_cons as
 * the undensitized Eulerian baryon number density, W*rho/m_b; a densitized
 * host variable must be converted before this call.
 *
 * After required pointer validation, outputs are transactional: validation,
 * both source stages, endpoint
 * bounds, and exchange assembly must succeed before either species is
 * published. An active pair reaction rejects number-floor repair in either
 * stage to conserve the shared number increment.
 *
 * This is a first-order split grey collision model, with number-current
 * normalizations and partner occupancies frozen during their subsolves; see
 * docs/raw/Radiation_pair_source_model.md. The call already includes independent CC
 * and scattering sources. The host must not apply these sources again.
 * Both diagnostics arrays are required; neutrino_diagnostics contains
 * caller-initialized accumulators. A hard pair failure increments
 * source_failures exactly once per species from those caller values; an
 * exhausted Newton schedule increments source_terminal_fallbacks exactly once
 * per species instead. No other caller-owned neutrino diagnostic field is
 * changed by an aborted pair transaction, and internal-stage source
 * diagnostics are not published on abort. On successful active pair
 * publication, independent-stage diagnostics are retained and
 * source_converged is incremented once per species for the pair E/F stage.
 * With no active pair fields, the call remains equivalent to the independent
 * single-species path. Exhausted Newton substep schedules return
 * ghl_error_m1_implicit_terminal_fallback with both source bases and zero
 * exchange packets.
 */
ghl_error_codes_t ghl_m1_solve_neutrino_pair_source_update(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[2],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates rates[2],
      const ghl_m1_neutrino_state state_input[2],
      const ghl_m1_neutrino_state state_transport[2],
      const double dt,
      const double n_b_cons,
      ghl_m1_neutrino_state state_out[2],
      ghl_m1_neutrino_exchange exchange[2],
      ghl_m1_neutrino_source_diagnostics diagnostics[2],
      ghl_m1_neutrino_diagnostics neutrino_diagnostics[2]);

/** @ingroup m1_sources
 *
 * Compute the matter Delta Y_e recommendation from a radiation number
 * increment and the species lepton weight. The increment passed here must be
 * the charged-current electron-lepton exchange dL_rad_cc, not the total
 * radiation number update when pair/thermal channels are present.
 *
 * dL_rad_cc is already species-signed, so
 *   Delta Y_e_matter = - Delta L_rad_cc / baryon_density_conserved
 *
 * Validation rejects wrong lepton weight, nonfinite inputs, and
 * baryon_density_conserved <= 0. The argument is the undensitized Eulerian
 * baryon number density, W*rho/m_b. A host using a densitized baryon-mass
 * variable must convert its normalization before calling this helper.
 *
 * @param rates Validated rates whose lepton_weight supplies the species sign.
 * @param dL_rad_cc Species-signed charged-current radiation lepton-number
 *        increment.
 * @param baryon_density_conserved Positive conserved baryon-density
 *        normalization in the host's chosen compatible units.
 * @param dYe_matter Output matter composition increment recommendation;
 *        unchanged on error.
 * @return @c ghl_success on publication; otherwise an M1 validation error.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_lepton_increment(
      const ghl_m1_neutrino_rates *restrict rates,
      const double dL_rad_cc,
      const double baryon_density_conserved,
      double *restrict dYe_matter);

/** @ingroup m1_sources
 *
 * Solve the local homogeneous implicit update for one neutrino species.
 *
 * An electron-flavor bundle that carries separated pair channels is rejected
 * because its inverse pair reaction needs the partner species; update nue and
 * anue together with ghl_m1_solve_neutrino_pair_source_update instead. The
 * lumped nux bundle always uses this single-species routine.
 *
 * Uses frozen primitives and frozen rates; does not call Con2Prim and does
 * not update matter variables. Returns the updated state_out, populates the
 * exchange struct with radiation increments and equal-and-opposite matter
 * increments, and records solver and neutrino diagnostics. The host applies
 * the exchange increments after coupled limiting.
 *
 * The solve is transactional. After required pointers are validated, every
 * non-success return restores state_out to state_in and returns a zero exchange
 * packet. Diagnostics are observability state: success increments
 * source_converged, exhausted retry schedules increment
 * source_terminal_fallbacks, and hard failures increment source_failures.
 * The terminal fallback is always the transactional no-update policy.
 * n_b_cons is the
 * explicit conserved baryon-number density used for the signed Y_e packet.
 * The final repaired endpoint is checked against enabled mean-energy bounds;
 * an out-of-bounds endpoint is rejected without clamping, and N == 0 retains
 * the existing skip of that ratio check. This public entry point has no
 * source-policy options: its established endpoint number update remains
 * ordinary backward Euler, and its signature and default behavior are
 * unchanged. The thermalized-number projection is available only through the
 * opt-in branched dispatcher.
 *
 * @param m1_params Initialized shared M1 parameters.
 * @param nu_params Neutrino number, floor, and mean-energy parameters.
 * @param metric Frozen cell metric used for lapse weighting and densitization.
 * @param prims_frozen Frozen fluid primitives used by closure/current calls.
 * @param rates Validated frozen rates for one species.
 * @param dt Coordinate-time timestep in code-time units.
 * @param n_b_cons Positive conserved baryon-density normalization.
 * @param state_in Undensitized input state in {N,E,Fx,Fy,Fz} order.
 * @param state_out Output state; initialized from @p state_in and committed
 *        only on success.
 * @param exchange Output exchange packet; zero on a transactional failure or
 *        terminal no-update return.
 * @param solve_diagnostics Required output diagnostics for the implicit solve.
 *        Initialized once the required pointers are validated, so a hard
 *        failure leaves a defined no-implicit-solve record rather than the
 *        caller's prior contents.
 * @param neutrino_diagnostics Required caller-owned neutrino diagnostics
 *        accumulator.
 * @return @c ghl_success on publication;
 *         @c ghl_error_m1_implicit_terminal_fallback when the retry schedule
 *         exhausts with no update; otherwise an error and transactional
 *         outputs.
 */
ghl_error_codes_t ghl_m1_solve_neutrino_implicit_homogeneous_update(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const ghl_m1_neutrino_state *restrict state_in,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_implicit_solve_diagnostics *restrict solve_diagnostics,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics);

#ifdef __cplusplus
}
#endif

/** @} */

#endif // GHL_M1_H_
