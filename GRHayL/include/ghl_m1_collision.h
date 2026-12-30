#ifndef GHL_M1_COLLISION_H_
#define GHL_M1_COLLISION_H_

#include "ghl_m1_neutrino.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @addtogroup Radiation
 *  @{ */

/**
 * @ingroup m1_sources
 * @brief Compute the E/F_i and N interaction sources from frozen neutrino rates.
 *
 * EF_sources uses provider-supplied eta_E, kappa_a_E, kappa_s, and a fresh shared
 * comoving moment/current evaluation. The number source is
 * N_source = eta_N - kappa_a_N*N/Gamma_N. The closure is computed freshly.
 * Write E/F sources and N_source together only after
 * all calculations succeed.
 *
 * This is a manual-only explicit interaction operator for hosts that assemble
 * and limit their own source packet. An endpoint-source host updates nue and
 * anue together with ghl_m1_solve_neutrino_pair_source_update when their rates
 * carry separate pair channels, and updates the combined nu_x rates with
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
 * @return @c ghl_success after computing both sources. On error both remain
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

/**
 * @ingroup m1_transport
 * @brief Compute comoving number density using a closure for the exact same metric,
 * primitives and E/F state.
 *
 * Number-current parameters and N are checked on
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

/**
 * @ingroup m1_sources
 * @brief Electron-flavor inverse extinction for the processes determined by partner
 * number density.
 *
 * Each enabled channel contributes its blocked LTE energy gain times
 * partner_n_com/(J_eq*partner_n_eq). A vacant partner gives zero
 * extinction. Reassemble precomputed rates after changing the selection.
 * The grey M1 options round the final opacity after multiplying by the
 * partner density. Errors preserve the output.
 */
ghl_error_codes_t ghl_m1_neutrino_pair_energy_extinction(
      const ghl_m1_neutrino_rates *restrict rates,
      const double partner_n_com,
      const double partner_n_eq,
      double *restrict kappa_a_E);

/**
 * @ingroup m1_sources
 * @brief Evaluate ordinary and coupled electron-flavor pair collision sources for
 * a trial state of all three species, ordered {nue, anue, nux}.
 *
 * Both electron flavors receive the same pair number source. Inverse plasmon
 * and bremsstrahlung losses scale with the product of the two number occupancies.
 * Electron-positron annihilation emits both members with optional final-state
 * vacancy factors and an energy split. pair_inverse controls the inverse plasmon
 * and bremsstrahlung reactions. inverse_annihilation enables grey
 * annihilation extinction. Charged-current lepton exchange uses only
 * eta_N_cc and kappa_a_N_cc with the trial number current. The nux lepton
 * source is zero. Radiation and equal-and-opposite matter sources are
 * evaluated together and written only after every species succeeds.
 *
 * Inputs stay fixed during this trial. The host handles nonlinear recovery,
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

/*
 * Intermediate values for one collision trial. Recompute them
 * whenever the metric, primitives, state, parameters or rates change. Fields are
 * library-produced numerical data; callers must not edit them.
 */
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

/**
 * @ingroup m1_sources
 * @brief Compute the same right-hand side as ghl_m1_compute_neutrino_collision_rhs
 * and save the intermediate values for this trial.
 *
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

/**
 * @ingroup m1_sources
 * @brief Radiation-column derivatives of the instantaneous coupled collision RHS.
 *
 * Geometry, fluid primitives and provider rates are held fixed; closure and
 * interspecies pair terms are differentiated. Columns use species-major
 * (N,E,Fx,Fy,Fz) order; derivatives[col][species] has the RHS packet layout.
 * A false column_valid entry requests numerical differentiation for a
 * nonsmooth closure branch or nonrepresentable derivative. Its packet must
 * not be used. The caller must first check the state with the collision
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

/**
 * @ingroup m1_sources
 * @brief Reuse the collision calculation's intermediate values for exactly the
 * same inputs.
 *
 * No closure solve or moment/geometry preparation is performed.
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

/**
 * @ingroup m1_sources
 * @brief Mixed Jacobian probe for a perturbation of a matter conservative.
 *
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

/**
 * @ingroup m1_sources
 * @brief Compute and densitize the complete explicit neutrino RHS source packet.
 *
 * This operation combines geometric sources with optional frozen-rate
 * interaction sources and writes all requested outputs together on success.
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
 * @return @c ghl_success after computing the sources. A validation error leaves outputs
 * unchanged.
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

/**
 * @ingroup m1_sources
 * @brief Compute frozen-rate interaction sources from a caller-supplied closure.
 *
 * The closure must correspond to the supplied metric, primitives, and state.
 * This routine uses the supplied closure without solving for it again.
 * An error leaves all outputs unchanged.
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
 * @return @c ghl_success after computing both sources. On error both remain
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

#ifdef __cplusplus
}
#endif

/** @} */

#endif // GHL_M1_COLLISION_H_
