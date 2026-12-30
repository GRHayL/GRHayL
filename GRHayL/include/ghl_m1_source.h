#ifndef GHL_M1_SOURCE_H_
#define GHL_M1_SOURCE_H_

#include "ghl_m1_neutrino.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @addtogroup Radiation
 *  @{ */

/**
 * @ingroup m1_sources
 * @brief Closed-form backward-Euler update of the neutrino number density.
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
 * are not applied inside the formula; the host should run the repair helper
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
 * @return @c ghl_success if the calculation succeeds, otherwise an M1 validation error.
 */
ghl_error_codes_t ghl_m1_update_neutrino_number_backward_euler(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_alpha,
      const double Gamma_N,
      const double N_in,
      double *restrict N_out);

/**
 * @ingroup m1_sources
 * @brief Try the opt-in thin explicit source update for one neutrino species.
 *
 * This validation-boundary helper is opt-in: it reports
 * `*thin_inequalities_hold = 0` and returns the input state and zero exchange when
 * `dt_alpha*kappa_tr >= 1`, where
 * `dt_alpha = metric->lapse * dt`. In moving matter it also declines a finite trial
 * outside the admissible E/F region before repair. Below unit transport depth, it
 * applies the explicit E/F interaction source, then performs the backward-Euler N update
 * using the repaired E/F endpoint current, as in the branched source policy's thin path,
 * and assembles one equal-and-opposite exchange packet. This wrapper omits the repair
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
 *        criterion rejects this branch, one when it selects it.
 * @param state_out Output state, initially a copy of @p state_in.
 * @param exchange Output exchange packet; zero when the branch is not selected
 *        or an error prevents the update.
 * @return @c ghl_success for a successful update or a valid non-selection;
 *         otherwise return the input state and zero exchange.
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

/**
 * @ingroup m1_sources
 * @brief Diagnostics-aware form of ghl_m1_try_neutrino_explicit_thin_update.
 *
 * Update the optional diagnostics only after completing the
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
 *        one when the thin criterion selects this branch.
 * @param state_out Output state, initialized from @p state_in.
 * @param exchange Output exchange, zero if the state is unchanged on failure.
 * @param diagnostics Optional repair-budget accumulator; NULL is allowed.
 * @return @c ghl_success for a successful update or valid non-selection;
 *         otherwise return the input state and zero exchange.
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

/**
 * @ingroup m1_sources
 * @brief Apply the selected neutrino source update at one point.
 *
 * state_input is the pre-transport stage state and state_transport is the
 * source base. Returned radiation increments are always measured from
 * state_transport. Metric, primitives, and rates remain frozen. The caller
 * supplies the coordinate-time stage timestep (the implementation forms
 * `dt_alpha = metric->lapse * dt`) and conserved baryon-number normalization;
 * the caller updates the stage counters and matter variables. The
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
 * @return @c ghl_success after the source update. If the update fails, return
 *         the transport state and zero exchange. The error identifies the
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

/**
 * @ingroup m1_sources
 * @brief Advance the coupled electron-neutrino and antineutrino pair sources.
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
 * Check the required pointers first. Input validation,
 * both source stages, endpoint
 * bounds, and exchange assembly must succeed before either species is
 * updated. An active pair reaction rejects number-floor repair in either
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
 * per species instead. No other neutrino diagnostic field is
 * changed by a failed pair update, and internal-stage source
 * diagnostics are omitted on failure. On success, the pair update
 * retains the independent-stage diagnostics and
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

/**
 * @ingroup m1_sources
 * @brief Compute the matter Delta Y_e recommendation from a radiation number
 * increment and the species lepton weight.
 *
 * The increment passed here must be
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
 * @return @c ghl_success if the calculation succeeds, otherwise an M1 validation error.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_lepton_increment(
      const ghl_m1_neutrino_rates *restrict rates,
      const double dL_rad_cc,
      const double baryon_density_conserved,
      double *restrict dYe_matter);

/**
 * @ingroup m1_sources
 * @brief Solve the local homogeneous implicit update for one neutrino species.
 *
 * Electron-flavor rates with separate pair channels require a coupled solve
 * because the inverse pair reaction needs the partner species; update nue and
 * anue together with ghl_m1_solve_neutrino_pair_source_update instead. The
 * combined nu_x rates always use this single-species routine.
 *
 * Uses frozen primitives and frozen rates; does not call Con2Prim and does
 * not update matter variables. Returns the updated state_out, populates the
 * exchange struct with radiation increments and equal-and-opposite matter
 * increments, and records solver and neutrino diagnostics. The host applies
 * the exchange increments after coupled limiting.
 *
 * After checking the required pointers, every
 * non-success return restores state_out to state_in and returns a zero exchange
 * packet. A successful update increments
 * source_converged, exhausted retry schedules increment
 * source_terminal_fallbacks, and hard failures increment source_failures.
 * If all attempts fail, return the input state and zero exchange.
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
 * @param exchange Output exchange, zero on failure or
 *        terminal no-update return.
 * @param solve_diagnostics Required output diagnostics for the implicit solve.
 *        Initialized once the required pointers are validated, so a hard
 *        failure leaves a defined no-implicit-solve record rather than the
 *        caller's prior contents.
 * @param neutrino_diagnostics Required caller-owned neutrino diagnostics
 *        accumulator.
 * @return @c ghl_success after updating the state, or
 *         @c ghl_error_m1_implicit_terminal_fallback when the retry schedule
 *         ends without an update. Other errors also restore the input state and zero the
 *         exchange.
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

#endif // GHL_M1_SOURCE_H_
