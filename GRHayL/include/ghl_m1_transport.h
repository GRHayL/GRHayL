#ifndef GHL_M1_TRANSPORT_H_
#define GHL_M1_TRANSPORT_H_

#include "ghl_m1.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @file ghl_m1_transport.h
 * @ingroup m1_transport
 *
 * Host-independent conservative low-order-anchor blend primitives for M1
 * transport. These are the state-free admissibility and retained-factor
 * helpers backing the conservative low-order-anchor correction
 *
 *     L^theta = L^L + theta (L^C - L^L),   0 <= theta <= 1,
 *
 * for an optically underresolved opacity-aware candidate flux. They expose
 * only the per-cell/per-face mathematics; they carry no host policy, no
 * ownership or redistribution composition, and no stage/time-integration
 * semantics. No automatic host migration is implied by these declarations:
 * existing host code paths and APIs are unchanged, and these additive entry
 * points may be adopted only by an explicit host update owned elsewhere.
 */

/** @ingroup m1_transport
 * Admissibility probe callback used by
 * ghl_m1_transport_retained_actual_face_factor.
 *
 * The host supplies the trial theta, with its three species entries already
 * scaled by the current common retention factor, and evaluates the actual
 * candidate face state under its own domain/ownership policy. Return values:
 *
 *   - 1 : admissible at the supplied (already scaled) theta;
 *   - 0 : inadmissible at that point, bisection may continue;
 *   - < 0 (or any value > 1) : fatal evaluation failure; the search
 *         terminates and ghl_m1_transport_retained_actual_face_factor returns
 *         ghl_error_m1_microphysics_failure.
 */
typedef int (
      *ghl_m1_transport_admissibility_probe)(const double theta[3], void *context);

/** @ingroup m1_transport
 * Strict-cone low-order-anchor blend factor between an admissible anchor and
 * a candidate state.
 *
 * Tests the blended state
 *
 *     E(theta)   = low_E    + theta (candidate_E    - low_E),
 *     F(theta)_i = low_F[i] + theta (candidate_F[i] - low_F[i]),
 *
 * against the strict M1 cone
 *
 *     sqrt(gammaUU^ij F_i F_j) <= sqrt(1 - m1_params->epsilon_c) E,
 *     E >= energy_floor   (E > 0 when energy_floor == 0),
 *
 * evaluated with the cell metric metric->gammaUU. energy_floor is an explicit
 * per-cell argument because a densitized host cell may require a different
 * floor than the global m1_params->E_floor; m1_params supplies only
 * m1_params->epsilon_c here. metric == NULL selects the identity metric
 * (flat/Minkowski), in which case the norm uses the exact flat hypot chain of
 * the commissioned limiter, so Minkowski results are bitwise identical to the
 * original flat path.
 *
 * In the exact (unrounded) domain, admissibility for a fixed SPD gammaUU is
 * convex (a positivity constraint intersected with a second-order cone), so
 * with an admissible anchor the admissible blend factors form a connected set
 * containing 0. The routine bisects on theta and returns the tested admissible
 * lower-endpoint value whose blended state was itself evaluated as admissible;
 * an already-admissible candidate yields theta = 1. The zero-floor domain
 * requires E > 0, and blended E/F are rounded per step. This is a tested
 * admissible lower endpoint, not a greatest-factor or rounding-monotonicity
 * guarantee. Select theta = 0 and theta = 1 directly from their input states;
 * when an endpoint difference overflows, interior trials use the weighted
 * sum (1-theta)*low + theta*candidate. A trial with nonfinite energy or flux
 * norm is inadmissible.
 *
 * Returns:
 *   - ghl_success with *theta set on success;
 *   - ghl_error_m1_null_pointer if m1_params or theta is NULL, or if any
 *     F/low_F/candidate_F pointer is NULL;
 *   - ghl_error_m1_invalid_epsilon_c if m1_params->epsilon_c is nonfinite or
 *     outside [0, 1);
 *   - ghl_error_m1_invalid_E_floor if energy_floor is nonfinite or negative;
 *   - ghl_error_m1_invalid_metric if metric is non-NULL and its gammaUU is
 *     nonfinite, asymmetric beyond rounding, or not positive definite (this
 *     check runs for every state, including zero flux);
 *   - ghl_error_m1_invalid_state if low_E, low_F, candidate_E, or candidate_F
 *     is nonfinite;
 *   - ghl_error_m1_implicit_admissibility if the low-order anchor itself is
 *     inadmissible.
 *   *theta is left unchanged on every error return.
 */
ghl_error_codes_t ghl_m1_transport_cone_blend_factor(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      double energy_floor,
      double low_E,
      const double low_F[3],
      double candidate_E,
      const double candidate_F[3],
      double *restrict theta);

/** @ingroup m1_transport
 * Retained actual-face factor protocol for the conservative low-order-anchor
 * correction over the three M1 species.
 *
 * Each probe must reconstruct from immutable low-order faces before testing
 * the supplied species bounds. It must not modify theta or retain its pointer.
 * The context and callback side effects remain caller-owned: failure does not
 * undo a probe's private mutations. The diagnostic count and factor outputs
 * must be disjoint from theta and the callback's mutable storage.
 *
 * The host restores its immutable per-species upper bounds theta[3] and
 * converges a single common scalar retention factor over its participating
 * domains. The routine FIRST probes the original supplied theta (the upper
 * bound); if that point is already admissible it returns with factor = 1 and
 * performs no further recheck, matching the accepted protocol. Otherwise it
 * probes the zero state as the anchor and bisects the common factor between
 * the zero anchor and the upper bound.
 *
 * Unlike ghl_m1_transport_cone_blend_factor this search is over the host's
 * OWN probe, which may not be monotone in the factor (a nonmonotone probe can
 * arise from a rounded face flux). NO claim is made that the returned factor
 * is a greatest representable admissible factor or that the predicate is
 * monotone under rounding. What is guaranteed is the retained actual-face
 * protocol:
 *
 *   - whenever the search path runs, the final retained state
 *     upper[3] * (returned factor) is re-evaluated by probe exactly once at
 *     its actual final point and committed ONLY after that re-evaluation
 *     returns admissible (the critical recheck against a nonmonotone probe);
 *   - on any error theta[] and *factor are left unchanged;
 *   - *probe_evaluations counts the total number of probe() calls made.
 *
 * The bisection terminates when the bracket reaches a single representable
 * interval, so there is no arbitrary iteration cap.
 *
 * Returns:
 *   - ghl_success on an admissible retained factor;
 *   - ghl_error_m1_null_pointer if theta, probe, probe_evaluations, or factor
 *     is NULL;
 *   - ghl_error_m1_invalid_state if any theta[s] is nonfinite or outside
 *     [0, 1];
 *   - ghl_error_m1_implicit_admissibility if the zero-scaled probe (the
 *     anchor) is not admissible, or the final re-evaluated retained state is
 *     reported inadmissible (a nonmonotone-probe artifact);
 *   - ghl_error_m1_microphysics_failure if probe reports a fatal evaluation
 *     error (returns negative or > 1).
 */
ghl_error_codes_t ghl_m1_transport_retained_actual_face_factor(
      double theta[3],
      ghl_m1_transport_admissibility_probe probe,
      void *context,
      size_t *restrict probe_evaluations,
      double *restrict factor);

/** @ingroup m1_transport
 * Transport opacities for one face endpoint over the three M1 species.
 *
 * Each opacity[s] is the endpoint's scalar kappa_tr plus the electron
 * flavor's plasmon and bremsstrahlung extinction. partner_n_com[s] is the
 * endpoint comoving density of the partner of transported species s.
 * nux uses its aggregate kappa_tr. With active electron-positron
 * annihilation, an occupied partner requires both species' energy and
 * number moments. Use ghl_m1_compute_neutrino_transport_opacities_from_states()
 * in this case and for inelastic scattering. A vacant partner has zero
 * pair extinction.
 *
 * This is the per-endpoint pointwise completion only: no ownership, no face
 * averaging, no require-nonzero host policy, no generation validation, and no
 * caching live here. Callers own all of those.
 *
 * Returns:
 *   - ghl_success with opacity[s] published on success;
 *   - ghl_error_m1_null_pointer if rates, partner_n_com, or opacity is NULL;
 *   - ghl_error_m1_microphysics_failure if species identity tags mismatch or
 *     if inelastic scattering is active or the completed opacity is invalid.
 *   - ghl_error_m1_invalid_state if active annihilation needs energy moments
 *     or the pair helper rejects its scalar inputs.
 * opacity[] is unchanged on every error return.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities(
      const ghl_m1_neutrino_rates rates[3],
      const double partner_n_com[3],
      double opacity[3]);

#ifdef __cplusplus
}
#endif

#endif
