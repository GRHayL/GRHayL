#ifndef GHL_M1_STRESS_ENERGY_H_
#define GHL_M1_STRESS_ENERGY_H_

#include "ghl.h"
#include "ghl_m1.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @addtogroup Radiation
 *  @{ */

/**
 * @file ghl_m1_stress_energy.h
 * @brief Pointwise composition of grey neutrino M1 stress-energy tensors for
 *        host spacetime coupling.
 *
 * These operations take canonical undensitized pointwise inputs (metric,
 * fluid primitives, and per-species neutrino states) and return neutrino
 * stress-energy contributions. They are host-neutral: number-density floor
 * policy, densitization, species aggregation beyond the fixed grey
 * three-species sum, storage packing, and grid publication remain caller or
 * host responsibilities.
 */

/** @ingroup m1_closure
 *
 * Compose one species of neutrino stress-energy from canonical undensitized
 * pointwise inputs.
 *
 * This runs the M1 closure solve from @p m1_params, @p metric, @p prims, and
 * the E/F moments of @p state, then builds the contravariant stress-energy
 * tensor R^{mu nu} with spacetime indices 0 through 3. As with
 * ghl_m1_compute_neutrino_stress_energy, this E/F-only path intentionally
 * ignores state->N and any number-floor policy; species summation and
 * number-state policy belong to the caller.
 *
 * The fluid primitives and the state E/F_i are validated for finiteness, and
 * the composed candidate is verified finite before publication. Output is
 * written into every symmetric entry of ghl_stress_energy::T4, so both
 * T4[mu][nu] and T4[nu][mu] are populated (a superset of the canonical
 * upper-triangle contract).
 *
 * On every error @p Rmunu is unchanged.
 *
 * @param m1_params M1 closure parameters; required.
 * @param metric    Pointwise ADM metric; required.
 * @param prims     Pointwise fluid primitives; required.
 * @param state     Per-species neutrino state supplying E/F moments; required.
 * @param Rmunu     Output contravariant neutrino stress-energy; required.
 * @return @c ghl_success on publication, @c ghl_error_m1_null_pointer for a
 *         NULL required pointer, @c ghl_error_m1_invalid_state for nonfinite
 *         inputs or a nonfinite candidate, or the first error returned by the
 *         closure solve or stress-energy construction.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_species_stress_energy(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      ghl_stress_energy *restrict Rmunu);

/** @ingroup m1_closure
 *
 * Compose the covariant T_{mu nu} stress-energy tensor of one M1 state
 * directly, from the actual closure and moments.
 *
 * The assembled Eulerian identities use the same E/F moments and the same
 * contravariant closure pressure as ghl_m1_compute_stress_energy:
 * P_ij = gamma_ik gamma_jl closure.P^{kl}, T_ij = P_ij,
 * T_0i = -alpha F_i + beta^j P_ji, and
 * T_00 = alpha^2 E - 2 alpha beta^i F_i + beta^i beta^j P_ij.
 * The spatial pressure is lowered once with ghl_m1_lower_spatial_tensor,
 * then the upper triangle of P_ij is copied to the lower triangle so the
 * assembled tensor is exactly symmetric; no contravariant four-tensor is
 * raised or lowered, so the beta^2 E cancellation of a full 4-D lowering
 * never occurs.
 *
 * Shared input validation follows ghl_m1_compute_stress_energy: non-NULL inputs,
 * the shared realizability cone on @p rad_state, and the closure finiteness,
 * trace and symmetry contract of
 * ghl_m1_validate_closure_tensor. The composed candidate is verified finite
 * before publication. Output is written into every symmetric entry of
 * ghl_stress_energy::T4, so both T4[mu][nu] and T4[nu][mu] are populated (a
 * superset of the canonical upper-triangle contract).
 *
 * On every error @p Rmunu_lowered is unchanged.
 *
 * @param m1_params     M1 closure parameters; required.
 * @param metric        Pointwise ADM metric; required.
 * @param rad_state     Eulerian E/F moments of the state; required.
 * @param closure       Contravariant closure pressure of the state; required.
 * @param Rmunu_lowered Output covariant stress-energy tensor; required.
 * @return @c ghl_success on publication, @c ghl_error_m1_null_pointer for a
 *         NULL required pointer, @c ghl_error_m1_invalid_metric for a
 *         nonpositive or nonfinite lapse, @c ghl_error_m1_invalid_state for
 *         nonfinite inputs or a nonfinite candidate, or the first error
 *         returned by the shared realizability or closure validation.
 */
ghl_error_codes_t ghl_m1_compute_stress_energy_covariant(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_stress_energy *restrict Rmunu_lowered);

/** @ingroup m1_closure
 *
 * Compose the whole covariant T_{mu nu} tensor summed over the three grey
 * neutrino species.
 *
 * The neutrino states are undensitized. For each species the closure is
 * composed with ghl_m1_compute_neutrino_closure and the species stress-energy
 * is assembled directly in covariant form with
 * ghl_m1_compute_stress_energy_covariant, then accumulated. A species whose E
 * and all three F_i are exactly zero is skipped as contributing exactly zero,
 * irrespective of its N.
 *
 * The independent (upper-triangle) entries of @p Rmunu_lowered are written
 * following the canonical ghl_stress_energy packing, so readers must use
 * T4[min(mu,nu)][max(mu,nu)]. Adding a matter base, compact ten-component
 * packing, and grid publication remain host responsibilities.
 *
 * The computation is transactional: any NULL input, any failing species, or
 * a nonfinite component leaves @p Rmunu_lowered unchanged.
 *
 * @param m1_params         M1 closure parameters; required.
 * @param metric            Pointwise ADM metric; required.
 * @param prims             Pointwise fluid primitives; required.
 * @param states            Three grey species neutrino states; required.
 * @param Rmunu_lowered     Output covariant species-summed neutrino tensor;
 *                          required.
 * @return @c ghl_success on publication, @c ghl_error_m1_null_pointer for a
 *         NULL required pointer, @c ghl_error_m1_invalid_state for nonfinite
 *         inputs or a nonfinite lowered component, or the first error
 *         returned by a per-species composition.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_species_tmunu_lowered(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state states[3],
      ghl_stress_energy *restrict Rmunu_lowered);

/** @} */

#ifdef __cplusplus
}
#endif

#endif // GHL_M1_STRESS_ENERGY_H_
