#ifndef GHL_NEUTRINO_RATE_PROVIDER_H_
#define GHL_NEUTRINO_RATE_PROVIDER_H_

#include "ghl_m1.h"
#include "ghl_nrpyleakage_medium.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/** @addtogroup Radiation
 *  @{ */

/*
 * The provider owns EOS/table lookup and channel-specific microphysics.
 * Radiation consumes frozen ghl_m1_neutrino_rates bundles and validates their
 * contract; it does not treat this interface as a direct production-rate
 * formula source. Every initializer declared here selects the production
 * Ruffert backend, and all of them accept only nu_x_multiplicity == 4 and
 * return an already-summed nu_x bundle; hosts must not multiply the returned
 * heavy-flavor state or exchange a second time. For electron flavors, scalar
 * effective extinction and emissivity fields contain charged-current contributions
 * only. By default charged-current extinction uses unblocked material beta
 * emission with LTE spectral weights. medium.disable_stimulated_absorption
 * selects ordinary absorption and its LTE emissivity product
 * (docs/raw/Radiation_charged_current_model.md).
 * Isoenergetic scattering is separate in kappa_s, and kappa_tr is the
 * transport sum kappa_a_E + kappa_s. Electron-flavor pair, plasmon, and
 * bremsstrahlung emission is carried in the process-indexed fields of
 * ghl_m1_neutrino_rates. For nu_x, the scalar coefficients include the
 * enabled aggregate pair, plasmon, and bremsstrahlung contributions. For
 * electron-flavor face transport, add the partner-dependent inverse pair
 * energy opacity to scalar kappa_tr; see docs/raw/Radiation_pair_source_model.md.
 */

typedef enum {
  ghl_neutrino_rate_channel_charged_current = 1 << 0,
  ghl_neutrino_rate_channel_nucleon_scattering = 1 << 1,
  ghl_neutrino_rate_channel_pair = 1 << 2,
  ghl_neutrino_rate_channel_bremsstrahlung = 1 << 3,
  ghl_neutrino_rate_channel_plasmon = 1 << 4,
  /** Heavy-only number-conserving e-/e+ energy exchange. */
  ghl_neutrino_rate_channel_inelastic_scattering = 1 << 5,
  /** Opt-in number-conserving e-/e+ energy exchange for electron neutrinos. */
  ghl_neutrino_rate_channel_nue_inelastic_scattering = 1 << 6,
  /** Opt-in number-conserving e-/e+ energy exchange for electron antineutrinos. */
  ghl_neutrino_rate_channel_anue_inelastic_scattering = 1 << 7,
  ghl_neutrino_rate_channel_electron_inelastic_scattering = ghl_neutrino_rate_channel_nue_inelastic_scattering
        | ghl_neutrino_rate_channel_anue_inelastic_scattering,
  /** Individual members of the charged-current and elastic-scattering families.
   * Clear the family bit to select only named members. Decay and coherent
   * targets also require the corresponding medium opt-in. */
  ghl_neutrino_rate_channel_beta_nue          = 1 << 9,
  ghl_neutrino_rate_channel_beta_anue         = 1 << 10,
  ghl_neutrino_rate_channel_nucleon_decay     = 1 << 11,
  ghl_neutrino_rate_channel_scatter_neutrons  = 1 << 12,
  ghl_neutrino_rate_channel_scatter_protons   = 1 << 13,
  ghl_neutrino_rate_channel_coherent_targets  = 1 << 14,
  /** Flavor-specific alternatives to the corresponding pair family bits. */
  ghl_neutrino_rate_channel_electron_pair     = 1 << 16,
  ghl_neutrino_rate_channel_heavy_pair        = 1 << 17,
  ghl_neutrino_rate_channel_electron_plasmon  = 1 << 18,
  ghl_neutrino_rate_channel_heavy_plasmon     = 1 << 19,
  ghl_neutrino_rate_channel_electron_bremsstrahlung = 1 << 21,
  ghl_neutrino_rate_channel_heavy_bremsstrahlung    = 1 << 22
} ghl_neutrino_rate_channel_t;

typedef enum {
  ghl_neutrino_rate_failure_return_error = 0,
  ghl_neutrino_rate_failure_transparent,
  /** Relax electron flavors only under charged current and the heavy group
   * only under pair, plasmon, or bremsstrahlung. Otherwise recover transparently. */
  ghl_neutrino_rate_failure_equilibrium
} ghl_neutrino_rate_failure_policy_t;

typedef enum {
  ghl_neutrino_rate_recovery_none = 0,
  ghl_neutrino_rate_recovery_transparent,
  ghl_neutrino_rate_recovery_equilibrium
} ghl_neutrino_rate_recovery_status_t;

typedef enum {
  ghl_neutrino_rate_table_bounds_return_error = 0,
  ghl_neutrino_rate_table_bounds_clamp
} ghl_neutrino_rate_table_bounds_policy_t;

/** Caller-supplied EOS adapter for state-dependent microscopic medium data.
 * The provider passes coordinates after any temperature recovery and table
 * bounds handling, and initializes @p medium from the provider's medium.
 * The adapter supplies composition by setting the corresponding presence
 * flags and preserves all interaction and correction switches. The provider
 * interpolates missing composition at the same coordinates. Coordinates use geometrized GRHayL
 * density units for @p rho, MeV for @p T, and dimensionless electron fraction
 * for @p Ye. The caller owns @p adapter_context and the EOS is read-only. */
typedef ghl_error_codes_t (*ghl_nrpyleakage_medium_eos_adapter_fn)(
      const ghl_eos_parameters *eos,
      double rho,
      double T,
      double Ye,
      const void *adapter_context,
      ghl_nrpyleakage_medium *medium);

/** @ingroup m1_rates */
typedef struct ghl_neutrino_rate_provider_context {
  /**
   * Enabled weak-interaction channels. Production equilibrium moments and
   * beta/Kirchhoff diagnostics are computed independently of this mask;
   * disabled channels contribute zero rates.
   */
  int channel_mask;
  ghl_neutrino_rate_failure_policy_t failure_policy;
  ghl_neutrino_rate_table_bounds_policy_t table_bounds_policy;
  double nu_x_multiplicity;
  /**
   * Host-managed identity for mutable EOS/table contents.  Initialize this
   * field through a provider initializer and advance
   * it after every in-place mutation of the EOS object or its table storage.
   */
  uint64_t eos_generation;
  /** Recovery absorption rate in inverse code-time units. */
  double equilibrium_recovery_rate;
  /** Optional scalar decay and coherent scattering. Initializers disable them.
   * medium.use_alpha_scattering separately adds point-alpha transport.
   * medium.use_coherent_scattering opts in to heavy-nucleus transport under
   * nucleon_scattering or coherent_targets. The provider reads X_a, X_h,
   * Abar and Zbar from the EOS unless the medium adapter supplies them.
   * Advance eos_generation after in-place EOS changes. Pointwise
   * NRPyLeakage and backend callers supply explicit values.
   * A zero-initialized medium selects the default blocking, capture shift,
   * stimulated absorption, forward pair vacancies and reciprocal plasmon
   * and bremsstrahlung terms for selected electron-flavor processes. */
  ghl_nrpyleakage_medium medium;
  /** Optional callback that refreshes state-dependent microscopic values.
   * Called on every evaluated state, including a candidate rate-cache hit.
   * The callback must be safe for concurrent read-only use of its adapter
   * context; advance eos_generation whenever mutable EOS or adapter data that
   * affect its result change. */
  ghl_nrpyleakage_medium_eos_adapter_fn medium_eos_adapter;
  const void *medium_eos_adapter_context;
  /** Automatic heavy-lepton scattering policy. The provider omits it
   * outside the material electron-degeneracy range. Active packets also
   * skip scattering outside the radiation lookup domain. Clear this
   * setting for strict lookups, as in the explicit NRPyLeakage initializer. */
  bool omit_heavy_inelastic_outside_material_domain;
} ghl_neutrino_rate_provider_context;

/** @ingroup m1_rates */
typedef struct ghl_neutrino_rate_provider_cache {
  bool thermo_valid;
  bool rates_valid;
  /* Recovered, validated thermodynamic key. */
  double thermo_rho;
  double thermo_T;
  double thermo_Ye;
  /* Final-rate key, intentionally distinct from the thermo key. */
  double rho;
  double T;
  double Ye;
  double muhat;
  double mu_e;
  double mu_p;
  double mu_n;
  double X_n;
  double X_p;
  ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
  /** Medium values returned by the adapter (or explicit packet) for the
   * cached rate bundle. */
  ghl_nrpyleakage_medium rate_medium_snapshot;
  ghl_neutrino_rate_provider_context provider_snapshot;
  const ghl_eos_parameters *eos_snapshot;
  double beta_kirchhoff_relative_mismatch[ghl_m1_neutrino_species_count];
  bool beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_species_count];
} ghl_neutrino_rate_provider_cache;

/** @ingroup m1_rates */
typedef struct ghl_neutrino_rate_provider_diagnostics {
  int failures;
  int table_bound_hits;
  int cache_hits;
  int cache_misses;
  int clamped_inputs;
  int transparent_recoveries;
  int equilibrium_recoveries;
  int active_channel_mask;
  ghl_error_codes_t last_error;
  /** Recovery used by the most recent call; none for an ordinary result. */
  ghl_neutrino_rate_recovery_status_t last_recovery;
  /** Last successfully published production-call consistency diagnostic. */
  double beta_kirchhoff_relative_mismatch[ghl_m1_neutrino_species_count];
  bool beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_species_count];
  /** The most recent successful production call omitted the default heavy
   * inelastic scattering channel because of material electron degeneracy. */
  bool heavy_inelastic_omitted;
} ghl_neutrino_rate_provider_diagnostics;

/** @ingroup m1_rates
 *
 * Initialize the production, table-backed M1 defaults, including
 * heavy-lepton inelastic scattering within its material degeneracy range.
 * Pair annihilation, plasmon decay and bremsstrahlung are selected for heavy
 * flavors only. Select @c ghl_neutrino_rate_channel_electron_pair,
 * @c ghl_neutrino_rate_channel_electron_plasmon or
 * @c ghl_neutrino_rate_channel_electron_bremsstrahlung in @c channel_mask
 * to opt in to the corresponding electron-flavor channel.
 * Clear @c medium.disable_nc_recoil to opt in to neutral-current recoil in
 * a build with recoil support. The correction requires an in-domain state.
 * Reuse a caller-owned material cache across calls with matching evaluated
 * thermodynamics and provenance.
 * Without HDF5 this initializer returns the disabled-feature error.
 *
 * @param provider Caller-owned context to initialize. Existing contents are
 *        replaced on success.
 * @return @c ghl_success when the table-backed context is available;
 *         @c ghl_error_m1_null_pointer for NULL @p provider; or
 *         @c ghl_error_used_disabled_hdf5 when HDF5 support is disabled.
 */
ghl_error_codes_t ghl_neutrino_rate_provider_initialize_default(
      ghl_neutrino_rate_provider_context *restrict provider);

/** @ingroup m1_rates
 *
 * Initialize a caller-owned provider cache before its first use.
 *
 * The initializer clears all cached state, sets thermo_valid and rates_valid
 * false, and clears the cached EOS/provider provenance. A cache may then be
 * reused across calls to ghl_neutrino_rate_provider_compute_cell(); the
 * provider context, EOS pointer/generation, and primitive keys determine
 * whether a cached value is reusable. Reinitialize the cache when its
 * contents are intentionally discarded. The cache must not be shared by
 * concurrent calls without external synchronization. Passing NULL is a
 * no-op.
 *
 * @param cache Caller-owned cache to clear, or NULL to do nothing.
 */
void ghl_neutrino_rate_provider_cache_initialize(
      ghl_neutrino_rate_provider_cache *restrict cache);

/** @ingroup m1_rates
 *
 * Initialize the production, table-backed NRPyLeakage rate provider with
 * its leakage channel set. Callers can select M1 inelastic scattering by
 * adding the desired species flags to the mask.
 *
 * @param provider Caller-owned context to initialize. Existing contents are
 *        replaced on success.
 * @return @c ghl_success when the table-backed context is available;
 *         @c ghl_error_m1_null_pointer for NULL @p provider; or
 *         @c ghl_error_used_disabled_hdf5 when HDF5 support is disabled.
 */
ghl_error_codes_t ghl_neutrino_rate_provider_initialize_nrpyleakage(
      ghl_neutrino_rate_provider_context *restrict provider);

/** @ingroup m1_rates
 *
 * Compute one frozen rate bundle per evolved species.
 *
 * The production provider accepts only nu_x_multiplicity == 4 and returns an
 * already-summed heavy-lepton bundle. Electron-flavor pair, plasmon, and
 * bremsstrahlung number and energy emissivities are retained independently in
 * the process-indexed fields of each electron-flavor result. Any other finite
 * or nonfinite multiplicity is rejected before cache lookup, thermodynamic
 * reconstruction, or rate calculation; recovery policies do not mask this
 * boundary error.
 *
 * The caller-owned cache is one transactional record with separate recovered
 * thermodynamic and final-rate keys. Cache hits require an exact primitive
 * key, complete provider-context snapshot, EOS pointer, eos_generation, and
 * resolved medium-input match. An adapter is called after temperature
 * recovery and table-bound handling and before checking the final-rate cache,
 * so callback-produced values are refreshed even when rates are reused.
 * A cache hit is validated like a freshly assembled bundle, including
 * the required round-to-nearest mode, and fails the same way when validation
 * rejects it. No validity flag or cached value is committed until a complete
 * rate bundle has passed validation.
 *
 * @param provider Initialized provider context; it is read-only for this call.
 * @param cache Optional caller-owned cache. Pass NULL to compute without cache
 *        reuse; a non-NULL cache must not be shared concurrently.
 * @param diagnostics Optional caller-owned diagnostics record. Counters and
 *        last-call status are updated when non-NULL.
 * @param eos Tabulated EOS parameters with registered dispatch pointers for
 *        the configured table type.
 * @param prims Frozen cell primitives. The provider reads density,
 *        temperature, and electron fraction and does not modify them. The
 *        adapter receives final evaluated density in geometrized GRHayL code
 *        units, temperature in MeV, and dimensionless electron fraction.
 * @param rates Output array indexed by
 *        ghl_m1_neutrino_species_t; all three entries are published only
 *        after the complete bundle passes validation.
 * @return @c ghl_success only on a validated bundle; otherwise an error such
 *         as @c ghl_error_m1_null_pointer,
 *         @c ghl_error_m1_microphysics_failure, or
 *         @c ghl_error_used_disabled_hdf5. When a recovery policy publishes a
 *         bundle into @p rates, the original error is still returned and
 *         diagnostics->last_recovery identifies the recovery; a host that
 *         accepts recovery must check that field. If physical thermodynamic
 *         targets are unavailable, @p rates and cached values remain
 *         unchanged.
 */
ghl_error_codes_t ghl_neutrino_rate_provider_compute_cell(
      const ghl_neutrino_rate_provider_context *restrict provider,
      ghl_neutrino_rate_provider_cache *restrict cache,
      ghl_neutrino_rate_provider_diagnostics *restrict diagnostics,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]);

/** Compute material rates once and evaluate the enabled per-species
 * scattering coefficients for the supplied comoving energy J and number
 * n_com, in species order. Disabled species receive zero coefficients.
 * A cache hit reuses material rates. Scattering is evaluated from the
 * supplied radiation moments on every call.
 * Both output arrays are published only on success. Cache and diagnostic
 * updates follow compute_cell, including when an output is withheld. */
ghl_error_codes_t ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
      const ghl_neutrino_rate_provider_context *restrict provider,
      ghl_neutrino_rate_provider_cache *restrict cache,
      ghl_neutrino_rate_provider_diagnostics *restrict diagnostics,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims,
      const double J[ghl_m1_neutrino_species_count],
      const double n_com[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_inelastic_coefficients
            coefficients[ghl_m1_neutrino_species_count]);

#ifdef __cplusplus
}
#endif

/** @} */

#endif // GHL_NEUTRINO_RATE_PROVIDER_H_
