#ifndef GHL_M1_NEUTRINO_H_
#define GHL_M1_NEUTRINO_H_

#include "ghl_m1_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @addtogroup Radiation
 *  @{ */

/*
 * Grey M1 transport evolves one number density N, energy density E and
 * covariant flux F_i per species. The electron lepton weights are +1 for
 * nu_e, -1 for anti-nu_e and 0 for the combined heavy-lepton species nu_x.
 *
 * The number current and its transport velocity use the energy closure
 * and comoving moments. The source solve holds the rates fixed. The rate
 * provider supplies the EOS data, equilibrium values and unit conversions.
 */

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

/**
 * @ingroup m1_sources
 * @brief Per-species neutrino state carried through transport and source solves.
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

/**
 * @ingroup m1_sources
 * @brief Per-species neutrino runtime parameters.
 *
 * Zero initialization permits N == 0, selects strict J > 0, uses
 * 64*DBL_EPSILON for the Gamma_N floor, disables optional comoving-mean-energy
 * bounds. If all attempts fail, the state remains unchanged. When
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
  /**
   * Opt-in transported mean-energy-squared opacity closure (r^2).
   * Zero preserves the stored grey coefficients. No spectral quadrature is
   * evaluated; all stage/trial calls must carry the same setting.
   */
  bool transported_spectrum;
  /**
   * Optional upper bound on this species' occupation over energy, in (0,1].
   * It must apply throughout the source call. Zero means unavailable.
   */
  double pair_max_occupation;
} ghl_m1_neutrino_parameters;

/** Logarithms of the unblocked pair emissivities and LTE blocking odds. */
typedef struct {
  bool active, use_trial_vacancy;
  double log_number, log_energy, log_odds[2];
} ghl_m1_neutrino_log_annihilation;

/**
 * Material-kernel metadata retained with the provider's LTE rate packet.
 * Energies are MeV. eta is the equilibrium neutrino degeneracy.
 * Zero initialization marks absent material metadata.
 */
typedef struct ghl_m1_neutrino_spectral_data {
  bool available;
  double temperature_MeV;
  double mu_e_MeV;
  double eta;
  int sign;
  /** True when the material charged-current rates include scalar decay. */
  bool use_decay;
} ghl_m1_neutrino_spectral_data;

/**
 * @ingroup m1_rates
 * @brief Frozen neutrino rates for one cell and one species.
 *
 * The provider computes the rates from EOS state, composition, blocking,
 * degeneracy, weak equilibrium, and channel-specific microphysics. Radiation
 * uses the rates without an EOS lookup. Optional transported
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
  /**
   * Optional inelastic scattering on electrons and positrons for this
   * species. Requires material T and mu_e in spectral. The aggregate
   * heavy-lepton closure assumes equal spectra for all four heavy species.
   */
  bool inelastic_scattering;
  /** Material vacuum correction for weighted electron pair emission. */
  ghl_nrpyleakage_pair_vacuum annihilation_vacuum;
  ghl_m1_neutrino_log_annihilation log_annihilation;
  /** Scale FD lookup units to the provider LTE moments. Zero uses unity. */
  double inelastic_number_scale, inelastic_energy_scale;
  /** Omit heavy scattering for a radiation state outside the lookup domain. */
  bool omit_inelastic_outside_radiation_domain;
  /**
   * The inverse plasmon and bremsstrahlung selections must match for both electron
   * flavors.
   */
  unsigned int pair_inverse;
  /**
   * For dilute electron flavors the projected LTE products can vanish.
   * The reciprocal coefficients multiply the partner number and either
   * the local number or energy. They already include the inverse mask.
   */
  bool dilute_lte;
  /** These grey reactions also use the precomputed reciprocal coefficients. */
  bool block_brems, inverse_annihilation;
  /** The inverse coefficients below carry a common factor of 2^DBL_MAX_EXP
   * when a positron-poor gas produces a very small emissivity. */
  bool scaled_inverse;
  /**
   * Inverse selection used to assemble the normalized dilute coefficients.
   * Recompute the packet when changing this selection.
   */
  unsigned int dilute_pair_inverse;
  double inverse_number, inverse_energy;
  /**
   * For caller-supplied rates with an E^2 kernel for every nonzero scalar
   * opacity. In this case both scattering components below must be zero.
   */
  bool opacities_are_energy_squared;
  /**
   * Material scattering split for transported-spectrum weighting. Their
   * sum must equal kappa_s when either component is supplied. Two zeros
   * leave kappa_s at its material value. Keeping both components preserves
   * small targets when the rounded total is dominated by the other one.
   */
  double kappa_s_energy_squared, kappa_s_fixed;
} ghl_m1_neutrino_rates;

/**
 * Fixed-number thermalization and l=0 stimulated flux drag, inverse code
 * time. This grey FD closure neglects finite electron mass.
 * See docs/raw/Radiation_heavy_inelastic_scattering.md.
 */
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

/**
 * Evaluate the species scattering map from comoving energy and literal number.
 * An out-of-domain state skips the channel when omission is enabled in the
 * rate packet. Strict lookup errors and invalid requests leave output unchanged.
 * Exact vacuum
 * returns zero; the disabled channel returns zero without reconstruction.
 * Does not query the EOS or perform runtime two-energy quadrature.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_inelastic_coefficients(
      const ghl_m1_neutrino_rates *restrict rates,
      double J,
      double n_com,
      ghl_m1_neutrino_inelastic_coefficients *restrict coefficients);

/**
 * Radiation-dependent extinction, separate from the cached LTE rates.
 * Units are inverse code time. Number and energy weights remain distinct.
 */
typedef struct ghl_m1_neutrino_opacities {
  double kappa_a_N, kappa_a_E, kappa_s, kappa_tr;
  /** Transported-to-equilibrium mean-energy ratio (diagnostic only). */
  double mean_energy_ratio;
  /**
   * Effective-to-material opacity ratios (one for a fixed or absent coefficient).
   * Factors saturate at DBL_MAX when needed; physical opacities are evaluated
   * independently of the diagnostic factors.
   */
  double absorption_number_factor, absorption_energy_factor, scattering_factor;
} ghl_m1_neutrino_opacities;

/**
 * Apply the transported grey opacity closure using comoving J and n_com.
 * With transported_spectrum enabled, multiply the declared E^2 contributions
 * by r^2, r=(J/n_com)/mean_energy, and rebuild kappa_tr. The physical provider
 * identifies coherent targets and recoil-free elastic nucleons. Capture,
 * heavy thermal absorption and recoil-corrected nucleons use material rates.
 * NEPS drag is separate: use the transport-from-states helper to include it.
 * No spectral quadrature, microscopic-response fallback or extra EOS call is
 * performed. The scaling assumes a dilation at fixed spectral shape.
 * Emissivities and equilibrium targets stay unchanged. Exact LTE anchors and
 * the empty spectrum retain baseline coefficients; mismatched zero moments
 * and unrepresentable final opacities leave the outputs unchanged on error.
 * A zero baseline coefficient stays zero. Inputs/outputs are code units.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_spectral_opacities(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      double J,
      double n_com,
      ghl_m1_neutrino_opacities *restrict opacities);

/**
 * @ingroup m1_transport
 * @brief State-aware transport opacity at a cell/face endpoint.
 *
 * Recompute from
 * each current IMEX stage endpoint; never cache this result with a matter-only
 * key. Includes the existing partner-dependent pair extinction.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities_from_states(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double opacity[ghl_m1_neutrino_species_count]);

/**
 * @ingroup m1_transport
 * @brief State-aware endpoint opacity using closures computed from the same
 * metric, fluid primitives and radiation states passed here.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities_from_closures(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_closure closure[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double opacity[ghl_m1_neutrino_species_count]);

/**
 * @ingroup m1_transport
 * @brief Transport opacities for one face endpoint over the three M1 species.
 *
 * Each opacity[s] is the endpoint's scalar kappa_tr plus the electron
 * flavor's selected pair extinction. partner_n_com[s] is the
 * endpoint comoving density of the partner of transported species s.
 * nux uses its aggregate kappa_tr. Use the state-aware interface for
 * transported-spectrum opacities or inelastic scattering.
 *
 * This is the per-endpoint pointwise completion only: the caller combines
 * face endpoints, chooses any nonzero requirement, and manages rate
 * freshness and caching.
 *
 * Returns:
 *   - ghl_success after writing opacity[s],
 *   - ghl_error_m1_null_pointer if rates, partner_n_com, or opacity is NULL;
 *   - ghl_error_m1_microphysics_failure if species identity tags mismatch or
 *     if inelastic scattering is active or the base or completed opacity is invalid.
 *   - ghl_error_m1_invalid_state for invalid pair inputs or incompatible inverse
 * selections. opacity[] is unchanged on every error return.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities(
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      const double partner_n_com[ghl_m1_neutrino_species_count],
      double opacity[ghl_m1_neutrino_species_count]);

/**
 * @ingroup m1_sources
 * @brief Undensitized instantaneous collision sources for one species and its
 * equal-and-opposite matter exchange.
 *
 * No timestep, lapse, volume factor, or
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

/**
 * @ingroup m1_sources
 * @brief Coupled radiation-matter exchange increments reported by the local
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

/**
 * @ingroup m1_sources
 * @brief Named values for the caller-supplied repair_stage diagnostic field.
 */
typedef enum {
  ghl_m1_neutrino_repair_stage_unknown = 0,
  ghl_m1_neutrino_repair_stage_post_transport = 1,
  ghl_m1_neutrino_repair_stage_post_source = 2,
  ghl_m1_neutrino_repair_stage_face_state = 3
} ghl_m1_neutrino_repair_stage_t;

/**
 * @ingroup m1_sources
 * @brief Local neutrino diagnostics counters.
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
  // Comoving mean-energy diagnostics (post-update). The consistency and
  // invalid flags are 0 or 1. The int type also permits sentinel values in tests.
  double mean_energy_diag;
  int mean_energy_consistent;
  int Jeq_over_neq_consistent;
  int mean_energy_diag_invalid;
  // Repair-budget accounting (accumulated over a run).
  double repair_dN;
  double repair_dE;
  double repair_dF[3];
  double repair_dL_e;
  /*
   * Transient inputs set by the host before each repair call.
   * repair_stage is caller-supplied metadata, not a physics selector.
   * repair_lepton_weight is the species lepton weight used to compute the
   * repair_dL_e magnitude.
   */
  ghl_m1_neutrino_repair_stage_t repair_stage;
  double repair_lepton_weight;
  // Accepted positive rate-product identities that rounded to exact zero.
  int rate_product_underflows;
} ghl_m1_neutrino_diagnostics;

/**
 * @ingroup m1_sources
 * @brief Initialize neutrino diagnostics before their first use.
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

/**
 * @ingroup m1_rates
 * @brief Check the supplied ghl_m1_neutrino_rates values.
 *
 * Checks species range, lepton weight matching the species, finiteness and
 * nonnegativity of all emissivities, opacities, equilibrium targets, mean
 * energy > 0, and kappa_tr >= 0. Increments
 * diagnostics->provider_validation_failures when diagnostics is non-NULL and
 * a validation rule fails. Accepted positive products that round to exact
 * increment diagnostics->rate_product_underflows. The input rates
 * remain unchanged.
 *
 * @param rates Rates supplied for one species.
 * @param diagnostics Optional diagnostics record. A validation failure is
 *        counted when this pointer is non-NULL.
 * @return @c ghl_success when the rates satisfy the aggregate and
 *         charged-current identities; otherwise
 *         @c ghl_error_m1_microphysics_failure or
 *         @c ghl_error_m1_null_pointer.
 */
ghl_error_codes_t ghl_m1_validate_neutrino_rates(
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_neutrino_diagnostics *restrict diagnostics);

/**
 * @ingroup m1_sources
 * @brief Repair a single neutrino state so it satisfies the per-species realizability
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
 * @return @c ghl_success after the repair. On error the state remains
 *         unchanged and the returned error identifies invalid input or
 *         geometry.
 */
ghl_error_codes_t ghl_m1_repair_neutrino_state(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      ghl_m1_neutrino_state *restrict state,
      ghl_m1_neutrino_diagnostics *restrict diagnostics);

/**
 * @ingroup m1_transport
 * @brief Neutrino-state wrapper for the optional energy-flux diffusion correction.
 *
 * As in ghl_m1_compute_diffusion_flux, an error leaves every output unchanged.
 * On success, return the fluxes with the selected diffusion correction.
 */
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

/**
 * @ingroup m1_transport
 * @brief Return the comoving number density from the same validated number current
 * used by transport and collisions.
 *
 * This evaluates the closure and enforces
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

/**
 * @ingroup m1_transport
 * @brief Compute the spatial contravariant number flux for one neutrino species.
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
 * @return @c ghl_success if the calculation succeeds, otherwise an M1 validation error.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_number_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      double number_flux[3],
      double number_transport_velocity[3]);

/**
 * @ingroup m1_transport
 * @brief Compute the spatial number flux from a caller-supplied closure.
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
 * @return @c ghl_success after writing the results. An error leaves outputs unchanged.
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

/**
 * @ingroup m1_transport
 * @brief Compute the undensitized coordinate physical flux of N in one direction.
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

/**
 * @ingroup m1_transport
 * @brief Closure-reuse companion to
 * ghl_m1_compute_neutrino_physical_number_flux.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_physical_number_flux_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      const ghl_m1_direction_t direction,
      double *restrict physical_number_flux);

/**
 * @ingroup m1_transport
 * @brief Compute an opt-in combined scalar N and E/F_i symmetric Rusanov flux.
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
 * @return @c ghl_success after computing the fluxes. On error all output fluxes remain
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

#ifdef __cplusplus
}
#endif

/** @} */

#endif // GHL_M1_NEUTRINO_H_
