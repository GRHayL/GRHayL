#ifndef GHL_NRPYLEAKAGE_MATERIAL_H_
#define GHL_NRPYLEAKAGE_MATERIAL_H_

#include "ghl_nrpyleakage.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @ingroup Neutrinos
 * @brief Number and energy moments of a material coefficient.
 */
typedef struct {
  /** Number moment or number-weighted coefficient. */
  double number;
  /** Energy moment or energy-weighted coefficient. */
  double energy;
} ghl_nrpyleakage_moment_pair_v1;

/**
 * @ingroup Neutrinos
 * @brief Charged-current material rates for one electron flavor.
 */
typedef struct {
  /** Blocked number and energy emissivities in cm^-3 s^-1 and MeV cm^-3 s^-1. */
  ghl_nrpyleakage_moment_pair_v1 eta_blocked;
  /** Unblocked number and energy emissivities in cm^-3 s^-1 and MeV cm^-3 s^-1. */
  ghl_nrpyleakage_moment_pair_v1 eta_unblocked;
  /** Ordinary number- and energy-weighted absorption opacities in cm^-1. */
  ghl_nrpyleakage_moment_pair_v1 kappa_absorption;
  /**
   * Stimulated relaxation opacities in cm^-1.
   * Use when `capture_relaxation_eligible` is true.
   */
  ghl_nrpyleakage_moment_pair_v1 kappa_relaxation;
} ghl_nrpyleakage_cc_rates_v1;

/**
 * @ingroup Neutrinos
 * @brief Equilibrium moments and scattering opacities for one physical species.
 */
typedef struct {
  /** Number density in cm^-3 and energy density in MeV cm^-3. */
  ghl_nrpyleakage_moment_pair_v1 equilibrium;
  /** Transport opacities proportional to E^2 in cm^-1. */
  ghl_nrpyleakage_moment_pair_v1 scatter_e2;
  /** Recoil-corrected free-nucleon opacities in cm^-1, zero without recoil. */
  ghl_nrpyleakage_moment_pair_v1 scatter_fixed;
  /**
   * Free-nucleon opacities in cm^-1. With weak magnetism and recoil these
   * are included in scatter_fixed. Otherwise they are included in scatter_e2.
   */
  ghl_nrpyleakage_moment_pair_v1 scatter_free;
  /** Elastic heavy-nucleus contribution already in scatter_e2, in cm^-1. */
  ghl_nrpyleakage_moment_pair_v1 scatter_heavy_nucleus;
  /** Elastic alpha-particle contribution already in scatter_e2, in cm^-1. */
  ghl_nrpyleakage_moment_pair_v1 scatter_alpha;
} ghl_nrpyleakage_species_rates_v1;

/**
 * @ingroup Neutrinos
 * @brief Local comoving material rates before optical-depth suppression.
 */
typedef struct {
  /** Species order is nue, anue, and one representative heavy-lepton species. */
  ghl_nrpyleakage_species_rates_v1 species[3];
  /**
   * Selected charged-current rates for the two electron flavors.
   * Includes nucleon decay and its inverse when enabled by config and medium.
   */
  ghl_nrpyleakage_cc_rates_v1 capture[2];
  /** Combined heavy-lepton thermal emissivities per physical species. */
  ghl_nrpyleakage_moment_pair_v1 heavy_thermal_emission;
  /**
   * False when the capture selections break spectral LTE balance.
   * Both capture relaxation slopes are then zero.
   */
  bool capture_relaxation_eligible;
  /** Requested charged-current channels, even when targets or rates vanish. */
  bool capture_selected[2];
  /** Whether recoil was applied to an active free-nucleon target. */
  bool scatter_recoil_applied;
} ghl_nrpyleakage_material_rates_v1;

/**
 * @ingroup Neutrinos
 * @brief Evaluate local comoving material coefficients at one EOS state.
 *
 * Electron-flavor LTE degeneracies are +/- (mu_e - muhat)/T and the
 * representative heavy flavor has zero degeneracy. All material calls use
 * the same LTE recoil domain for a given composition. The returned moments
 * are local rates and opacities before optical-depth suppression.
 *
 * NULL `config` selects the legacy interaction defaults. NULL `medium` supplies
 * no composition or per-state overrides. Disabled channels contribute zero.
 * Capture eligibility reports whether the material controls preserve
 * the spectral LTE assumptions of stimulated relaxation.
 * Stimulated slopes use the emissivity before final-neutrino blocking
 * divided by the corresponding LTE population and c. Ordinary absorption
 * and the inherited grey blocked emissivity are reported separately.
 *
 * Input and output storage must be disjoint. Both requested
 * outputs are initialized on success and unchanged on error. Positive
 * rates below the representable range may round to zero.
 * The v1 equilibrium convention and result layout are fixed. Build the library
 * and callers with compatible configuration, medium, and pair coefficient headers.
 *
 * @param[in] config Interaction selection, or NULL for leakage defaults.
 * @param[in] medium Composition and optional interaction controls, or NULL.
 * @param[in] eos Initialized tabulated equation of state.
 * @param[in] rho Rest-mass density in GRHayL geometric units.
 * @param[in] Ye Electron fraction.
 * @param[in] T Temperature in MeV.
 * @param[out] rates Material moments and opacities in the units specified
 *                    by `ghl_nrpyleakage_material_rates_v1`.
 * @param[out] pair Optional pair coefficients evaluated at the same LTE state.
 *                   Refresh it when the EOS, state, or selection changes.
 * @return `ghl_success` on success, or an error for invalid inputs,
 *         unavailable HDF5, an EOS failure, or an unrepresentable result.
 */
ghl_error_codes_t NRPyLeakage_compute_material_rates_v1(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      double rho,
      double Ye,
      double T,
      ghl_nrpyleakage_material_rates_v1 *restrict rates,
      ghl_nrpyleakage_pair_coefficients *restrict pair);

/**
 * @ingroup Neutrinos
 * @brief EOS composition at a single density, electron fraction and temperature.
 *
 * muhat and mu_e are the neutron-proton chemical potential difference and
 * electron chemical potential in MeV. X_n and X_p are free mass fractions.
 */
typedef struct {
  /** Neutron minus proton chemical potential in MeV. */
  double muhat;
  /** Electron chemical potential including rest mass in MeV. */
  double mu_e;
  /** Free neutron mass fraction. */
  double X_n;
  /** Free proton mass fraction. */
  double X_p;
} ghl_nrpyleakage_composition;

/**
 * @ingroup Neutrinos
 * @brief Evaluate local material rates from a supplied EOS composition.
 *
 * All prepared rate calls require an HDF5-enabled build. They skip the EOS
 * lookup and use the composition at the supplied rho, Ye and T. Selection,
 * units and error codes follow NRPyLeakage_compute_material_rates_v1().
 * Keep all inputs and outputs disjoint. On error all outputs are unchanged.
 *
 * @param[in] config Interaction selection, or NULL for leakage defaults.
 * @param[in] medium Composition and optional interaction controls, or NULL.
 * @param[in] composition Chemical potentials and free nucleon mass fractions.
 * @param[in] rho Rest-mass density in GRHayL geometric units.
 * @param[in] Ye Electron fraction.
 * @param[in] T Temperature in MeV.
 * @param[out] rates Material moments, emissivities and opacities.
 * @param[out] pair Optional pair coefficients at the same LTE state.
 * @return `ghl_success` on success, otherwise a material rate error.
 */
ghl_error_codes_t NRPyLeakage_compute_prepared_material_rates_v1(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_nrpyleakage_composition *restrict composition,
      double rho,
      double Ye,
      double T,
      ghl_nrpyleakage_material_rates_v1 *restrict rates,
      ghl_nrpyleakage_pair_coefficients *restrict pair);

/**
 * @ingroup Neutrinos
 * @brief Evaluate prepared material rates for stimulated relaxation.
 *
 * Inputs, units, HDF5 requirements and output guarantees follow
 * NRPyLeakage_compute_prepared_material_rates_v1().
 * When capture_relaxation_eligible is true, eta_blocked and kappa_absorption
 * may be omitted (zero). Use only eta_unblocked and kappa_relaxation for
 * capture in that case. Ineligible states return the full ordinary rates.
 * All other material and pair fields retain their usual meaning.
 */
ghl_error_codes_t NRPyLeakage_compute_prepared_relaxation_rates_v1(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_nrpyleakage_composition *restrict composition,
      double rho,
      double Ye,
      double T,
      ghl_nrpyleakage_material_rates_v1 *restrict rates,
      ghl_nrpyleakage_pair_coefficients *restrict pair);

/**
 * @ingroup Neutrinos
 * @brief Natural logarithms of electron-flavor LTE moments and plasmon rates.
 *
 * Equilibrium densities use cm^-3 and MeV cm^-3 in {nue, anue} order.
 * Plasmon emissivities use cm^-3 s^-1 and MeV cm^-3 s^-1.
 */
typedef struct {
  /** Logarithms of equilibrium densities in cm^-3 and MeV cm^-3 by species. */
  ghl_nrpyleakage_moment_pair_v1 equilibrium[2];
  /** Logarithms of plasmon emissivities in cm^-3 s^-1 and MeV cm^-3 s^-1. */
  ghl_nrpyleakage_moment_pair_v1 plasmon;
} ghl_nrpyleakage_log_lte;

/**
 * @ingroup Neutrinos
 * @brief Return prepared material rates and logarithms for dilute neutrinos.
 *
 * Supply a non-NULL logs output. Other arguments, units, HDF5 requirements
 * and output guarantees follow NRPyLeakage_compute_prepared_material_rates_v1().
 * A disabled plasmon channel has log emissivities of minus infinity.
 *
 * Electron-flavor equilibrium densities in rates and pair can round to zero
 * on success. Use logs for detailed balance in that case. Neither ordinary
 * pair-source routine accepts a zero equilibrium density required by an
 * active coefficient, even for radiation in vacuum.
 * @see NRPyLeakage_compute_pair_sources
 */
ghl_error_codes_t NRPyLeakage_compute_prepared_material_rates_log_lte(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_nrpyleakage_composition *restrict composition,
      double rho,
      double Ye,
      double T,
      ghl_nrpyleakage_material_rates_v1 *restrict rates,
      ghl_nrpyleakage_pair_coefficients *restrict pair,
      ghl_nrpyleakage_log_lte *restrict logs);

#ifdef __cplusplus
}
#endif

#endif // GHL_NRPYLEAKAGE_MATERIAL_H_
