#ifndef NRPYLEAKAGE_H_
#define NRPYLEAKAGE_H_

#include "ghl_build_config.h"
#include "ghl_nrpyleakage_medium.h"
#include "ghl_radiation.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

/**
 * @ingroup Neutrinos
 * @brief Select leakage interactions for one call.
 *
 * NRPyLeakage_default_config() selects the legacy reactions. Zero initialization
 * disables every channel.
 * The beta switches select capture and its inverse absorption.
 * Heavy-nucleus scattering, alpha scattering and nucleon decay each require
 * the corresponding switches in both the configuration and the medium.
 */
typedef struct ghl_nrpyleakage_config {
  /** Enable electron capture and inverse electron-neutrino absorption. */
  bool beta_nue;
  /** Enable positron capture and inverse electron-antineutrino absorption. */
  bool beta_anue;
  /** Enable electron-positron annihilation into electron-flavor pairs. */
  bool pair_nue_anue;
  /** Enable electron-positron annihilation into heavy-lepton pairs. */
  bool pair_nux_anux;
  /** Enable plasmon decay into electron-flavor pairs. */
  bool plasmon_nue_anue;
  /** Enable plasmon decay into heavy-lepton pairs. */
  bool plasmon_nux_anux;
  /** Enable bremsstrahlung for all flavors, overriding both flavor switches. */
  bool brems_nui_anui;
  /** Enable scattering on free neutrons. */
  bool scatter_neutrons;
  /** Enable scattering on free protons. */
  bool scatter_protons;
  /** Enable heavy-nucleus scattering when the medium also selects it. */
  bool coherent_scattering;
  /** Enable coherent alpha scattering when the medium also selects it. */
  bool alpha_scattering;
  /**
   * Apply neutral-current recoil to the selected free nucleons. This requires
   * a recoil-enabled build. A non-NULL medium can set `disable_nc_recoil`
   * to suppress the correction.
   */
  bool nc_recoil;
  /** Enable electron-flavor bremsstrahlung when brems_nui_anui is false. */
  bool brems_nue_anue;
  /** Enable heavy-lepton bremsstrahlung when brems_nui_anui is false. */
  bool brems_nux_anux;
  /** Enable nucleon decay and inverse decay when `medium->use_decay` is true. */
  bool nucleon_decay;
} ghl_nrpyleakage_config;

/**
 * @ingroup Neutrinos
 * @brief Process indices for electron-flavor pair emission and absorption.
 */
typedef enum {
  ghl_nrpyleakage_pair_annihilation,
  ghl_nrpyleakage_pair_plasmon,
  ghl_nrpyleakage_pair_bremsstrahlung,
  ghl_nrpyleakage_pair_process_count
} ghl_nrpyleakage_pair_process_t;

/**
 * @ingroup Neutrinos
 * @brief Comoving pair coefficients in species order `{nue, anue}`.
 *
 * `eta_N[c]` is the shared number emissivity per member [cm^-3 s^-1].
 * `eta_E[s][c]` is the energy emissivity per member [MeV cm^-3 s^-1].
 * `n_eq[s]` [cm^-3] and `J_eq[s]` [MeV cm^-3] are the comoving equilibrium
 * moments for the pair model. Refresh the coefficients when the EOS,
 * fluid state, optical depths, interaction selection, or medium inputs change.
 */
typedef struct ghl_nrpyleakage_pair_coefficients {
  /** Number emissivity per pair member and process in cm^-3 s^-1. */
  double eta_N[ghl_nrpyleakage_pair_process_count];
  /** Energy emissivity per species and process in MeV cm^-3 s^-1. */
  double eta_E[2][ghl_nrpyleakage_pair_process_count];
  /** Equilibrium number density of each species in cm^-3. */
  double n_eq[2];
  /** Equilibrium energy density of each species in MeV cm^-3. */
  double J_eq[2];
  /** Vacancy and energy-splitting corrections for annihilation. */
  ghl_nrpyleakage_pair_vacuum annihilation_vacuum;
  /** Bitwise combination of ghl_pair_inverse_option_t for electron-flavor losses. */
  unsigned int pair_inverse;
  /**
   * Use logarithmic annihilation emissivities. Leave this flag false when
   * supplying `eta_N` and `eta_E` without their logarithms.
   *
   * Store natural logarithms of the forward number emissivity and the mean
   * energy emissivity per member in the same cgs units as `eta_N` and `eta_E`.
   * The vacancy factors use `log_annihilation_odds` in `{nue, anue}` order.
   * With the vacancy correction disabled, store the blocked rates and set
   * both log odds to `-INFINITY`. The rounded blocked rates remain in
   * `eta_N` and `eta_E`. The energy asymmetry remains in `annihilation_vacuum`.
   */
  bool has_log_annihilation;
  /** Natural log of the forward number emissivity in cm^-3 s^-1. */
  double log_annihilation_number;
  /** Natural log of the mean energy emissivity per member in MeV cm^-3 s^-1. */
  double log_annihilation_energy;
  /** Natural log of each species' equilibrium occupation odds. */
  double log_annihilation_odds[2];
} ghl_nrpyleakage_pair_coefficients;

/**
 * @ingroup Neutrinos
 * @brief Comoving radiation moments in species order `{nue, anue}`.
 *
 * `n` is a number density [cm^-3] and `J` is an energy density [MeV cm^-3].
 */
typedef struct ghl_nrpyleakage_pair_radiation {
  /** Comoving number density per species in cm^-3. */
  double n[2];
  /** Comoving energy density per species in MeV cm^-3. */
  double J[2];
  /**
   * Upper bound on the occupation over each species' spectrum.
   *
   * Values in (0, 1] bound the forward vacancy correction. Use zero if
   * no bound is available. The vacuum condition uses `n` and `J`.
   */
  double max_occupation[2];
} ghl_nrpyleakage_pair_radiation;

/**
 * @ingroup Neutrinos
 * @brief Comoving pair sources before lapse, volume, or timestep factors.
 *
 * Both members share the signed `number_source` [cm^-3 s^-1].
 * The resulting electron lepton-number source is zero.
 * `energy_source[s]` [MeV cm^-3 s^-1] is signed emission minus absorption.
 * `extinction[s]` [s^-1] is the partner-dependent coefficient for inverse
 * plasmon decay and bremsstrahlung.
 * When coupling to matter, count forward emission once and apply the
 * opposite energy exchange to the fluid.
 */
typedef struct ghl_nrpyleakage_pair_sources {
  /** Net number source per member in cm^-3 s^-1 or the requested units. */
  double number_source;
  /** Net energy source per species in MeV cm^-3 s^-1. */
  double energy_source[2];
  /** Inverse pair reaction rate coefficient per species in s^-1. */
  double extinction[2];
} ghl_nrpyleakage_pair_sources;

/**
 * @ingroup Neutrinos
 * @brief Return the legacy interaction selection.
 *
 * The returned configuration disables alpha scattering and neutral-current recoil.
 */
static inline ghl_nrpyleakage_config NRPyLeakage_default_config(void) {
  ghl_nrpyleakage_config config;
  memset(&config, 0, sizeof(config));
  config.beta_nue = true;
  config.beta_anue = true;
  config.pair_nue_anue = true;
  config.pair_nux_anux = true;
  config.plasmon_nue_anue = true;
  config.plasmon_nux_anux = true;
  config.brems_nui_anui = true;
  config.scatter_neutrons = true;
  config.scatter_protons = true;
  config.coherent_scattering = true;
  config.nucleon_decay = true;
  return config;
}

// Historical emission constants; runtime selection uses ghl_nrpyleakage_config.
// "Primary" parameters
#define NRPyLeakage_enable_beta_nue         (1)
#define NRPyLeakage_enable_beta_anue        (1)
#define NRPyLeakage_enable_pair_nue_anue    (1)
#define NRPyLeakage_enable_pair_nux_anux    (1)
#define NRPyLeakage_enable_plasmon_nue_anue (1)
#define NRPyLeakage_enable_plasmon_nux_anux (1)
#define NRPyLeakage_enable_brems_nui_anui   (1)
#define NRPyLeakage_Q_npmass                (1.2935)
#define NRPyLeakage_gamma_0                 (5.565e-2)
#define NRPyLeakage_sigma_0                 (1.76e-44)
#define NRPyLeakage_alpha                   (1.25)
#define NRPyLeakage_C_A                     (0.5)
#define NRPyLeakage_sinthw2                 (0.23)
#define NRPyLeakage_Brems_C1                (2.9988e7)
#define NRPyLeakage_Brems_C2                (6.5428e7)
#define NRPyLeakage_Brems_zeta              (0.5)
#define NRPyLeakage_eta_nue_0               (0.0)
#define NRPyLeakage_eta_anue_0              (0.0)
#define NRPyLeakage_c_light                 (2.997924580000000e+10)
#define NRPyLeakage_N_A                     (6.022140760000000e+23)
#define NRPyLeakage_alpha_fs                (7.297352569300000e-03)
#define NRPyLeakage_MeV_to_erg              (1.602176634e-6)
#define NRPyLeakage_amu                     (1.660539066600000e-24)
#define NRPyLeakage_hc3                     (1.905895198207216e-30)
#define NRPyLeakage_m_e_c2                  (5.109989499961642e-01)
#define NRPyLeakage_units_geom_to_cgs_D     (6.175828479261933e+17)
#define NRPyLeakage_units_cgs_to_geom_D     (1.619215953548485e-18)
#define NRPyLeakage_units_cgs_to_geom_R     (7.975433521479384e-24)
#define NRPyLeakage_units_cgs_to_geom_Q     (1.421750164721599e-50)
#define NRPyLeakage_units_geom_to_cgs_M     (1.988409870698051e+33)
#define NRPyLeakage_units_geom_to_cgs_L     (1.476625038050125e+05)
#define NRPyLeakage_units_geom_to_cgs_T     (4.925490947641267e-06)
#define NRPyLeakage_units_cgs_to_geom_M     (5.029144215870041e-34)
#define NRPyLeakage_units_cgs_to_geom_L     (6.772199944005382e-06)
#define NRPyLeakage_units_cgs_to_geom_T     (2.030254467280836e+05)
#define NRPyLeakage_ZL_Q_npmass             (1.293333)
#define NRPyLeakage_ZL_alpha                (1.23)
#define NRPyLeakage_ZL_N_A                  (6.0221367e+23)
#define NRPyLeakage_ZL_alpha_fs             (7.297352520505561e-03)
#define NRPyLeakage_ZL_amu                  (1.674927211e-24)
#define NRPyLeakage_ZL_hc3                  (1.905893979207552e-30)
#define NRPyLeakage_ZL_m_e_c2               (5.1099891e-01)
// "Derived" parameters
#define NRPyLeakage_C_V                     (NRPyLeakage_C_A + 2 * NRPyLeakage_sinthw2)
#define NRPyLeakage_beta                     \
  (NRPyLeakage_c_light * NRPyLeakage_sigma_0 \
   / ((NRPyLeakage_m_e_c2) * (NRPyLeakage_m_e_c2)))
#define NRPyLeakage_C1pC2_nue_anue                                               \
  (((-NRPyLeakage_C_A + NRPyLeakage_C_V) * (-NRPyLeakage_C_A + NRPyLeakage_C_V)) \
   + ((NRPyLeakage_C_A + NRPyLeakage_C_V) * (NRPyLeakage_C_A + NRPyLeakage_C_V)))
#define NRPyLeakage_C1pC2_nux_anux                                               \
  (((-NRPyLeakage_C_A + NRPyLeakage_C_V) * (-NRPyLeakage_C_A + NRPyLeakage_C_V)) \
   + ((NRPyLeakage_C_A + NRPyLeakage_C_V - 2)                                    \
      * (NRPyLeakage_C_A + NRPyLeakage_C_V - 2)))

#ifdef __cplusplus
extern "C" {
#endif

// Function prototypes
ghl_error_codes_t NRPyLeakage_Fermi_Dirac_integrals(
      const int k,
      const double z,
      double *restrict Fermi_Dirac_integral);

/**
 * Compute neutrino opacities.
 *
 * `rho` is in GRHayL geometric density units, `T` and EOS chemical potentials
 * are in MeV, and `tau` is dimensionless. `kappa` is returned in inverse
 * GRHayL length units. `ghl_success` means no public output required final
 * sanitization; internal expression guards can still apply.
 * `ghl_error_used_disabled_hdf5`, EOS errors,
 * and `ghl_error_nrpyleakage_blocking` return before modifying `kappa`.
 * At an exactly-one-zero normalized free-nucleon endpoint, the routine uses
 * the analytic zero limit of this closure's charged-current products while
 * retaining the occupied-species scattering and other channels.
 * `ghl_error_nrpyleakage_nonfinite_output` replaces each nonfinite
 * opacity moment with the finite opacity floor; finite sibling moments remain
 * unchanged. Fallback values are not certified physically valid.
 */
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa);

/**
 * Compute neutrino luminosities.
 *
 * Density and temperature use the units described for
 * NRPyLeakage_compute_neutrino_opacities(). `tau` is dimensionless. Each
 * returned luminosity is a geometrized energy-emission rate multiplied by
 * `W*alpha^2*sqrt(det(gamma_ij))`. `ghl_success` means no public output
 * required final sanitization; internal expression guards can still apply.
 * `ghl_error_used_disabled_hdf5`, EOS errors,
 * Fermi-integral errors, and `ghl_error_nrpyleakage_blocking` return before
 * modifying `lum`. At an exactly-one-zero normalized free-nucleon endpoint,
 * the routine uses the analytic zero limit of this closure's charged-current
 * products while retaining the other emission channels.
 * `ghl_error_nrpyleakage_nonfinite_output` sets each
 * nonfinite luminosity to zero; finite sibling luminosities remain unchanged.
 * Fallback values are not certified physically valid.
 */
ghl_error_codes_t NRPyLeakage_compute_neutrino_luminosities(
      const ghl_eos_parameters *restrict eos,
      const double alpha,
      const double gammaxx,
      const double gammaxy,
      const double gammaxz,
      const double gammayy,
      const double gammayz,
      const double gammazz,
      const double rho,
      const double Y_e,
      const double T,
      const double W,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_luminosities *restrict lum);

/**
 * Compute neutrino opacities and GRMHD source terms.
 *
 * Density, temperature, opacity, and optical-depth units match
 * NRPyLeakage_compute_neutrino_opacities(). `R_source` and `Q_source` are
 * signed scalar matter rates per fluid-frame proper volume and proper time,
 * in the geometric units defined by `NRPyLeakage_units_*`:
 * - `R_source` is the atomic mass unit times the effective electron
 *   antineutrino-minus-neutrino number rate. It sources `rho_b*Y_e` under the
 *   baryon-density convention `rho_b = m_u*n_b`; positive values raise `Y_e`.
 *   The baryon-mass factor is already included. A different EOS baryon-mass
 *   convention requires a consistent adaptation.
 * - `Q_source` is minus the total effective energy-emission rate: positive
 *   emission gives a negative `Q_source`. The factor four for the four
 *   assumed-equal heavy-lepton species is already included.
 *
 * Neither scalar includes lapse, metric determinant, Lorentz factor,
 * velocity, or timestep factors. For the isotropic fluid-frame closure
 * `G^mu = Q_source*u^mu`, add these leakage terms to the already densitized
 * Valencia conservative RHS, where `D = rho_b*W`:
 * - `sqrt(gamma)*D`: zero;
 * - `sqrt(gamma)*tau`: `alpha*sqrt(gamma)*W*Q_source`;
 * - `sqrt(gamma)*S_j`: `alpha*sqrt(gamma)*u_j*Q_source`;
 * - `sqrt(gamma)*D*Y_e`: `alpha*sqrt(gamma)*R_source`.
 *
 * Here `gamma = det(gamma_ij)`, `alpha` is the lapse, `beta^i` is the shift,
 * `W = alpha*u^0`, `u_j = W*v_j`, and `v_j` is the covariant Eulerian
 * Valencia velocity. GRHayL's `prims.vU[i] = u^i/u^0` is the transport
 * velocity: the Eulerian velocity is `(prims.vU[i] + beta^i)/alpha`.
 * Add the signed `Q_source` as written; do not apply another cooling minus
 * sign, baryon-mass factor, heavy-species factor, or composition `W` factor.
 * This closure supplies no independent absorption-heating or neutrino
 * momentum-deposition model.
 *
 * `ghl_success` means no public output
 * required final sanitization; internal expression guards can still apply.
 * `ghl_error_used_disabled_hdf5`, EOS errors,
 * Fermi-integral errors, and `ghl_error_nrpyleakage_blocking` return before
 * modifying any output. At an exactly-one-zero normalized free-nucleon
 * endpoint, the routine uses the analytic zero limit of this closure's
 * charged-current products while retaining occupied-species scattering and
 * the other emission channels. `ghl_error_nrpyleakage_nonfinite_output`
 * replaces each nonfinite opacity with the finite opacity floor and each
 * nonfinite source with zero; finite sibling outputs remain unchanged.
 * Fallback values are not certified physically valid.
 */
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms(
      const ghl_eos_parameters *restrict eos,
      const double rho_b,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source);

/**
 * @ingroup Neutrinos
 * @brief Compute neutrino opacities for the selected interactions.
 *
 * A NULL `config` selects the legacy defaults, which disable alpha scattering
 * and neutral-current recoil. A NULL `medium` supplies no nuclear composition
 * or per-state overrides. An explicit `config` can enable free-nucleon recoil
 * with a NULL `medium`.
 * Use the same config and medium for opacity, source, luminosity and optical depth.
 * Recompute optical depths after changing interactions.
 * Disabled channels contribute zero before diffusion suppression. The calls
 * still validate the EOS and can evaluate shared thermodynamic quantities
 * when every channel is disabled. A missing tabulated EOS or chemistry
 * callback returns `ghl_error_invalid_eos_type` before any output is written.
 * The calls retain the legacy output behavior on numerical failures.
 */
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities_with_config(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa);

/**
 * @ingroup Neutrinos
 * @brief Compute neutrino luminosities for the selected interactions.
 * @see NRPyLeakage_compute_neutrino_opacities_with_config()
 */
ghl_error_codes_t NRPyLeakage_compute_neutrino_luminosities_with_config(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double alpha,
      const double gammaxx,
      const double gammaxy,
      const double gammaxz,
      const double gammayy,
      const double gammayz,
      const double gammazz,
      const double rho,
      const double Y_e,
      const double T,
      const double W,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_luminosities *restrict lum);

/**
 * @ingroup Neutrinos
 * @brief Compute leakage opacities and matter sources for the selected interactions.
 * @see NRPyLeakage_compute_neutrino_opacities_with_config()
 */
ghl_error_codes_t
NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source);

/**
 * @ingroup Neutrinos
 * @brief Compute leakage sources and pair coefficients from one EOS lookup.
 *
 * The leakage inputs and outputs follow the configurable call above.
 * All six optical depths must be finite and nonnegative. Invalid depths
 * return `ghl_error_nrpyleakage_pair_invalid`.
 * Every output is required and remains unchanged on error, including when
 * the configurable call would replace nonfinite sources or opacities.
 * Coefficients retain leakage's optical-depth-dependent anchor convention.
 * No inverse reaction is applied to the returned legacy cooling or opacity.
 * Use NRPyLeakage_compute_pair_sources() with supplied radiation moments.
 */
ghl_error_codes_t
NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_pair_coefficients(
      const ghl_nrpyleakage_config *restrict config,
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source,
      ghl_nrpyleakage_pair_coefficients *restrict coefficients);

/**
 * @ingroup Neutrinos
 * @brief Evaluate electron-flavor pair sources and extinction.
 *
 * Electron-positron annihilation uses the comoving number and energy moments
 * of both species, with forward blocking limited by any supplied occupation bound.
 * An active number emissivity requires both n_eq values to be positive.
 * An active energy emissivity for species s requires positive J_eq[s] and
 * n_eq[1-s]. Active annihilation requires both moments for both species.
 * These conditions also apply in vacuum and to coefficients from
 * NRPyLeakage_compute_prepared_material_rates_log_lte().
 * An actual vacuum has n = J = 0. A vacant partner gives zero extinction.
 * Only inverse plasmon decay and bremsstrahlung contribute energy extinction.
 * They use the partner number density. pair_inverse controls those two losses
 * independently. Electron-positron annihilation contributes only forward emission.
 *
 * transport_opacities copies base_opacities and adds the inverse pair
 * extinction to the electron energy slots [1] in inverse GRHayL length units.
 * The base must exclude this pair extinction. All pointers are required and
 * restrict operands must be disjoint. On invalid input or an unrepresentable
 * output the routine returns an error and preserves both outputs. The caller
 * must preserve positivity and apply the opposite energy exchange to matter.
 */
ghl_error_codes_t NRPyLeakage_compute_pair_sources(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const ghl_neutrino_opacities *restrict base_opacities,
      ghl_nrpyleakage_pair_sources *restrict sources,
      ghl_neutrino_opacities *restrict transport_opacities);

/**
 * @ingroup Neutrinos
 * @brief Evaluate pair sources with the number result in caller-selected units.
 *
 * number_scale is a finite, positive multiplier (output units per cgs rate).
 * A value of one selects the cgs convention. The number conversion can
 * preserve rates below cgs binary64 range. Energy, extinction, and opacity
 * use the same units as NRPyLeakage_compute_pair_sources(). The same
 * equilibrium density requirements apply. Both outputs are
 * unchanged on error.
 */
ghl_error_codes_t NRPyLeakage_compute_pair_sources_with_number_scale(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const ghl_neutrino_opacities *restrict base_opacities,
      double number_scale,
      ghl_nrpyleakage_pair_sources *restrict sources,
      ghl_neutrino_opacities *restrict transport_opacities);

/**
 * @ingroup Neutrinos
 * @brief Compute the fractional vacuum nu_e energy shift from the shared mean.
 *
 * Both charged-lepton reaction means must use the same energy units.
 */
double NRPyLeakage_pair_vacuum_energy_asymmetry(
      const double mean_e_minus,
      const double mean_e_plus);

/**
 * @ingroup Neutrinos
 * @brief Compute forward pair factors relative to the LTE rates.
 *
 * The vacuum limit is unblocked, and each occupied member retains its own
 * vacancy correction. Output order is shared number, nu_e energy, anti-nu_e energy.
 */
void NRPyLeakage_pair_vacuum_forward_ratios(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double number_ratios[2],
      double forward[3]);

/**
 * Update one optical-depth cell from six ordered neighbors.
 *
 * `dxx` stores `{dx, dy, dz}`. Each metric stencil stores
 * `{minus-neighbor, center, plus-neighbor}`. Neighbor parameters are ordered
 * minus, then plus, for the x, y, and z axes; each opacity must remain paired
 * with the optical depth from the same neighbor.
 */
void NRPyLeakage_optical_depths_PathOfLeastResistance(
      const double *restrict dxx,
      const double *restrict stencil_gxx,
      const double *restrict stencil_gyy,
      const double *restrict stencil_gzz,
      const ghl_neutrino_opacities *restrict kappa_im1_j_k,
      const ghl_neutrino_opacities *restrict kappa_ip1_j_k,
      const ghl_neutrino_opacities *restrict kappa_i_jm1_k,
      const ghl_neutrino_opacities *restrict kappa_i_jp1_k,
      const ghl_neutrino_opacities *restrict kappa_i_j_km1,
      const ghl_neutrino_opacities *restrict kappa_i_j_kp1,
      const ghl_neutrino_opacities *restrict tau_im1_j_k,
      const ghl_neutrino_opacities *restrict tau_ip1_j_k,
      const ghl_neutrino_opacities *restrict tau_i_jm1_k,
      const ghl_neutrino_opacities *restrict tau_i_jp1_k,
      const ghl_neutrino_opacities *restrict tau_i_j_km1,
      const ghl_neutrino_opacities *restrict tau_i_j_kp1,
      const ghl_neutrino_opacities *restrict kappa_i_j_k,
      ghl_neutrino_optical_depths *restrict tau_i_j_k);

/* Test-only selector for direct coverage of the portable fallback. */
#if !defined(GHL_NRPYLEAKAGE_FORCE_PORTABLE_CLASSIFIERS) && defined(UINT64_MAX) \
      && defined(UINT64_C)
#if UINT64_MAX == UINT64_C(0xffffffffffffffff)
#define GHL_NRPYLEAKAGE_HAVE_UINT64_BITS 1
#endif
#endif
#ifndef GHL_NRPYLEAKAGE_HAVE_UINT64_BITS
#define GHL_NRPYLEAKAGE_HAVE_UINT64_BITS 0
#endif

#if GHL_NRPYLEAKAGE_HAVE_UINT64_BITS && FLT_RADIX == 2 && DBL_MANT_DIG == 53 \
      && DBL_MIN_EXP == -1021 && DBL_MAX_EXP == 1024
#define GHL_NRPYLEAKAGE_BINARY64 1
#else
#define GHL_NRPYLEAKAGE_BINARY64 0
#endif
#undef GHL_NRPYLEAKAGE_HAVE_UINT64_BITS

/**
 * Classify a double as NaN without floating-point comparison semantics.
 *
 * Fast-math permits compilers to assume that floating-point values are never
 * NaNs. On IEEE binary64 targets, inspect the object representation instead;
 * memcpy preserves strict aliasing and optimizes to an integer move. Other
 * floating-point representations retain the standard C classifier.
 */
static inline int robust_isnan(const double x) {
#if GHL_NRPYLEAKAGE_BINARY64
  typedef char
        ghl_nrpyleakage_binary64_size_check[sizeof(double) == sizeof(uint64_t) ? 1 : -1];
  (void)sizeof(ghl_nrpyleakage_binary64_size_check);
  uint64_t bits;
  memcpy(&bits, &x, sizeof(bits));
  bits &= UINT64_C(0x7fffffffffffffff);
  return bits > UINT64_C(0x7ff0000000000000);
#else
  return isnan(x) != 0;
#endif
}

/**
 * Classify a double as finite without floating-point comparison semantics.
 *
 * @see robust_isnan() for the IEEE binary64 assumptions under fast-math.
 */
static inline int robust_isfinite(const double x) {
#if GHL_NRPYLEAKAGE_BINARY64
  typedef char
        ghl_nrpyleakage_binary64_size_check[sizeof(double) == sizeof(uint64_t) ? 1 : -1];
  (void)sizeof(ghl_nrpyleakage_binary64_size_check);
  uint64_t bits;
  memcpy(&bits, &x, sizeof(bits));
  bits &= UINT64_C(0x7fffffffffffffff);
  return bits < UINT64_C(0x7ff0000000000000);
#else
  return isfinite(x) != 0;
#endif
}

// Helper macro for Fermi-Dirac integrals
#define NRPYLEAKAGE_FD_OR_RETURN(out, k, z)                                \
  do {                                                                     \
    ghl_error_codes_t err = NRPyLeakage_Fermi_Dirac_integrals(k, z, &out); \
    if(err != ghl_success) {                                               \
      return err;                                                          \
    }                                                                      \
  } while(0)

#ifdef __cplusplus
} // extern "C"
#endif

#endif // NRPYLEAKAGE_H_
