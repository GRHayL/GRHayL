#ifndef NRPYLEAKAGE_H_
#define NRPYLEAKAGE_H_

#include <ghl_build_config.h>
#include "ghl_nrpyleakage_medium.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

/** Per-call legacy leakage interaction selection. Initialize with
 * NRPyLeakage_default_config() to retain all existing interactions; zero
 * initialization disables every interaction. No global state is modified.
 * The beta switches select capture and its inverse absorption. Decay and
 * coherent scattering additionally require their existing medium opt-ins.
 * Alpha scattering is disabled by default and requires both config and medium opt-ins.
 * These switches do not configure the separate M1 rate-provider kernels.
 */
typedef struct {
  bool beta_nue;
  bool beta_anue;
  bool pair_nue_anue;
  bool pair_nux_anux;
  bool plasmon_nue_anue;
  bool plasmon_nux_anux;
  bool brems_nui_anui;
  bool scatter_neutrons;
  bool scatter_protons;
  bool coherent_scattering;
  bool nucleon_decay;
  /** Opt-in coherent alpha-particle scattering; also requires medium support. */
  bool alpha_scattering;
  /** Opt in to direct neutral-current recoil on enabled free-nucleon targets.
   * Requires a recoil-enabled build. The optional medium veto still applies. */
  bool nc_recoil;
} ghl_nrpyleakage_config;

/** Process slots in the instantaneous electron-flavor pair model. */
typedef enum {
  ghl_nrpyleakage_pair_annihilation,
  ghl_nrpyleakage_pair_plasmon,
  ghl_nrpyleakage_pair_bremsstrahlung,
  ghl_nrpyleakage_pair_process_count
} ghl_nrpyleakage_pair_process;

/** Caller-owned material coefficients, with species order {nue, anue}.
 * eta_N[c] is the shared per-member number emissivity [cm^-3 s^-1];
 * eta_E[s][c] is the per-member energy emissivity [MeV cm^-3 s^-1].
 * n_eq[s] [cm^-3] and J_eq[s] [MeV cm^-3] are the declared comoving
 * targets, not a reconstruction of the actual radiation population.
 * Refresh this packet whenever its EOS/material, optical depths, interaction
 * selection or optional-medium inputs change. No cache is owned here.
 */
typedef struct {
  double eta_N[ghl_nrpyleakage_pair_process_count];
  double eta_E[2][ghl_nrpyleakage_pair_process_count];
  double n_eq[2], J_eq[2];
  ghl_nrpyleakage_pair_vacuum annihilation_vacuum;
  /** LTE widths for the inverse energy closure. */
  double annihilation_equilibrium_width[2];
  /** Unblocked inverse energy rate on the LTE spectrum over its anchor. */
  double annihilation_unblocked_energy_ratio[2];
  /** Positive fractional increase from the LTE anchor to unblocked inverse number loss.
   */
  double annihilation_number_unblocking_excess;
  /** Fourth root of the material coefficient bounding inverse number blocking,
   * in the same number and energy units as the radiation moments. An active
   * inverse number reaction with positive unblocking excess requires a positive
   * scale. */
  double annihilation_number_blocking_scale;
  ghl_pair_inverse_material inverse_annihilation;
} ghl_nrpyleakage_pair_coefficients;

/** Actual supplied comoving moments in {nue, anue} order.
 * n is a number density [cm^-3], J an energy density [MeV cm^-3].
 * These are neither Eulerian conserved variables nor mean energies.
 */
typedef struct {
  double n[2], J[2];
  /** Optional dimensionless comoving widths n*M2/J^2 (zero means absent).
   * M2 is the second energy moment of the number spectrum. Widths set the
   * inverse energy weighting. Two narrow occupied spectra also constrain
   * final charged-lepton blocking in degenerate matter. */
  double spectral_width[2];
  /** Optional upper bound on the dimensionless occupation over the spectrum of
   * each leg. Values in (0,1] bound forward vacancy and inverse number
   * suppression. Zero means unavailable. Actual vacuum is determined from n and J. */
  double max_occupation[2];
} ghl_nrpyleakage_pair_radiation;

/** Instantaneous pair-only radiation sources; no lapse/volume/dt factors.
 * number_source [cm^-3 s^-1] is the SAME signed reaction for both members,
 * so the pair channel has zero electron-lepton and matter-Ye source.
 * energy_source[s] [MeV cm^-3 s^-1] is signed emission minus absorption;
 * extinction[s] [s^-1] is the nonnegative partner-dependent energy loss.
 * These sources include forward emission already present in leakage cooling:
 * do not add them wholesale to the historical matter R/Q outputs. A host
 * must define a consistent replacement and opposite matter exchange.
 */
typedef struct {
  double number_source;
  double energy_source[2], extinction[2];
} ghl_nrpyleakage_pair_sources;

/** Return the legacy-enabled selection with alpha scattering and NC recoil
 * disabled. Optional physics is subject to its medium and build requirements. */
static inline ghl_nrpyleakage_config NRPyLeakage_default_config(void) {
  const ghl_nrpyleakage_config config = { .beta_nue = true,
                                          .beta_anue = true,
                                          .pair_nue_anue = true,
                                          .pair_nux_anux = true,
                                          .plasmon_nue_anue = true,
                                          .plasmon_nux_anux = true,
                                          .brems_nui_anui = true,
                                          .scatter_neutrons = true,
                                          .scatter_protons = true,
                                          .coherent_scattering = true,
                                          .nucleon_decay = true };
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
 * `ghl_error_used_disabled_hdf5`, EOS errors, Fermi-integral errors,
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

/** Explicit medium variant; NULL or all optional flags false preserves the original
 * behavior. Enabled inputs must match the EOS state and total chemical-potential
 * convention. Missing/invalid medium inputs return before publishing outputs. */
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities_with_medium(
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa);

/** Explicit medium variant; NULL or all optional flags false preserves the original
 * behavior. Enabled inputs must match the EOS state and total chemical-potential
 * convention. Missing/invalid medium inputs return before publishing outputs. */
ghl_error_codes_t NRPyLeakage_compute_neutrino_luminosities_with_medium(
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

/** Explicit medium variant; NULL or all optional flags false preserves the original
 * behavior. Enabled inputs must match the EOS state and total chemical-potential
 * convention. Missing/invalid medium inputs return before publishing outputs. */
ghl_error_codes_t
NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_medium(
      const ghl_nrpyleakage_medium *restrict medium,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      const ghl_neutrino_optical_depths *restrict tau,
      ghl_neutrino_opacities *restrict kappa,
      double *restrict R_source,
      double *restrict Q_source);

/** Configurable variants of the corresponding legacy routines.
 * NULL config selects the legacy-enabled default with alpha scattering and NC recoil
 * off; NULL medium selects legacy physics. Use the same config and medium for opacity,
 * source, luminosity and optical- depth preparation. Recompute optical depths after
 * changing interactions. Disabled contributions are exactly zero before diffusion
 * suppression. Existing HDF5/EOS errors and output-on-error contracts still apply,
 * including when all interactions are disabled. Shared thermodynamic work may still run.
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

/** Combined leakage call with selected pair coefficients from the SAME EOS
 * and emissivity evaluation. Inputs/legacy outputs follow the configurable
 * call above; coefficients use the units documented on their struct. NULL
 * config/medium have their usual meanings. Every output is required and all
 * remain unchanged on any error, including final leakage sanitization.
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

/** Evaluate electron-flavor pair sources and extinction. Electron-positron
 * annihilation uses both species' comoving number and energy moments, with
 * forward blocking constrained by any supplied per-species occupation bound.
 * Both equilibrium moments must be positive for active annihilation.
 * An actual vacuum has n = J = 0. A vacant partner gives zero extinction.
 * At self vacuum the extinction limit uses the LTE mean energy.
 * Plasmon decay and bremsstrahlung use partner number density.
 *
 * transport_opacities copies base_opacities and adds the inverse pair
 * extinction to the electron energy slots [1] in inverse GRHayL length units.
 * The base must exclude this pair extinction. All pointers are required and
 * restrict operands must be disjoint. On invalid input or an unrepresentable
 * output the routine returns an error and preserves both outputs. The host
 * owns positivity over a timestep and matter exchange. */
ghl_error_codes_t NRPyLeakage_compute_pair_sources(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const ghl_neutrino_opacities *restrict base_opacities,
      ghl_nrpyleakage_pair_sources *restrict sources,
      ghl_neutrino_opacities *restrict transport_opacities);

/** Fractional vacuum nu_e energy shift relative to the shared mean.
 * Both charged-lepton reaction means must use the same energy units. */
double NRPyLeakage_pair_vacuum_energy_asymmetry(double mean_e_minus, double mean_e_plus);

/** Forward factors relative to the existing LTE anchor.
 * The vacuum limit is unblocked, and each occupied member retains its own
 * vacancy correction. Output order is shared number, nu_e energy, anti-nu_e energy. */
void NRPyLeakage_pair_vacuum_forward_ratios(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double number_ratios[2],
      double forward[3]);

/** Width factor with a continuous approach to the weak-blocking limit as
 * the sum of the incident mean energies grows above the LTE sum. A zero
 * unblocked ratio selects the width-only factor. Inputs use one unit system. */
double NRPyLeakage_pair_inverse_width_factor(
      double width,
      double lte_width,
      double unblocked_ratio,
      double lte_mean_sum,
      double actual_mean_sum);

/** Equivalent spelling of NRPyLeakage_compute_pair_sources(). */
ghl_error_codes_t NRPyLeakage_compute_energy_weighted_pair_sources(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const ghl_neutrino_opacities *restrict base_opacities,
      ghl_nrpyleakage_pair_sources *restrict sources,
      ghl_neutrino_opacities *restrict transport_opacities);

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

/**
 * Classify a double as NaN without floating-point comparison semantics.
 *
 * Fast-math permits compilers to assume that floating-point values are never
 * NaNs. On IEEE binary64 targets, inspect the object representation instead;
 * memcpy preserves strict aliasing and optimizes to an integer move. Other
 * floating-point representations retain the standard C classifier.
 */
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

static inline int robust_isnan(const double x) {
#if GHL_NRPYLEAKAGE_HAVE_UINT64_BITS && FLT_RADIX == 2 && DBL_MANT_DIG == 53 \
      && DBL_MIN_EXP == -1021 && DBL_MAX_EXP == 1024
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
 * @see robust_isnan() for the fast-math and representation contract.
 */
static inline int robust_isfinite(const double x) {
#if GHL_NRPYLEAKAGE_HAVE_UINT64_BITS && FLT_RADIX == 2 && DBL_MANT_DIG == 53 \
      && DBL_MIN_EXP == -1021 && DBL_MAX_EXP == 1024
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

#undef GHL_NRPYLEAKAGE_HAVE_UINT64_BITS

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
