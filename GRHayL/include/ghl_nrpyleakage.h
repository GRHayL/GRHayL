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
} ghl_nrpyleakage_config;

/** Return the all-enabled interaction selection. Optional physics remains
 * subject to the existing medium flags and build-time model choices. */
static inline ghl_nrpyleakage_config NRPyLeakage_default_config(void) {
  const ghl_nrpyleakage_config config = {
    true, true, true, true, true, true, true, true, true, true, true
  };
  return config;
}

// Historical emission constants; runtime selection uses ghl_nrpyleakage_config.
// "Primary" parameters
#define NRPyLeakage_enable_beta_nue (1)
#define NRPyLeakage_enable_beta_anue (1)
#define NRPyLeakage_enable_pair_nue_anue (1)
#define NRPyLeakage_enable_pair_nux_anux (1)
#define NRPyLeakage_enable_plasmon_nue_anue (1)
#define NRPyLeakage_enable_plasmon_nux_anux (1)
#define NRPyLeakage_enable_brems_nui_anui (1)
#define NRPyLeakage_Q_npmass (1.2935)
#define NRPyLeakage_gamma_0 (5.565e-2)
#define NRPyLeakage_sigma_0 (1.76e-44)
#define NRPyLeakage_alpha (1.25)
#define NRPyLeakage_C_A (0.5)
#define NRPyLeakage_sinthw2 (0.23)
#define NRPyLeakage_Brems_C1 (2.9988e7)
#define NRPyLeakage_Brems_C2 (6.5428e7)
#define NRPyLeakage_Brems_zeta (0.5)
#define NRPyLeakage_eta_nue_0 (0.0)
#define NRPyLeakage_eta_anue_0 (0.0)
#define NRPyLeakage_c_light (2.997924580000000e+10)
#define NRPyLeakage_N_A (6.022140760000000e+23)
#define NRPyLeakage_alpha_fs (7.297352569300000e-03)
#define NRPyLeakage_amu (1.660539066600000e-24)
#define NRPyLeakage_hc3 (1.905895198207216e-30)
#define NRPyLeakage_m_e_c2 (5.109989499961642e-01)
#define NRPyLeakage_units_geom_to_cgs_D (6.175828479261933e+17)
#define NRPyLeakage_units_cgs_to_geom_D (1.619215953548485e-18)
#define NRPyLeakage_units_cgs_to_geom_R (7.975433521479384e-24)
#define NRPyLeakage_units_cgs_to_geom_Q (1.421750164721599e-50)
#define NRPyLeakage_units_geom_to_cgs_M (1.988409870698051e+33)
#define NRPyLeakage_units_geom_to_cgs_L (1.476625038050125e+05)
#define NRPyLeakage_units_geom_to_cgs_T (4.925490947641267e-06)
#define NRPyLeakage_units_cgs_to_geom_M (5.029144215870041e-34)
#define NRPyLeakage_units_cgs_to_geom_L (6.772199944005382e-06)
#define NRPyLeakage_units_cgs_to_geom_T (2.030254467280836e+05)
#define NRPyLeakage_ZL_Q_npmass (1.293333)
#define NRPyLeakage_ZL_alpha (1.23)
#define NRPyLeakage_ZL_N_A (6.0221367e+23)
#define NRPyLeakage_ZL_alpha_fs (7.297352520505561e-03)
#define NRPyLeakage_ZL_amu (1.674927211e-24)
#define NRPyLeakage_ZL_hc3 (1.905893979207552e-30)
#define NRPyLeakage_ZL_m_e_c2 (5.1099891e-01)
// "Derived" parameters
#define NRPyLeakage_C_V (NRPyLeakage_C_A + 2*NRPyLeakage_sinthw2)
#define NRPyLeakage_beta (NRPyLeakage_c_light*NRPyLeakage_sigma_0/((NRPyLeakage_m_e_c2)*(NRPyLeakage_m_e_c2)))
#define NRPyLeakage_C1pC2_nue_anue (((-NRPyLeakage_C_A + NRPyLeakage_C_V)*(-NRPyLeakage_C_A + NRPyLeakage_C_V)) + ((NRPyLeakage_C_A + NRPyLeakage_C_V)*(NRPyLeakage_C_A + NRPyLeakage_C_V)))
#define NRPyLeakage_C1pC2_nux_anux (((-NRPyLeakage_C_A + NRPyLeakage_C_V)*(-NRPyLeakage_C_A + NRPyLeakage_C_V)) + ((NRPyLeakage_C_A + NRPyLeakage_C_V - 2)*(NRPyLeakage_C_A + NRPyLeakage_C_V - 2)))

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
      ghl_neutrino_opacities *restrict kappa );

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
      ghl_neutrino_luminosities *restrict lum );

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
      double *restrict Q_source );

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
ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_medium(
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
 * NULL config selects all interactions; NULL medium selects legacy physics.
 * Use the same config and medium for opacity, source, luminosity and optical-
 * depth preparation. Recompute optical depths after changing interactions.
 * Disabled contributions are exactly zero before diffusion suppression.
 * Existing HDF5/EOS errors and output-on-error contracts still apply, including
 * when all interactions are disabled. Shared thermodynamic work may still run.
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

ghl_error_codes_t NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms_with_config(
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
      ghl_neutrino_optical_depths *restrict tau_i_j_k );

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
