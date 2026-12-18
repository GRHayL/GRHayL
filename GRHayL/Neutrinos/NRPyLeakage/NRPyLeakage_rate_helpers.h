#ifndef NRPYLEAKAGE_RATE_HELPERS_H_
#define NRPYLEAKAGE_RATE_HELPERS_H_

#include <float.h>
#include <math.h>

#include "ghl_nrpyleakage.h"
#include "NRPyLeakage_nc_recoil_private.h"

/**
 * Bound the roundoff in a trilinearly interpolated EOS mass fraction.
 * The expanded polynomial has 27 signed corner terms of magnitude at most
 * one, each evaluated with fewer than 64 rounded operations.
 */
static inline double nrpyl_fraction_roundoff(void) {
  const double gamma_64 = 64.0 * DBL_EPSILON / (1.0 - 64.0 * DBL_EPSILON);
  return 27.0 * gamma_64;
}

/** Check the binary64 exponent directly when finite-math optimizations apply. */
static inline int nrpyl_isnormal(const double x) {
#if GHL_NRPYLEAKAGE_BINARY64
  uint64_t bits;
  memcpy(&bits, &x, sizeof(bits));
  const uint64_t exponent = (bits >> 52) & UINT64_C(0x7ff);
  return exponent != 0 && exponent != UINT64_C(0x7ff);
#else
  return isnormal(x) != 0;
#endif
}

static inline int nrpyl_is_negative_infinity(const double x) {
#if GHL_NRPYLEAKAGE_BINARY64
  uint64_t bits;
  memcpy(&bits, &x, sizeof(bits));
  return bits == UINT64_C(0xfff0000000000000);
#else
  return isinf(x) && signbit(x);
#endif
}

/** Return the correction to unity in the dilute Takahashi fit denominator for F3. */
static inline double nrpyl_fermi_d3(double z) {
  return 0.055899999999999998 * exp(0.90690000000000004 * z);
}

/** Return the correction to unity in the dilute Takahashi fit denominator for F4. */
static inline double nrpyl_fermi_d4(double z) {
  return 0.0287 * exp(0.92569999999999997 * z);
}

static inline double nrpyl_log_add(double a, double b) {
  if(nrpyl_is_negative_infinity(a)) {
    return b;
  }
  return fmax(a, b) + log1p(exp(-fabs(a - b)));
}

/** Negative log of the vacancy for log odds x. */
static inline double nrpyl_softplus(double x) {
  return x >= 34. ? x : fmax(x, 0.) + log1p(exp(-fabs(x)));
}

static inline double nrpyl_material_log_fermi(int order, double eta, double fd) {
  if(eta < -40.0 && !nrpyl_isnormal(fd)) {
    // For eta < -40, F_k = k! exp(eta) to binary64 precision.
    // Use 2! and 3! directly to avoid modifying signgam in lgamma().
    return (order == 2 ? log(2.) : log(6.)) + eta;
  }
  return log(fd);
}

static inline double
nrpyl_material_log_equilibrium(double T, double eta, double fd, int order) {
  return log(4.0 * M_PI / NRPyLeakage_hc3) + (order + 1) * log(T)
         + nrpyl_material_log_fermi(order, eta, fd);
}

/** Complete Fermi integrals of orders 2 through 5 at one degeneracy. */
typedef struct {
  double F2, F3, F4, F5;
} nrpyl_fermi_integrals;

void nrpyl_fermi_moments(double z, nrpyl_fermi_integrals *restrict moments);

/*
 * Apply the direct NC factor for the species, moment, and free target.
 * Disabled builds evaluate the original opacity expression as supplied.
 */
#if NRPyLeakage_enable_nc_recoil_form_factors
#define NRPYL_WM_SCATTER(factors, value, species, moment, target) \
  ((value) * (factors)[(species)][(moment)][(target)])
#else
#define NRPYL_WM_SCATTER(factors, value, species, moment, target) (value)
#endif

/**
 * Four-point Lagrange stencil for a uniform lookup coordinate. Shift the
 * stencil at the endpoints so the enclosing cell always stays in the table.
 */
static inline int nrpyl_cubic_weights(
      const int cell,
      const double fraction,
      const int size,
      double weights[4]) {
  const int first = cell == 0 ? 0 : (cell < size - 2 ? cell - 1 : size - 4);
  const double x = (cell - first) + fraction;
  weights[0] = -(x - 1) * (x - 2) * (x - 3) / 6;
  weights[1] = x * (x - 2) * (x - 3) / 2;
  weights[2] = -x * (x - 1) * (x - 3) / 2;
  weights[3] = x * (x - 1) * (x - 2) / 6;
  return first;
}

/** Small positive fallback used by generated cgs leakage expressions. */
static const double nrpyl_cgs_numerical_floor = 1.0e-15;

/** Replace a nonfinite generated cgs intermediate with the numerical floor. */
static inline double nrpyl_finite_cgs_or_floor(const double value) {
  return robust_isfinite(value) ? value : nrpyl_cgs_numerical_floor;
}

/** Convert the cgs inverse-length floor to the public geometrized unit. */
static inline double nrpyl_opacity_floor_geom(void) {
  return NRPyLeakage_units_geom_to_cgs_L * nrpyl_cgs_numerical_floor;
}

/** Composition factor for nucleon-nucleon bremsstrahlung. */
static inline double nrpyl_bremsstrahlung_composition(double X_n, double X_p) {
  return X_n * X_n + (28.0 / 3.0) * X_n * X_p + X_p * X_p;
}

static inline double nrpyl_bremsstrahlung_number_from_factors(
      double T45,
      double rho_cgs,
      double composition) {
  return NRPyLeakage_Brems_C1 * NRPyLeakage_Brems_zeta * T45 * rho_cgs * rho_cgs
         * composition;
}

/**
 * Compute the unsuppressed nucleon-bremsstrahlung number-emission rate.
 *
 * @param[in] T Temperature in MeV.
 * @param[in] rho_cgs Rest-mass density in g/cm^3.
 * @param[in] X_n Free-neutron mass fraction.
 * @param[in] X_p Free-proton mass fraction.
 * @return Number-emission rate in cgs units.
 */
static inline double nrpyl_bremsstrahlung_number_rate(
      const double T,
      const double rho_cgs,
      const double X_n,
      const double X_p) {
  return nrpyl_bremsstrahlung_number_from_factors(
        pow(T, 4.5), rho_cgs, nrpyl_bremsstrahlung_composition(X_n, X_p));
}

/**
 * Convert a bremsstrahlung number-emission rate to its energy moment.
 *
 * @param[in] T Temperature in MeV.
 * @param[in] number_rate Number-emission rate in cgs units.
 * @return Energy-emission rate in cgs units.
 */
static inline double
nrpyl_bremsstrahlung_energy_rate(const double T, const double number_rate) {
  return NRPyLeakage_Brems_C2 * T * number_rate / NRPyLeakage_Brems_C1;
}

/** Vacuum annihilation with the dilute F3 fugacity kept in log space. */
static inline double nrpyl_log_pair_number(
      double log_T,
      double z,
      double dense_F3,
      double d3,
      double weak_strength) {
  return log((16. / 9.) * NRPyLeakage_beta * weak_strength * M_PI * M_PI
             / (NRPyLeakage_hc3 * NRPyLeakage_hc3))
         + log(dense_F3) + log(6.) - log1p(d3) + 8. * log_T - z;
}

/**
 * Common factors of the generated electron-positron annihilation rates.
 * The callers apply weak strengths and neutrino blocking for each flavor.
 */
typedef struct {
  double prefactor, electron_phase_space, phase_space, number_rate;
  double blocking_exponent, mean_energy;
} nrpyl_annihilation_factors;

static inline nrpyl_annihilation_factors nrpyl_compute_annihilation_factors(
      double T,
      double eta_e,
      double electron_F3,
      double electron_F4,
      double positron_F3,
      double positron_F4,
      double T8,
      double T9) {
  const double pi2 = M_PI * M_PI;
  const double hc3_squared = NRPyLeakage_hc3 * NRPyLeakage_hc3;
  const double inv_hc3_squared = 1.0 / hc3_squared;
  // The weak prefactor times the dilute F3 can underflow well before
  // the dimensional rate does. Factor out the Boltzmann fugacity before
  // taking either reciprocal. Leave prefactor zero for log extraction.
  if(fabs(eta_e) > log(6. * NRPyLeakage_beta / DBL_MIN)) {
    const double dense3 = eta_e > 0. ? electron_F3 : positron_F3;
    const double dense4 = eta_e > 0. ? electron_F4 : positron_F4;
    const double mean = .5 * (dense4 / dense3 + 4.);
    const double log_rate = nrpyl_log_pair_number(log(T), fabs(eta_e), dense3, 0., 1.);
    return (nrpyl_annihilation_factors){ .number_rate = exp(log_rate),
                                         .blocking_exponent = -mean,
                                         .mean_energy = T * mean };
  }
  const double inv_electron_F3 = 1.0 / electron_F3;
  const double inv_positron_F3 = 1.0 / positron_F3;
  const double electron_phase_space = electron_F3 * pi2 * inv_hc3_squared;
  const double prefactor = (16.0 / 9.0) * NRPyLeakage_beta * positron_F3;
  const double energy_scale = 32 * T9;
  return (nrpyl_annihilation_factors){
    .prefactor = prefactor,
    .electron_phase_space = electron_phase_space,
    .phase_space = prefactor * electron_phase_space,
    .number_rate = prefactor * electron_phase_space * T8,
    .blocking_exponent
    = -0.5 * inv_electron_F3 * electron_F4 - 0.5 * positron_F4 * inv_positron_F3,
    .mean_energy = (1.0 / 64.0) * hc3_squared * inv_electron_F3 * inv_positron_F3
                   * (positron_F4 * electron_phase_space * energy_scale
                      + positron_F3 * electron_F4 * pi2 * inv_hc3_squared * energy_scale)
                   / (pi2 * T8)
  };
}

/** Common factors of the generated plasmon-decay rates. */
typedef struct {
  double gamma, blocking_exponent, number_prefactor, mean_energy;
} nrpyl_plasmon_factors;

static inline nrpyl_plasmon_factors
nrpyl_compute_plasmon_factors(double T, double mu_e, double T8) {
  const double gamma0 = NRPyLeakage_gamma_0;
  const double phase = (1.0 / 3.0) * (M_PI * M_PI) + (mu_e * mu_e) / (T * T);
  const double gamma = gamma0 * sqrt(phase);
  const double energy_ratio = gamma0 * gamma0 * phase / (gamma + 1.0);
  const double inv_hc3_squared = 1.0 / (NRPyLeakage_hc3 * NRPyLeakage_hc3);
  return (nrpyl_plasmon_factors){ .gamma = gamma,
                                  .blocking_exponent = -0.5 * energy_ratio - 1.0,
                                  .number_prefactor
                                  = (1.0 / 3.0) * (M_PI * M_PI * M_PI) * NRPyLeakage_beta
                                    * pow(gamma0, 6) * inv_hc3_squared * T8
                                    * (phase * phase * phase) * (gamma + 1.0)
                                    * exp(-gamma) / NRPyLeakage_alpha_fs,
                                  .mean_energy = 0.5 * T * (energy_ratio + 2.0) };
}

/** Heavy flavors have identical, nonpositive log odds. */
static inline double nrpyl_blocked_heavy_rate(double unblocked, double exponent) {
  const double factor = exp(exponent) + 1.;
  return unblocked / (factor * factor);
}

typedef struct {
  double odds[2], denominator;
} nrpyl_thermal_blocking;

/**
 * At most one vacancy denominator can exceed two because the flavor
 * degeneracies have opposite signs or vanish. If that denominator would
 * overflow, apply the square root of the combined vacancy twice.
 */
static inline double nrpyl_blocked_electron_rate(
      double unblocked,
      double nue,
      double anue,
      nrpyl_thermal_blocking *blocking) {
  if(fmax(nue, anue) > log(DBL_MAX / 2.)) {
    const double half = exp(-.5 * (nrpyl_softplus(nue) + nrpyl_softplus(anue)));
    blocking->denominator = INFINITY;
    return (unblocked * half) * half;
  }
  blocking->odds[0] = exp(nue);
  blocking->odds[1] = exp(anue);
  blocking->denominator = (blocking->odds[1] + 1.) * (blocking->odds[0] + 1.);
  return unblocked / blocking->denominator;
}

/** Round a subnormal exponential with an ordinary exp and a multiply. */
static inline double nrpyl_pair_exp(double x) {
  if(x >= log(DBL_MIN)) {
    return exp(x);
  }
  if(x <= -746.) {
    return 0.;
  }
  const double root = exp(.5 * x);
  return root * root;
}

/**
 * Evaluate the same diffusion law when the ratio exceeds binary64 range
 * or the decay calculation retained only the logarithm of the opacity.
 */
static inline double nrpyl_effective_emission_from_log(
      double free_rate,
      double tau,
      double log_opacity,
      double phase_space) {
  const double log_free_rate = log(free_rate);
  const double log_ratio = 2.0 * log(fabs(tau)) + log(6.0 / NRPyLeakage_c_light)
                           + log_free_rate - log_opacity
                           - log(fmax(phase_space, nrpyl_cgs_numerical_floor));
  return nrpyl_pair_exp(log_free_rate - nrpyl_softplus(log_ratio));
}

/**
 * Suppress a free emission rate by the leakage diffusion timescale.
 *
 * The cgs diffusion time is @f$t_{\rm diff}=6\tau^2/(c\kappa)@f$.
 * One free rate supplies both the numerator and its own inverse loss time;
 * this is especially important for the single-species heavy-lepton rate.
 *
 * @param[in] free_rate Optically thin emission rate.
 * @param[in] tau Optical depth for the corresponding moment and species.
 * @param[in] opacity Opacity for the corresponding moment and species.
 * @param[in] phase_space Equilibrium phase-space density.
 * @return Effective emission rate.
 */
static inline double nrpyl_effective_emission_rate(
      const double free_rate,
      const double tau,
      const double opacity,
      const double phase_space) {
  if(free_rate == 0.0) {
    return 0.0;
  }
  if(tau == 0.0) {
    return free_rate;
  }
  if(opacity == 0.0) {
    return 0.0;
  }

  const double numerator = tau * tau * (6.0 / NRPyLeakage_c_light) * free_rate;
  const double denominator = opacity * fmax(phase_space, nrpyl_cgs_numerical_floor);
  // Check before division. Even a positive opacity can give a rounded zero denominator
  // or an overflowing ratio with a finite final rate.
  if(numerator >= DBL_MAX * fmin(1., denominator)) {
    return nrpyl_effective_emission_from_log(free_rate, tau, log(opacity), phase_space);
  }
  return free_rate / (numerator / denominator + 1.0);
}

/**
 * Combine the energy rates that cool the fluid.
 *
 * The heavy-lepton rate is per species, so the matter source includes all
 * four species: muon and tau neutrinos and their antiparticles.
 *
 * @param[in] Q_eff_nue Electron-neutrino effective energy rate.
 * @param[in] Q_eff_anue Electron-antineutrino effective energy rate.
 * @param[in] Q_eff_nux Single-species heavy-lepton effective energy rate.
 * @return Geometrized matter energy source.
 */
static inline double nrpyl_matter_energy_source(
      const double Q_eff_nue,
      const double Q_eff_anue,
      const double Q_eff_nux) {
  return NRPyLeakage_units_cgs_to_geom_Q * (-Q_eff_nue - Q_eff_anue - 4.0 * Q_eff_nux);
}

/** Replace a nonfinite opacity with the established positive floor. */
static inline double nrpyl_finite_opacity_or_floor(const double value) {
  return robust_isfinite(value) ? value : nrpyl_opacity_floor_geom();
}

/** Replace a nonfinite emitted or signed rate with the neutral value. */
static inline double nrpyl_finite_rate_or_zero(const double value) {
  return robust_isfinite(value) ? value : 0.0;
}

/** Floor nonfinite opacity moments and report whether any were replaced. */
static inline bool nrpyl_sanitize_opacities(ghl_neutrino_opacities *restrict kappa) {
  bool replaced = false;
  for(int i = 0; i < 2; i++) {
    replaced |= !robust_isfinite(kappa->nue[i]);
    replaced |= !robust_isfinite(kappa->anue[i]);
    replaced |= !robust_isfinite(kappa->nux[i]);
    kappa->nue[i] = nrpyl_finite_opacity_or_floor(kappa->nue[i]);
    kappa->anue[i] = nrpyl_finite_opacity_or_floor(kappa->anue[i]);
    kappa->nux[i] = nrpyl_finite_opacity_or_floor(kappa->nux[i]);
  }
  return replaced;
}

/** Set nonfinite luminosities to zero and report whether any were replaced. */
static inline bool nrpyl_sanitize_luminosities(ghl_neutrino_luminosities *restrict lum) {
  const bool replaced = !robust_isfinite(lum->nue) || !robust_isfinite(lum->anue)
                        || !robust_isfinite(lum->nux);
  lum->nue = nrpyl_finite_rate_or_zero(lum->nue);
  lum->anue = nrpyl_finite_rate_or_zero(lum->anue);
  lum->nux = nrpyl_finite_rate_or_zero(lum->nux);
  return replaced;
}

/** Set nonfinite GRMHD source terms to zero and report whether either was replaced. */
static inline bool
nrpyl_sanitize_sources(double *restrict R_source, double *restrict Q_source) {
  const bool replaced = !robust_isfinite(*R_source) || !robust_isfinite(*Q_source);
  *R_source = nrpyl_finite_rate_or_zero(*R_source);
  *Q_source = nrpyl_finite_rate_or_zero(*Q_source);
  return replaced;
}

/** Apply the phase-space normalization before the dilute Fermi moments. */
static inline double nrpyl_equilibrium_number_scale(double T) {
  const double phase = M_PI / NRPyLeakage_hc3;
  return 4. * (T * T * T) * phase;
}

static inline double nrpyl_equilibrium_energy_scale(double T) {
  const double phase = M_PI / NRPyLeakage_hc3;
  return 4. * (T * T * T * T) * phase;
}

/** Common cgs opacity scale N_A sigma_0 (k_B T)^2 rho / (m_e c^2)^2. */
static inline double nrpyl_nucleon_opacity_scale(const double T, const double rho_cgs) {
  return NRPyLeakage_N_A * NRPyLeakage_sigma_0 * ((T) * (T)) * rho_cgs
         / ((NRPyLeakage_m_e_c2) * (NRPyLeakage_m_e_c2));
}

/** Neutral-current free-neutron transport strength with blocking weight B_n. */
static inline double nrpyl_free_neutron_strength(const double B_n) {
  return B_n * ((5.0 / 24.0) * ((NRPyLeakage_alpha) * (NRPyLeakage_alpha)) + 1.0 / 24.0);
}

/** Neutral-current free-proton transport strength with blocking weight B_p. */
static inline double nrpyl_free_proton_strength(const double B_p) {
  const double vector2 = (NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1);
  return B_p
         * ((1.0 / 6.0) * vector2
            + (5.0 / 24.0) * ((NRPyLeakage_alpha) * (NRPyLeakage_alpha)));
}

/** Charged-current strength of the electron-flavor absorption terms. */
static inline double nrpyl_cc_strength(void) {
  return (3.0 / 4.0) * ((NRPyLeakage_alpha) * (NRPyLeakage_alpha)) + 1.0 / 4.0;
}

/** Common T^5 emission scale before target and beta moments. */
static inline double nrpyl_beta_emission_scale(double T, double rho_cgs) {
  const double phase = M_PI / NRPyLeakage_hc3;
  return 8. * NRPyLeakage_N_A * NRPyLeakage_beta * (T * T * T * T * T) * rho_cgs * phase
         * (0.5 * nrpyl_cc_strength());
}

/**
 * Raw charged-current absorption opacity: opacity scale times the free
 * target abundance (Y_np for nue, Y_pn for anue), the CC strength, and the
 * selected number or energy absorption moment.
 */
static inline double
nrpyl_cc_opacity(const double scale, const double target, const double beta_moment) {
  // Zero moments include inactive channels and separately recovered tails. Preserve
  // their exact zero even when the common scale overflows.
  return beta_moment == 0.0 ? 0.0 : scale * target * nrpyl_cc_strength() * beta_moment;
}

#endif // NRPYLEAKAGE_RATE_HELPERS_H_
