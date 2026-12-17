#ifndef GHL_NRPYLEAKAGE_LEGACY_RATES_H_
#define GHL_NRPYLEAKAGE_LEGACY_RATES_H_

#include <float.h>
#include <math.h>

#include "ghl.h"
#include "ghl_radiation.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @ingroup Neutrinos
 * @brief Channel flags for the legacy grey rate calculation.
 */
typedef enum {
  /** Accepted for compatibility. Beta and Kirchhoff diagnostics are unconditional. */
  ghl_nrpyleakage_legacy_channel_charged_current = 1 << 0,
  ghl_nrpyleakage_legacy_channel_nucleon_scattering = 1 << 1,
  ghl_nrpyleakage_legacy_channel_pair = 1 << 2,
  ghl_nrpyleakage_legacy_channel_bremsstrahlung = 1 << 3,
  ghl_nrpyleakage_legacy_channel_plasmon = 1 << 4
} ghl_nrpyleakage_legacy_channel_t;

/**
 * @ingroup Neutrinos
 * @brief Validate and normalize free nucleon fractions using the legacy tolerance.
 * @retval ghl_error_nrpyleakage_medium_invalid An output pointer is NULL.
 * @retval ghl_error_nrpyleakage_blocking A fraction is nonfinite or out of tolerance.
 */
ghl_error_codes_t NRPyLeakage_normalize_free_fractions(
      double X_n,
      double X_p,
      double *restrict normalized_X_n,
      double *restrict normalized_X_p);

typedef enum {
  ghl_nrpyleakage_legacy_nue = 0,
  ghl_nrpyleakage_legacy_anue = 1,
  ghl_nrpyleakage_legacy_nux = 2,
  ghl_nrpyleakage_legacy_species_count = 3
} ghl_nrpyleakage_legacy_species_t;

typedef struct {
  /** Rest-mass density in GRHayL geometric units. */
  double rho;
  /** Temperature in MeV. */
  double T;
  /** Electron fraction. */
  double Ye;
  /** Neutron minus proton chemical potential in MeV. */
  double muhat;
  /** Electron chemical potential including rest mass in MeV. */
  double mu_e;
  /** Proton chemical potential in MeV. */
  double mu_p;
  /** Neutron chemical potential in MeV. */
  double mu_n;
  /** Free neutron mass fraction. */
  double X_n;
  /** Free proton mass fraction. */
  double X_p;
} ghl_nrpyleakage_legacy_thermo_state;

typedef struct {
  /** Neutrino chemical potential divided by temperature, zero for heavy flavors. */
  double neutrino_degeneracy;
  /** Second-order Fermi-Dirac integral. */
  double F2;
  /** Third-order Fermi-Dirac integral. */
  double F3;
  /** Fourth-order Fermi-Dirac integral, zero without nucleon scattering. */
  double F4;
  /** Fifth-order Fermi-Dirac integral, zero without nucleon scattering. */
  double F5;

  /** Equilibrium number density in cm^-3. */
  double n_eq_cgs;
  /** Equilibrium energy density in MeV cm^-3. */
  double J_eq_mev_cgs;
  /** Mean neutrino energy in MeV. */
  double mean_energy_mev;

  /** Beta capture number emissivity in cm^-3 s^-1. */
  double eta_N_beta_cgs;
  /** Electron-positron annihilation number emissivity in cm^-3 s^-1. */
  double eta_N_pair_cgs;
  /** Plasmon decay number emissivity in cm^-3 s^-1. */
  double eta_N_plasmon_cgs;
  /** Bremsstrahlung number emissivity in cm^-3 s^-1. */
  double eta_N_brems_cgs;

  /** Beta capture energy emissivity in MeV cm^-3 s^-1. */
  double eta_E_beta_mev_cgs;
  /** Electron-positron annihilation energy emissivity in MeV cm^-3 s^-1. */
  double eta_E_pair_mev_cgs;
  /** Plasmon decay energy emissivity in MeV cm^-3 s^-1. */
  double eta_E_plasmon_mev_cgs;
  /** Bremsstrahlung energy emissivity in MeV cm^-3 s^-1. */
  double eta_E_brems_mev_cgs;

  /** Number-weighted charged-current absorption opacity in cm^-1. */
  double kappa_a_N_cc_cgs;
  /** Energy-weighted charged-current absorption opacity in cm^-1. */
  double kappa_a_E_cc_cgs;

  /** Number-weighted neutron scattering opacity in cm^-1. */
  double kappa_s_N_neutron_cgs;
  /** Number-weighted proton scattering opacity in cm^-1. */
  double kappa_s_N_proton_cgs;
  /** Energy-weighted neutron scattering opacity in cm^-1. */
  double kappa_s_E_neutron_cgs;
  /** Energy-weighted proton scattering opacity in cm^-1. */
  double kappa_s_E_proton_cgs;
} ghl_nrpyleakage_legacy_species_raw_rates;

typedef struct {
  /** Rates indexed by legacy neutrino species. */
  ghl_nrpyleakage_legacy_species_raw_rates species[ghl_nrpyleakage_legacy_species_count];
  /** One physical heavy-lepton species per reported heavy-flavor rate. */
  int nux_single_species_multiplicity;
} ghl_nrpyleakage_legacy_raw_rates;

/**
 * @ingroup Neutrinos
 * @brief Prepare a legacy rate state from caller-supplied EOS quantities.
 *
 * Density is in GRHayL geometric units. Temperature and chemical potentials
 * are in MeV. The output is unchanged on error.
 * @retval ghl_error_nrpyleakage_medium_invalid A pointer is NULL, an input is
 * nonfinite, density or temperature is nonpositive, or Ye is outside [0,1].
 * @retval ghl_error_nrpyleakage_blocking A finite free fraction is out of tolerance.
 */
ghl_error_codes_t NRPyLeakage_build_legacy_thermo_state_from_eos_quantities(
      double rho,
      double Ye,
      double T,
      double muhat,
      double mu_e,
      double mu_p,
      double mu_n,
      double X_n,
      double X_p,
      ghl_nrpyleakage_legacy_thermo_state *restrict thermo);

/**
 * @ingroup Neutrinos
 * @brief Evaluate legacy grey rates with all channels enabled.
 * Error codes and output handling follow the masked evaluator.
 * @see NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask()
 */
ghl_error_codes_t NRPyLeakage_compute_legacy_raw_rates_from_thermo(
      const ghl_nrpyleakage_legacy_thermo_state *restrict thermo,
      const double neutrino_degeneracy[ghl_nrpyleakage_legacy_species_count],
      ghl_nrpyleakage_legacy_raw_rates *restrict raw);

/**
 * @ingroup Neutrinos
 * @brief Evaluate legacy grey rates for the selected channels.
 *
 * Supply the electron neutrino and antineutrino degeneracies in the first
 * two entries. The third entry must be finite. The legacy heavy-lepton model
 * uses and reports zero degeneracy. Rates use cgs units with
 * energies in MeV. Heavy-lepton rates are per physical species. Disabled
 * thermal and scattering channels contribute zero. Equilibrium moments and
 * beta/Kirchhoff diagnostics are available for all masks. The output is
 * unchanged on error.
 *
 * @retval ghl_error_nrpyleakage_medium_invalid A required pointer is NULL, an
 * input is nonfinite, rho or T is nonpositive, Ye is outside [0,1], or the
 * channel mask contains an unknown bit.
 * @retval ghl_error_nrpyleakage_blocking Free fraction normalization or
 * nucleon blocking failed, including overflow of the density in cgs units.
 * @retval ghl_error_nrpyleakage_nonfinite_output A calculated moment or rate
 * is outside the representable range.
 */
ghl_error_codes_t NRPyLeakage_compute_legacy_raw_rates_from_thermo_with_mask(
      const ghl_nrpyleakage_legacy_thermo_state *restrict thermo,
      const double neutrino_degeneracy[ghl_nrpyleakage_legacy_species_count],
      int channel_mask,
      ghl_nrpyleakage_legacy_raw_rates *restrict raw);

#ifdef __cplusplus
}
#endif

#endif // GHL_NRPYLEAKAGE_LEGACY_RATES_H_
