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
  double rho;
  double T;
  double Ye;
  double muhat;
  double mu_e;
  double mu_p;
  double mu_n;
  double X_n;
  double X_p;
} ghl_nrpyleakage_legacy_thermo_state;

typedef struct {
  double neutrino_degeneracy;
  double F2;
  double F3;
  /** Both higher moments are zero when nucleon scattering is unselected. */
  double F4;
  double F5;

  double n_eq_cgs;
  double J_eq_mev_cgs;
  double mean_energy_mev;

  double eta_N_beta_cgs;
  double eta_N_pair_cgs;
  double eta_N_plasmon_cgs;
  double eta_N_brems_cgs;

  double eta_E_beta_mev_cgs;
  double eta_E_pair_mev_cgs;
  double eta_E_plasmon_mev_cgs;
  double eta_E_brems_mev_cgs;

  double kappa_a_N_cc_cgs;
  double kappa_a_E_cc_cgs;

  double kappa_s_N_neutron_cgs;
  double kappa_s_N_proton_cgs;
  double kappa_s_E_neutron_cgs;
  double kappa_s_E_proton_cgs;
} ghl_nrpyleakage_legacy_species_raw_rates;

typedef struct {
  ghl_nrpyleakage_legacy_species_raw_rates species[ghl_nrpyleakage_legacy_species_count];
  int nux_single_species_multiplicity;
} ghl_nrpyleakage_legacy_raw_rates;

/**
 * @ingroup Neutrinos
 * @brief Prepare a legacy rate state from caller-supplied EOS quantities.
 *
 * Density is in GRHayL geometric units. Temperature and chemical potentials
 * are in MeV. The output is unchanged on error.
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
