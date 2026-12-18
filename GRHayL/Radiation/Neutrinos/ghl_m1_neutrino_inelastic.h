#ifndef GHL_M1_NEUTRINO_INELASTIC_H_
#define GHL_M1_NEUTRINO_INELASTIC_H_
#include "ghl_m1.h"
/*
 * Neutrino--e-/e+ inelastic (NEPS) grey l=0 closure.
 * The independent fixed-number FD equilibrium map below is used solely to
 * build the new collision term; provider grey equilibrium targets and all
 * existing channel coefficients are never replaced or rescaled here.
 */
bool ghl_m1_neutrino_heavy_inelastic_material_supported(double eta_e);

ghl_error_codes_t ghl_m1_neutrino_inelastic_equilibrium_moments(
      double temperature_MeV,
      double eta,
      double multiplicity,
      double *n_code,
      double *J_code);
/*
 * Internal dimensional conversion. Validate wide products before
 * narrowing, preserving J for a thermally matched electron spectrum.
 */
ghl_error_codes_t ghl_m1_neutrino_inelastic_narrow(
      long double lambda,
      long double drag,
      long double equilibrium,
      double J,
      bool preserve_J,
      ghl_m1_neutrino_inelastic_coefficients *result);
/*
 * Finish a local coefficient packet for J > 0. Wide products have
 * already passed the range checks above. Apply any calibrated equilibrium
 * only after validation. Discard the packet on error.
 */
ghl_error_codes_t ghl_m1_neutrino_inelastic_source(
      double J,
      bool wide,
      const double *calibrated_J,
      ghl_m1_neutrino_inelastic_coefficients *result);

/*
 * Private, caller-owned cache with bit-exact keys. Zero initialize before
 * first use. Use a separate workspace for each implicit solve. Coefficients depend on
 * these keys and immutable tables. The checked entry validates the full
 * rate packet even on a hit.
 */
#define GHL_NEPS_CACHE_SIZE 8
typedef struct {
  double key[GHL_NEPS_CACHE_SIZE][7]; /* Moments, material state and LTE calibration. */
  ghl_m1_neutrino_species_t species[GHL_NEPS_CACHE_SIZE];
  ghl_m1_neutrino_inelastic_coefficients value[GHL_NEPS_CACHE_SIZE];
  unsigned count, next;
  unsigned long hits, evaluations;
  // Omission status of the last successful coefficient evaluation.
  bool omitted_outside_radiation_domain;
} ghl_m1_neutrino_inelastic_workspace;

ghl_error_codes_t ghl_m1_neutrino_inelastic_coefficients_with_workspace(
      const ghl_m1_neutrino_rates *restrict rates,
      double J,
      double n_com,
      ghl_m1_neutrino_inelastic_coefficients *restrict coefficients,
      ghl_m1_neutrino_inelastic_workspace *workspace);

/*
 * Paired evaluation of the two electron flavors, nue then anue. When both
 * packets are electron flavors with bit-identical material temperature and
 * electron chemical potential, the shared T-only units and eta_e bracket are
 * computed once; every per-flavor output is bit-identical to two sequential
 * _validated calls with a NULL workspace. Otherwise or on any non-electron
 * packet, evaluation falls back to those two sequential calls. Both outputs
 * are written only if both evaluations succeed.
 */
ghl_error_codes_t ghl_m1_neutrino_inelastic_coefficients_pair_validated(
      const ghl_m1_neutrino_rates *restrict rates_first,
      double J_first,
      double n_first,
      const ghl_m1_neutrino_rates *restrict rates_second,
      double J_second,
      double n_second,
      ghl_m1_neutrino_inelastic_coefficients pair[restrict 2]);

/* Use only after validating this same rate packet in the current call. */
ghl_error_codes_t ghl_m1_neutrino_inelastic_coefficients_validated(
      const ghl_m1_neutrino_rates *restrict rates,
      double J,
      double n_com,
      ghl_m1_neutrino_inelastic_coefficients *restrict coefficients,
      ghl_m1_neutrino_inelastic_workspace *workspace);
#endif
