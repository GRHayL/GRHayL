#ifndef GHL_M1_NEUTRINO_SPECTRAL_SOLVE_H_
#define GHL_M1_NEUTRINO_SPECTRAL_SOLVE_H_

#include "ghl_m1_neutrino_implicit.h"

/*
 * Enforce all five backward-Euler equations at the same endpoint. The
 * radiation-dependent source is evaluated afresh at every trial; the
 * finite-difference fallback differentiates the complete operator.
 */
typedef struct {
  const ghl_m1_parameters *m1;
  const ghl_m1_neutrino_parameters *nu;
  const ghl_metric_quantities *metric;
  const ghl_primitive_quantities *prims;
  const ghl_m1_neutrino_rates *rates;
  double h;
  double energy_scale;
  double number_scale;
  double base[5];
  // A collision-invariant number is known exactly, not a reconstructed
  // product of a scaled Newton variable. Keep the null number equation but
  // eliminate its physical trial dependence for pure scattering.
  double conserved_number;
  bool closure_fallback;
  ghl_m1_neutrino_inelastic_workspace inelastic_workspace;
} ghl_m1_spectral_context;

ghl_error_codes_t ghl_m1_spectral_compute_residual(
      ghl_m1_spectral_context *context,
      const double x[5],
      double residual[5]);

ghl_error_codes_t ghl_m1_spectral_compute_jacobian(
      ghl_m1_spectral_context *context,
      const double x[5],
      const double residual[5],
      double jacobian[5][5]);

/*
 * Construct a thermal Newton seed and its residual for an inelastic
 * heating step. Only use x and r on success.
 */
bool ghl_m1_spectral_thermal_guess(
      ghl_m1_spectral_context *c,
      const ghl_m1_neutrino_state *initial,
      double x[5],
      double r[5]);

/* residual comes from a successful residual evaluation at x. */
ghl_error_codes_t ghl_m1_spectral_iterate_from_guess(
      ghl_m1_spectral_context *context,
      double x[5],
      double residual[5],
      ghl_m1_neutrino_state *endpoint,
      ghl_m1_implicit_solve_diagnostics *diagnostics);

/* Coupled five-variable endpoint solve for spectrum-dependent sources. */
ghl_error_codes_t ghl_m1_solve_neutrino_spectral_update_internal(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      bool rates_validated,
      const double dt,
      const double n_b_cons,
      const ghl_m1_neutrino_state *restrict state_in,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_implicit_solve_diagnostics *restrict solve_diagnostics,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics);

ghl_error_codes_t ghl_m1_solve_neutrino_spectral_update(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const ghl_m1_neutrino_state *restrict state_in,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_implicit_solve_diagnostics *restrict solve_diagnostics,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics);

#endif
