#include "ghl_m1.h"
#include "ghl_m1_neutrino_implicit.h"
#include "ghl_m1_neutrino_time_integrator.h"
#include <float.h>

/*
 * Matter Delta Y_e recommendation. dL_rad_cc is already
 * species-signed:
 *   Delta Y_e_matter = -Delta L_rad_cc / baryon_density_conserved
 *
 * Sign consequences:
 *   - emitting nu_e     (dL_rad_cc > 0, lw = +1) -> Delta Y_e < 0
 *   - absorbing nu_e    (dL_rad_cc < 0, lw = +1) -> Delta Y_e > 0
 *   - emitting nu_bar_e (dL_rad_cc < 0) -> Delta Y_e > 0
 *   - absorbing nu_bar_e(dL_rad_cc > 0) -> Delta Y_e < 0
 *   - nu_x (lw = 0) gives Delta Y_e = 0 when dL_rad_cc = 0; the caller
 *     must supply zero charged-current exchange for this species.
 *
 * The provider supplies the lepton weight via ghl_m1_neutrino_rates and is
 * responsible for ensuring species consistency. baryon_density_conserved
 * must be the positive undensitized Eulerian baryon number density, W*rho/m_b.
 * A host storing a densitized baryon-mass variable must convert its
 * normalization before calling this helper.
 *
 */

ghl_error_codes_t ghl_m1_compute_neutrino_lepton_increment(
      const ghl_m1_neutrino_rates *restrict rates,
      const double dL_rad_cc,
      const double baryon_density_conserved,
      double *restrict dYe_matter) {

  if(rates == NULL || dYe_matter == NULL) {
    return ghl_error_m1_null_pointer;
  }

  if(!isfinite(dL_rad_cc) || !isfinite(baryon_density_conserved)) {
    return ghl_error_m1_invalid_state;
  }

  if(baryon_density_conserved <= 0.0) {
    return ghl_error_m1_invalid_state;
  }

  if(rates->lepton_weight != ghl_m1_species_lepton_weight(rates->species)) {
    return ghl_error_m1_microphysics_failure;
  }

  /* Heavy flavor carries no electron-lepton number.  The documented contract
   * above requires the caller to supply zero charged-current exchange for this
   * species; enforce it here so a malformed bundle cannot silently publish a
   * nonzero composition source.  Signed zero satisfies the check. */
  if(rates->species == ghl_m1_neutrino_nux && dL_rad_cc != 0.0) {
    return ghl_error_m1_microphysics_failure;
  }

  const double candidate = -dL_rad_cc / baryon_density_conserved;
  if(!isfinite(candidate)) {
    return ghl_error_m1_invalid_state;
  }

  *dYe_matter = candidate;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_charged_current_lepton_delta(
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_alpha,
      const double number_initial,
      const bool number_projected,
      const double physical_number_endpoint,
      const double physical_number_gamma,
      double *restrict dL_rad_cc) {

  if(rates == NULL || dL_rad_cc == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(number_initial) || number_initial < 0.0 || !isfinite(dt_alpha)
     || dt_alpha < 0.0 || !isfinite(physical_number_endpoint)
     || physical_number_endpoint < 0.0 || !isfinite(physical_number_gamma)
     || physical_number_gamma <= 0.0) {
    return ghl_error_m1_invalid_state;
  }

  /* Validated single-species electron rates contain only charged-current
   * number reactions. Ordinary backward Euler therefore transfers exactly
   * the un-repaired change in N. Re-evaluating emission minus absorption at
   * its rounded endpoint loses that change in the stiff equilibrium limit.
   * Heavy flavor has no charged-current exchange. The optional mean-energy
   * projection is not backward Euler and retains its endpoint-source rule. */
  double candidate = 0.0;
  if(rates->lepton_weight != 0.0) {
    if(number_projected) {
      double absorption_number = 0.0;
      if(!ghl_m1_neutrino_absorption_number(
               rates->kappa_a_N_cc, physical_number_endpoint, physical_number_gamma,
               &absorption_number)) {
        return ghl_error_m1_invalid_state;
      }
      const double dN_cc = dt_alpha * (rates->eta_N_cc - absorption_number);
      candidate = rates->lepton_weight * dN_cc;
    }
    else {
      candidate = ghl_m1_neutrino_backward_euler_lepton_delta_validated(
            rates->lepton_weight, number_initial, physical_number_endpoint);
    }
  }
  if(!isfinite(candidate)) {
    return ghl_error_m1_invalid_state;
  }

  *dL_rad_cc = candidate;
  return ghl_success;
}

/* Neumaier accumulation keeps cancellation-sensitive signed quadrature
 * independent of rounded endpoint subtraction and accepted-step count. */
ghl_error_codes_t
ghl_m1_accumulate_lepton(double increment, double *lepton, double *tail) {
  const double sum = *lepton + increment;
  if(!isfinite(sum)) {
    return ghl_error_m1_invalid_state;
  }
  const double correction = fabs(*lepton) >= fabs(increment)
                                  ? (*lepton - sum) + increment
                                  : (increment - sum) + *lepton;
  const double next_tail = *tail + correction;
  if(!isfinite(next_tail)) {
    return ghl_error_m1_invalid_state;
  }
  *lepton = sum;
  *tail = next_tail;
  return ghl_success;
}
