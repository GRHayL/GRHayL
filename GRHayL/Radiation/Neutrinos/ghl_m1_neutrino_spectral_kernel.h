#ifndef GHL_M1_NEUTRINO_SPECTRAL_KERNEL_H_
#define GHL_M1_NEUTRINO_SPECTRAL_KERNEL_H_

#include "ghl_m1.h"

/* Log normalized averages in MeV^2: CC number, CC energy, NC energy.
 * Inactive channels return -INFINITY. Outputs publish together on success. */
ghl_error_codes_t ghl_m1_neutrino_spectral_log_moments(
      const ghl_m1_neutrino_spectral_data *data, double Tnu,
      long double moments[3]);

/* Log FD number/energy normalization at matter temperature. For eta<0 the
 * common exp(eta) is cancelled, matching the spectral integrator's weights. */
ghl_error_codes_t ghl_m1_neutrino_spectral_log_normalization(
      const ghl_m1_neutrino_spectral_data *data, long double normalization[2]);

/* Log number/energy stimulated CC averages (MeV^2 per baryon) from the
 * unequal-dispersion quasiparticle response. The frozen data carry material
 * temperature, mu_e, eta, and the explicit medium packet; the finite-density
 * response is rebuilt and validated against the EOS free nucleon fractions
 * by nrpyl_qp_build. Target populations Y_np/Y_pn never multiply this
 * response; material temperature stays fixed in the state while the target
 * average is taken at the transported Tnu. */
ghl_error_codes_t ghl_m1_neutrino_spectral_qp_log_averages(
      const ghl_m1_neutrino_spectral_data *data, double Tnu,
      long double averages[2]);

#endif
