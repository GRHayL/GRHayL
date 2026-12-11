#ifndef GHL_NRPYLEAKAGE_NC_RECOIL_H_
#define GHL_NRPYLEAKAGE_NC_RECOIL_H_

#include "ghl.h"
#include "ghl_build_config.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @ingroup Neutrinos
 * @brief Interpolate recoil and weak-magnetism factors for neutral-current opacity.
 *
 * The tabulated transport factors use Horowitz Appendix B form factors and
 * the GRHayL baseline constants. The heavy-lepton factor averages neutrino
 * and antineutrino spectra at zero degeneracy.
 *
 * @param[in] T Temperature in MeV, from 0.1 to 50.
 * @param[in] eta_nue Electron-neutrino degeneracy, from -40 to 40.
 * @param[in] eta_anue Electron-antineutrino degeneracy, from -40 to 40.
 * @param[out] factors Indexed by species (nue, anue, nux), moment (number,
 *                     energy), and target (proton, neutron).
 * @return `ghl_success` on success or `ghl_error_nrpyleakage_blocking` for a
 *         disabled build, unsupported constants, or invalid inputs.
 *         A failed call leaves the output unchanged and emits no diagnostic.
 */
ghl_error_codes_t NRPyLeakage_compute_nc_recoil_factors(
      double T,
      double eta_nue,
      double eta_anue,
      double factors[3][2][2]);

#ifdef __cplusplus
}
#endif
#endif // GHL_NRPYLEAKAGE_NC_RECOIL_H_
