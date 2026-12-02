#ifndef GHL_NRPYLEAKAGE_MEDIUM_H_
#define GHL_NRPYLEAKAGE_MEDIUM_H_

#include <stdbool.h>

/** Optional leakage decay and coherent scattering inputs. */
typedef struct {
  /** Add elastic decay/inverse decay using the same prepared q/populations.
   * The gap is inferred from the EOS as muhat-T*(eta_n-eta_p). */
  bool use_decay;
  /** Opt-in coherent elastic heavy-nucleus scattering. The host owns EOS
   * provenance for the explicit nuclear composition below; values are never
   * inferred from chemical potentials or Ye. has_X_h must be set whenever
   * use_coherent_scattering is set. Abar/Zbar must be set (has_Abar,has_Zbar)
   * for any state with X_h > 0; they may be omitted when the state carries
   * no nuclei (X_h == 0). Enabled states use the EOS free X_n/X_p as-is and
   * reject additive overcounting X_n+X_p+X_h > 1 beyond the established
   * nucleon-blocking roundoff envelope. Additive transport-only contribution. */
  bool use_coherent_scattering;
  bool has_X_h, has_Abar, has_Zbar;
  double X_h, Abar, Zbar;
  /** Independent spin-zero alpha elastic scattering. X_a is an explicit
   * alpha mass fraction, not an inferred light-cluster fraction. Appended
   * fields change the public ABI: rebuild library and consumers together. */
  bool use_alpha_scattering, has_X_a;
  double X_a;
  /** Veto recoil selected by the M1 provider or by the leakage config. */
  bool disable_nc_recoil;
} ghl_nrpyleakage_medium;

/** Representative-energy vacancy corrections for the electron pair gain.
 * unblocking[s] is the equilibrium blocking odds f_eq/(1-f_eq).
 * energy_asymmetry is the fractional vacuum energy shift for nu_e.
 * A zero-initialized value leaves the legacy gain at unity.
 */
typedef struct {
  double unblocking[2], energy_asymmetry;
} ghl_nrpyleakage_pair_vacuum;

/** Material data for inverse annihilation when the electron or positron
 * Fermi surface resolves the incident spectrum. The unblocked rate at the
 * equilibrium radiation energy densities has the units of number emissivity.
 * The signed electron chemical potential and the matter temperature have
 * the same units as J/n. A zero unblocked rate omits this material term. */
typedef struct {
  double unblocked_number, mu_e, temperature, degenerate_fraction;
} ghl_pair_inverse_material;

#endif
