#ifndef GHL_NRPYLEAKAGE_MEDIUM_H_
#define GHL_NRPYLEAKAGE_MEDIUM_H_

#include <stdbool.h>

/** Explicit local charged-current medium inputs, in MeV. Zero initialization
 * disables this model. Missing enabled quantities are errors, never inferred
 * from chemical potentials. dU is U_n-U_p (vector/additive potential); dm_eff
 * is the FULL m*_n-m*_p, not its change from the vacuum gap. A nonrelativistic
 * potential already containing scalar-mass shifts must not be combined with
 * Dirac effective masses. The host owns EOS provenance and state matching. */
typedef struct {
  bool use_dU, use_dm_eff;
  bool has_dU, has_dm_eff;
  double dU_MeV, dm_eff_MeV;
  /** Add elastic decay/inverse decay using the same prepared q/populations.
   * Independent of the medium switches: when both are off, retain the legacy
   * inferred gap muhat-T*(eta_n-eta_p), rather than imposing a vacuum gap. */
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
  /** Opt-in equal-momentum quasiparticle response. The host owns EOS
   * provenance: effective masses are positive finite Dirac masses m*, the
   * kinetic chemical potentials exclude effective rest mass and vector potential
   * and satisfy
   * mu_n_kin-mu_p_kin = muhat-q with q = (use_dm_eff?dm_eff:vacuum gap)+dU,
   * and nb_fm3 is the explicit state packet baryon density validated against
   * rho/amu. All values require has_quasiparticles
   * whenever either medium switch resolves the response numerically. */
  bool has_quasiparticles;
  double m_n_eff_MeV, m_p_eff_MeV;
  double mu_n_kin_MeV, mu_p_kin_MeV;
  double nb_fm3;
} ghl_nrpyleakage_medium;

#endif
