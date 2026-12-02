#ifndef GHL_NRPYLEAKAGE_MEDIUM_H_
#define GHL_NRPYLEAKAGE_MEDIUM_H_

#include <stdbool.h>

/** Flags for electron-flavor inverse reactions, in pair-process order.
 * Zero enables inverse plasmon decay and bremsstrahlung for number and energy.
 * Electron-positron annihilation contributes only forward emission.
 * Combine individual vetoes with |. Forward emission uses the family switches. */
typedef enum {
  ghl_pair_inverse_default = 0,
  ghl_pair_inverse_energy_weighted = ghl_pair_inverse_default, /* historical spelling */
  ghl_pair_inverse_disable_annihilation = 1 << 0, /* accepted for compatibility */
  ghl_pair_inverse_disable_plasmon = 1 << 1,
  ghl_pair_inverse_disable_bremsstrahlung = 1 << 2,
  ghl_pair_inverse_off = ghl_pair_inverse_disable_annihilation
                         | ghl_pair_inverse_disable_plasmon | ghl_pair_inverse_disable_bremsstrahlung
} ghl_pair_inverse_option_t;

static inline bool ghl_pair_inverse_enabled(unsigned int selection, int process) {
  return (process == 1 || process == 2) && (selection & (1u << process)) == 0;
}

static inline bool ghl_pair_inverse_valid(unsigned int selection) {
  return (selection & ~(unsigned int)ghl_pair_inverse_off) == 0;
}

/* Apply the inverse-direction switches to number or energy emissivities. */
static inline const double *ghl_pair_inverse_emissivities(
      unsigned int selection, const double emission[3], double selected[3]) {
  for(int c = 0; c < 3; ++c) {
    selected[c] = ghl_pair_inverse_enabled(selection, c) ? emission[c] : 0.0;
  }
  return selected;
}

/** Material inputs and switches shared by leakage and the physical M1 provider. */
typedef struct ghl_nrpyleakage_medium {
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
  /** Use the free target fractions for scattering and beta transitions. */
  bool disable_nucleon_blocking;
  /** Use q=0 for capture. Scalar decay still uses its own EOS gap. */
  bool disable_reaction_shift;
  /** M1 only. Use ordinary absorption with LTE-normalized grey emissivities. */
  bool disable_stimulated_absorption;
  /** Electron-flavor pair helper and M1 source/transport selection. */
  unsigned int pair_inverse;
  /** Omit the radiation-dependent forward vacancy gain or energy split. */
  bool disable_pair_vacancy, disable_pair_energy_asymmetry;
  /** Reserved for compatibility with the retired annihilation sink. */
  bool disable_pair_inverse_blocking;
} ghl_nrpyleakage_medium;

/** Representative-energy vacancy corrections for the electron pair gain.
 * unblocking[s] is the equilibrium blocking odds f_eq/(1-f_eq).
 * energy_asymmetry is the fractional vacuum energy shift for nu_e.
 * A zero-initialized value leaves the legacy gain at unity.
 */
typedef struct ghl_nrpyleakage_pair_vacuum {
  double unblocking[2], energy_asymmetry;
} ghl_nrpyleakage_pair_vacuum;

/** Reserved packet layout from the retired inverse-annihilation model. */
typedef struct {
  double unblocked_number, mu_e, temperature, degenerate_fraction;
} ghl_pair_inverse_material;

#endif // GHL_NRPYLEAKAGE_MEDIUM_H_
