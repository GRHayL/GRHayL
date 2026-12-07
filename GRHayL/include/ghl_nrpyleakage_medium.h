#ifndef GHL_NRPYLEAKAGE_MEDIUM_H_
#define GHL_NRPYLEAKAGE_MEDIUM_H_

#include <stdbool.h>

/**
 * @ingroup Neutrinos
 * @brief Select electron-flavor inverse pair reactions.
 *
 * Zero enables inverse plasmon decay and bremsstrahlung for number and energy.
 * Electron-positron annihilation contributes only forward emission.
 * Combine inverse-reaction flags with `|`. Forward emission follows the
 * interaction selection in `ghl_nrpyleakage_config`.
 */
typedef enum {
  ghl_pair_inverse_default = 0,
  ghl_pair_inverse_disable_plasmon = 1 << 1,
  ghl_pair_inverse_disable_bremsstrahlung = 1 << 2,
  ghl_pair_inverse_off = ghl_pair_inverse_disable_plasmon
                         | ghl_pair_inverse_disable_bremsstrahlung
} ghl_pair_inverse_option_t;

static inline bool ghl_pair_inverse_enabled(unsigned int selection, int process) {
  return (process == 1 || process == 2) && (selection & (1u << process)) == 0;
}

static inline bool ghl_pair_inverse_valid(unsigned int selection) {
  return (selection & ~(unsigned int)ghl_pair_inverse_off) == 0;
}

/* Apply the inverse-direction switches to number or energy emissivities. */
static inline const double *ghl_pair_inverse_emissivities(
      unsigned int selection,
      const double emission[3],
      double selected[3]) {
  for(int c = 0; c < 3; ++c) {
    selected[c] = ghl_pair_inverse_enabled(selection, c) ? emission[c] : 0.0;
  }
  return selected;
}

/**
 * @ingroup Neutrinos
 * @brief Nuclear composition and per-state controls for configurable leakage.
 */
typedef struct ghl_nrpyleakage_medium {
  /**
   * Enable coherent heavy-nucleus scattering.
   *
   * Set `has_X_h` and supply `X_h` from the same EOS state as the free
   * neutron and proton fractions. Enabled nuclear fractions accept the same
   * interpolation roundoff at zero and one as the free nucleon fractions.
   * For positive `X_h` after clamping, also set `has_Abar` and
   * `has_Zbar` and supply the mean mass and charge numbers. The scattering
   * term adds transport opacity. The free and enabled nuclear fractions
   * must sum to at most one, up to the EOS interpolation tolerance.
   */
  bool use_coherent_scattering;
  bool has_X_h, has_Abar, has_Zbar;
  double X_h, Abar, Zbar;
  /**
   * Independent spin-zero alpha elastic scattering. X_a is an explicit
   * alpha mass fraction for helium-4.
   */
  bool use_alpha_scattering, has_X_a;
  double X_a;
  /** Veto recoil selected by the leakage configuration. */
  bool disable_nc_recoil;
  /** Use the free target fractions for scattering and beta transitions. */
  bool disable_nucleon_blocking;
  /** Set the charged-current reaction energy shift to zero. */
  bool disable_reaction_shift;
  /** Inverse plasmon and bremsstrahlung selection for electron flavors. */
  unsigned int pair_inverse;
  /** Omit the radiation-dependent forward vacancy gain or energy split. */
  bool disable_pair_vacancy, disable_pair_energy_asymmetry;
} ghl_nrpyleakage_medium;

/**
 * @ingroup Neutrinos
 * @brief Representative-energy vacancy correction for electron-flavor pairs.
 *
 * `unblocking[s]` is the finite, nonnegative equilibrium odds f_eq/(1 - f_eq).
 * `energy_asymmetry` is the fractional vacuum energy shift for nu_e, with
 * magnitude less than one. Zero initialization gives a unit forward factor.
 */
typedef struct ghl_nrpyleakage_pair_vacuum {
  double unblocking[2], energy_asymmetry;
} ghl_nrpyleakage_pair_vacuum;

#endif // GHL_NRPYLEAKAGE_MEDIUM_H_
