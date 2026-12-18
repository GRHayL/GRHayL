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

static inline bool ghl_pair_inverse_valid(unsigned int selection) {
  return (selection & ~(unsigned int)ghl_pair_inverse_off) == 0;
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
   * `has_Zbar` and supply the mean mass and charge numbers. The sum of the
   * free and enabled nuclear mass fractions may exceed one by at most the
   * interpolation tolerance, or by 1e-9 when alpha scattering is enabled.
   */
  bool use_coherent_scattering;
  /** True when the EOS supplied the heavy-nucleus mass fraction. */
  bool has_X_h;
  /** True when the EOS supplied the mean heavy-nucleus mass number. */
  bool has_Abar;
  /** True when the EOS supplied the mean heavy-nucleus charge number. */
  bool has_Zbar;
  /** Heavy-nucleus mass fraction. */
  double X_h;
  /** Mean heavy-nucleus mass number. */
  double Abar;
  /** Mean heavy-nucleus charge number. */
  double Zbar;
  /** Enable elastic scattering on spin-zero alpha particles. */
  bool use_alpha_scattering;
  /** True when the EOS supplied X_a for the same thermodynamic state. */
  bool has_X_a;
  /** Helium-4 mass fraction required for alpha scattering. */
  double X_a;
  /** Veto recoil selected by the leakage configuration. */
  bool disable_nc_recoil;
  /** Use the free target fractions for scattering and beta transitions. */
  bool disable_nucleon_blocking;
  /**
   * Set the energy shift for capture and inverse absorption to zero.
   * Nucleon decay and inverse decay still use the EOS reaction gap.
   */
  bool disable_reaction_shift;
  /** Inverse plasmon and bremsstrahlung selection for electron flavors. */
  unsigned int pair_inverse;
  /** Omit the radiation-dependent forward vacancy gain. */
  bool disable_pair_vacancy;
  /** Split annihilation energy equally between the two species. */
  bool disable_pair_energy_asymmetry;
  /** Opt in to nucleon decay and inverse decay using the EOS reaction gap. */
  bool use_decay;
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
  /** Equilibrium occupation odds for each species. */
  double unblocking[2];
  /** Fractional vacuum energy shift of the electron neutrino. */
  double energy_asymmetry;
} ghl_nrpyleakage_pair_vacuum;

#endif // GHL_NRPYLEAKAGE_MEDIUM_H_
