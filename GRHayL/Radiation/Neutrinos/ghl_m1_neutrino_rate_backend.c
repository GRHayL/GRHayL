#include "ghl_pair_number_blocking.h"
#include "ghl_m1_neutrino_rate_backend.h"
#include "ghl_m1_neutrino_inelastic.h"

#ifdef GHL_DISABLE_HDF5

#define BACKEND_STUB_UNUSED(value) ((void)(value))

ghl_error_codes_t ghl_m1_neutrino_rate_backend_initialize(void) {
  return ghl_error_used_disabled_hdf5;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_temperature_from_eps(
      const ghl_eos_parameters *restrict eos,
      double rho,
      double Ye,
      double eps,
      double *restrict T) {
  BACKEND_STUB_UNUSED(eos);
  BACKEND_STUB_UNUSED(rho);
  BACKEND_STUB_UNUSED(Ye);
  BACKEND_STUB_UNUSED(eps);
  BACKEND_STUB_UNUSED(T);
  return ghl_error_used_disabled_hdf5;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_thermo_from_T(
      const ghl_eos_parameters *restrict eos,
      double rho,
      double Ye,
      double T,
      double *restrict muhat,
      double *restrict mu_e,
      double *restrict mu_p,
      double *restrict mu_n,
      double *restrict X_n,
      double *restrict X_p) {
  BACKEND_STUB_UNUSED(eos);
  BACKEND_STUB_UNUSED(rho);
  BACKEND_STUB_UNUSED(Ye);
  BACKEND_STUB_UNUSED(T);
  BACKEND_STUB_UNUSED(muhat);
  BACKEND_STUB_UNUSED(mu_e);
  BACKEND_STUB_UNUSED(mu_p);
  BACKEND_STUB_UNUSED(mu_n);
  BACKEND_STUB_UNUSED(X_n);
  BACKEND_STUB_UNUSED(X_p);
  return ghl_error_used_disabled_hdf5;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_assemble_with_medium(
      const ghl_nrpyleakage_medium *medium,
      int channel_mask,
      double nu_x_multiplicity,
      double rho,
      double T,
      double Ye,
      double muhat,
      double mu_e,
      double mu_p,
      double mu_n,
      double X_n,
      double X_p,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double mismatch[ghl_m1_neutrino_species_count],
      bool mismatch_valid[ghl_m1_neutrino_species_count]) {
  BACKEND_STUB_UNUSED(medium);
  BACKEND_STUB_UNUSED(channel_mask);
  BACKEND_STUB_UNUSED(nu_x_multiplicity);
  BACKEND_STUB_UNUSED(rho);
  BACKEND_STUB_UNUSED(T);
  BACKEND_STUB_UNUSED(Ye);
  BACKEND_STUB_UNUSED(muhat);
  BACKEND_STUB_UNUSED(mu_e);
  BACKEND_STUB_UNUSED(mu_p);
  BACKEND_STUB_UNUSED(mu_n);
  BACKEND_STUB_UNUSED(X_n);
  BACKEND_STUB_UNUSED(X_p);
  BACKEND_STUB_UNUSED(rates);
  BACKEND_STUB_UNUSED(mismatch);
  BACKEND_STUB_UNUSED(mismatch_valid);
  return ghl_error_used_disabled_hdf5;
}

#undef BACKEND_STUB_UNUSED

#else

#include "ghl_m1_nrpyleakage_kernel.h"
#include "ghl_nrpyeos_tabulated.h"
#include "ghl_nrpyleakage.h"
#include <float.h>
#include <math.h>
#include <string.h>

static double species_lepton_weight(const ghl_m1_neutrino_species_t species) {
  static const double weights[ghl_m1_neutrino_species_count]
        = { [ghl_m1_neutrino_nue] = 1.0,
            [ghl_m1_neutrino_anue] = -1.0,
            [ghl_m1_neutrino_nux] = 0.0 };
  return weights[species];
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_initialize(void) { return ghl_success; }

ghl_error_codes_t ghl_m1_neutrino_rate_backend_temperature_from_eps(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Ye,
      const double eps,
      double *restrict T) {
  double candidate = *T;
  const ghl_error_codes_t error
        = ghl_tabulated_compute_T_from_eps(eos, rho, Ye, eps, &candidate);
  if(error != ghl_success) {
    return error;
  }
  if(!isfinite(candidate) || candidate <= 0.0) {
    return ghl_error_m1_microphysics_failure;
  }
  *T = candidate;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_thermo_from_T(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Ye,
      const double T,
      double *restrict muhat,
      double *restrict mu_e,
      double *restrict mu_p,
      double *restrict mu_n,
      double *restrict X_n,
      double *restrict X_p) {
  double candidate_muhat = 0.0, candidate_mu_e = 0.0, candidate_mu_p = 0.0;
  double candidate_mu_n = 0.0, candidate_X_n = 0.0, candidate_X_p = 0.0;
  ghl_error_codes_t error = ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T(
        eos, rho, Ye, T, &candidate_muhat, &candidate_mu_e, &candidate_mu_p,
        &candidate_mu_n, &candidate_X_n, &candidate_X_p);
  if(error != ghl_success) {
    return error;
  }
  if(!isfinite(candidate_mu_e) || !isfinite(candidate_mu_p) || !isfinite(candidate_mu_n)
     || !isfinite(candidate_muhat)) {
    return ghl_error_m1_microphysics_failure;
  }
  double normalized_X_n = candidate_X_n, normalized_X_p = candidate_X_p;
  error = ghl_m1_nrpyleakage_normalize_nucleon_fractions(
        candidate_X_n, candidate_X_p, &normalized_X_n, &normalized_X_p);
  if(error != ghl_success) {
    return ghl_error_m1_microphysics_failure;
  }
  *muhat = candidate_muhat;
  *mu_e = candidate_mu_e;
  *mu_p = candidate_mu_p;
  *mu_n = candidate_mu_n;
  *X_n = normalized_X_n;
  *X_p = normalized_X_p;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_rate_backend_assemble_with_medium(
      const ghl_nrpyleakage_medium *medium,
      const int channel_mask,
      const double nu_x_multiplicity,
      const double rho,
      const double T,
      const double Ye,
      const double muhat,
      const double mu_e,
      const double mu_p,
      const double mu_n,
      const double X_n,
      const double X_p,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double beta_kirchhoff_relative_mismatch[ghl_m1_neutrino_species_count],
      bool beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_species_count]) {

  ghl_m1_nrpyleakage_thermo_state thermo;
  ghl_error_codes_t err = ghl_m1_nrpyleakage_build_thermo_state_from_eos_quantities(
        rho, Ye, T, muhat, mu_e, mu_p, mu_n, X_n, X_p, &thermo);
  if(err != ghl_success) {
    return err;
  }

  if(medium != NULL) {
    thermo.medium = *medium;
  }

  const double eta[ghl_m1_nrpyleakage_species_count]
        = { (mu_e - muhat) / T, -(mu_e - muhat) / T, 0.0 };
  ghl_m1_nrpyleakage_raw_rates raw;
  err = ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
        &thermo, eta,
        channel_mask
              & ~(ghl_neutrino_rate_channel_inelastic_scattering
                  | ghl_neutrino_rate_channel_electron_inelastic_scattering),
        &raw);
  if(err != ghl_success) {
    return err;
  }
  /* The raw bridge exposes one unsummed heavy species.  The provider owns
   * the sole conversion to the configured four-flavor aggregate below. */

  const double L0 = NRPyLeakage_units_geom_to_cgs_L;
  const double t0 = NRPyLeakage_units_geom_to_cgs_T;
  const double E0
        = NRPyLeakage_units_geom_to_cgs_M * NRPyLeakage_c_light * NRPyLeakage_c_light;
  const double volume = L0 * L0 * L0;
  const double number_emissivity_conversion = volume * t0;
  const double energy_density_conversion = NRPyLeakage_MeV_to_erg * volume / E0;
  const double energy_emissivity_conversion = NRPyLeakage_MeV_to_erg * volume * t0 / E0;
  const int mask = channel_mask;

  const bool electron_pair = (mask & ghl_neutrino_rate_channel_pair) != 0;
  const double unblocked_pair_number
        = electron_pair
                ? (NRPyLeakage_beta * NRPyLeakage_C1pC2_nue_anue / 9.0)
                        * raw.species[0].J_eq_mev_cgs * raw.species[1].J_eq_mev_cgs
                : 0.0;

  ghl_pair_inverse_material inverse_material = { 0 };
  if(electron_pair) {
    inverse_material = ghl_pair_prepare_inverse_material(
          T, mu_e, unblocked_pair_number, raw.species[0].eta_N_pair_cgs);
    inverse_material.unblocked_number *= number_emissivity_conversion;
    inverse_material.mu_e *= energy_density_conversion / volume;
    inverse_material.temperature *= energy_density_conversion / volume;
  }

  for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    const ghl_m1_nrpyleakage_species_raw_rates *const rr = &raw.species[s];
    ghl_m1_neutrino_rates *const out = &rates[s];
    const double multiplicity = s == ghl_m1_neutrino_nux ? nu_x_multiplicity : 1.0;
    beta_kirchhoff_relative_mismatch[s] = 0.0;
    beta_kirchhoff_mismatch_valid[s] = false;
    *out = (ghl_m1_neutrino_rates){ 0 };
    out->species = (ghl_m1_neutrino_species_t)s;
    out->lepton_weight = species_lepton_weight(out->species);
    const double raw_n_eq = multiplicity * rr->n_eq_cgs * volume;
    const double raw_J_eq = multiplicity * rr->J_eq_mev_cgs * energy_density_conversion;
    /* Even when raw evaluation succeeds, moment products and unit conversion
     * must produce representable positive equilibrium targets. This provider
     * requires positive converted targets for the detailed-
     * balance divisions below; raw success alone does not satisfy that
     * requirement. */
    if(raw_n_eq <= 0.0 || raw_J_eq <= 0.0) {
      return ghl_error_m1_microphysics_failure;
    }
    /* Preserve the two raw FD moments.  The mean is derived from the same
     * converted targets so validation and detailed balance use one physical
     * equilibrium state. Unrepresentable targets are a provider-domain
     * failure, not a reason to substitute an energy floor. The final bundle
     * validation also checks finiteness and consistency. */
    out->n_eq = raw_n_eq;
    out->J_eq = raw_J_eq;
    out->mean_energy = out->J_eq / out->n_eq;

    if(s != ghl_m1_neutrino_nux) {
      const double beta = rr->eta_N_beta_cgs * number_emissivity_conversion;
      const double kirchhoff = rr->kappa_a_N_cc_cgs * L0 * out->n_eq;
      beta_kirchhoff_relative_mismatch[s]
            = fabs(beta - kirchhoff) / fmax(fmax(fabs(beta), fabs(kirchhoff)), DBL_MIN);
      beta_kirchhoff_mismatch_valid[s] = true;
    }

    double kappa_a_N = 0.0;
    double kappa_a_E = 0.0;
    if((mask & ghl_neutrino_rate_channel_charged_current) != 0
       && s != ghl_m1_neutrino_nux) {
      /* C_epsilon = j*(1-f)-chi*f = (j+chi)*(f_eq-f).
       * Detailed balance gives integral[(j+chi)*f_eq] = integral[j].
       * Hence the existing LTE-spectrum grey relaxation requires material
       * emission / equilibrium moment, NOT ordinary leakage absorption.
       * This fixes the normalization, but does not reconstruct an off-LTE
       * transported spectrum or change the legacy leakage coefficients. */
      out->kappa_a_N_cc
            = rr->eta_N_beta_unblocked_cgs * number_emissivity_conversion / out->n_eq;
      kappa_a_N += out->kappa_a_N_cc;
      kappa_a_E += rr->eta_E_beta_unblocked_mev_cgs * energy_emissivity_conversion
                   / out->J_eq;
    }

    if((mask & ghl_neutrino_rate_channel_pair) != 0 && s == ghl_m1_neutrino_nux) {
      const double eta_N_channel
            = multiplicity * rr->eta_N_pair_cgs * number_emissivity_conversion;
      const double eta_E_channel
            = multiplicity * rr->eta_E_pair_mev_cgs * energy_emissivity_conversion;
      kappa_a_N += eta_N_channel / out->n_eq;
      kappa_a_E += eta_E_channel / out->J_eq;
    }
    if((mask & ghl_neutrino_rate_channel_plasmon) != 0 && s == ghl_m1_neutrino_nux) {
      const double eta_N_channel
            = multiplicity * rr->eta_N_plasmon_cgs * number_emissivity_conversion;
      const double eta_E_channel
            = multiplicity * rr->eta_E_plasmon_mev_cgs * energy_emissivity_conversion;
      kappa_a_N += eta_N_channel / out->n_eq;
      kappa_a_E += eta_E_channel / out->J_eq;
    }
    if((mask & ghl_neutrino_rate_channel_bremsstrahlung) != 0
       && s == ghl_m1_neutrino_nux) {
      const double eta_N_channel
            = multiplicity * rr->eta_N_brems_cgs * number_emissivity_conversion;
      const double eta_E_channel
            = multiplicity * rr->eta_E_brems_mev_cgs * energy_emissivity_conversion;
      kappa_a_N += eta_N_channel / out->n_eq;
      kappa_a_E += eta_E_channel / out->J_eq;
    }

    /* Electron-flavor emission remains separate from the aggregate
     * charged-current/scattering coefficients.  The raw adapter supplies a
     * common number emissivity for the electron pair; copy both raw number
     * and energy rates without rebuilding either from a grey opacity. */
    if(s != ghl_m1_neutrino_nux) {
      if((mask & ghl_neutrino_rate_channel_pair) != 0) {
        out->eta_N_pair[ghl_m1_neutrino_pair_process_pair]
              = rr->eta_N_pair_cgs * number_emissivity_conversion;
        out->eta_E_pair[ghl_m1_neutrino_pair_process_pair]
              = rr->eta_E_pair_mev_cgs * energy_emissivity_conversion;
        if(rr->eta_N_pair_cgs > 0.0 || inverse_material.unblocked_number > 0.0) {
          out->annihilation_vacuum = raw.annihilation_vacuum;
          out->inverse_annihilation = inverse_material;
          if(inverse_material.unblocked_number == 0.0) {
            out->annihilation_number_unblocking_excess
                  = ghl_pair_number_unblocking_excess(
                        unblocked_pair_number, rr->eta_N_pair_cgs);
          }
          if(s == ghl_m1_neutrino_nue
             && (inverse_material.unblocked_number > 0.0
                 || out->annihilation_number_unblocking_excess > 0.0)) {
            /* n_geom = volume*n_cgs and J_geom = energy_density_conversion*J_cgs. */
            out->annihilation_number_blocking_scale
                  = ghl_pair_number_blocking_scale_cgs(T, mu_e)
                    * (sqrt(energy_density_conversion) / L0);
          }
          double F4 = rr->F4;
          /* Pair-only masks do not otherwise prepare the scattering moment. */
          if(F4 == 0.0 && (mask & ghl_neutrino_rate_channel_nucleon_scattering) == 0) {
            (void)NRPyLeakage_Fermi_Dirac_integrals(4, eta[s], &F4);
          }
          const double width = (rr->F2 / rr->F3) * (F4 / rr->F3);
          if(isfinite(width) && width >= 1.0) {
            out->annihilation_equilibrium_width = width;
            if(inverse_material.unblocked_number == 0.0
               && rr->eta_E_pair_mev_cgs > 0.0) {
              const double unblocked_energy
                    = unblocked_pair_number * (rr->J_eq_mev_cgs / rr->n_eq_cgs) * width;
              const double ratio = unblocked_energy / rr->eta_E_pair_mev_cgs;
              if(isfinite(ratio) && ratio > 0.0) {
                out->annihilation_unblocked_energy_ratio = ratio;
              }
            }
          }
        }
      }
      if((mask & ghl_neutrino_rate_channel_plasmon) != 0) {
        out->eta_N_pair[ghl_m1_neutrino_pair_process_plasmon]
              = rr->eta_N_plasmon_cgs * number_emissivity_conversion;
        out->eta_E_pair[ghl_m1_neutrino_pair_process_plasmon]
              = rr->eta_E_plasmon_mev_cgs * energy_emissivity_conversion;
      }
      if((mask & ghl_neutrino_rate_channel_bremsstrahlung) != 0) {
        out->eta_N_pair[ghl_m1_neutrino_pair_process_bremsstrahlung]
              = rr->eta_N_brems_cgs * number_emissivity_conversion;
        out->eta_E_pair[ghl_m1_neutrino_pair_process_bremsstrahlung]
              = rr->eta_E_brems_mev_cgs * energy_emissivity_conversion;
      }
    }

    out->kappa_a_N = kappa_a_N;
    out->kappa_a_E = kappa_a_E;
    if((mask & ghl_neutrino_rate_channel_nucleon_scattering) != 0) {
      out->kappa_s = L0 * (rr->kappa_s_E_neutron_cgs + rr->kappa_s_E_proton_cgs);
      if(rr->kappa_s_E_heavy_cgs > 0.0) {
        out->kappa_s += L0 * rr->kappa_s_E_heavy_cgs;
      }
    }
    out->kappa_tr = out->kappa_a_E + out->kappa_s;
    out->eta_N = out->kappa_a_N * out->n_eq;
    out->eta_E = out->kappa_a_E * out->J_eq;
    out->eta_N_cc = out->kappa_a_N_cc * out->n_eq;
    out->spectral = rr->spectral;
    const int inelastic_channel[] = {
      [ghl_m1_neutrino_nue] = ghl_neutrino_rate_channel_nue_inelastic_scattering,
      [ghl_m1_neutrino_anue] = ghl_neutrino_rate_channel_anue_inelastic_scattering,
      [ghl_m1_neutrino_nux] = ghl_neutrino_rate_channel_inelastic_scattering,
    };
    out->inelastic_scattering = (mask & inelastic_channel[s]) != 0;
    if(out->inelastic_scattering) {
      /* Calibrate the FD scattering coordinates to the provider's LTE moments. */
      out->spectral.available = true;
      out->spectral.temperature_MeV = T;
      out->spectral.mu_e_MeV = mu_e;
      double fd_number, fd_energy;
      if(ghl_m1_neutrino_inelastic_equilibrium_moments(
               T, eta[s], multiplicity, &fd_number, &fd_energy)
         != ghl_success) {
        return ghl_error_m1_microphysics_failure;
      }
      out->inelastic_number_scale = out->n_eq / fd_number;
      out->inelastic_energy_scale = out->J_eq / fd_energy;
    }
  }
  return ghl_success;
}

#endif /* GHL_DISABLE_HDF5 */

ghl_error_codes_t ghl_m1_neutrino_rate_backend_assemble(
      int channel_mask,
      double nu_x_multiplicity,
      double rho,
      double T,
      double Ye,
      double muhat,
      double mu_e,
      double mu_p,
      double mu_n,
      double X_n,
      double X_p,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double beta_kirchhoff_relative_mismatch[ghl_m1_neutrino_species_count],
      bool beta_kirchhoff_mismatch_valid[ghl_m1_neutrino_species_count]) {
  return ghl_m1_neutrino_rate_backend_assemble_with_medium(
        NULL, channel_mask, nu_x_multiplicity, rho, T, Ye, muhat, mu_e, mu_p, mu_n, X_n,
        X_p, rates, beta_kirchhoff_relative_mismatch, beta_kirchhoff_mismatch_valid);
}
