#include "ghl_m1_neutrino_inelastic.h"
#include "ghl_m1_neutrino_rate_backend.h"
#include "ghl_neutrino_rate_provider_private.h"
#include "ghl_nrpyeos_tabulated.h"
#include <math.h>
#include <string.h>

void ghl_neutrino_rate_provider_cache_initialize(
      ghl_neutrino_rate_provider_cache *restrict cache) {
  if(cache != NULL) {
    *cache = (ghl_neutrino_rate_provider_cache){ 0 };
  }
}

ghl_error_codes_t ghl_neutrino_rate_provider_initialize_nrpyleakage(
      ghl_neutrino_rate_provider_context *restrict provider) {
  if(provider == NULL) {
    return ghl_error_m1_null_pointer;
  }
#ifdef GHL_DISABLE_HDF5
  return ghl_m1_neutrino_rate_backend_initialize();
#else
  /* The enabled backend initializer is a pure, unconditional success. */
  memset(provider, 0, sizeof(*provider));
  provider->channel_mask
        = ghl_neutrino_rate_channel_charged_current
          | ghl_neutrino_rate_channel_nucleon_scattering | ghl_neutrino_rate_channel_pair
          | ghl_neutrino_rate_channel_bremsstrahlung | ghl_neutrino_rate_channel_plasmon;
  /* Both policies are contiguous from zero. Unsigned bounds reject negative
   * casts as well as values above the supported policy range. */
  provider->failure_policy = ghl_neutrino_rate_failure_return_error;
  provider->table_bounds_policy = ghl_neutrino_rate_table_bounds_return_error;
  provider->nu_x_multiplicity = 4.0;
  provider->medium.pair_inverse = ghl_pair_inverse_disable_bremsstrahlung;
  provider->eos_generation = 0;
  provider->equilibrium_recovery_rate = 1.0;
  return ghl_success;
#endif
}

ghl_error_codes_t ghl_neutrino_rate_provider_initialize_default(
      ghl_neutrino_rate_provider_context *restrict provider) {
  const ghl_error_codes_t error
        = ghl_neutrino_rate_provider_initialize_nrpyleakage(provider);
#ifdef GHL_DISABLE_HDF5
  /* The disabled backend initializer fails for every argument, so the
   * inelastic channel and omission defaults cannot apply in this
   * configuration. Argument and error behavior is unchanged. */
  return error;
#else
  if(error == ghl_success) {
    /* Omit electron-flavor emission and inverse loss together to retain
     * LTE balance while the off-equilibrium rates await validation. */
    provider->channel_mask
          &= ~(ghl_neutrino_rate_channel_pair | ghl_neutrino_rate_channel_plasmon
               | ghl_neutrino_rate_channel_bremsstrahlung);
    provider->channel_mask |= ghl_neutrino_rate_channel_heavy_pair
                              | ghl_neutrino_rate_channel_heavy_plasmon
                              | ghl_neutrino_rate_channel_heavy_bremsstrahlung
                              | ghl_neutrino_rate_channel_inelastic_scattering;
    provider->medium.disable_nc_recoil = true;
    provider->omit_heavy_inelastic_outside_material_domain = true;
  }
  return error;
#endif
}

static ghl_error_codes_t validate_provider_context(
      const ghl_neutrino_rate_provider_context *restrict provider,
      const ghl_eos_parameters *restrict eos) {
  const int valid_channels = m1_material_channels
                             | ghl_neutrino_rate_channel_inelastic_scattering
                             | ghl_neutrino_rate_channel_electron_inelastic_scattering;
  if(!isfinite(provider->nu_x_multiplicity) || provider->nu_x_multiplicity != 4.0
     || (provider->channel_mask & ~valid_channels) != 0
     || !ghl_pair_inverse_valid(provider->medium.pair_inverse)
     || (unsigned)provider->failure_policy
              > (unsigned)ghl_neutrino_rate_failure_equilibrium
     || (unsigned)provider->table_bounds_policy
              > (unsigned)ghl_neutrino_rate_table_bounds_clamp
     || !isfinite(provider->equilibrium_recovery_rate)
     || provider->equilibrium_recovery_rate <= 0.0) {
    return ghl_error_m1_microphysics_failure;
  }
  if(provider->medium_eos_adapter == NULL
     && provider->medium_eos_adapter_context != NULL) {
    return ghl_error_m1_microphysics_failure;
  }
#ifdef GHL_DISABLE_HDF5
  /* Context validation precedes the disabled-backend error; EOS and primitive
   * validation, cache lookup, and recovery never run in this configuration. */
  (void)eos;
  return ghl_m1_neutrino_rate_backend_initialize();
#else
  if(eos == NULL || eos->eos_type != ghl_eos_tabulated
     || eos->table_type == ghl_eos_table_unknown) {
    return ghl_error_m1_microphysics_failure;
  }
  if((provider->medium.use_coherent_scattering || provider->medium.use_alpha_scattering)
     && (provider->channel_mask & m1_nuclei)
     && (eos->table_all == NULL || eos->N_rho < 2 || eos->N_T < 2 || eos->N_Ye < 2)) {
    return ghl_error_nrpyleakage_medium_unavailable;
  }
  return ghl_success;
#endif
}

#ifndef GHL_DISABLE_HDF5
/* Table-backed cache, thermodynamics, and recovery implementation. */
static bool same_medium_selection(
      const ghl_nrpyleakage_medium *lhs,
      const ghl_nrpyleakage_medium *rhs) {
  return lhs->use_decay == rhs->use_decay
         && lhs->use_coherent_scattering == rhs->use_coherent_scattering
         && lhs->use_alpha_scattering == rhs->use_alpha_scattering
         && lhs->disable_nc_recoil == rhs->disable_nc_recoil
         && lhs->disable_nucleon_blocking == rhs->disable_nucleon_blocking
         && lhs->disable_reaction_shift == rhs->disable_reaction_shift
         && lhs->pair_inverse == rhs->pair_inverse
         && lhs->disable_pair_vacancy == rhs->disable_pair_vacancy
         && lhs->disable_pair_energy_asymmetry == rhs->disable_pair_energy_asymmetry;
}

bool ghl_neutrino_rate_provider_same_configuration(
      const ghl_neutrino_rate_provider_context *restrict lhs,
      const ghl_neutrino_rate_provider_context *restrict rhs) {
  /* Require the complete provider snapshot to match before cache reuse. */
  return lhs->channel_mask == rhs->channel_mask
         && lhs->disable_stimulated_absorption == rhs->disable_stimulated_absorption
         && lhs->failure_policy == rhs->failure_policy
         && lhs->table_bounds_policy == rhs->table_bounds_policy
         && lhs->omit_heavy_inelastic_outside_material_domain
                  == rhs->omit_heavy_inelastic_outside_material_domain
         && lhs->nu_x_multiplicity == rhs->nu_x_multiplicity
         && lhs->eos_generation == rhs->eos_generation
         && lhs->equilibrium_recovery_rate == rhs->equilibrium_recovery_rate
         && same_medium_selection(&lhs->medium, &rhs->medium)
         && lhs->medium_eos_adapter == rhs->medium_eos_adapter
         && lhs->medium_eos_adapter_context == rhs->medium_eos_adapter_context;
}

static bool same_medium_packet(
      const ghl_nrpyleakage_medium *restrict lhs,
      const ghl_nrpyleakage_medium *restrict rhs) {
  return same_medium_selection(lhs, rhs) && lhs->has_X_a == rhs->has_X_a
         && (!lhs->has_X_a || lhs->X_a == rhs->X_a) && lhs->has_X_h == rhs->has_X_h
         && (!lhs->has_X_h || lhs->X_h == rhs->X_h) && lhs->has_Abar == rhs->has_Abar
         && (!lhs->has_Abar || lhs->Abar == rhs->Abar) && lhs->has_Zbar == rhs->has_Zbar
         && (!lhs->has_Zbar || lhs->Zbar == rhs->Zbar);
}

static bool same_provenance(
      const ghl_neutrino_rate_provider_cache *restrict cache,
      const ghl_neutrino_rate_provider_context *restrict provider,
      const ghl_eos_parameters *restrict eos) {
  return cache != NULL && cache->eos_snapshot == eos
         && ghl_neutrino_rate_provider_same_configuration(
               &cache->provider_snapshot, provider);
}

static bool same_thermo_key(
      const ghl_neutrino_rate_provider_cache *restrict cache,
      const ghl_neutrino_rate_provider_context *restrict provider,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double T,
      const double Ye) {
  /* A thermodynamic cache hit requires provenance, validity, and all keys. */
  return same_provenance(cache, provider, eos) && cache->thermo_valid
         && cache->thermo_rho == rho && cache->thermo_T == T && cache->thermo_Ye == Ye;
}

static bool same_rates_key(
      const ghl_neutrino_rate_provider_cache *restrict cache,
      const ghl_neutrino_rate_provider_context *restrict provider,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double T,
      const double Ye,
      const ghl_nrpyleakage_medium *restrict medium) {
  /* Final rates have their own validity flag and primitive keys. */
  return same_provenance(cache, provider, eos) && cache->rates_valid && cache->rho == rho
         && cache->T == T && cache->Ye == Ye
         && same_medium_packet(&cache->rate_medium_snapshot, medium);
}

static ghl_error_codes_t resolve_medium_packet(
      const ghl_neutrino_rate_provider_context *restrict provider,
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double T,
      const double Ye,
      ghl_nrpyleakage_medium *restrict medium) {
  *medium = provider->medium;
  if(provider->medium_eos_adapter == NULL) {
    medium->has_X_h = medium->has_Abar = medium->has_Zbar = medium->has_X_a = false;
    return ghl_success;
  }
  const ghl_error_codes_t error = provider->medium_eos_adapter(
        eos, rho, T, Ye, provider->medium_eos_adapter_context, medium);
  if(error != ghl_success) {
    return error;
  }
  /* Only the provider context controls which reactions and corrections run. */
  if(!same_medium_selection(medium, &provider->medium)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  return ghl_success;
}

static ghl_error_codes_t validate_inputs(
      const ghl_neutrino_rate_provider_context *restrict provider,
      ghl_neutrino_rate_provider_diagnostics *restrict diagnostics,
      const ghl_eos_parameters *restrict eos,
      double *restrict rho,
      double *restrict T,
      double *restrict Ye) {
  if(!isfinite(*rho) || !isfinite(*Ye) || *rho <= 0.0 || *Ye < 0.0 || *Ye > 1.0) {
    return ghl_error_m1_microphysics_failure;
  }
  bool out_of_bounds = false;
  const double rho_lo = eos->table_rho_min > 0.0 ? eos->table_rho_min : eos->rho_min;
  const double rho_hi = eos->table_rho_max > 0.0 ? eos->table_rho_max : eos->rho_max;
  const double T_lo = eos->table_T_min > 0.0 ? eos->table_T_min : eos->T_min;
  const double T_hi = eos->table_T_max > 0.0 ? eos->table_T_max : eos->T_max;
  const double Ye_lo = (eos->table_Y_e_min > 0.0
                        || (eos->table_Y_e_min == 0.0 && eos->table_Y_e_max > 0.0))
                             ? eos->table_Y_e_min
                             : eos->Y_e_min;
  const double Ye_hi = eos->table_Y_e_max > 0.0 ? eos->table_Y_e_max : eos->Y_e_max;
  if(!isfinite(rho_lo) || !isfinite(rho_hi) || rho_lo <= 0.0 || rho_lo >= rho_hi
     || !isfinite(T_lo) || !isfinite(T_hi) || T_lo <= 0.0 || T_lo >= T_hi
     || !isfinite(Ye_lo) || !isfinite(Ye_hi) || Ye_lo < 0.0 || Ye_hi > 1.0
     || Ye_lo >= Ye_hi) {
    return ghl_error_m1_microphysics_failure;
  }
  out_of_bounds = *rho < rho_lo || *rho > rho_hi || *T < T_lo || *T > T_hi || *Ye < Ye_lo
                  || *Ye > Ye_hi;
  if(!out_of_bounds) {
    return ghl_success;
  }
  if(diagnostics != NULL) {
    diagnostics->table_bound_hits++;
  }
  if(provider->table_bounds_policy != ghl_neutrino_rate_table_bounds_clamp) {
    return ghl_error_m1_microphysics_failure;
  }
  *rho = ghl_clamp(*rho, rho_lo, rho_hi);
  *T = ghl_clamp(*T, T_lo, T_hi);
  *Ye = ghl_clamp(*Ye, Ye_lo, Ye_hi);
  if(diagnostics != NULL) {
    diagnostics->clamped_inputs++;
  }
  return ghl_success;
}

static ghl_error_codes_t compute_thermo(
      const ghl_neutrino_rate_provider_context *restrict provider,
      const ghl_neutrino_rate_provider_cache *restrict cache,
      ghl_neutrino_rate_provider_diagnostics *restrict diagnostics,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims,
      double *restrict rho,
      double *restrict T,
      double *restrict Ye,
      double *restrict muhat,
      double *restrict mu_e,
      double *restrict mu_p,
      double *restrict mu_n,
      double *restrict X_n,
      double *restrict X_p) {
  *rho = prims->rho;
  *Ye = prims->Y_e;
  *T = prims->temperature;
  if(!isfinite(*T) || *T <= 0.0) {
    const double T_lo = eos->table_T_min > 0.0 ? eos->table_T_min : eos->T_min;
    const double T_hi = eos->table_T_max > 0.0 ? eos->table_T_max : eos->T_max;
    if(!isfinite(T_lo) || !isfinite(T_hi) || T_lo <= 0.0 || T_lo >= T_hi
       || !isfinite(prims->eps)) {
      return ghl_error_m1_microphysics_failure;
    }
    *T = exp(0.5 * (log(T_lo) + log(T_hi)));
    ghl_error_codes_t error = validate_inputs(provider, diagnostics, eos, rho, T, Ye);
    if(error != ghl_success) {
      return error;
    }
    error = ghl_m1_neutrino_rate_backend_temperature_from_eps(
          eos, *rho, *Ye, prims->eps, T);
    if(error != ghl_success) {
      return error;
    }
  }
  ghl_error_codes_t error = validate_inputs(provider, diagnostics, eos, rho, T, Ye);
  if(error != ghl_success) {
    return error;
  }

  if(same_thermo_key(cache, provider, eos, *rho, *T, *Ye)) {
    *muhat = cache->muhat;
    *mu_e = cache->mu_e;
    *mu_p = cache->mu_p;
    *mu_n = cache->mu_n;
    *X_n = cache->X_n;
    *X_p = cache->X_p;
    return ghl_success;
  }

  return ghl_m1_neutrino_rate_backend_thermo_from_T(
        eos, *rho, *Ye, *T, muhat, mu_e, mu_p, mu_n, X_n, X_p);
}

static ghl_error_codes_t publish_recovered_rates(
      const ghl_m1_neutrino_rates candidate[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]) {
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    const ghl_error_codes_t error
          = ghl_m1_validate_neutrino_rates(&candidate[species], NULL);
    /* Equilibrium recovery scales the assembled targets by the configured
     * recovery rate; finite factors can still overflow during that scaling. */
    if(error != ghl_success) {
      return error;
    }
  }
  memcpy(
        rates, candidate, sizeof(ghl_m1_neutrino_rates) * ghl_m1_neutrino_species_count);
  return ghl_success;
}

static void record_failure(
      ghl_neutrino_rate_provider_diagnostics *restrict diagnostics,
      const ghl_error_codes_t error) {
  if(diagnostics != NULL) {
    diagnostics->failures++;
    diagnostics->last_error = error;
  }
}

static ghl_error_codes_t recover_failure(
      const ghl_neutrino_rate_provider_context *restrict provider,
      ghl_neutrino_rate_provider_diagnostics *restrict diagnostics,
      const double rho,
      const double T,
      const double Ye,
      const double muhat,
      const double mu_e,
      const double mu_p,
      const double mu_n,
      const double X_n,
      const double X_p,
      const ghl_error_codes_t original_error,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]) {
  record_failure(diagnostics, original_error);
  if(provider->failure_policy == ghl_neutrino_rate_failure_return_error) {
    return original_error;
  }

  ghl_m1_neutrino_rates candidate[ghl_m1_neutrino_species_count];
  double mismatch[ghl_m1_neutrino_species_count] = { 0.0 };
  bool mismatch_valid[ghl_m1_neutrino_species_count] = { false };
  const ghl_error_codes_t target_error = ghl_m1_neutrino_rate_backend_assemble(
        0, provider->nu_x_multiplicity, rho, T, Ye, muhat, mu_e, mu_p, mu_n, X_n, X_p,
        candidate, mismatch, mismatch_valid);
  /* A failed primary assembly does not guarantee representable mask-zero
   * targets; underflow in the same thermodynamics can reject recovery too. */
  if(target_error != ghl_success) {
    return original_error;
  }
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    if(ghl_m1_validate_neutrino_rates(&candidate[species], NULL) != ghl_success) {
      return original_error;
    }
  }

  bool has_equilibrium_relaxation = false;
  if(provider->failure_policy == ghl_neutrino_rate_failure_equilibrium) {
    const int heavy_thermal_channels = m1_heavy_pair | m1_heavy_plasmon | m1_heavy_brems;
    for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
      const int capture = species == ghl_m1_neutrino_nue ? m1_beta_nue : m1_beta_anue;
      const int electron_channels
            = capture | (provider->medium.use_decay ? m1_decay : 0);
      const int channels = species == ghl_m1_neutrino_nux ? heavy_thermal_channels
                                                          : electron_channels;
      if(!(provider->channel_mask & channels)) {
        continue;
      }
      has_equilibrium_relaxation = true;
      ghl_m1_neutrino_rates *const rate = &candidate[species];
      rate->kappa_a_N = provider->equilibrium_recovery_rate;
      rate->kappa_a_E = provider->equilibrium_recovery_rate;
      rate->kappa_tr = rate->kappa_a_E;
      rate->eta_N = rate->kappa_a_N * rate->n_eq;
      rate->eta_E = rate->kappa_a_E * rate->J_eq;
      if(rate->lepton_weight != 0.0) {
        rate->kappa_a_N_cc = provider->equilibrium_recovery_rate;
        rate->eta_N_cc = rate->kappa_a_N_cc * rate->n_eq;
      }
    }
  }

  /* The configured equilibrium scaling above can produce invalid rates;
   * validate the final recovery candidate before publishing any species. */
  if(publish_recovered_rates(candidate, rates) != ghl_success) {
    return original_error;
  }
  if(diagnostics != NULL) {
    memcpy(diagnostics->beta_kirchhoff_relative_mismatch, mismatch, sizeof(mismatch));
    memcpy(
          diagnostics->beta_kirchhoff_mismatch_valid, mismatch_valid,
          sizeof(mismatch_valid));
    if(!has_equilibrium_relaxation) {
      diagnostics->transparent_recoveries++;
      diagnostics->last_recovery = ghl_neutrino_rate_recovery_transparent;
    }
    else {
      diagnostics->equilibrium_recoveries++;
      diagnostics->last_recovery = ghl_neutrino_rate_recovery_equilibrium;
    }
  }
  return original_error;
}

#endif

#ifdef GHL_DISABLE_HDF5
/* Preserve the public failure boundary without compiling unavailable table
 * operations. Required-pointer errors leave diagnostics unchanged; valid
 * pointers reset recovery before context/backend validation. */
ghl_error_codes_t ghl_neutrino_rate_provider_compute_cell(
      const ghl_neutrino_rate_provider_context *restrict provider,
      ghl_neutrino_rate_provider_cache *restrict cache,
      ghl_neutrino_rate_provider_diagnostics *restrict diagnostics,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]) {
  (void)cache;
  if(provider == NULL || prims == NULL || rates == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(diagnostics != NULL) {
    diagnostics->last_recovery = ghl_neutrino_rate_recovery_none;
  }
  const ghl_error_codes_t error = validate_provider_context(provider, eos);
  if(diagnostics != NULL) {
    diagnostics->failures++;
    diagnostics->last_error = error;
  }
  return error;
}
#else
ghl_error_codes_t ghl_neutrino_rate_provider_compute_cell(
      const ghl_neutrino_rate_provider_context *restrict provider,
      ghl_neutrino_rate_provider_cache *restrict cache,
      ghl_neutrino_rate_provider_diagnostics *restrict diagnostics,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims,
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]) {
  if(provider == NULL || prims == NULL || rates == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(diagnostics != NULL) {
    diagnostics->last_recovery = ghl_neutrino_rate_recovery_none;
  }
  const ghl_error_codes_t context_error = validate_provider_context(provider, eos);
  if(context_error != ghl_success) {
    if(diagnostics != NULL) {
      diagnostics->failures++;
      diagnostics->last_error = context_error;
    }
    return context_error;
  }
  if(diagnostics != NULL) {
    diagnostics->active_channel_mask = provider->channel_mask;
    diagnostics->last_error = ghl_success;
  }

  double rho = 0.0, T = 0.0, Ye = 0.0;
  double muhat = 0.0, mu_e = 0.0, mu_p = 0.0, mu_n = 0.0;
  double X_n = 0.0, X_p = 0.0;
  ghl_error_codes_t error = compute_thermo(
        provider, cache, diagnostics, eos, prims, &rho, &T, &Ye, &muhat, &mu_e, &mu_p,
        &mu_n, &X_n, &X_p);
  if(error != ghl_success) {
    record_failure(diagnostics, error);
    return error;
  }

  /* Resolve state-dependent medium data after the final evaluated coordinates
   * and physical thermodynamics are known. Run the callback before the rate
   * cache lookup so changed outputs cannot reuse stale rates. */
  ghl_nrpyleakage_medium resolved_medium;
  error = resolve_medium_packet(provider, eos, rho, T, Ye, &resolved_medium);
  if(error != ghl_success) {
    return recover_failure(
          provider, diagnostics, rho, T, Ye, muhat, mu_e, mu_p, mu_n, X_n, X_p, error,
          rates);
  }

  ghl_m1_neutrino_rates candidate_rates[ghl_m1_neutrino_species_count];
  double candidate_mismatch[ghl_m1_neutrino_species_count] = { 0.0 };
  bool candidate_mismatch_valid[ghl_m1_neutrino_species_count] = { false };
  const bool cache_hit
        = same_rates_key(cache, provider, eos, rho, T, Ye, &resolved_medium);
  if(cache_hit) {
    if(diagnostics != NULL) {
      diagnostics->cache_hits++;
    }
  }
  else {
    if(diagnostics != NULL) {
      diagnostics->cache_misses++;
    }
    ghl_nrpyleakage_medium local_medium = resolved_medium;
    local_medium.use_coherent_scattering
          = local_medium.use_coherent_scattering && (provider->channel_mask & m1_nuclei);
    local_medium.use_alpha_scattering
          = local_medium.use_alpha_scattering && (provider->channel_mask & m1_nuclei);
    if(local_medium.use_coherent_scattering || local_medium.use_alpha_scattering) {
      const bool heavy = local_medium.use_coherent_scattering;
      const bool need_heavy_species
            = heavy && (!local_medium.has_X_h || local_medium.X_h > 0.0);
      const struct {
        int key;
        bool needed;
        bool *present;
        double *value;
      } fields[] = {
        { NRPyEOS_X_h_key, heavy, &local_medium.has_X_h, &local_medium.X_h },
        { NRPyEOS_Abar_key, need_heavy_species, &local_medium.has_Abar,
          &local_medium.Abar },
        { NRPyEOS_Zbar_key, need_heavy_species, &local_medium.has_Zbar,
          &local_medium.Zbar },
        { NRPyEOS_X_a_key, local_medium.use_alpha_scattering, &local_medium.has_X_a,
          &local_medium.X_a },
      };
      int keys[4], indices[4], count = 0;
      for(int i = 0; i < 4; ++i) {
        if(fields[i].needed && !*fields[i].present) {
          keys[count] = fields[i].key;
          indices[count++] = i;
        }
      }
      if(count > 0) {
        double composition[4];
        error = NRPyEOS_from_rho_Ye_T_interpolate_n_quantities(
              eos, count, rho, Ye, T, keys, composition);
        if(error != ghl_success) {
          return recover_failure(
                provider, diagnostics, rho, T, Ye, muhat, mu_e, mu_p, mu_n, X_n, X_p,
                error, rates);
        }
        for(int i = 0; i < count; ++i) {
          *fields[indices[i]].present = true;
          *fields[indices[i]].value = composition[i];
        }
      }
    }
    int active_mask = provider->channel_mask;
    if(provider->omit_heavy_inelastic_outside_material_domain
       && (active_mask & ghl_neutrino_rate_channel_inelastic_scattering)
       && !ghl_m1_neutrino_heavy_inelastic_material_supported(mu_e / T)) {
      active_mask &= ~ghl_neutrino_rate_channel_inelastic_scattering;
    }
    /* A later cache hit may request the mismatch even if this call does not. */
    const bool need_mismatch = cache != NULL || diagnostics != NULL;
    error = ghl_m1_neutrino_rate_backend_assemble_with_medium(
          &local_medium, provider->disable_stimulated_absorption, active_mask,
          provider->nu_x_multiplicity, rho, T, Ye, muhat, mu_e, mu_p, mu_n, X_n, X_p,
          candidate_rates, need_mismatch ? candidate_mismatch : NULL,
          need_mismatch ? candidate_mismatch_valid : NULL);
    if(error != ghl_success) {
      return recover_failure(
            provider, diagnostics, rho, T, Ye, muhat, mu_e, mu_p, mu_n, X_n, X_p, error,
            rates);
    }
    candidate_rates[ghl_m1_neutrino_nux].omit_inelastic_outside_radiation_domain
          = provider->omit_heavy_inelastic_outside_material_domain
            && candidate_rates[ghl_m1_neutrino_nux].inelastic_scattering;
  }
  /* A hit can validate the stored bundle directly. Publish only after all
   * species pass the same checks as a fresh assembly. */
  const ghl_m1_neutrino_rates *result_rates = cache_hit ? cache->rates : candidate_rates;
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    error = ghl_m1_validate_neutrino_rates(&result_rates[species], NULL);
    /* Fresh and cached bundles share this validation, including the required
     * rounding mode, so a cache hit cannot publish what a fresh calculation
     * would reject. */
    if(error != ghl_success) {
      return recover_failure(
            provider, diagnostics, rho, T, Ye, muhat, mu_e, mu_p, mu_n, X_n, X_p, error,
            rates);
    }
  }

  if(cache != NULL && !cache_hit) {
    /* All error exits precede this point. Fill the caller's cache directly
     * with the validated thermodynamics and material rates. */
    cache->thermo_valid = true;
    cache->thermo_rho = rho;
    cache->thermo_T = T;
    cache->thermo_Ye = Ye;
    cache->rates_valid = true;
    cache->rho = rho;
    cache->T = T;
    cache->Ye = Ye;
    cache->muhat = muhat;
    cache->mu_e = mu_e;
    cache->mu_p = mu_p;
    cache->mu_n = mu_n;
    cache->X_n = X_n;
    cache->X_p = X_p;
    memcpy(cache->rates, candidate_rates, sizeof(cache->rates));
    memcpy(
          cache->beta_kirchhoff_relative_mismatch, candidate_mismatch,
          sizeof(candidate_mismatch));
    memcpy(
          cache->beta_kirchhoff_mismatch_valid, candidate_mismatch_valid,
          sizeof(candidate_mismatch_valid));
    cache->rate_medium_snapshot = resolved_medium;
    cache->provider_snapshot = *provider;
    cache->eos_snapshot = eos;
  }
  memcpy(rates, result_rates, sizeof(candidate_rates));
  if(diagnostics != NULL) {
    diagnostics->heavy_inelastic_omitted
          = (provider->channel_mask & ghl_neutrino_rate_channel_inelastic_scattering)
            && !result_rates[ghl_m1_neutrino_nux].inelastic_scattering;
    if(diagnostics->heavy_inelastic_omitted) {
      diagnostics->active_channel_mask
            &= ~ghl_neutrino_rate_channel_inelastic_scattering;
    }
    memcpy(
          diagnostics->beta_kirchhoff_relative_mismatch,
          cache_hit ? cache->beta_kirchhoff_relative_mismatch : candidate_mismatch,
          sizeof(candidate_mismatch));
    memcpy(
          diagnostics->beta_kirchhoff_mismatch_valid,
          cache_hit ? cache->beta_kirchhoff_mismatch_valid : candidate_mismatch_valid,
          sizeof(candidate_mismatch_valid));
  }
  return ghl_success;
}

#endif

ghl_error_codes_t ghl_neutrino_rate_provider_compute_cell_with_inelastic_coefficients(
      const ghl_neutrino_rate_provider_context *restrict provider,
      ghl_neutrino_rate_provider_cache *restrict cache,
      ghl_neutrino_rate_provider_diagnostics *restrict diagnostics,
      const ghl_eos_parameters *restrict eos,
      const ghl_primitive_quantities *restrict prims,
      const double J[ghl_m1_neutrino_species_count],
      const double n_com[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_inelastic_coefficients
            coefficients[ghl_m1_neutrino_species_count]) {
  if(J == NULL || n_com == NULL || rates == NULL || coefficients == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_rates material[ghl_m1_neutrino_species_count];
  ghl_error_codes_t error = ghl_neutrino_rate_provider_compute_cell(
        provider, cache, diagnostics, eos, prims, material);
#ifdef GHL_DISABLE_HDF5
  /* The table-backed material provider fails for every argument in a no-HDF5
   * build, so the inelastic coefficient evaluation below cannot succeed in
   * this configuration. Argument and error behavior is unchanged. */
  return error;
#else
  if(error != ghl_success) {
    return error;
  }
  ghl_m1_neutrino_inelastic_coefficients result[ghl_m1_neutrino_species_count] = { 0 };
  if(material[ghl_m1_neutrino_nue].inelastic_scattering
     || material[ghl_m1_neutrino_anue].inelastic_scattering) {
    error = ghl_m1_neutrino_inelastic_coefficients_pair_validated(
          &material[ghl_m1_neutrino_nue], J[ghl_m1_neutrino_nue],
          n_com[ghl_m1_neutrino_nue], &material[ghl_m1_neutrino_anue],
          J[ghl_m1_neutrino_anue], n_com[ghl_m1_neutrino_anue], result);
    if(error != ghl_success) {
      return error;
    }
  }
  error = ghl_m1_neutrino_inelastic_coefficients_validated(
        &material[ghl_m1_neutrino_nux], J[ghl_m1_neutrino_nux],
        n_com[ghl_m1_neutrino_nux], &result[ghl_m1_neutrino_nux], NULL);
  if(error != ghl_success) {
    return error;
  }
  memcpy(rates, material, sizeof(material));
  memcpy(coefficients, result, sizeof(result));
  return ghl_success;
#endif
}
