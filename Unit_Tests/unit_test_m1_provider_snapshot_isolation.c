/* Gap-closure: individually exercise every same_provider_configuration
 * comparison leaf (the static helper inside ghl_neutrino_rate_provider.c)
 * and the medium_eos_adapter / coherent-scattering mismatch arms of
 * validate_provider_context.
 *
 * Production callers reach the inner same_provider_configuration medium
 * leaves only after each earlier operand matches, so aggregate tests can
 * short-circuit before them.  Cover them by direct private-source inclusion
 * under private entry names, matching the pattern at
 * unit_test_m1_spectral_residual.c. Adapter function pointers use real
 * distinct stub functions; adapter-context pointers use addresses of
 * distinct static objects. */

#define ghl_neutrino_rate_provider_cache_initialize \
  test_provider_cache_initialize_unused
#define ghl_neutrino_rate_provider_initialize_nrpyleakage \
  test_provider_initialize_nrpyleakage_unused
#define ghl_neutrino_rate_provider_initialize_default \
  test_provider_initialize_default_unused
#define ghl_neutrino_rate_provider_compute_cell test_provider_compute_cell_unused
#include "../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider.c"
#undef ghl_neutrino_rate_provider_compute_cell
#undef ghl_neutrino_rate_provider_initialize_default
#undef ghl_neutrino_rate_provider_initialize_nrpyleakage
#undef ghl_neutrino_rate_provider_cache_initialize

#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures;
static int context_object_a;
#define CHECK(x) do { if(!(x)) { fprintf(stderr,"line %d: %s\n",__LINE__,#x); ++failures; } } while(0)

/* Distinct ISO C adapter stubs.  Never invoked; only their identity is
 * compared by same_provider_configuration. */
#ifndef GHL_DISABLE_HDF5
static ghl_error_codes_t adapter_a(
      const ghl_eos_parameters *eos, double rho, double T, double Ye,
      const void *adapter_context, ghl_nrpyleakage_medium *medium) {
  (void)eos; (void)rho; (void)T; (void)Ye; (void)adapter_context; (void)medium;
  return ghl_success;
}
static ghl_error_codes_t adapter_b(
      const ghl_eos_parameters *eos, double rho, double T, double Ye,
      const void *adapter_context, ghl_nrpyleakage_medium *medium) {
  (void)eos; (void)rho; (void)T; (void)Ye; (void)adapter_context; (void)medium;
  return ghl_success;
}

/* Distinct ISO C context objects. */
static int context_object_b;

static ghl_neutrino_rate_provider_context make_base(void) {
  ghl_neutrino_rate_provider_context p = { 0 };
  p.channel_mask = ghl_neutrino_rate_channel_charged_current;
  p.failure_policy = ghl_neutrino_rate_failure_return_error;
  p.table_bounds_policy = ghl_neutrino_rate_table_bounds_return_error;
  p.nu_x_multiplicity = 4.0;
  p.eos_generation = 7;
  p.equilibrium_recovery_rate = 1.0;
  /* Enable all medium switches so the inner field-comparison leaves are
   * reachable. Use arbitrary but equal explicit values on both sides. */
  p.medium.use_dU = true;
  p.medium.has_dU = true;
  p.medium.dU_MeV = 5.0;
  p.medium.use_dm_eff = true;
  p.medium.has_dm_eff = true;
  p.medium.dm_eff_MeV = 1.0;
  p.medium.has_quasiparticles = true;
  p.medium.m_n_eff_MeV = 939.0;
  p.medium.m_p_eff_MeV = 938.0;
  p.medium.mu_n_kin_MeV = 100.0;
  p.medium.mu_p_kin_MeV = 90.0;
  p.medium.nb_fm3 = 0.15;
  p.medium.use_decay = true;
  p.medium.use_coherent_scattering = true;
  p.medium_eos_adapter = adapter_a;
  p.medium_eos_adapter_context = &context_object_a;
  return p;
}

#endif

int main(void) {
#ifndef GHL_DISABLE_HDF5
  const ghl_neutrino_rate_provider_context base = make_base();
  /* Same snapshot: every comparison true. */
  CHECK(same_provider_configuration(&base, &base));

  /* Outer scalar/toggle leaves. Each variant flips exactly one operand. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.channel_mask ^= ghl_neutrino_rate_channel_nucleon_scattering;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.failure_policy = ghl_neutrino_rate_failure_equilibrium;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.table_bounds_policy = ghl_neutrino_rate_table_bounds_clamp;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.nu_x_multiplicity = 2.0;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.eos_generation += 1;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.equilibrium_recovery_rate = 0.5;
    CHECK(!same_provider_configuration(&base, &v));
  }

  /* Medium switch leaves. Each variant flips exactly one use_* switch. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.use_dU = false;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.use_dm_eff = false;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.use_decay = false;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.use_coherent_scattering = false;
    CHECK(!same_provider_configuration(&base, &v));
  }

  /* Adapter identity leaves. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium_eos_adapter = adapter_b;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium_eos_adapter_context = &context_object_b;
    CHECK(!same_provider_configuration(&base, &v));
  }

  /* Inner medium-field leaves under use_dU. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.has_dU = false;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.dU_MeV = 6.0;
    CHECK(!same_provider_configuration(&base, &v));
  }
  /* Inner medium-field leaves under use_dm_eff. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.has_dm_eff = false;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.dm_eff_MeV = 2.0;
    CHECK(!same_provider_configuration(&base, &v));
  }
  /* Quasiparticle packet leaves. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.has_quasiparticles = false;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.m_n_eff_MeV = 940.0;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.m_p_eff_MeV = 937.0;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.mu_n_kin_MeV = 101.0;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.mu_p_kin_MeV = 89.0;
    CHECK(!same_provider_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.nb_fm3 = 0.16;
    CHECK(!same_provider_configuration(&base, &v));
  }

#endif
  /* validate_provider_context adapter/context mismatch arm: adapter NULL but
   * stored adapter context pointer non-NULL. Second operand is unused on the
   * HDF5-disabled path; a NULL EOS also reaches this arm before the EOS
   * validation clause. */
  {
    ghl_neutrino_rate_provider_context p = { 0 };
    p.channel_mask = ghl_neutrino_rate_channel_charged_current;
    p.failure_policy = ghl_neutrino_rate_failure_return_error;
    p.table_bounds_policy = ghl_neutrino_rate_table_bounds_return_error;
    p.nu_x_multiplicity = 4.0;
    p.equilibrium_recovery_rate = 1.0;
    p.medium_eos_adapter = NULL;
    p.medium_eos_adapter_context = &context_object_a;
    ghl_eos_parameters eos = { 0 };
    eos.eos_type = ghl_eos_tabulated;
    eos.table_type = ghl_eos_table_stellarcollapse;
    const ghl_error_codes_t error = validate_provider_context(&p, &eos);
    CHECK(error == ghl_error_m1_microphysics_failure);
  }

  /* validate_provider_context: coherent-scattering channel mask set but the
   * EOS lacks the heavy-nucleus table payload (eos->table_all == NULL). */
  {
    ghl_neutrino_rate_provider_context p = { 0 };
    p.channel_mask = ghl_neutrino_rate_channel_charged_current
                     | ghl_neutrino_rate_channel_nucleon_scattering;
    p.failure_policy = ghl_neutrino_rate_failure_return_error;
    p.table_bounds_policy = ghl_neutrino_rate_table_bounds_return_error;
    p.nu_x_multiplicity = 4.0;
    p.equilibrium_recovery_rate = 1.0;
    p.medium.use_coherent_scattering = true;
    ghl_eos_parameters eos = { 0 };
    eos.eos_type = ghl_eos_tabulated;
    eos.table_type = ghl_eos_table_stellarcollapse;
    eos.table_all = NULL;
    eos.N_rho = 0;
    eos.N_T = 0;
    eos.N_Ye = 0;
    const ghl_error_codes_t error = validate_provider_context(&p, &eos);
#ifdef GHL_DISABLE_HDF5
    CHECK(error == ghl_error_used_disabled_hdf5);
#else
    CHECK(error == ghl_error_nrpyleakage_medium_unavailable);
#endif
  }

  if(failures != 0) {
    fprintf(stderr, "unit_test_m1_provider_snapshot_isolation: %d failures\n",
            failures);
    return 1;
  }
  return 0;
}
