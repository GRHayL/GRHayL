/* Exercise individual provider cache-key comparisons and invalid medium settings. */
#include "../GRHayL/Radiation/Neutrinos/ghl_neutrino_rate_provider_private.h"
#include "m1_test_utils.h"

static int context_object_a;

/* Distinct ISO C adapter stubs.  Never invoked; only their identity is
 * compared by ghl_neutrino_rate_provider_same_configuration. */
#ifndef GHL_DISABLE_HDF5
static ghl_error_codes_t adapter_a(
      const ghl_eos_parameters *eos,
      double rho,
      double T,
      double Ye,
      const void *adapter_context,
      ghl_nrpyleakage_medium *medium) {
  (void)eos;
  (void)rho;
  (void)T;
  (void)Ye;
  (void)adapter_context;
  (void)medium;
  return ghl_success;
}
static ghl_error_codes_t adapter_b(
      const ghl_eos_parameters *eos,
      double rho,
      double T,
      double Ye,
      const void *adapter_context,
      ghl_nrpyleakage_medium *medium) {
  (void)eos;
  (void)rho;
  (void)T;
  (void)Ye;
  (void)adapter_context;
  (void)medium;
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
  M1_TEST_CHECK(ghl_neutrino_rate_provider_same_configuration(&base, &base));

  /* Outer scalar/toggle leaves. Each variant flips exactly one operand. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.channel_mask ^= ghl_neutrino_rate_channel_nucleon_scattering;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.failure_policy = ghl_neutrino_rate_failure_equilibrium;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.table_bounds_policy = ghl_neutrino_rate_table_bounds_clamp;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.nu_x_multiplicity = 2.0;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.eos_generation += 1;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.equilibrium_recovery_rate = 0.5;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }

  /* Medium switch leaves. Each variant flips exactly one use_* switch. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.use_decay = false;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.use_coherent_scattering = false;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.use_alpha_scattering = true;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.disable_nc_recoil = true;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.disable_nucleon_blocking = true;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.disable_reaction_shift = true;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.disable_stimulated_absorption = true;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  /* Remaining compared medium leaves: inverse-annihilation selection and
   * pair blocking-policy switches. Each variant flips exactly one leaf. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.pair_inverse ^= ghl_pair_inverse_disable_bremsstrahlung;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.disable_pair_vacancy = true;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.disable_pair_energy_asymmetry = true;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium.pair_inverse ^= ghl_pair_inverse_disable_plasmon;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }

  /* Adapter identity leaves. */
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium_eos_adapter = adapter_b;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
  }
  {
    ghl_neutrino_rate_provider_context v = base;
    v.medium_eos_adapter_context = &context_object_b;
    M1_TEST_CHECK(!ghl_neutrino_rate_provider_same_configuration(&base, &v));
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
    const ghl_primitive_quantities prims = { 0 };
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    const ghl_error_codes_t error
          = ghl_neutrino_rate_provider_compute_cell(&p, NULL, NULL, &eos, &prims, rates);
    M1_TEST_CHECK(error == ghl_error_m1_microphysics_failure);
  }

  /* Heavy-nucleus interpolation requires a payload and a cell on each axis. */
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
    double payload = 0.0;
    const ghl_primitive_quantities prims = { 0 };
    ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count];
    for(int missing = 0; missing < 4; ++missing) {
      eos.table_all = missing == 0 ? NULL : &payload;
      eos.N_rho = missing == 1 ? 1 : 2;
      eos.N_T = missing == 2 ? 1 : 2;
      eos.N_Ye = missing == 3 ? 1 : 2;
      const ghl_error_codes_t error = ghl_neutrino_rate_provider_compute_cell(
            &p, NULL, NULL, &eos, &prims, rates);
#ifdef GHL_DISABLE_HDF5
      M1_TEST_CHECK(error == ghl_error_used_disabled_hdf5);
#else
      M1_TEST_CHECK(error == ghl_error_nrpyleakage_medium_unavailable);
#endif
    }
  }

  return 0;
}
