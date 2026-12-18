#ifndef GHL_NEUTRINO_RATE_PROVIDER_PRIVATE_H_
#define GHL_NEUTRINO_RATE_PROVIDER_PRIVATE_H_

#include "ghl_neutrino_rate_provider.h"

/*
 * Each member accepts either its family bit or its individual bit. Use the
 * same selectors for material rates, EOS composition lookup and recovery.
 */
enum {
  m1_beta_nue = ghl_neutrino_rate_channel_charged_current
        | ghl_neutrino_rate_channel_beta_nue,
  m1_beta_anue = ghl_neutrino_rate_channel_charged_current
        | ghl_neutrino_rate_channel_beta_anue,
  m1_decay = ghl_neutrino_rate_channel_charged_current
        | ghl_neutrino_rate_channel_nucleon_decay,
  m1_neutrons = ghl_neutrino_rate_channel_nucleon_scattering
        | ghl_neutrino_rate_channel_scatter_neutrons,
  m1_protons = ghl_neutrino_rate_channel_nucleon_scattering
        | ghl_neutrino_rate_channel_scatter_protons,
  m1_nuclei = ghl_neutrino_rate_channel_nucleon_scattering
        | ghl_neutrino_rate_channel_coherent_targets,
  m1_electron_pair = ghl_neutrino_rate_channel_pair
        | ghl_neutrino_rate_channel_electron_pair,
  m1_heavy_pair = ghl_neutrino_rate_channel_pair | ghl_neutrino_rate_channel_heavy_pair,
  m1_electron_plasmon = ghl_neutrino_rate_channel_plasmon
        | ghl_neutrino_rate_channel_electron_plasmon,
  m1_heavy_plasmon = ghl_neutrino_rate_channel_plasmon
        | ghl_neutrino_rate_channel_heavy_plasmon,
  m1_electron_brems = ghl_neutrino_rate_channel_bremsstrahlung
        | ghl_neutrino_rate_channel_electron_bremsstrahlung,
  m1_heavy_brems = ghl_neutrino_rate_channel_bremsstrahlung
        | ghl_neutrino_rate_channel_heavy_bremsstrahlung,
  m1_material_channels = m1_beta_nue | m1_beta_anue | m1_decay | m1_neutrons | m1_protons
        | m1_nuclei | m1_electron_pair | m1_heavy_pair | m1_electron_plasmon
        | m1_heavy_plasmon | m1_electron_brems | m1_heavy_brems
};

#ifndef GHL_DISABLE_HDF5
/* Compare the configuration fields that determine whether cached rates apply. */
bool ghl_neutrino_rate_provider_same_configuration(
      const ghl_neutrino_rate_provider_context *restrict lhs,
      const ghl_neutrino_rate_provider_context *restrict rhs);
#endif

#endif
