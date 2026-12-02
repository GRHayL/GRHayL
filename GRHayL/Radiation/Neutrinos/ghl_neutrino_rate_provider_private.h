#ifndef GHL_NEUTRINO_RATE_PROVIDER_PRIVATE_H_
#define GHL_NEUTRINO_RATE_PROVIDER_PRIVATE_H_

#include "ghl_neutrino_rate_provider.h"

#ifndef GHL_DISABLE_HDF5
/* Compare the configuration fields that determine whether cached rates apply. */
bool ghl_neutrino_rate_provider_same_configuration(
      const ghl_neutrino_rate_provider_context *restrict lhs,
      const ghl_neutrino_rate_provider_context *restrict rhs);
#endif

#endif
