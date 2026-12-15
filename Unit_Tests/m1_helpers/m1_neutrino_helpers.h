#ifndef M1_NEUTRINO_HELPERS_H_
#define M1_NEUTRINO_HELPERS_H_

#include "../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"

static inline ghl_error_codes_t m1_test_neutrino_build_current_from_moments(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_comoving *restrict comoving,
      const double V_con[3],
      const double W,
      ghl_m1_neutrino_current *restrict current) {
  return ghl_m1_neutrino_build_current_with_pressure(
        NULL, metric, nu_params, state, comoving, NULL, V_con, W, current);
}

#endif // M1_NEUTRINO_HELPERS_H_
