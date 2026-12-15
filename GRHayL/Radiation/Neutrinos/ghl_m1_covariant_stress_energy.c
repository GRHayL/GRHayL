#include "../ghl_m1_utils.h"
#include "ghl_m1_stress_energy.h"

#include <math.h>

static bool ghl_m1_stress_energy_primitives_are_finite(
      const ghl_primitive_quantities *restrict prims) {
  const double scalar_values[]
        = { prims->rho, prims->press,       prims->eps,    prims->u0,
            prims->Y_e, prims->temperature, prims->entropy };
  for(unsigned int index = 0; index < sizeof(scalar_values) / sizeof(scalar_values[0]);
      ++index) {
    if(!isfinite(scalar_values[index])) {
      return false;
    }
  }
  for(int direction = 0; direction < 3; ++direction) {
    if(!isfinite(prims->vU[direction]) || !isfinite(prims->BU[direction])) {
      return false;
    }
  }
  return true;
}

static bool
ghl_m1_stress_energy_ef_is_finite(const ghl_m1_neutrino_state *restrict state) {
  if(!isfinite(state->E)) {
    return false;
  }
  for(int direction = 0; direction < 3; ++direction) {
    if(!isfinite(state->F[direction])) {
      return false;
    }
  }
  return true;
}

ghl_error_codes_t ghl_m1_compute_neutrino_species_stress_energy(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      ghl_stress_energy *restrict Rmunu) {
  if(m1_params == NULL || metric == NULL || prims == NULL || state == NULL
     || Rmunu == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!ghl_m1_stress_energy_primitives_are_finite(prims)
     || !ghl_m1_stress_energy_ef_is_finite(state)) {
    return ghl_error_m1_invalid_state;
  }

  ghl_m1_closure closure = { 0 };
  ghl_error_codes_t error
        = ghl_m1_compute_neutrino_closure(m1_params, metric, prims, state, &closure);
  if(error != ghl_success) {
    return error;
  }

  ghl_stress_energy candidate = { 0 };
  error = ghl_m1_compute_neutrino_stress_energy(
        m1_params, metric, state, &closure, &candidate);
  if(error != ghl_success) {
    return error;
  }
  *Rmunu = candidate;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_species_tmunu_lowered(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state states[3],
      ghl_stress_energy *restrict Rmunu_lowered) {
  if(m1_params == NULL || metric == NULL || prims == NULL || states == NULL
     || Rmunu_lowered == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!ghl_m1_stress_energy_primitives_are_finite(prims)) {
    return ghl_error_m1_invalid_state;
  }

  /* Lower-triangle entries stay zero, preserving the canonical
   * ghl_stress_energy upper-triangle read contract. */
  ghl_stress_energy candidate = { 0 };
  ghl_stress_energy tensors[3] = { 0 };
  for(int species = 0; species < 3; ++species) {
    /* A zero E/F state contributes zero tensor, irrespective of N. */
    if(states[species].E == 0.0 && states[species].F[0] == 0.0
       && states[species].F[1] == 0.0 && states[species].F[2] == 0.0) {
      continue;
    }
    if(!ghl_m1_stress_energy_ef_is_finite(&states[species])) {
      return ghl_error_m1_invalid_state;
    }

    ghl_m1_closure closure = { 0 };
    ghl_error_codes_t error = ghl_m1_compute_neutrino_closure(
          m1_params, metric, prims, &states[species], &closure);
    if(error != ghl_success) {
      return error;
    }

    const ghl_m1_rad_state rad_state
          = ghl_m1_neutrino_project_rad_state(&states[species]);
    error = ghl_m1_compute_stress_energy_covariant(
          m1_params, metric, &rad_state, &closure, &tensors[species]);
    if(error != ghl_success) {
      return error;
    }
  }

  for(int mu = 0; mu < 4; ++mu) {
    for(int nu = mu; nu < 4; ++nu) {
      /* Add opposite signs first when possible to avoid intermediate
       * overflow. Keep both rounding errors through cancellation. */
      const double a = tensors[0].T4[mu][nu];
      const double b = tensors[1].T4[mu][nu];
      const double c = tensors[2].T4[mu][nu];
      const bool swap = signbit(a) == signbit(b) && signbit(a) != signbit(c);
      const ghl_m1_compensated_pair first = ghl_m1_compensated_sum(a, swap ? c : b);
      const ghl_m1_compensated_pair total
            = ghl_m1_compensated_sum(first.hi, swap ? b : c);
      candidate.T4[mu][nu] = total.hi + (first.lo + total.lo);
      if(!isfinite(candidate.T4[mu][nu])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }

  *Rmunu_lowered = candidate;
  return ghl_success;
}
