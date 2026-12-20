#include "../../utils_Palenzuela1D.h"

ghl_error_codes_t ghl_tabulated_Palenzuela1D_entropy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  const ghl_error_codes_t error = ghl_tabulated_Palenzuela1D(
        ghl_palenzuela_entropy, params, eos, metric_adm, cons_undens, prims,
        diagnostics);
  if(error == ghl_success) {
    diagnostics->which_routine = ghl_con2prim_id_Palenzuela1D_entropy;
  }
  return error;
}
