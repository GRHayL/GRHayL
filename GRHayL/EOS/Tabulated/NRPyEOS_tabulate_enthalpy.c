#include "ghl_nrpyeos_tabulated.h"

// This function tabulates the specific enthalpy, assuming geometrized units.
// We store log(h), so h itself must remain strictly positive.
ghl_error_codes_t NRPyEOS_tabulate_enthalpy_checked(ghl_eos_parameters *restrict eos) {
  const double eps0 = eos->energy_shift;
  for(int iy = 0; iy < eos->N_Ye; iy++) {
    for(int it = 0; it < eos->N_T; it++) {
      for(int ir = 0; ir < eos->N_rho; ir++) {
        const int iprs = NRPYEOS_IDX3D(eos, ir, it, iy, NRPyEOS_press_key);
        const int ieps = NRPYEOS_IDX3D(eos, ir, it, iy, NRPyEOS_eps_key);
        const int ient = NRPYEOS_IDX3D(eos, ir, it, iy, NRPyEOS_enthalpy_key);

        const double rho = exp(eos->table_logrho[ir]);
        const double P = exp(eos->table_all[iprs]);
        const double shifted = exp(eos->table_all[ieps]);
        if(!isfinite(P) || P <= 0.0 || !isfinite(shifted) || shifted <= 0.0) {
          ghl_warn(
                "Invalid EOS %s at (%d, %d, %d) in code units\n",
                !isfinite(P) || P <= 0.0 ? "logpress" : "logenergy", ir, it, iy);
          return ghl_error_invalid_eos_table;
        }
        const double eps = shifted - eps0;
        const double h = 1.0 + eps + P / rho;
        if(h <= 0.0 || !isfinite(h)) {
          ghl_warn(
                "Invalid enthalpy in EOS table at (%d, %d, %d): h = %.15e\n", ir, it, iy,
                h);
          return ghl_error_invalid_eos_table;
        }

        const int ih = ir + eos->N_rho * ( it + eos->N_T * iy );
        const double logh = log(h);
        eos->table_all[ient] = logh;
        eos->table_logh[ih] = logh;
      }
    }
  }
  return ghl_success;
}

void NRPyEOS_tabulate_enthalpy(ghl_eos_parameters *restrict eos) {
  (void)NRPyEOS_tabulate_enthalpy_checked(eos);
}
