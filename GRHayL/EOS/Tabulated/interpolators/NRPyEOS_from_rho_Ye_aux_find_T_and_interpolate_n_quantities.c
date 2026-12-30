#include "NRPyEOS_tabulated_helpers.h"
#include "ghl_nrpyeos_tabulated.h"

/*
 * Find log(T) at which 1 + eps + P/rho, with the interpolated P and eps, equals h.
 * Between table points the interpolated log(h) lies above the log of this sum.
 */
static ghl_error_codes_t NRPyEOS_findtemp_from_h(
      const ghl_eos_parameters *restrict eos,
      const double lr,
      const double lt0,
      const double ye,
      const double h,
      const double prec,
      double *restrict ltout) {

  // Start with the temperature interval of the guess and step toward h until the sums
  // at its two ends enclose h. Keep the values at the end that two intervals share.
  const double *lt = eos->table_logT;
  int it = ghl_iclamp((int)((lt0 - lt[0]) * eos->dtempi), 0, eos->N_T - 2);
  double lp[2], le[2], sum[2];
  // At a table temperature, ln(P) and ln(eps + energy_shift) need only the four points
  // around (ln(rho), Y_e), with the same weights at every temperature. At lt[0] these
  // points are idx[2], idx[4], idx[6], and idx[7].
  int idx[8];
  double delx, dely, delz;
  NRPyEOS_get_interp_spots(eos, lr, lt[0], ye, &delx, &dely, &delz, idx);
  const double wr = delx * eos->drhoi, wy = delz * eos->dyei;
  const double w2 = (1.0 - wr) * (1.0 - wy), w4 = wr * (1.0 - wy);
  const double w6 = (1.0 - wr) * wy, w7 = wr * wy;
  for(int first = 0, last = 1;;) {
    for(int i = first; i <= last; i++) {
      const double *at_T = eos->table_all + NRPyEOS_ntablekeys * eos->N_rho * (it + i);
      const double *P = at_T + NRPyEOS_press_key, *e = at_T + NRPyEOS_eps_key;
      lp[i] = w2 * P[idx[2]] + w4 * P[idx[4]] + w6 * P[idx[6]] + w7 * P[idx[7]];
      le[i] = w2 * e[idx[2]] + w4 * e[idx[4]] + w6 * e[idx[6]] + w7 * e[idx[7]];
      sum[i] = 1.0 - eos->energy_shift + exp(le[i]) + exp(lp[i] - lr);
    }
    if(it == 0 && h <= sum[0] * (1.0 + prec)
       && (h >= sum[0] * (1.0 - prec) || h <= sum[1])) {
      // As in NRPyEOS_bisection, h below the table gives its lowest temperature. So does
      // an h within prec of its value there.
      *ltout = lt[0];
      return ghl_success;
    }
    const int up = !(sum[0] >= h); // also for h = NaN, which ends in the error below
    if(up == (sum[1] >= h)) {
      break;
    }
    if(up && it == eos->N_T - 2) {
      // h above the table is an error, except within prec of the highest value.
      *ltout = lt[it + 1];
      return h <= sum[1] * (1.0 + prec) ? ghl_success : ghl_error_table_bisection;
    }
    it += up ? 1 : -1;
    lp[1 - up] = lp[up];
    le[1 - up] = le[up];
    sum[1 - up] = sum[up];
    first = last = up;
  }

  // Within an interval P and eps + energy_shift are exponentials of log(T), so the sum
  // is convex. Newton's method that starts at the end a with the larger sum therefore
  // approaches the root from one side. x is the distance from a in interval widths.
  const int a = sum[1] >= h;
  const double dlp = lp[1 - a] - lp[a];
  const double dle = le[1 - a] - le[a];
  double x = 0.0, dx;
  do {
    const double p = exp(lp[a] + dlp * x - lr);
    const double e = exp(le[a] + dle * x);
    dx = (h - (1.0 - eos->energy_shift + e + p)) / (dlp * p + dle * e);
    x += dx;
  } while(dx > prec);
  // Roundoff in the last step must not leave the interval.
  *ltout = ghl_clamp(lt[it + a] + (lt[it + 1 - a] - lt[it + a]) * x, lt[it], lt[it + 1]);
  return ghl_success;
}

/*
 * (c) 2022 Leo Werneck
 */
ghl_error_codes_t NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities(
      const ghl_eos_parameters *restrict eos,
      const int n,
      const double prec,
      const double rho,
      const double Y_e,
      const double tablevar_in,
      const int tablevar_in_key,
      const int *restrict tablevars_keys,
      double *restrict tablevars,
      double *restrict T) {

  // This function will interpolate n table quantities from
  // (rho,Ye,aux). It replaces EOS_Omni calls with keytemp != 1
  if(n > NRPyEOS_ntablekeys) {
    return ghl_error_exceed_table_vars;
  }

  // Check table bounds for input variables
  ghl_error_codes_t error = NRPyEOS_checkbounds_kt0_noTcheck(eos, rho, Y_e);
  if(error) {
    return error;
  }

  // First step is to recover the temperature. The variable
  // tablevar_in is the one used in the temperature recovery.
  // For example, if tablevar_in = eps, then we recover T
  // using (rho,Ye,eps).
  double aux = tablevar_in;

  if(tablevar_in_key == NRPyEOS_press_key || tablevar_in_key == NRPyEOS_enthalpy_key) {
    // If aux = P, then we need log(P). For aux = h, log(h) turns h < 0 into NaN.
    aux = log(aux);
  }
  else if(tablevar_in_key == NRPyEOS_eps_key) {
    // If aux = eps, then we need log(eps+eps0).
    // Compute eps+eps0
    aux += eos->energy_shift;
    // At this point, aux *must* be positive. If not, error out.
    if(aux < 0.0) {
      return ghl_error_table_neg_energy;
    }

    // Compute log(eps+eps0)
    aux = log(aux);
  }

  // Now compute the temperature
  const double lr = log(rho);
  const double lt0 = log(*T);
  double lt = 0.0;
  if(tablevar_in_key == NRPyEOS_enthalpy_key) {
    // exp(log(h)) is NaN for h < 0, which returns an error.
    error = NRPyEOS_findtemp_from_h(eos, lr, lt0, Y_e, exp(aux), prec, &lt);
  }
  else {
    error = NRPyEOS_findtemp_from_any(
          eos, tablevar_in_key, lr, lt0, Y_e, aux, prec, &lt);
  }
  if(error) {
    return error;
  }

  // Now set the temperature
  *T = exp(lt);

  // Then interpolate the quantities we want from (rho,Ye,T)
  return NRPyEOS_from_rho_Ye_T_interpolate_n_quantities(
        eos, n, rho, Y_e, *T, tablevars_keys, tablevars);
}
