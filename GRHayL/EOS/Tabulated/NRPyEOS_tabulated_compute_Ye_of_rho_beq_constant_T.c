#include "ghl_nrpyeos_tabulated.h"
#include <float.h>

// Both directions interpolate on increasing log coordinates. Only log density
// is uniform. A pressure inverse requires strict ordering checked at rebuild.
static ghl_error_codes_t interpolate(
      const ghl_eos_parameters *restrict eos,
      const double *restrict values,
      const double input,
      const bool inverse,
      double *restrict result,
      double *restrict slope) {

  const int last = eos->N_rho - 1;
  const double *x = inverse ? eos->lp_of_lr : eos->table_logrho;
  if(last < 1 || x == NULL || values == NULL) {
    return ghl_error_invalid_eos_table;
  }
  if(!isfinite(input) || input <= 0.0) {
    return ghl_error_invalid_eos_parameters;
  }

  double q = log(input);
  // log(exp(x)) can move an endpoint by a rounding error.
  if(q <= x[0]) {
    if(input < exp(x[0])) {
      return ghl_error_root_not_bracketed;
    }
    q = x[0];
  }
  if(q >= x[last]) {
    if(input > exp(x[last])) {
      return ghl_error_root_not_bracketed;
    }
    q = x[last];
  }

  int i = 0;
  if(inverse) {
    if(!eos->beq_pressure_increasing) {
      return ghl_error_table_bisection;
    }
    int hi = last;
    while(hi - i > 1) {
      const int mid = i + (hi - i) / 2;
      if(x[mid] > q) {
        hi = mid;
      }
      else {
        i = mid;
      }
    }
  }
  else {
    const double estimate = (q - x[0]) * eos->drhoi;
    if(!isfinite(estimate)) {
      return ghl_error_invalid_eos_table;
    }
    i = (int)fmin(fmax(estimate, 0.0), last - 1);
    while(i > 0 && q < x[i]) {
      i--;
    }
    while(i < last - 1 && q >= x[i + 1]) {
      i++;
    }
  }

  const double dx = x[i + 1] - x[i];
  if(!isfinite(dx) || dx <= 0.0 || q < x[i] || q > x[i + 1]) {
    return ghl_error_invalid_eos_table;
  }
  const double weight = (q - x[i]) / dx;
  const double value = (1.0 - weight) * values[i] + weight * values[i + 1];
  if(!isfinite(value)) {
    return ghl_error_invalid_eos_table;
  }
  if(slope != NULL) {
    *slope = (values[i + 1] - values[i]) / dx;
    if(!isfinite(*slope)) {
      return ghl_error_invalid_eos_table;
    }
  }
  *result = value;
  return ghl_success;
}

ghl_error_codes_t NRPyEOS_tabulated_compute_Ye_from_rho(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      double *restrict Ye) {
  *Ye = NAN;
  return interpolate(eos, eos->Ye_of_lr, rho, false, Ye, NULL);
}

static ghl_error_codes_t interpolate_log(
      const ghl_eos_parameters *restrict eos,
      const double *restrict values,
      const double input,
      const bool inverse,
      double *restrict result,
      double *restrict slope) {
  *result = NAN;
  double log_value;
  const ghl_error_codes_t err
        = interpolate(eos, values, input, inverse, &log_value, slope);
  if(err != ghl_success) {
    return err;
  }
  const double value = exp(log_value);
  if(!isfinite(value) || value <= 0.0) {
    return ghl_error_invalid_eos_table;
  }
  *result = value;
  return ghl_success;
}

ghl_error_codes_t NRPyEOS_tabulated_compute_P_from_rho(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      double *restrict P) {
  return interpolate_log(eos, eos->lp_of_lr, rho, false, P, NULL);
}

ghl_error_codes_t NRPyEOS_tabulated_compute_rho_from_P(
      const ghl_eos_parameters *restrict eos,
      const double P,
      double *restrict rho) {
  return interpolate_log(eos, eos->table_logrho, P, true, rho, NULL);
}

ghl_error_codes_t NRPyEOS_tabulated_compute_eps_from_rho(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      double *restrict eps) {
  const ghl_error_codes_t err
        = interpolate_log(eos, eos->le_of_lr, rho, false, eps, NULL);
  if(err != ghl_success) {
    return err;
  }
  *eps -= eos->energy_shift;
  return isfinite(*eps) ? ghl_success : ghl_error_invalid_eos_table;
}

void NRPyEOS_tabulated_free_beq_quantities(ghl_eos_parameters *restrict eos) {
  free(eos->Ye_of_lr);
  free(eos->lp_of_lr);
  free(eos->le_of_lr);
  free(eos->lh_of_lr);
  eos->Ye_of_lr = NULL;
  eos->lp_of_lr = NULL;
  eos->le_of_lr = NULL;
  eos->lh_of_lr = NULL;
  eos->beq_pressure_increasing = false;
}

static ghl_error_codes_t build_equilibrium(
      const double T,
      const bool thermodynamics,
      ghl_eos_parameters *restrict eos) {

  if(!isfinite(T) || T <= 0.0) {
    return ghl_error_invalid_eos_parameters;
  }
  const int nr = eos->N_rho;
  if(nr < 2 || eos->N_T < 2 || eos->N_Ye < 2 || eos->table_all == NULL
     || eos->table_Y_e == NULL || eos->table_logrho == NULL || eos->table_logT == NULL) {
    return ghl_error_invalid_eos_table;
  }
  if(T < eos->table_T_min) {
    return ghl_error_table_min_T;
  }
  if(T > eos->table_T_max) {
    return ghl_error_table_max_T;
  }
  int it = ghl_tabulated_get_index_T(eos, T);
  if(it < 0 || it >= eos->N_T) {
    return ghl_error_invalid_eos_table;
  }
  if(it == eos->N_T - 1) {
    it--;
  }
  const double dlt = eos->table_logT[it + 1] - eos->table_logT[it];
  if(!isfinite(dlt) || dlt <= 0.0) {
    return ghl_error_invalid_eos_table;
  }
  const double lt = log(T);
  double weight = (lt - eos->table_logT[it]) / dlt;
  // Conversion from log10(T) can move an exact grid plane by a few ulps.
  // Snap only at the scale of that conversion, never across a narrow cell.
  const double tol = fmin(4.0 * DBL_EPSILON * fabs(lt), 0.25 * dlt);
  if(T == eos->table_T_min || fabs(lt - eos->table_logT[it]) <= tol) {
    weight = 0.0;
  }
  if(T == eos->table_T_max || fabs(lt - eos->table_logT[it + 1]) <= tol) {
    weight = 1.0;
  }
  if(!isfinite(weight) || weight < 0.0 || weight > 1.0) {
    return ghl_error_invalid_eos_table;
  }

  const size_t size = sizeof(double) * nr;
  double *ye = malloc(size);
  double *lp = thermodynamics ? malloc(size) : NULL;
  double *le = thermodynamics ? malloc(size) : NULL;
  double *lh = thermodynamics ? malloc(size) : NULL;
  ghl_error_codes_t err = ghl_error_out_of_memory;
  if(ye == NULL || (thermodynamics && (lp == NULL || le == NULL || lh == NULL))) {
    goto cleanup;
  }

  int missing = 0, first = 0, last = 0;
  double largest = 0.0;
  bool increasing = thermodynamics;
  for(int ir = 0; ir < nr; ir++) {
    err = ghl_error_invalid_eos_table;
    double previous = 0.0, residual = INFINITY;
    const double *Y = eos->table_Y_e;
    // Scan in increasing Y_e. A strict improvement preserves the lower
    // Y_e on ties when the column contains no root.
    for(int iy = 0; iy < eos->N_Ye; iy++) {
      const double a = eos->table_all[NRPYEOS_IDX3D(eos, ir, it, iy, NRPyEOS_munu_key)];
      const double b
            = eos->table_all[NRPYEOS_IDX3D(eos, ir, it + 1, iy, NRPyEOS_munu_key)];
      const double mu = (1.0 - weight) * a + weight * b;
      if(!isfinite(mu)) {
        goto cleanup;
      }
      if(fabs(mu) < residual) {
        residual = fabs(mu);
        ye[ir] = Y[iy];
        if(mu == 0.0) {
          break;
        }
      }
      if(iy > 0 && (previous < 0.0) != (mu < 0.0)) {
        // Scale before summing the two magnitudes to avoid overflow.
        const double scale = fmax(fabs(previous), fabs(mu));
        const double w
              = (fabs(previous) / scale) / (fabs(previous) / scale + fabs(mu) / scale);
        ye[ir] = Y[iy - 1] + w * (Y[iy] - Y[iy - 1]);
        residual = 0.0;
        break;
      }
      previous = mu;
    }
    if(!isfinite(ye[ir])) {
      goto cleanup;
    }
    if(residual > 0.0) {
      if(missing++ == 0) {
        first = ir;
      }
      last = ir;
      largest = fmax(residual, largest);
    }
    if(thermodynamics) {
      const double rho = exp(eos->table_logrho[ir]);
      if(!isfinite(rho) || rho <= 0.0) {
        goto cleanup;
      }
      double P, eps;
      err = ghl_tabulated_compute_P_eps_from_T(eos, rho, ye[ir], T, &P, &eps);
      if(err != ghl_success) {
        goto cleanup;
      }
      err = ghl_error_invalid_eos_table;
      const double shifted = eps + eos->energy_shift;
      const double h = 1.0 + eps + P / rho;
      if(!isfinite(P) || P <= 0.0 || !isfinite(shifted) || shifted <= 0.0 || !isfinite(h)
         || h <= 0.0) {
        goto cleanup;
      }
      lp[ir] = log(P);
      le[ir] = log(shifted);
      lh[ir] = log(h);
      if(ir > 0 && lp[ir] <= lp[ir - 1]) {
        increasing = false;
      }
    }
  }

  if(missing > 0) {
    ghl_warn(
          "No beta-equilibrium root at T=%.15e in %d density columns spanning "
          "rho=[%.15e, %.15e]. Using nearest samples, max |munu|=%.15e\n",
          T, missing, exp(eos->table_logrho[first]), exp(eos->table_logrho[last]),
          largest);
  }
  NRPyEOS_tabulated_free_beq_quantities(eos);
  eos->Ye_of_lr = ye;
  eos->lp_of_lr = lp;
  eos->le_of_lr = le;
  eos->lh_of_lr = lh;
  eos->beq_pressure_increasing = increasing;
  return ghl_success;

cleanup:
  free(ye);
  free(lp);
  free(le);
  free(lh);
  return err;
}

ghl_error_codes_t NRPyEOS_tabulated_compute_Ye_of_rho_beq_constant_T(
      const double T,
      ghl_eos_parameters *restrict eos) {
  return build_equilibrium(T, false, eos);
}

ghl_error_codes_t NRPyEOS_tabulated_compute_Ye_P_eps_of_rho_beq_constant_T(
      const double T,
      ghl_eos_parameters *restrict eos) {
  return build_equilibrium(T, true, eos);
}

static ghl_error_codes_t pressure_and_derivative(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      double *restrict P,
      double *restrict dP_drho) {
  double slope;
  const ghl_error_codes_t err
        = interpolate_log(eos, eos->lp_of_lr, rho, false, P, &slope);
  if(err != ghl_success) {
    return err;
  }
  *dP_drho = slope * (*P / rho);
  return isfinite(*dP_drho) ? ghl_success : ghl_error_invalid_eos_table;
}

ghl_error_codes_t NRPyEOS_tabulated_compute_dP_drho_from_rho(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      double *restrict dP_drho) {
  double P;
  return pressure_and_derivative(eos, rho, &P, dP_drho);
}

ghl_error_codes_t NRPyEOS_tabulated_compute_deps_dP_from_rho(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      double *restrict deps_dP) {
  double P, eps, dP_drho;
  ghl_error_codes_t err = pressure_and_derivative(eos, rho, &P, &dP_drho);
  if(err != ghl_success) {
    return err;
  }
  if(dP_drho == 0.0) {
    return ghl_error_invalid_eos_table;
  }
  err = NRPyEOS_tabulated_compute_eps_from_rho(eos, rho, &eps);
  if(err != ghl_success) {
    return err;
  }
  *deps_dP = (1.0 + eps + P / rho) / dP_drho;
  return isfinite(*deps_dP) ? ghl_success : ghl_error_invalid_eos_table;
}
