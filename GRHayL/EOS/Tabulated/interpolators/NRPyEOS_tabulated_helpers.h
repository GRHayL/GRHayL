#ifndef NRPYEOS_TABULATED_HELPERS_H
#define NRPYEOS_TABULATED_HELPERS_H
#ifndef GHL_DISABLE_HDF5
#include "ghl_nrpyeos_tabulated.h"
/*
 * (c) 2022 Leo Werneck
 *
 * This file contains modified functions from the original
 * helpers.hh file from the Zelmani eosdrivercxx repository.
 * Source: https://bitbucket.org/zelmani/eosdrivercxx
 */

#include <float.h>

static inline ghl_error_codes_t
NRPyEOS_checkbounds_kt0_noTcheck(const ghl_eos_parameters *eos, double rho, double ye) {
  if(!isfinite(rho) || !isfinite(ye)) {
    return ghl_error_invalid_eos_parameters;
  }
  if(rho > eos->table_rho_max) {
    return ghl_error_table_max_rho;
  }
  if(rho < eos->table_rho_min || rho <= 0) {
    return ghl_error_table_min_rho;
  }
  if(ye > eos->table_Y_e_max) {
    return ghl_error_table_max_ye;
  }
  if(ye < eos->table_Y_e_min) {
    return ghl_error_table_min_ye;
  }
  return ghl_success;
}

static inline ghl_error_codes_t
NRPyEOS_checkbounds(const ghl_eos_parameters *eos, double rho, double temp, double ye) {
  const ghl_error_codes_t err = NRPyEOS_checkbounds_kt0_noTcheck(eos, rho, ye);
  if(err) {
    return err;
  }
  if(!isfinite(temp)) {
    return ghl_error_invalid_eos_parameters;
  }
  if(temp > eos->table_T_max) {
    return ghl_error_table_max_T;
  }
  if(temp < eos->table_T_min || temp <= 0) {
    return ghl_error_table_min_T;
  }
  return ghl_success;
}

// A temperature ray shares its density and electron-fraction weights.
typedef struct {
  int offset, stride, plane;
  double r, y;
} NRPyEOS_ray;

static inline int NRPyEOS_cell(const double *axis, int n, double inv, double x) {
  // The first interval estimates the index. Use the actual local width
  // even when the producer rounded a nominally uniform axis.
  const double k = (x - axis[0]) * inv;
  if(!isfinite(k)) {
    return -1;
  }
  int i = k <= 0 ? 0 : k >= n - 1 ? n - 2 : (int)k;
  if(i > 0 && x < axis[i]) {
    --i;
  }
  if(i < n - 2 && x > axis[i + 1]) {
    ++i;
  }
  return i;
}

static inline double NRPyEOS_fraction(const double *axis, int i, double x) {
  // Round trips through exp and log can move a tabulated node by a few ulps.
  const double roundoff = 2.0 * DBL_EPSILON * fmax(1.0, fabs(x));
  if(x <= axis[i] || (x < axis[i + 1] && x - axis[i] <= roundoff)) {
    return 0.0;
  }
  if(x >= axis[i + 1] || axis[i + 1] - x <= roundoff) {
    return 1.0;
  }
  return (x - axis[i]) / (axis[i + 1] - axis[i]);
}

static inline bool
NRPyEOS_set_ray(const ghl_eos_parameters *eos, double lr, double ye, NRPyEOS_ray *ray) {
  const int ir = NRPyEOS_cell(eos->table_logrho, eos->N_rho, eos->drhoi, lr);
  const int iy = NRPyEOS_cell(eos->table_Y_e, eos->N_Ye, eos->dyei, ye);
  if(ir < 0 || iy < 0) {
    return false;
  }
  ray->stride = eos->N_rho * NRPyEOS_ntablekeys;
  ray->plane = ray->stride * eos->N_T;
  ray->offset = ir * NRPyEOS_ntablekeys + iy * ray->plane;
  ray->r = NRPyEOS_fraction(eos->table_logrho, ir, lr);
  ray->y = NRPyEOS_fraction(eos->table_Y_e, iy, ye);
  return true;
}

static inline double NRPyEOS_linear(double a, double b, double w) {
  return w == 0.0 ? a : w == 1.0 ? b : a + w * (b - a);
}

static inline double NRPyEOS_on_plane(
      const ghl_eos_parameters *eos,
      const NRPyEOS_ray *ray,
      int it,
      int key) {
  const double *a = eos->table_all + (ray->offset + it * ray->stride + key);
  const double *b = a + ray->plane;
  return NRPyEOS_linear(
        NRPyEOS_linear(a[0], a[NRPyEOS_ntablekeys], ray->r),
        NRPyEOS_linear(b[0], b[NRPyEOS_ntablekeys], ray->r), ray->y);
}

static inline double NRPyEOS_interpolate(
      const ghl_eos_parameters *eos,
      const NRPyEOS_ray *ray,
      int it,
      double w,
      int key) {
  return NRPyEOS_linear(
        NRPyEOS_on_plane(eos, ray, it, key), NRPyEOS_on_plane(eos, ray, it + 1, key), w);
}

// Used only by the built-in Noble finalizer on a runtime temperature restriction.
ghl_error_codes_t NRPyEOS_bounded_enthalpy_temperature(
      const ghl_eos_parameters *eos,
      double rho,
      double ye,
      double h,
      double *T,
      bool *limited);

#endif
#endif
