#include "ghl_m1_neutrino_inelastic.h"
#include "ghl_m1_neutrino_fermi_dirac.h"
#define GHL_NEPS_INCLUDE_PROJECTED
#include "ghl_m1_neutrino_inelastic_table.h"
#include "ghl_radiation.h"

#include "ghl_nrpyleakage.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

/* The table contains positive dimensionless rates. All expensive two-energy
 * kernel quadrature is offline. A moment-matched Fermi-Dirac spectrum determines the
 * lookup; neither weak-equilibrium degeneracy nor a leakage emissivity is
 * substituted for the transported number. */

/* Evaluate the degree-five fit at the normalized cell coordinate using Horner's rule. */
static double direct_polynomial(const double p[6], const double u) {
  double value = p[5];
  for(int i = 4; i >= 0; --i) {
    value = value * u + p[i];
  }
  return value;
}

/* Locate x on [low, high) and map its cell coordinate to [-1, 1). */
static bool direct_location(
      const double x,
      const double low,
      const double high,
      int *index,
      double *u) {
  if(!(x >= low && x < high)) {
    return false;
  }
  const double position = (x - low) * (GHL_NEPS_DIRECT_COUNT / (high - low));
  *index = (int)position;
  *u = 2.0 * (position - *index) - 1.0;
  return *index < GHL_NEPS_DIRECT_COUNT;
}

static double direct_slope(const double p[6], const double u) {
  return (((5.0 * p[5] * u + 4.0 * p[4]) * u + 3.0 * p[3]) * u + 2.0 * p[2]) * u + p[1];
}

/* Stay farther from sharp decisions than the measured interpolation error,
 * using the existing physical table's rounding allowance. */
static bool direct_interior(double x, double low, double high) {
  const double margin = 256.0 * DBL_EPSILON * fmax(1.0, fmax(fabs(low), fabs(high)));
  return x > low + margin && x < high - margin;
}

/* From normalized moments, F2(eta_eq) = n, and the excess
 * log(j) - (4/3) log(n) - log(3^(4/3)/4) depends only on transported eta.
 * Tabulating log(F2) against log(excess) gives log(Tnu/T) without solving
 * for transported eta. The number-equilibrium map supplies eta_eq and F3.
 * Both fits are restricted to the interior of the physical lookup domain. */
static bool direct_coordinates(
      double n,
      double j,
      bool electron,
      double *eta_eq,
      double *j_eq,
      double *log_theta) {
  const double ln = log(n), lj = log(j);
  int eq_index, tr_index;
  double eq_u, tr_u;
  if(!direct_location(
           ln, GHL_NEPS_DIRECT_EQUILIBRIUM_LOW, GHL_NEPS_DIRECT_EQUILIBRIUM_HIGH,
           &eq_index, &eq_u)) {
    return false;
  }
  const double eta = direct_polynomial(neps_direct_equilibrium[eq_index][0], eq_u);
  if(!direct_interior(
           eta, ghl_neps_eta_eq[0], ghl_neps_eta_eq[GHL_NEPS_NUMBER_COUNT - 1])) {
    return false;
  }
  const double leq = direct_polynomial(neps_direct_equilibrium[eq_index][1], eq_u);
  const double abs_leq = fabs(leq);
  const double thermal_scale = abs_leq > 1.0 ? abs_leq : 1.0;
  const bool near_thermal = fabs(lj - leq) <= 256.0 * DBL_EPSILON * thermal_scale;
  const double pauli_minimum
        = (4.0 / 3.0) * 1.0986122886681096914 - 2.0 * 0.69314718055994530942;
  const double excess = lj - (4.0 / 3.0) * ln - pauli_minimum;
  if(excess <= 0.0) {
    return false;
  }
  const double log_excess = log(excess);
  const bool tail = electron && log_excess < GHL_NEPS_DIRECT_TRANSPORT_LOW;
  const double *p;
  double transport_scale;
  if(tail) {
    if(!(log_excess >= GHL_NEPS_TAIL_TRANSPORT_LOW)) {
      return false;
    }
    transport_scale = 2.0 * GHL_NEPS_TAIL_COUNT
                      / (GHL_NEPS_TAIL_TRANSPORT_HIGH - GHL_NEPS_TAIL_TRANSPORT_LOW);
    const double pos
          = (log_excess - GHL_NEPS_TAIL_TRANSPORT_LOW) * (transport_scale / 2);
    /* The tail spans [-10,-6) with 256 cells. In binary arithmetic the
     * offset from -10 and the scale by 64 are both exact. */
    tr_index = (int)pos;
#if FLT_RADIX != 2
    if(tr_index >= GHL_NEPS_TAIL_COUNT) {
      return false;
    }
#endif
    tr_u = 2.0 * (pos - tr_index) - 1.0;
    p = neps_tail_transport[tr_index][0];
  }
  else {
    if(!direct_location(
             log_excess, GHL_NEPS_DIRECT_TRANSPORT_LOW, GHL_NEPS_DIRECT_TRANSPORT_HIGH,
             &tr_index, &tr_u)) {
      return false;
    }
    transport_scale = 2.0 * GHL_NEPS_DIRECT_COUNT
                      / (GHL_NEPS_DIRECT_TRANSPORT_HIGH - GHL_NEPS_DIRECT_TRANSPORT_LOW);
    p = neps_direct_transport[tr_index][0];
  }
  const double ltheta = (ln - direct_polynomial(p, tr_u)) / 3.0;
  /* Propagate the original Pauli cancellation allowance through log(excess)
   * and the local polynomial. Degenerate spectra magnify that cancellation. */
  const double pauli_error
        = 16.0 * DBL_EPSILON * (1.0 + fabs(lj) + (4.0 / 3.0) * fabs(ln));
  /* On |u|<=1 the sum of absolute derivative coefficients bounds
   * the degree-five polynomial's slope. The generator rounds that global
   * bound upward to a power of two. */
  const double low = electron ? ghl_neps_cold_log_theta[0] : ghl_neps_log_theta[0];
  const double high = ghl_neps_log_theta[GHL_NEPS_THETA_COUNT - 1];
  const double error = 16 * (pauli_error / excess);
  if(!direct_interior(ltheta - error, low, high)
     || !direct_interior(ltheta + error, low, high)) {
    const double slope = fabs(direct_slope(p, tr_u)) * transport_scale / 3.0;
    const double theta_error = slope * (pauli_error / excess);
    if(!direct_interior(ltheta - theta_error, low, high)
       || !direct_interior(ltheta + theta_error, low, high)) {
      return false;
    }
  }
  *log_theta = ltheta;
  if(near_thermal) {
    /* Preserve the sign of J_eq-J with the same solve as the fallback.
     * A failed solve invalidates the entire coordinate tuple. */
    return ghl_m1_neutrino_fermi_dirac_equilibrium(n, eta_eq, j_eq)
           == ghl_m1_neutrino_fermi_dirac_success;
  }
  *eta_eq = eta;
  *j_eq = exp(leq);
  return true;
}

/* Return the offset within one segment of the piecewise uniform electron
 * axis. Scalar bracketing truncates the local offset before adding the
 * integer origin. The three-axis interpolation needs the full coordinate. */
static inline double electron_axis_offset(const double eta, int *origin) {
  if(eta < -5.0) {
    *origin = 0;
    return eta + 10.0;
  }
  if(eta < 5.0) {
    *origin = 5;
    return (eta + 5.0) * 4.0;
  }
  *origin = 45;
  return eta - 5.0;
}

static inline int electron_axis_cell(const double eta) {
  int origin;
  const double offset = electron_axis_offset(eta, &origin);
  return origin + (int)offset;
}

static inline double number_axis_coordinate(const double eta) {
  return (eta + 12.0) * 2.0;
}

/* x is finite and lies between the endpoints, inclusive. */
static void bracket_in_range(
      const double *axis,
      const int size,
      double x,
      int *index,
      double *weight) {
  /* Piecewise regular axes give a cheap proposed interval. The actual
   * endpoints decide the interval, including ties and roundoff near nodes. */
  int guess;
  if(axis == ghl_neps_eta_e) {
    guess = electron_axis_cell(x);
  }
  else {
    guess = (int)((x - axis[0]) * ((size - 1) / (axis[size - 1] - axis[0])));
  }
  if(guess >= size - 1) {
    guess = size - 2;
  }
  /* A miss still bounds the remaining search, including on the
   * nonuniform heavy-flavor tail. Keep the upper endpoint in the last cell. */
  int lo = 0, hi = size - 1;
  if(x < axis[guess]) {
    hi = guess;
  }
  else if(x >= axis[guess + 1] && guess < size - 2) {
    lo = guess + 1;
  }
  else {
    lo = guess;
    hi = guess + 1;
  }
  while(hi - lo > 1) {
    const int mid = lo + (hi - lo) / 2;
    if(x < axis[mid]) {
      hi = mid;
    }
    else {
      lo = mid;
    }
  }
  *index = lo;
  *weight = (x - axis[lo]) / (axis[lo + 1] - axis[lo]);
}

static bool
bracket(const double *axis, const int size, double x, int *index, double *weight) {
  if(!isfinite(x)) {
    return false;
  }
  const double lo_edge = axis[0], hi_edge = axis[size - 1];
  if(x < lo_edge || x > hi_edge) {
    /* The roundoff allowance is scaled by the full axis. */
    const double edge = x < lo_edge ? lo_edge : hi_edge;
    const double tolerance
          = 256.0 * DBL_EPSILON * fmax(1.0, fmax(fabs(lo_edge), fabs(hi_edge)));
    if(fabs(x - edge) > tolerance) {
      return false;
    }
    x = edge;
  }
  bracket_in_range(axis, size, x, index, weight);
  return true;
}

/* The fast path proposes a cell on each uniform or piecewise uniform
 * axis. Use original endpoint checks and roundoff fallback near boundaries. */
static inline bool bracket_electron_axis(double x, int *index, double *weight) {
  if(!(x > -10.0 && x < 30.0)) {
    return bracket(ghl_neps_eta_e, GHL_NEPS_ELECTRON_COUNT, x, index, weight);
  }
  const int cell = electron_axis_cell(x);
  /* The three cell maps are monotone and exact at grid nodes. The last
   * segment's subtraction is exact near 30, so x < 30 selects a valid cell.
   * Roundoff can promote x just below an interior node to that node. */
  if(x < ghl_neps_eta_e[cell]) {
    return bracket(ghl_neps_eta_e, GHL_NEPS_ELECTRON_COUNT, x, index, weight);
  }
  *index = cell;
  *weight = (x - ghl_neps_eta_e[cell]) * (cell >= 5 && cell < 45 ? 4.0 : 1.0);
  return true;
}

/* The caller has already clamped the number coordinate to the table. */
static inline void bracket_number_axis(double x, int *index, double *weight) {
  int cell = (int)number_axis_coordinate(x);
  /* Every node maps exactly to its integer coordinate. Monotonic rounding
   * can promote a value just below a node to that node's integer. */
  if(cell == GHL_NEPS_NUMBER_COUNT - 1 || x < ghl_neps_eta_eq[cell]) {
    --cell;
  }
  *index = cell;
  *weight = (x - ghl_neps_eta_eq[cell]) * 2.0;
}

/* Clamp only inside the existing roundoff envelope. The grid axes have
 * fixed uniform steps or the three documented electron spacings. */
static inline bool clamp_axis(double *x, const double lo, const double hi) {
  if(!isfinite(*x)) {
    return false;
  }
  if(*x < lo || *x > hi) {
    const double edge = *x < lo ? lo : hi;
    const double tolerance = 256.0 * DBL_EPSILON * fmax(1.0, fabs(edge));
    if(fabs(*x - edge) > tolerance) {
      return false;
    }
    *x = edge;
  }
  return true;
}

enum {
  heavy_electron_tail_count = sizeof(ghl_neps_heavy_eta_e_tail)
  / sizeof(ghl_neps_heavy_eta_e_tail[0])
};

bool ghl_m1_neutrino_heavy_inelastic_material_supported(double eta_e) {
  return clamp_axis(
        &eta_e, ghl_neps_eta_e[0],
        ghl_neps_heavy_eta_e_tail[heavy_electron_tail_count - 1]);
}

/* The number coordinate and temperature have been clamped by the caller. */
static bool
brackets(double eta_e, double eta_eq, double log_theta, int index[3], double weight[3]) {
  const double lo_theta = ghl_neps_log_theta[0];
  const double hi_theta = ghl_neps_log_theta[GHL_NEPS_THETA_COUNT - 1];
  if(!clamp_axis(
           &eta_e, ghl_neps_eta_e[0],
           ghl_neps_heavy_eta_e_tail[heavy_electron_tail_count - 1])) {
    return false;
  }

  int electron_origin;
  const double offset = electron_axis_offset(eta_e, &electron_origin);
  const double e = electron_origin + offset;
  const double n = number_axis_coordinate(eta_eq);
  const double t
        = (log_theta - lo_theta) * ((GHL_NEPS_THETA_COUNT - 1) / (hi_theta - lo_theta));

  const double position[3] = { e, n, t };
  const int cells[3] = { GHL_NEPS_ELECTRON_COUNT - 1, GHL_NEPS_NUMBER_COUNT - 1,
                         GHL_NEPS_THETA_COUNT - 1 };
  for(int i = 0; i < 3; ++i) {
    const int k = (int)position[i];
    index[i] = k < cells[i] ? k : cells[i] - 1;
    weight[i] = position[i] - index[i];
  }
  if(eta_e > ghl_neps_heavy_eta_e_tail[0]) {
    int cell;
    bracket_in_range(
          ghl_neps_heavy_eta_e_tail, heavy_electron_tail_count, eta_e, &cell,
          &weight[0]);
    index[0] = GHL_NEPS_ELECTRON_COUNT - 1 + cell;
  }
  return true;
}

static inline void
accumulate_log_rates(int e, int n, int t, double w, double log_rates[2]) {
  const int k = (e * GHL_NEPS_NUMBER_COUNT + n) * GHL_NEPS_THETA_COUNT + t;
  for(int i = 0; i < 2; ++i) {
    log_rates[i] += w * ghl_neps_log_rates[k][i];
  }
}

/* Interpolate the two log rates quadratically in electron degeneracy and
 * linearly in number degeneracy and log temperature ratio. */
static void interpolate_heavy_pair(
      const int index[3],
      const double fraction[3],
      double *lambda,
      double *drag) {
  const int e = index[0];
  const int neighbor = e == 0 ? e + 2 : e - 1;
  double third = e == 0 ? 2.0 : e == 5 ? -4.0 : e == 45 ? -.25 : -1.0;
  double inverse = e == 5 ? .05 : e == 45 ? 3.2 : .5;
  if(e >= GHL_NEPS_ELECTRON_COUNT) {
    const int cell = e - (GHL_NEPS_ELECTRON_COUNT - 1);
    const double mid = ghl_neps_heavy_eta_e_tail[cell];
    third = (ghl_neps_heavy_eta_e_tail[cell - 1] - mid)
            / (ghl_neps_heavy_eta_e_tail[cell + 1] - mid);
    inverse = 1.0 / (third * (third - 1.0));
  }
  const double x = fraction[0];
  const double q = x * (x - 1.0) * inverse;
  const double e_weight[3] = { 1.0 - x - (1.0 - third) * q, x - third * q, q };
  const int e_index[3] = { e, e + 1, neighbor };
  const int n = index[1], t = index[2];
  const double n_high = fraction[1], t_high = fraction[2];
  const double weights[4] = { (1.0 - n_high) * (1.0 - t_high), (1.0 - n_high) * t_high,
                              n_high * (1.0 - t_high), n_high * t_high };
  double rates[2] = { 0.0, 0.0 };
  for(int i = 0; i < 3; ++i) {
    const double w = e_weight[i];
    accumulate_log_rates(e_index[i], n, t, w * weights[0], rates);
    accumulate_log_rates(e_index[i], n, t + 1, w * weights[1], rates);
    accumulate_log_rates(e_index[i], n + 1, t, w * weights[2], rates);
    accumulate_log_rates(e_index[i], n + 1, t + 1, w * weights[3], rates);
  }
  *lambda = exp(rates[0]);
  *drag = exp(rates[1]);
}

/* The table stores two little-endian uint16 log codes per node. */
static uint32_t projected_log_codes(const unsigned char node[4]) {
  return (uint32_t)node[0] | ((uint32_t)node[1] << 8) | ((uint32_t)node[2] << 16)
         | ((uint32_t)node[3] << 24);
}

/* Split a convex interpolation of uint16 codes into a tabulated exponent
 * and a cubic remainder. Its relative error is below 1.6e-10. */
static double exp_quantized_log(const double code) {
  const int k = (int)(code * (1.0 / 32));
  const double y = (code - 32.0 * k) * (1.0 / 4096);
  return neps_exp_grid[k] * (1.0 + y * (1.0 + y * (0.5 + y / 6.0)));
}

/* The shared cold/warm axis contains only one seam plane. Use the original
 * bracket for domain checks, then select a subcell on the refined grid. */
static void interpolate_electron_pair(
      const int species,
      const int index[3],
      const double weight[3],
      double *lambda,
      double *drag) {
  const double xx = 4 * weight[0], yy = 2 * weight[1], zz = 2 * weight[2];
  const int ex = xx == 4 ? 3 : (int)xx;
  const int ny = yy == 2 ? 1 : (int)yy;
  const int tz = zz == 2 ? 1 : (int)zz;
  const int i = 4 * index[0] + ex, j = 2 * index[1] + ny, k = 2 * index[2] + tz;
  const double x = xx - ex, y = yy - ny, z = zz - tz;
  const double lx[2] = { 1 - x, x }, ly[2] = { 1 - y, y }, lz[2] = { 1 - z, z };

  double l = 0.0, d = 0.0;
  for(int a = 0; a < 2; ++a) {
    for(int b = 0; b < 2; ++b) {
      const unsigned char *row = neps_projected_rates[species][i + a][j + b] + 4 * k;
      const double w = lx[a] * ly[b];
      for(int c = 0; c < 2; ++c) {
        const double wc = w * lz[c];
        const uint32_t codes = projected_log_codes(row + 4 * c);
        l += wc * (codes & 65535u);
        d += wc * (codes >> 16);
      }
    }
  }
  *lambda = exp_quantized_log(l);
  *drag = exp_quantized_log(d);
}

ghl_error_codes_t ghl_m1_neutrino_inelastic_equilibrium_moments(
      const double temperature_MeV,
      const double eta,
      const double multiplicity,
      double *n_code,
      double *J_code) {
  if(n_code == NULL || J_code == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(temperature_MeV) || temperature_MeV <= 0.0 || !isfinite(multiplicity)
     || multiplicity <= 0.0) {
    return ghl_error_m1_microphysics_failure;
  }
  double F2, F3;
  if(ghl_m1_neutrino_fermi_dirac_integrals(eta, &F2, &F3)
     != ghl_m1_neutrino_fermi_dirac_success) {
    return ghl_error_m1_microphysics_failure;
  }
  const long double T = temperature_MeV;
  const long double length_nm = NRPyLeakage_units_geom_to_cgs_L * 1.0e7L;
  const long double E0
        = NRPyLeakage_units_geom_to_cgs_M * NRPyLeakage_c_light * NRPyLeakage_c_light;
  const long double unit
        = multiplicity * GHL_NEPS_A_NM * T * T * T * length_nm * length_nm * length_nm;
  const long double n = unit * F2, J = unit * T * F3 * 1.602176634e-6L / E0;
  /* Check the upper bounds before narrowing and the lower bounds after rounding. */
  if(!(n <= DBL_MAX && J <= DBL_MAX && (double)n > 0.0 && (double)J > 0.0)) {
    return ghl_error_m1_microphysics_failure;
  }
  *n_code = (double)n;
  *J_code = (double)J;
  return ghl_success;
}

/* Same-material electron flavors can reuse the binary64 unit factors and
 * electron-axis bracket. Acquire both only when their normal checks run. */
typedef struct {
  double number_unit, energy_unit, rate_scale, electron_weight;
  int electron_index;
  bool units_ready, scale_ready, bracket_ready;
} ghl_neps_material_cache;

static ghl_error_codes_t outside_radiation_domain(
      const bool omit,
      ghl_m1_neutrino_inelastic_coefficients *coefficients) {
  if(!omit) {
    return ghl_error_m1_microphysics_failure;
  }
  *coefficients
        = (ghl_m1_neutrino_inelastic_coefficients){ .omitted_outside_radiation_domain
                                                    = true };
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_inelastic_narrow(
      long double lambda,
      long double drag,
      long double equilibrium,
      double J,
      bool preserve_J,
      ghl_m1_neutrino_inelastic_coefficients *result) {
  /* Check the range before conversion and positivity after rounding to double.
   * A positive T^5 rate can round to zero even when the moments are normal. */
  if(!(fabsl(lambda) <= DBL_MAX && (double)lambda > 0.0 && fabsl(drag) <= DBL_MAX
       && (double)drag > 0.0 && fabsl(equilibrium) <= DBL_MAX
       && (double)equilibrium > 0.0)) {
    return ghl_error_m1_microphysics_failure;
  }
  result->J_eq_number = preserve_J ? J : (double)equilibrium;
  result->energy_relaxation = (double)lambda;
  result->momentum_relaxation = (double)drag;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_inelastic_source(
      double J,
      bool wide,
      const double *calibrated_J,
      ghl_m1_neutrino_inelastic_coefficients *result) {
  if(!wide) {
    if(!isfinite(result->energy_relaxation) || !isfinite(result->momentum_relaxation)
       || !isfinite(result->J_eq_number) || result->energy_relaxation <= 0.0
       || result->momentum_relaxation <= 0.0 || result->J_eq_number <= 0.0) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  if(calibrated_J != NULL) {
    result->J_eq_number = *calibrated_J;
  }
  result->momentum_bound_applied = false;
  result->energy_source = result->energy_relaxation * (result->J_eq_number - J);
  if(!isfinite(result->energy_source)) {
    return ghl_error_m1_invalid_state;
  }
  /* Exact l=0 coefficients obey Q+Gamma_H J >= 0. Preserve this inequality
   * after independent interpolation, so cooling cannot outrun flux damping
   * and turn an admissible rest-frame beam into |F|>E. The diagnostic exposes
   * any use of the bound; it is not a validation claim for angular dynamics. */
  if(result->energy_source < 0.0) {
    const double minimum_drag = -result->energy_source / J;
    if(result->momentum_relaxation < minimum_drag) {
      result->momentum_relaxation = minimum_drag;
      result->momentum_bound_applied = true;
    }
  }
  return ghl_success;
}

static ghl_error_codes_t evaluate_coefficients(
      const ghl_m1_neutrino_rates *restrict rates,
      const double J,
      const double n_com,
      ghl_m1_neutrino_inelastic_coefficients *restrict coefficients,
      ghl_m1_neutrino_inelastic_workspace *workspace,
      ghl_neps_material_cache *material) {
  if(rates == NULL || coefficients == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_inelastic_coefficients result = { 0 };
  if(!rates->inelastic_scattering) {
    *coefficients = result;
    return ghl_success;
  }
  /* The warm table blocks follow the M1 species order. The cold extension
   * only has electron-flavor blocks. */
  if((unsigned)rates->species >= ghl_m1_neutrino_species_count) {
    return ghl_error_m1_microphysics_failure;
  }
  if(!isfinite(J) || J < 0.0 || !isfinite(n_com) || n_com < 0.0) {
    return ghl_error_m1_invalid_state;
  }
  const bool may_omit = rates->species == ghl_m1_neutrino_nux
                        && rates->omit_inelastic_outside_radiation_domain;
  if(J == 0.0 || n_com == 0.0) {
    if(n_com == 0.0 && J > 0.0 && may_omit) {
      return outside_radiation_domain(true, coefficients);
    }
    if(J != 0.0 || n_com != 0.0) {
      return ghl_error_m1_invalid_state;
    }
    /* No seed neutrinos, no scattering, and no spontaneous source. */
    *coefficients = result;
    return ghl_success;
  }
  /* A cached J_eq may come from either reconstruction. Reuse only an
   * exact-key result so the exact fallback is independent of call history. */
  const bool calibrated
        = rates->inelastic_energy_scale != 0.0 || rates->inelastic_number_scale != 0.0;
  const bool at_equilibrium_number = calibrated && n_com == rates->n_eq;
  const double key[] = { J,
                         n_com,
                         rates->spectral.temperature_MeV,
                         rates->spectral.mu_e_MeV,
                         rates->inelastic_number_scale,
                         rates->inelastic_energy_scale,
                         at_equilibrium_number ? rates->J_eq : 0.0 };
  if(workspace != NULL) {
    for(unsigned i = 0; i < workspace->count; ++i) {
      if(workspace->species[i] == rates->species
         && memcmp(workspace->key[i], key, sizeof(key)) == 0) {
        ++workspace->hits;
        *coefficients = workspace->value[i];
        return ghl_success;
      }
    }
    ++workspace->evaluations;
  }
  const double T = rates->spectral.temperature_MeV;
  const bool electron = rates->species != ghl_m1_neutrino_nux;
  const double length_nm = NRPyLeakage_units_geom_to_cgs_L * 1.0e7;
  const double number_unit = GHL_NEPS_A_NM * length_nm * length_nm * length_nm;
  const double mev_per_mass = 1.602176634e-6
                              / (NRPyLeakage_units_geom_to_cgs_M * NRPyLeakage_c_light
                                 * NRPyLeakage_c_light);
  double eta_eq, j_eq, theta, log_theta, n, j;
  double energy_unit = 0.0;
  long double exact_energy_unit = 0.0L;
  bool fast = false;
  {
    double n_unit;
    if(material != NULL && material->units_ready) {
      n_unit = material->number_unit;
      energy_unit = material->energy_unit;
    }
    else {
      n_unit = (T * T) * T * number_unit;
      energy_unit = n_unit * T * mev_per_mass;
      if(material != NULL) {
        material->number_unit = n_unit;
        material->energy_unit = energy_unit;
        material->units_ready = true;
      }
    }
    /* Scale the common per-species units exactly for the four heavy
     * flavors. Keep the long-double path near thermal equilibrium, where
     * a rounded coordinate could change the sign of energy exchange. */
    if(!electron) {
      n_unit *= 4.;
      energy_unit *= 4.;
    }
    if(rates->inelastic_number_scale != 0.0) {
      n_unit *= rates->inelastic_number_scale;
    }
    if(rates->inelastic_energy_scale != 0.0) {
      energy_unit *= rates->inelastic_energy_scale;
    }
    if(isnormal(n_unit) && isnormal(energy_unit)) {
      n = n_com / n_unit;
      j = J / energy_unit;
      if(isnormal(n) && isnormal(j)) {
        fast = direct_coordinates(n, j, electron, &eta_eq, &j_eq, &log_theta);
        if(fast && !electron && fabs(j - j_eq) <= 1.e-10 * j_eq) {
          fast = false;
        }
      }
    }
  }
  if(!fast) {
    const long double length = NRPyLeakage_units_geom_to_cgs_L * 1.0e7L;
    const long double energy_erg
          = NRPyLeakage_units_geom_to_cgs_M * NRPyLeakage_c_light * NRPyLeakage_c_light;
    const long double multiplicity = electron ? 1.0L : 4.0L;
    long double n_unit
          = multiplicity * GHL_NEPS_A_NM * T * T * T * length * length * length;
    exact_energy_unit = n_unit * T * 1.602176634e-6L / energy_erg;
    if(rates->inelastic_number_scale != 0.0) {
      n_unit *= rates->inelastic_number_scale;
    }
    if(rates->inelastic_energy_scale != 0.0) {
      exact_energy_unit *= rates->inelastic_energy_scale;
    }
    /* Validated scales are positive when present. The units use at most
     * four powers of T and one scale. The fixed unit factors and their
     * intermediate products lie between 2^-256 and 2^256. */
#if FLT_RADIX != 2 || LDBL_MAX_EXP <= 5 * DBL_MAX_EXP + 256 \
      || LDBL_MIN_EXP >= 5 * (DBL_MIN_EXP - DBL_MANT_DIG) - 256
    if(!isfinite(n_unit) || !isfinite(exact_energy_unit) || n_unit <= 0.0L
       || exact_energy_unit <= 0.0L) {
      return ghl_error_m1_invalid_state;
    }
#endif
    const long double exact_n = n_com / n_unit, exact_j = J / exact_energy_unit;
    if(!(exact_n <= DBL_MAX && exact_j <= DBL_MAX)) {
      return ghl_error_m1_invalid_state;
    }
    n = (double)exact_n;
    j = (double)exact_j;
    if(!(n > 0.0 && j > 0.0)) {
      return ghl_error_m1_invalid_state;
    }
    if(!direct_coordinates(n, j, electron, &eta_eq, &j_eq, &log_theta)) {
      double eta_nu;
      if(ghl_m1_neutrino_fermi_dirac_equilibrium(n, &eta_eq, &j_eq)
         != ghl_m1_neutrino_fermi_dirac_success) {
        return ghl_error_m1_invalid_state;
      }
      const ghl_m1_neutrino_fermi_dirac_status_t reconstruction
            = ghl_m1_neutrino_fermi_dirac_reconstruct(n, j, &theta, &eta_nu);
      /* The exact Pauli limit is a valid Fermi-Dirac state below the lookup range. */
      if(reconstruction == ghl_m1_neutrino_fermi_dirac_success && theta == 0.0
         && may_omit) {
        return outside_radiation_domain(true, coefficients);
      }
      /* Successful reconstruction gives a finite temperature, including zero. */
      if(reconstruction != ghl_m1_neutrino_fermi_dirac_success || theta <= 0.0) {
        return ghl_error_m1_invalid_state;
      }
      log_theta = log(theta);
    }
    else {
      theta = exp(log_theta);
    }
  }
  else {
    theta = exp(log_theta);
  }
  if(at_equilibrium_number && J == rates->J_eq) {
    log_theta = 0.0;
    theta = 1.0;
  }

  const double cold_edge = electron ? ghl_neps_cold_log_theta[0] : ghl_neps_log_theta[0];
  const double hot_edge = ghl_neps_log_theta[GHL_NEPS_THETA_COUNT - 1];
  /* Fixed-number inversion can amplify moment roundoff near degeneracy. */
  const double temperature_tolerance = 1.0e-10;
  if(log_theta < cold_edge) {
    if(log_theta < cold_edge - temperature_tolerance) {
      return outside_radiation_domain(may_omit, coefficients);
    }
    log_theta = cold_edge;
    theta = exp(cold_edge);
  }
  else if(log_theta > hot_edge) {
    if(log_theta > hot_edge + temperature_tolerance) {
      return outside_radiation_domain(may_omit, coefficients);
    }
    log_theta = hot_edge;
    theta = exp(hot_edge);
  }
  if(!clamp_axis(&eta_eq, -12.0, 12.0)) {
    return outside_radiation_domain(may_omit, coefficients);
  }

  int index[3];
  double weight[3];
  double L, D;
  if(electron) {
    if(material != NULL && material->bracket_ready) {
      index[0] = material->electron_index;
      weight[0] = material->electron_weight;
    }
    else {
      const double eta_e = rates->spectral.mu_e_MeV / T;
      if(!bracket_electron_axis(eta_e, &index[0], &weight[0])) {
        return ghl_error_m1_microphysics_failure;
      }
      if(material != NULL) {
        material->electron_index = index[0];
        material->electron_weight = weight[0];
        material->bracket_ready = true;
      }
    }
    bracket_number_axis(eta_eq, &index[1], &weight[1]);

    /* Cold and warm tables share the plane at Tnu/T = 0.25. */
    const double seam = ghl_neps_log_theta[0];
    if(log_theta < seam - 256.0 * DBL_EPSILON * fabs(seam)) {
      bracket_in_range(
            ghl_neps_cold_log_theta, GHL_NEPS_COLD_COUNT, log_theta, &index[2],
            &weight[2]);
    }
    else {
      /* The temperature was bounded above. Within the seam tolerance,
       * use the shared first plane of the warm and cold tables. */
      bracket_in_range(
            ghl_neps_log_theta, GHL_NEPS_THETA_COUNT, fmax(log_theta, seam), &index[2],
            &weight[2]);
      index[2] += GHL_NEPS_COLD_COUNT - 1;
    }
    interpolate_electron_pair(rates->species, index, weight, &L, &D);
  }
  else {
    if(!brackets(rates->spectral.mu_e_MeV / T, eta_eq, log_theta, index, weight)) {
      return ghl_error_m1_microphysics_failure;
    }
    interpolate_heavy_pair(index, weight, &L, &D);
  }
  if(fast) {
    double scale;
    if(material != NULL && material->scale_ready) {
      scale = material->rate_scale;
    }
    else {
      scale = ((T * T) * T) * (T * T)
              * (GHL_NEPS_AK_S * NRPyLeakage_units_geom_to_cgs_T);
      if(material != NULL) {
        material->rate_scale = scale;
        material->scale_ready = true;
      }
    }
    result.energy_relaxation = scale * L;
    result.momentum_relaxation = scale * D;
    result.J_eq_number = j_eq == j ? J : energy_unit * j_eq;
  }
  else {
    const long double scale = GHL_NEPS_AK_S * (long double)T * T * T * T * T
                              * NRPyLeakage_units_geom_to_cgs_T;
    const long double lambda = scale * L, drag = scale * D;
    const long double equilibrium = exact_energy_unit * j_eq;
    const ghl_error_codes_t conversion = ghl_m1_neutrino_inelastic_narrow(
          lambda, drag, equilibrium, J, electron && j_eq == j, &result);
    if(conversion != ghl_success) {
      return conversion;
    }
  }
  result.temperature_ratio = theta;
  result.eta_number_equilibrium = eta_eq;
  const ghl_error_codes_t source = ghl_m1_neutrino_inelastic_source(
        J, !fast, at_equilibrium_number ? &rates->J_eq : NULL, &result);
  if(source != ghl_success) {
    return source;
  }
  if(workspace != NULL) {
    const unsigned slot = workspace->next;
    memcpy(workspace->key[slot], key, sizeof(key));
    workspace->species[slot] = rates->species;
    workspace->value[slot] = result;
    workspace->next = (slot + 1) % GHL_NEPS_CACHE_SIZE;
    if(workspace->count < GHL_NEPS_CACHE_SIZE) {
      ++workspace->count;
    }
  }
  *coefficients = result;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_inelastic_coefficients_validated(
      const ghl_m1_neutrino_rates *restrict rates,
      const double J,
      const double n_com,
      ghl_m1_neutrino_inelastic_coefficients *restrict coefficients,
      ghl_m1_neutrino_inelastic_workspace *workspace) {
  const ghl_error_codes_t error
        = evaluate_coefficients(rates, J, n_com, coefficients, workspace, NULL);
  if(error == ghl_success && workspace != NULL) {
    workspace->omitted_outside_radiation_domain
          = coefficients->omitted_outside_radiation_domain;
  }
  return error;
}

ghl_error_codes_t ghl_m1_neutrino_inelastic_coefficients_pair_validated(
      const ghl_m1_neutrino_rates *restrict rates_first,
      const double J_first,
      const double n_first,
      const ghl_m1_neutrino_rates *restrict rates_second,
      const double J_second,
      const double n_second,
      ghl_m1_neutrino_inelastic_coefficients pair[restrict 2]) {
  if(rates_first == NULL || rates_second == NULL || pair == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_neps_material_cache material = { 0 };
  const bool same_material
        = rates_first->species == ghl_m1_neutrino_nue
          && rates_second->species == ghl_m1_neutrino_anue
          && rates_first->spectral.temperature_MeV
                   == rates_second->spectral.temperature_MeV
          && rates_first->spectral.mu_e_MeV == rates_second->spectral.mu_e_MeV;
  ghl_neps_material_cache *shared = same_material ? &material : NULL;
  ghl_m1_neutrino_inelastic_coefficients result[2];
  ghl_error_codes_t error
        = evaluate_coefficients(rates_first, J_first, n_first, &result[0], NULL, shared);
  if(error != ghl_success) {
    return error;
  }
  error = evaluate_coefficients(
        rates_second, J_second, n_second, &result[1], NULL, shared);
  if(error != ghl_success) {
    return error;
  }
  pair[0] = result[0];
  pair[1] = result[1];
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_inelastic_coefficients_with_workspace(
      const ghl_m1_neutrino_rates *restrict rates,
      const double J,
      const double n_com,
      ghl_m1_neutrino_inelastic_coefficients *restrict coefficients,
      ghl_m1_neutrino_inelastic_workspace *workspace) {
  if(rates == NULL || coefficients == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(rates->inelastic_scattering) {
    if((unsigned)rates->species >= ghl_m1_neutrino_species_count) {
      return ghl_error_m1_microphysics_failure;
    }
    const ghl_error_codes_t validation = ghl_m1_validate_neutrino_rates(rates, NULL);
    if(validation != ghl_success) {
      return validation;
    }
  }
  return ghl_m1_neutrino_inelastic_coefficients_validated(
        rates, J, n_com, coefficients, workspace);
}

ghl_error_codes_t ghl_m1_compute_neutrino_inelastic_coefficients(
      const ghl_m1_neutrino_rates *restrict rates,
      const double J,
      const double n_com,
      ghl_m1_neutrino_inelastic_coefficients *restrict coefficients) {
  return ghl_m1_neutrino_inelastic_coefficients_with_workspace(
        rates, J, n_com, coefficients, NULL);
}
