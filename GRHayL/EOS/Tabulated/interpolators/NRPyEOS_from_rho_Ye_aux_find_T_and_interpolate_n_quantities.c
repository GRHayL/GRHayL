#include "NRPyEOS_tabulated_helpers.h"
#include "ghl_nrpyeos_tabulated.h"

/*
 * (c) 2022 Leo Werneck
 */

// All auxiliary fields except physical h are affine in u = log(T) in one cell.
// For h we interpolate log(shifted energy) and log(P) on the same two planes.
typedef struct {
  const ghl_eos_parameters *eos;
  NRPyEOS_ray ray;
  int key;
  double rho, target, precision;
} temperature_search;

typedef struct {
  double a, p;
} plane_values;

typedef struct {
  double u, value, slope, roundoff;
} evaluation;

static inline plane_values read_plane(const temperature_search *s, int it) {
  const bool h = s->key == NRPyEOS_enthalpy_key;
  return (plane_values){
    NRPyEOS_on_plane(s->eos, &s->ray, it, h ? NRPyEOS_eps_key : s->key),
    h ? NRPyEOS_on_plane(s->eos, &s->ray, it, NRPyEOS_press_key) : 0.0
  };
}

static inline evaluation
evaluate(const temperature_search *s, int i, plane_values l, plane_values r, double u) {
  const double *axis = s->eos->table_logT + i;
  const double du = axis[1] - axis[0];
  // The outward search evaluates many grid points. Their plane values are exact.
  const double t = u == axis[0] ? 0.0 : u == axis[1] ? 1.0 : NRPyEOS_fraction(axis, 0, u);
  const double a = NRPyEOS_linear(l.a, r.a, t);
  double value = a, slope = (r.a - l.a) / du;
  double scale = 1.0 + fabs(l.a) + fabs(r.a);
  if(s->key == NRPyEOS_enthalpy_key) {
    const double e = exp(a);
    const double p = exp(NRPyEOS_linear(l.p, r.p, t)) / s->rho;
    value = 1.0 + (e - s->eos->energy_shift) + p;
    slope = e * slope + p * ((r.p - l.p) / du);
    scale = 1.0 + fabs(s->eos->energy_shift) + e * scale
            + p * (1.0 + fabs(l.p) + fabs(r.p));
    if(!(e > 0 && p > 0 && value > 0)) {
      value = NAN;
    }
  }
  // Include interpolation and exp/log roundoff and the coordinate error
  // when the recovered temperature is converted back to log(T).
  return (evaluation){ u, value, slope,
                       DBL_EPSILON * (8 * scale + 4 * (1 + fabs(u)) * fabs(slope)) };
}

static inline bool matches(const temperature_search *s, evaluation x) {
  if(!isfinite(x.value) || !isfinite(x.roundoff)) {
    return false;
  }
  const double tol = s->key == NRPyEOS_enthalpy_key
                           ? s->precision * fmin(s->target, fabs(x.slope))
                           : s->precision;
  return fabs(x.value - s->target) <= tol + x.roundoff;
}

static inline bool brackets(double a, double b, double target) {
  return (a <= target && target <= b) || (b <= target && target <= a);
}

// Once bracketed, a linear field takes one step. Keep Newton inside
// the selected monotone piece of h and bisect on a poor step.
static bool refine(
      const temperature_search *s,
      int i,
      plane_values l,
      plane_values r,
      evaluation a,
      evaluation b,
      double seed,
      double *root) {
  if(matches(s, a) || matches(s, b)) {
    *root = matches(s, b) && (!matches(s, a) || fabs(seed - b.u) < fabs(seed - a.u))
                  ? b.u
                  : a.u;
    return true;
  }
  if(!brackets(a.value, b.value, s->target) || a.value == b.value) {
    return false;
  }
  double u = a.u + (b.u - a.u) * ((s->target - a.value) / (b.value - a.value));
  for(int n = 0; n < 64; n++) {
    const evaluation x = evaluate(s, i, l, r, u);
    if(matches(s, x)) {
      *root = u;
      return true;
    }
    if(!isfinite(x.value)) {
      return false;
    }
    if(brackets(a.value, x.value, s->target)) {
      b = x;
    }
    else {
      a = x;
    }
    const double trial = x.slope == 0 ? NAN : u + (s->target - x.value) / x.slope;
    u = trial > a.u && trial < b.u && n < 10 ? trial : a.u + 0.5 * (b.u - a.u);
    if(u == a.u || u == b.u) {
      break;
    }
  }
  return false;
}

typedef struct {
  evaluation min, max;
  bool invalid;
} extrema;

static void include_point(extrema *range, evaluation x) {
  if(!isfinite(x.value) || !isfinite(x.roundoff)) {
    range->invalid = true;
  }
  if(x.value < range->min.value || (x.value == range->min.value && x.u < range->min.u)) {
    range->min = x;
  }
  if(x.value > range->max.value) {
    range->max = x;
  }
}

// H'' is a sum of nonnegative terms. Opposite logarithmic slopes
// can give two roots separated by one interior minimum.
static bool search_cell(
      const temperature_search *s,
      int i,
      plane_values l,
      plane_values r,
      double lo,
      double hi,
      double seed,
      extrema *range,
      double *root) {
  const double *u = s->eos->table_logT + i;
  evaluation a = evaluate(s, i, l, r, fmax(lo, u[0]));
  evaluation b = evaluate(s, i, l, r, fmin(hi, u[1]));
  include_point(range, a);
  include_point(range, b);
  if(range->invalid) {
    return false;
  }
  if(a.slope < 0 && b.slope > 0) {
    const double de = r.a - l.a, dp = r.p - l.p;
    const double t
          = (log(fabs(dp)) - log(fabs(de)) + l.p - log(s->rho) - l.a) / (de - dp);
    evaluation mid = evaluate(s, i, l, r, ghl_clamp(u[0] + (u[1] - u[0]) * t, a.u, b.u));
    include_point(range, mid);
    double left, right;
    const bool ok_l = refine(s, i, l, r, a, mid, seed, &left);
    const bool ok_r = refine(s, i, l, r, mid, b, seed, &right);
    if(ok_l || ok_r) {
      *root = ok_l && (!ok_r || fabs(left - seed) <= fabs(right - seed)) ? left : right;
      return true;
    }
    return false;
  }
  return refine(s, i, l, r, a, b, seed, root);
}

// Try the seed and a short Newton search first. On a flat cell or a
// failed step, expand from the seed, reusing each shared plane.
static ghl_error_codes_t NRPyEOS_findtemp_from_any(
      temperature_search *s,
      double ye,
      double Tmin,
      double Tmax,
      double *T,
      bool *project) {
  const ghl_eos_parameters *eos = s->eos;
  const double *u = eos->table_logT;
  const double lo = Tmin == eos->table_T_min ? u[0] : log(Tmin);
  const double hi = Tmax == eos->table_T_max ? u[eos->N_T - 1] : log(Tmax);
  if(!NRPyEOS_set_ray(eos, log(s->rho), ye, &s->ray) || !isfinite(lo) || !isfinite(hi)
     || lo > hi) {
    return ghl_error_invalid_eos_parameters;
  }
  const double seed
        = isfinite(*T) && *T > 0 ? ghl_clamp(log(*T), lo, hi) : 0.5 * (lo + hi);
  double root = seed;
  const int start = NRPyEOS_cell(u, eos->N_T, eos->dtempi, seed);
  if(start < 0) {
    return ghl_error_invalid_eos_table;
  }
  int i = start;
  bool found = false;
  for(int n = 0; n < 10; n++) {
    const plane_values l = read_plane(s, i), r = read_plane(s, i + 1);
    evaluation x = evaluate(s, i, l, r, root);
    if(!isfinite(x.value) || !isfinite(x.roundoff)) {
      return ghl_error_invalid_eos_table;
    }
    if(s->key != NRPyEOS_enthalpy_key && l.a != r.a && brackets(l.a, r.a, s->target)) {
      // Solve the affine equation directly to avoid carrying warm-start
      // residuals into an interpolated field close to zero.
      const double fraction = (s->target - l.a) / (r.a - l.a);
      const double candidate = NRPyEOS_linear(u[i], u[i + 1], fraction);
      if(candidate >= lo && candidate <= hi
         && matches(s, evaluate(s, i, l, r, candidate))) {
        root = candidate;
        found = true;
        break;
      }
    }
    if(matches(s, x)) {
      found = true;
      break;
    }
    if(x.slope == 0) {
      break;
    }
    const double step = (s->target - x.value) / x.slope;
    if(!isfinite(step)) {
      break;
    }
    const double next = ghl_clamp(root + step, lo, hi);
    if(next == root) {
      break;
    }
    if(next >= u[i] && next <= u[i + 1]) {
      // Solve both pieces when a stationary point is possible.
      if((r.a - l.a) * (r.p - l.p) < 0) {
        break;
      }
      if(s->key == NRPyEOS_enthalpy_key && matches(s, evaluate(s, i, l, r, next))) {
        root = next;
        found = true;
        break;
      }
    }
    root = next;
    i = NRPyEOS_cell(u, eos->N_T, eos->dtempi, root);
    if(i < 0) {
      return ghl_error_invalid_eos_table;
    }
  }
  if(!found) {
    extrema range = { .min.value = INFINITY, .max.value = -INFINITY };
    int left = start, right = start + 1;
    plane_values l = read_plane(s, left), r = read_plane(s, right);
    found = search_cell(s, left, l, r, lo, hi, seed, &range, &root);
    while(!found && !range.invalid) {
      const bool down = left > 0 && u[left] > lo;
      const bool up = right + 1 < eos->N_T && u[right] < hi;
      if(!down && !up) {
        break;
      }
      if(down && (!up || seed - u[left] <= u[right] - seed)) {
        const plane_values prev = l;
        l = read_plane(s, --left);
        found = search_cell(s, left, l, prev, lo, hi, seed, &range, &root);
      }
      else {
        const plane_values prev = r;
        r = read_plane(s, ++right);
        found = search_cell(s, right - 1, prev, r, lo, hi, seed, &range, &root);
      }
    }
    if(range.invalid) {
      return ghl_error_invalid_eos_table;
    }
    if(!found) {
      // Saturation needs a proved range miss. Interior failures are errors.
      if(s->target >= range.min.value && s->target <= range.max.value) {
        return ghl_error_table_bisection;
      }
      const bool low = s->target < range.min.value;
      if(project) {
        *project = true;
      }
      else if(!low || s->key == NRPyEOS_enthalpy_key || range.min.u != lo) {
        return ghl_error_table_bisection;
      }
      root = low ? range.min.u : range.max.u;
    }
  }
  const double result = root <= lo   ? Tmin
                        : root >= hi ? Tmax
                                     : ghl_clamp(exp(root), Tmin, Tmax);
  if(!isfinite(result) || result <= 0) {
    return ghl_error_table_bisection;
  }
  if(found) {
    const double returned = log(result);
    i = NRPyEOS_cell(u, eos->N_T, eos->dtempi, returned);
    if(i < 0
       || !matches(
             s, evaluate(s, i, read_plane(s, i), read_plane(s, i + 1), returned))) {
      return ghl_error_table_bisection;
    }
  }
  *T = result;
  return ghl_success;
}

ghl_error_codes_t NRPyEOS_bounded_enthalpy_temperature(
      const ghl_eos_parameters *eos,
      double rho,
      double ye,
      double h,
      double *T,
      bool *limited) {
  temperature_search s = { .eos = eos,
                           .key = NRPyEOS_enthalpy_key,
                           .rho = rho,
                           .target = h,
                           .precision = eos->root_finding_precision };
  *limited = false;
  return NRPyEOS_findtemp_from_any(&s, ye, eos->T_min, eos->T_max, T, limited);
}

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
  if(n < 0 || n > NRPyEOS_ntablekeys || tablevar_in_key < 0
     || tablevar_in_key >= NRPyEOS_ntablekeys) {
    return ghl_error_exceed_table_vars;
  }
  ghl_error_codes_t error = NRPyEOS_checkbounds_kt0_noTcheck(eos, rho, Y_e);
  if(error) {
    return error;
  }
  if(!isfinite(tablevar_in) || !isfinite(prec) || prec <= 0) {
    return ghl_error_invalid_eos_parameters;
  }
  temperature_search s = { .eos = eos,
                           .key = tablevar_in_key,
                           .rho = rho,
                           .target = tablevar_in,
                           .precision = prec };
  if(s.key == NRPyEOS_enthalpy_key) {
    if(tablevar_in <= 0) {
      return ghl_error_invalid_eos_parameters;
    }
  }
  else if(s.key == NRPyEOS_eps_key || s.key == NRPyEOS_press_key) {
    if(s.key == NRPyEOS_eps_key) {
      s.target += eos->energy_shift;
      if(s.target <= 0) {
        return ghl_error_table_neg_energy;
      }
    }
    if(!isfinite(s.target) || s.target <= 0) {
      return ghl_error_invalid_eos_parameters;
    }
    s.target = log(s.target);
    s.precision = log1p(prec);
  }
  else {
    s.precision *= fmax(1.0, fabs(s.target));
  }
  double result = *T;
  error = NRPyEOS_findtemp_from_any(
        &s, Y_e, eos->table_T_min, eos->table_T_max, &result, NULL);
  if(error) {
    return error;
  }
  error = NRPyEOS_from_rho_Ye_T_interpolate_n_quantities(
        eos, n, rho, Y_e, result, tablevars_keys, tablevars);
  if(!error) {
    *T = result;
  }
  return error;
}
