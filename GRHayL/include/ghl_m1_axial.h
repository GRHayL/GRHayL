#ifndef GHL_M1_AXIAL_H_
#define GHL_M1_AXIAL_H_

#include <float.h>
#include <math.h>
#include <stddef.h>

/**
 * @file ghl_m1_axial.h
 * @ingroup m1_transport
 * @brief Source-free, plane-parallel Eulerian M1 in Cartesian Minkowski space.
 *
 * The host supplies U = (N,E,Fx,Fy,Fz) and verifies geometry and symmetry.
 * All functions return 1 on success, 0 on failure.
 */
typedef struct ghl_m1_axial_split {
  double pos[5];     /**< (physical z flux + U)/2 */
  double neg[5];     /**< (physical z flux - U)/2 */
  double transverse; /**< Pxx = Pyy */
} ghl_m1_axial_split;

/**
 * Permit the vacuum apex and either exact null ray. Every other packet
 * must lie inside the numerical cone, including before division rounds.
 */
static inline int ghl_m1_axial_valid(const double u[5], const double epsilon_c) {
  if(u == NULL || !(epsilon_c > 0.0 && epsilon_c < 1.0) || !isfinite(u[0]) || u[0] < 0.0
     || !isfinite(u[1]) || u[1] < 0.0 || u[2] != 0.0 || u[3] != 0.0 || !isfinite(u[4])) {
    return 0;
  }
  const double E = u[1], F = fabs(u[4]);
  if(E == 0.0) {
    return u[0] == 0.0 && F == 0.0;
  }
  if(F >= E) {
    return F == E;
  }
  return F / E <= sqrt(1.0 - epsilon_c)
         && (long double)F / E <= sqrtl(1.0L - (long double)epsilon_c);
}

/**
 * Split (N Fz/E, Fz, 0, 0, Pzz) at unit light speed. For |Fz|=E,
 * the sole outgoing characteristic carries the entire packet. No reduced
 * flux is formed for the vacuum apex. Invalid input leaves out untouched.
 */
static inline int
ghl_m1_axial_flux(const double u[5], const double epsilon_c, ghl_m1_axial_split *out) {
  if(out == NULL || !ghl_m1_axial_valid(u, epsilon_c)) {
    return 0;
  }
  const double N = u[0], E = u[1], F = fabs(u[4]);
  const double sign = u[4] < 0.0 ? -1.0 : 1.0;
  ghl_m1_axial_split split = { { 0.0 }, { 0.0 }, 0.0 };
  if(E > 0.0) {
    double *forward = sign > 0.0 ? split.pos : split.neg;
    double *backward = sign > 0.0 ? split.neg : split.pos;
    if(F < E) {
      // Factor E - Pzz to retain precision close to saturation.
      // Minerbo chi = 1/3 + f^2 (6 - 2f + 6f^2)/15.
      const double gap = E - F, f = F / E;
      const double deficit = gap * ((10.0 + f * (10.0 + f * (4.0 + 6.0 * f))) / 15.0);
      split.transverse = 0.5 * deficit;
      backward[0] = -sign * (0.5 * (gap / E)) * N;
      backward[1] = -sign * 0.5 * gap;
      backward[4] = 0.5 * (gap - deficit);
    }
    forward[0] = sign * N + backward[0];
    forward[1] = sign * E + backward[1];
    forward[4] = F + backward[4];
  }
  *out = split;
  return 1;
}

/**
 * @ingroup m1_transport
 * @brief Return the conservative correction to a piecewise-constant null sweep.
 *
 * The host supplies seven (N,E) averages for one species on a uniform line
 * in propagation order. It must verify Cartesian Minkowski geometry, plane
 * symmetry, a single exact null direction, no sources and valid history.
 * For a swept fraction p in [0,1] the right integral in cell units is
 * p*u[3]+delta. Subtract successive integrals for a shared face transfer,
 * accounting for whole-cell shifts. Keep the same stencil for both ends
 * of a partial sweep. Vacuum has N=E=0. Each nonempty parcel has N,E>0.
 * Infeasible control bounds recover the constant profile. Invalid input
 * returns zero without modifying delta.
 */
static inline int
ghl_m1_axial_swept_correction(const double u[7][2], const double p, double delta[2]) {
  if(!u || !delta || !(p >= 0 && p <= 1)) {
    return 0;
  }
  for(int j = 0; j < 7; ++j) {
    if(!isfinite(u[j][0]) || !isfinite(u[j][1]) || u[j][0] < 0 || u[j][1] < 0
       || (u[j][0] == 0) != (u[j][1] == 0)) {
      return 0;
    }
  }

  const double N = u[3][0], E = u[3][1];
  if(p == 0 || p == 1 || E == 0) {
    delta[0] = delta[1] = 0;
    return 1;
  }
  // For two plateaus separated by one cut, the same fraction of the
  // parcel must be occupied by the right state in both moments.
  if(u[1][0] == u[2][0] && u[1][1] == u[2][1] && u[5][0] == u[4][0] && u[5][1] == u[4][1]
     && N >= fmin(u[2][0], u[4][0]) && N <= fmax(u[2][0], u[4][0])
     && E >= fmin(u[2][1], u[4][1]) && E <= fmax(u[2][1], u[4][1])
     && ((long double)N - u[2][0]) * (u[4][1] - E)
              == ((long double)E - u[2][1]) * (u[4][0] - N)) {
    for(int k = 0; k < 2; ++k) {
      const double l = u[2][k], v = u[3][k], r = u[4][k];
      delta[k] = copysign(fmin(p * fabs(r - v), (1 - p) * fabs(v - l)), r - l);
    }
    return 1;
  }

  // Degree-six Bernstein coefficients for the polynomial matching the
  // seven cell means. Rows 4..6 follow by reflection. Each basis function
  // integrates to 1/7, so zero-sum deviations preserve the cell average.
  static const int weight[3][7] = { { -540, 4500, -18180, 57420, 38520, -6840, 720 },
                                    { -540, 4640, -19930, 74570, 21370, -5090, 580 },
                                    { -393, 3583, -17270, 86890, 4535, -2017, 272 } };
  const long double ratio = (long double)N / E;
  long double lo = ratio, hi = ratio;
  for(int j = 2; j <= 4; j += 2) {
    if(u[j][1] == 0) {
      continue;
    }
    const long double neighbor = (long double)u[j][0] / u[j][1];
    if(neighbor < lo) {
      lo = neighbor;
    }
    if(neighbor > hi) {
      hi = neighbor;
    }
  }
  // Positive double ratios range from DBL_TRUE_MIN/DBL_MAX to its reciprocal.
  // Only check for underflow and overflow if long double cannot span that range.
#if LDBL_MAX_EXP <= DBL_MAX_EXP - DBL_MIN_EXP + DBL_MANT_DIG \
      || LDBL_MIN_EXP > DBL_MIN_EXP - DBL_MANT_DIG - DBL_MAX_EXP
  if(!(lo > 0) || !isfinite(hi)) {
    return 0;
  }
#endif
  const int extremum = ratio == lo || ratio == hi;
  long double d[2][7] = { { 0 } };
  for(int k = extremum ? 1 : 0; k < 2; ++k) {
    const double l = u[2][k], v = u[3][k], r = u[4][k];
    if(!((l < v && v < r) || (r < v && v < l))) {
      continue;
    }
    long double low = 0, high = 0;
    for(int i = 0; i < 7; ++i) {
      if(i == 3) {
        continue;
      }
      for(int j = 0; j < 7; ++j) {
        d[k][i] += weight[i < 3 ? i : 6 - i][j]
                   * ((long double)u[i < 3 ? j : 6 - j][k] - v);
      }
      // The absolute weights in each row sum to less than 2^18. Each
      // difference of nonnegative cell averages is at most DBL_MAX.
#if LDBL_MAX_EXP <= DBL_MAX_EXP + 18
      if(!isfinite(d[k][i])) {
        return 0;
      }
#endif
      d[k][i] /= 75600;
      d[k][3] -= d[k][i];
    }
    for(int i = 0; i < 7; ++i) {
      if(d[k][i] < low) {
        low = d[k][i];
      }
      if(d[k][i] > high) {
        high = d[k][i];
      }
    }
    long double theta = 1;
    if(low < fmin(l, r) - v) {
      theta = (fmin(l, r) - v) / low;
    }
    if(theta * high > fmax(l, r) - v) {
      theta = (fmax(l, r) - v) / high;
    }
    for(int i = 0; i < 7; ++i) {
      d[k][i] *= theta;
    }
  }

  // Keep every control pair between the neighboring N/E ratios. The
  // Bernstein basis is nonnegative, so any swept interval inherits them.
  // Redistribute the number correction within the available bounds.
  const long double nmin = fmin(N, fmin(u[2][0], u[4][0])) - N;
  const long double nmax = fmax(N, fmax(u[2][0], u[4][0])) - N;
  if(extremum) {
    // An extremal mean ratio forces that ratio throughout the parcel.
    long double theta = 1;
    for(int i = 0; i < 7; ++i) {
      const long double dn = ratio * d[1][i];
      if(theta * dn > nmax) {
        theta = nmax / dn;
      }
      if(theta * dn < nmin) {
        theta = nmin / dn;
      }
    }
    for(int i = 0; i < 7; ++i) {
      d[1][i] *= theta;
      d[0][i] = ratio * d[1][i];
    }
  }
  else {
    long double lower[7], upper[7], sum = 0, down = 0, up = 0;
    for(int i = 0; i < 7; ++i) {
      const long double energy = E + d[1][i];
      lower[i] = fmaxl(nmin, lo * energy - N);
      upper[i] = fminl(nmax, hi * energy - N);
      if(lower[i] > upper[i]) {
        goto constant;
      }
      d[0][i] = fmaxl(lower[i], fminl(upper[i], d[0][i]));
      sum += d[0][i];
      down += d[0][i] - lower[i];
      up += upper[i] - d[0][i];
    }
    if(sum > down || -sum > up) {
      goto constant;
    }
    if(sum != 0) {
      const long double fraction = sum > 0 ? sum / down : -sum / up;
      for(int i = 0; i < 7; ++i) {
        d[0][i] += fraction * ((sum > 0 ? lower[i] : upper[i]) - d[0][i]);
      }
    }
  }
  // The primitive has cumulative coefficients divided by seven.
  // Factor out p*(1-p). The remaining weights are binom(7,i+1)/7.
  for(int k = 0; k < 2; ++k) {
    static const int choose[6] = { 1, 3, 5, 5, 3, 1 };
    long double cumulative = 0, value = 0, power = 1;
    for(int i = 0; i < 6; ++i) {
      cumulative += d[k][i];
      value = (1 - p) * value + choose[i] * power * cumulative;
      power *= p;
    }
    delta[k] = (double)(p * (1 - p) * value);
  }
  return 1;

constant:
  delta[0] = delta[1] = 0;
  return 1;
}

#endif
