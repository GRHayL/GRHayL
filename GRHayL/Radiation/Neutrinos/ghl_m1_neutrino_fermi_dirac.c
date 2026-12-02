#include "ghl_m1_neutrino_fermi_dirac.h"
#include "ghl_m1_neutrino_fermi_dirac_seed.h"
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>

static const double pi2 = 9.8696044010893586188;
static const double log2_value = 0.69314718055994530942;
static const double log3_value = 1.0986122886681096914;
static const double log6_value = 1.7917594692280550008;

/* For z in [0,1], approximate -Li_{k+1}(-z)/z. Coefficients are the
 * degree-23 Chebyshev interpolant, evaluated by Horner. No runtime table
 * initialization or quadrature; two 24-coefficient polynomials per call.
 * Reflection identities extend these polynomials to positive degeneracy.
 */
/* F2/(2! z), Chebyshev-interpolated polynomial; max error estimate 1.352e-22. */
static const double p2[24] = { -2.248332828569548e-08,
                               2.965159914232086e-07,
                               -1.8702810025600709e-06,
                               7.5443176971474346e-06,
                               -2.2003667815026364e-05,
                               4.9890618967023942e-05,
                               -9.271187047531363e-05,
                               0.00014771260438091065,
                               -0.00021048807653720967,
                               0.00027923700658860612,
                               -0.00035722477864214187,
                               0.00045265100772618074,
                               -0.00057798539811474499,
                               0.00075114879722706701,
                               -0.00099996938228129697,
                               0.0013717376840830888,
                               -0.0019531245090229213,
                               0.0029154518545549926,
                               -0.0046296296272460465,
                               0.0079999999999055046,
                               -0.015624999999997689,
                               0.037037037037037007,
                               -0.125,
                               1 };
/* F3/(3! z), Chebyshev-interpolated polynomial; max error estimate 7.179e-24. */
static const double p3[24] = { -1.2579308378785072e-09,
                               1.6674066097390702e-08,
                               -1.0586444397755028e-07,
                               4.3075323935496526e-07,
                               -1.2710569240463126e-06,
                               2.9280867328920245e-06,
                               -5.5609280261368138e-06,
                               9.1260889873344202e-06,
                               -1.3526404303874699e-05,
                               1.8868658189863346e-05,
                               -2.5655175667291752e-05,
                               3.4881133749346309e-05,
                               -4.8187588586939304e-05,
                               6.8292605702832375e-05,
                               -9.999838469002395e-05,
                               0.00015241555625674695,
                               -0.00024414059901957882,
                               0.00041649312571860386,
                               -0.00077160493814523387,
                               0.0015999999999949867,
                               -0.0039062499999998773,
                               0.012345679012345677,
                               -0.0625,
                               1 };

static double
negative_polynomials(double eta, double *q2, double *q3, double *dq2, double *dq3) {
  const double z = exp(-fabs(eta));
  double a = p2[0], b = p3[0], da = 0.0, db = 0.0;
  int i;
  for(i = 1; i < 24; ++i) {
    da = da * z + a;
    db = db * z + b;
    a = a * z + p2[i];
    b = b * z + p3[i];
  }
  *q2 = a;
  *q3 = b;
  *dq2 = da;
  *dq3 = db;
  return z;
}

/* Also return the logarithmic excess above the zero-temperature ratio,
 * log(F3/F2^(4/3)) - log(3^(4/3)/4). Use log1p in the degenerate tail
 * so the inversion does not subtract large, almost equal logarithms. */
static void log_integrals(
      double eta,
      double *l2,
      double *l3,
      double *excess,
      double *dl2,
      double *dexcess) {
  double a, b, da, db;
  const double minimum = (4.0 / 3.0) * log3_value - 2.0 * log2_value;
  const double z = negative_polynomials(eta, &a, &b, &da, &db);
  if(eta <= 0.0) {
    *dl2 = 1.0 + z * da / a;
    *dexcess = -1.0 / 3.0 + z * db / b - (4.0 / 3.0) * z * da / a;
    *l2 = log2_value + eta + log(a);
    *l3 = log6_value + eta + log(b);
    *excess = log6_value - (4.0 / 3.0) * log2_value - eta / 3.0 + log(b)
              - (4.0 / 3.0) * log(a) - minimum;
  }
  else if(eta < 1.0) {
    *l2 = log(2.0 * z * a + eta * (eta * eta + pi2) / 3.0);
    *l3
          = log(eta * eta * (eta * eta / 4.0 + pi2 / 2.0) + 7.0 * pi2 * pi2 / 60.0
                - 6.0 * z * b);
    *dl2 = (eta * eta + pi2 / 3.0 - 2.0 * z * (a + z * da)) * exp(-*l2);
    *dexcess = (eta * (eta * eta + pi2) + 6.0 * z * (b + z * db)) * exp(-*l3)
               - (4.0 / 3.0) * (*dl2);
    *excess = *l3 - (4.0 / 3.0) * (*l2) - minimum;
  }
  else {
    const double inverse = 1.0 / eta;
    const double u = inverse * inverse;
    const double c2 = log1p(pi2 * u + 6.0 * z * a * u * inverse);
    const double c3
          = log1p(2.0 * pi2 * u + (7.0 * pi2 * pi2 / 15.0 - 24.0 * z * b) * u * u);
    const double dc2
          = (-2.0 * pi2 * u * inverse
             + 6.0 * u * inverse * (-z * (a + z * da) - 3.0 * z * a * inverse))
            * exp(-c2);
    const double dc3
          = (-4.0 * pi2 * u * inverse
             + u * u
                     * (24.0 * z * (b + z * db)
                        - 4.0 * (7.0 * pi2 * pi2 / 15.0 - 24.0 * z * b) * inverse))
            * exp(-c3);
    *dl2 = 3.0 * inverse + dc2;
    *dexcess = dc3 - (4.0 / 3.0) * dc2;
    *l2 = 3.0 * log(eta) - log3_value + c2;
    *l3 = 4.0 * log(eta) - 2.0 * log2_value + c3;
    *excess = c3 - (4.0 / 3.0) * c2;
  }
}

static bool exp_energy_moment(double log_moment, double *moment) {
#if FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024
  /* Largest binary64 argument below log(DBL_MAX). Its exponential is
   * more than 200 representable values below DBL_MAX. Checking the
   * argument also rejects overflow when exp rounds toward a finite value. */
  const double limit = 0x1.62e42fefa39efp+9;
#else
  const double limit = log(DBL_MAX);
#endif
  if(!(log_moment <= limit)) {
    return false;
  }
  const double value = exp(log_moment);
#if FLT_RADIX != 2 || DBL_MANT_DIG != 53 || DBL_MAX_EXP != 1024
  if(!isfinite(value)) {
    return false;
  }
#endif
  *moment = value;
  return true;
}

ghl_m1_neutrino_fermi_dirac_status_t
ghl_m1_neutrino_fermi_dirac_integrals(double eta, double *F2, double *F3) {
  double a, b, excess, derivative, dexcess;
  if(!F2 || !F3 || F2 == F3 || !isfinite(eta)) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  log_integrals(eta, &a, &b, &excess, &derivative, &dexcess);
  /* F3 bounds the range of F2. At nonpositive eta both moments are
   * small, and at large positive eta F3 grows faster (eta^4 vs eta^3). */
  double energy;
  if(!exp_energy_moment(b, &energy)) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  *F2 = exp(a);
  *F3 = energy;
  return ghl_m1_neutrino_fermi_dirac_success;
}

/* Keep the Newton step inside the bracket and periodically bisect so a
 * poor step cannot stall bracket contraction. */
static inline double bracketed_newton_step(
      double mid, double residual, double derivative, double lo, double hi, int iteration) {
  const double next = mid - residual / derivative;
  /* A strict open interval rejects nonfinite proposals as well. */
  if(!(next > lo && next < hi) || iteration % 8 == 7) {
    return lo + 0.5 * (hi - lo);
  }
  return next;
}

ghl_m1_neutrino_fermi_dirac_status_t
ghl_m1_neutrino_fermi_dirac_equilibrium(double n, double *eta, double *J) {
  double lo, hi, mid = 0.0, l2, l3, excess, target, derivative, dexcess;
  if(!eta || !J || eta == J || !isfinite(n) || n < 0.0) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  if(n == 0.0) {
    *eta = -INFINITY;
    *J = 0.0;
    return ghl_m1_neutrino_fermi_dirac_success;
  }
  target = log(n);
  lo = target - log2_value;
  hi = fmax(1.0, exp((target + log3_value) / 3.0));
  mid = inverse_seed(target, seed_l2, 0, target < 1.0 ? lo : hi);
  /* Keep the moments synchronized with mid, including at the iteration limit. */
  log_integrals(mid, &l2, &l3, &excess, &derivative, &dexcess);
  for(int i = 0; i < 80; ++i) {
    const double residual = l2 - target;
    if(fabs(residual) <= 4.0 * DBL_EPSILON * fmax(1.0, fabs(target))) {
      break;
    }
    if(residual < 0.0) {
      lo = mid;
    }
    else {
      hi = mid;
    }
    const double next = bracketed_newton_step(mid, residual, derivative, lo, hi, i);
    if(next == mid) {
      break;
    }
    mid = next;
    log_integrals(mid, &l2, &l3, &excess, &derivative, &dexcess);
  }
  if(fabs(l2 - target) > 64.0 * DBL_EPSILON * fmax(1.0, fabs(target))) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  double energy;
  if(!exp_energy_moment(l3, &energy)) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  *eta = mid;
  *J = energy;
  return ghl_m1_neutrino_fermi_dirac_success;
}

ghl_m1_neutrino_fermi_dirac_status_t ghl_m1_neutrino_fermi_dirac_reconstruct(
      double n,
      double J,
      double *temperature_ratio,
      double *eta) {
  double ln, lj, target, tolerance, lo, hi, mid = 0.0, l2, l3, excess, t;
  double derivative, dexcess;
  const double minimum = (4.0 / 3.0) * log3_value - 2.0 * log2_value;
  if(!temperature_ratio || !eta || temperature_ratio == eta || !isfinite(n)
     || !isfinite(J) || n < 0.0 || J < 0.0) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  if(n == 0.0) {
    if(J != 0.0) {
      return ghl_m1_neutrino_fermi_dirac_invalid_moments;
    }
    *temperature_ratio = 0.0;
    *eta = -INFINITY;
    return ghl_m1_neutrino_fermi_dirac_success;
  }
  if(J == 0.0) {
    return ghl_m1_neutrino_fermi_dirac_below_pauli_bound;
  }
  ln = log(n);
  lj = log(J);
  target = lj - (4.0 / 3.0) * ln - minimum;
  tolerance = 16.0 * DBL_EPSILON * (1.0 + fabs(lj) + (4.0 / 3.0) * fabs(ln));
  if(target < -tolerance) {
    return ghl_m1_neutrino_fermi_dirac_below_pauli_bound;
  }
  if(target <= tolerance) {
    *temperature_ratio = 0.0;
    *eta = INFINITY;
    return ghl_m1_neutrino_fermi_dirac_success;
  }
  /* Classical and Sommerfeld limits give generous finite brackets. */
  lo = fmin(
        -1.0, 3.0 * (log6_value - (4.0 / 3.0) * log2_value - minimum - target) - 2.0);
  hi = fmax(2.0, 2.0 * sqrt(2.0 * pi2 / (3.0 * target)));
  mid = inverse_seed(target, seed_excess, 1, target > 1.0 ? lo + 2.0 : 0.5 * hi);
  log_integrals(mid, &l2, &l3, &excess, &derivative, &dexcess);
  for(int i = 0; i < 80; ++i) {
    const double residual = excess - target;
    if(fabs(residual) <= 4.0 * DBL_EPSILON * target) {
      break;
    }
    if(residual > 0.0) {
      lo = mid;
    }
    else {
      hi = mid;
    }
    const double next = bracketed_newton_step(mid, residual, dexcess, lo, hi, i);
    if(next == mid) {
      break;
    }
    mid = next;
    log_integrals(mid, &l2, &l3, &excess, &derivative, &dexcess);
  }
  /* Never report an unconverged bounded iteration as a successful inverse.
   * The second term admits one rounding-sized step in eta near eta=0. */
  if(fabs(excess - target)
     > 64.0 * DBL_EPSILON * target
             + 16.0 * DBL_EPSILON * fabs(dexcess) * fmax(1.0, fabs(mid))) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  /* The Pauli tolerance bounds hi below 1e8 and hence l2 below 60.
   * Even the smallest positive binary64 n keeps (ln - l2)/3 above -269. */
  t = exp((ln - l2) / 3.0);
  if(!isfinite(t)) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  *temperature_ratio = t;
  *eta = mid;
  return ghl_m1_neutrino_fermi_dirac_success;
}
