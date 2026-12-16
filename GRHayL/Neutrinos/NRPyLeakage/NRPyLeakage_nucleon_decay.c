#include "NRPyLeakage_nucleon_decay.h"

/* glibc's x86-64 libmvec ABI is available through the usual -lm link. */
#if defined(__GLIBC__) && defined(__x86_64__) && defined(__GNUC__) \
      && !defined(NRPYL_DISABLE_DECAY_AVX2)
#if __GLIBC_PREREQ(2, 22)
#include <immintrin.h>
#define NRPYL_HAVE_DECAY_AVX2 1
#ifdef __cplusplus
extern "C" {
#endif
extern __attribute__((target("avx2"))) __m256d _ZGVdN4v_exp(__m256d);
#ifdef __cplusplus
}
#endif
#endif
#endif

static const double nrpyl_decay_nodes[16] = {
  0.0052995325041750307, 0.0277124884633837,  0.067184398806084122, 0.1222977958224985,
  0.19106187779867811,   0.27099161117138632, 0.35919822461037054,  0.45249374508118129,
  0.54750625491881877,   0.64080177538962946, 0.72900838882861363,  0.80893812220132189,
  0.87770220417750155,   0.93281560119391593, 0.9722875115366163,   0.99470046749582497
};
static const double nrpyl_decay_weights[16] = {
  0.013576229705877088, 0.031126761969323728, 0.047579255841246303, 0.062314485627767036,
  0.074797994408288354, 0.084578259697501323, 0.09130170752246182,  0.09472530522753432,
  0.09472530522753432,  0.09130170752246182,  0.084578259697501323, 0.074797994408288354,
  0.062314485627767036, 0.047579255841246303, 0.031126761969323728, 0.013576229705877088
};

#ifdef NRPYL_HAVE_DECAY_AVX2
/* Sixteen Gauss-Legendre nodes on [0,1], with the scalar endpoint transform.
 * Dispatch calls this only for ordinary scalar leakage moments. */
static __attribute__((target("avx2"))) void nrpyl_cc_decay_avx2(
      const double T,
      const double lepton_edge_over_T,
      const double eta_nu,
      const double hi,
      const int panels,
      const double fd[2],
      double emission[2],
      double inverse[2]) {
  const double width = hi / panels;
  const __m256d one = _mm256_set1_pd(1.0), zero = _mm256_setzero_pd();
  const __m256d negative = _mm256_set1_pd(-0.0);
  const __m256d eta = _mm256_set1_pd(eta_nu);
  const __m256d mass = _mm256_set1_pd(NRPyLeakage_m_e_c2 / T);
  const __m256d twice_mass = mass + mass;
  /* An occupation at z <= -40 rounds to unity throughout the window. */
  const bool saturated_lepton = lepton_edge_over_T + hi <= -40.;
  __m256d sum_number = zero, sum_energy = zero;
  for(int panel = 0; panel < panels; ++panel) {
    const double start = panel * width;
    for(int i = 0; i < 16; i += 4) {
      const __m256d u = _mm256_loadu_pd(nrpyl_decay_nodes + i);
      const __m256d offset = _mm256_set1_pd(width) * u * u;
      const __m256d x = _mm256_set1_pd(hi - start) - offset;
      const __m256d excess = _mm256_set1_pd(start) + offset;
      /* Phase space and both FD arguments are dimensionless here. */
      const __m256d z = _mm256_set1_pd(lepton_edge_over_T) + excess, y = x - eta;
      const __m256d phase
            = (mass + excess) * _mm256_sqrt_pd(excess * (twice_mass + excess));
      const __m256d pref = _mm256_loadu_pd(nrpyl_decay_weights + i) * _mm256_set1_pd(2.0)
                           * _mm256_set1_pd(width) * u * x * x * phase;

      /* Set the sign bit to evaluate both exponentials at -abs(argument).
       * Build the occupation and vacancy without subtracting from one. */
      const __m256d exp_y = _ZGVdN4v_exp(_mm256_or_pd(y, negative));
      const __m256d pos_y = _mm256_cmp_pd(y, zero, _CMP_GT_OQ);
      const __m256d norm_y = one / (one + exp_y);
      const __m256d neutrino = _mm256_blendv_pd(one, exp_y, pos_y) * norm_y;
      __m256d absorb;
      if(saturated_lepton) {
        absorb = pref * neutrino;
      }
      else {
        const __m256d exp_z = _ZGVdN4v_exp(_mm256_or_pd(z, negative));
        const __m256d pos_z = _mm256_cmp_pd(z, zero, _CMP_GT_OQ);
        const __m256d norm_z = one / (one + exp_z);
        const __m256d lepton = _mm256_blendv_pd(one, exp_z, pos_z) * norm_z;
        absorb = pref * (neutrino * lepton);
      }

      sum_number += absorb;
      sum_energy += absorb * x;
    }
  }
  double number[4], energy[4];
  _mm256_storeu_pd(number, sum_number);
  _mm256_storeu_pd(energy, sum_energy);
  double in = 0., ie = 0.;
  for(int lane = 0; lane < 4; ++lane) {
    in += number[lane];
    ie += energy[lane];
  }
  /* z+y is independent of x. Over the guarded vector window this ratio
   * and both products are representable. Apply it before normalization. */
  if(emission) {
    const double ratio = exp(lepton_edge_over_T + hi - eta_nu);
    emission[0] = in * ratio;
    emission[1] = ie * ratio;
  }
  inverse[0] = in / fd[0];
  inverse[1] = ie / fd[1];
}

#endif

/* The charged-lepton mass introduces a second small scale near the
 * endpoint for hot, narrow windows. Resolve it on both paths. */
static double decay_step(double T) {
  return fmin(NRPyLeakage_cc_quadrature_step, T > 10. ? .5 : 2.);
}

/* With x=E_nu/T, y=hi-x, the charged-lepton and neutrino arguments
 * are c-x and x-eta. Extract the largest exponential from each product
 * before integration. Both paired products then have the same shape:
 * exp(-distance from [min(a,b),max(a,b)]) divided by the FD denominators,
 * where a and b are the two Fermi edges clipped to [0,hi]. This preserves
 * the forward/inverse ratio even when either direction rounds to zero. */
static void decay_scalar(
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      double hi,
      double logs[2][3]) {
  const double step = decay_step(T);
  const double mass = NRPyLeakage_m_e_c2;
  const double z0 = (mass + sign * mu_e) / T;
  const double c = hi + z0;
  const double a = fmin(hi, fmax(0., c));
  const double b = fmin(hi, fmax(0., eta));
  /* Keep the low bits of the lepton edge near the upper endpoint. */
  const double correction = a > hi * .5 ? (hi - a) + fmin(z0, 0.) : 0.;
  const double separation = (a - b) + correction;
  const double edge[] = { 0., fmin(a, b), fmax(a, b), hi };
  const double low_correction = a <= b ? correction : 0.;
  const double high_correction = correction - low_correction;
  const double gap = -sign * q;
  const double rest = mass / gap;
  const double kinetic = (gap - mass) / gap;
  double unblocked[2] = { 0 }, paired[2] = { 0 };

  for(int k = 0; k < 3; ++k) {
    const double lo = edge[k], upper = edge[k + 1];
    if(upper <= lo) {
      continue;
    }
    /* Resolve both edges and the physical endpoints. Beyond 48 thermal
     * widths the remaining FD correction is below binary64 precision.
     * Limit the ratio of endpoint distances on long smooth intervals
     * to resolve the square root even for a very wide window. */
    const double pad = 48.;
    const double cut[] = { lo, lo + pad, upper - pad, upper };
    const bool short_interval = upper - lo <= 2. * pad;
    const int pieces = short_interval ? 1 : 3;
    for(int piece = 0; piece < pieces; ++piece) {
      const double left = cut[piece];
      const double right = short_interval ? upper : cut[piece + 1];
      const int panels = (int)ceil((right - left) / step);
      double top = right;
      for(int panel = 0; top > left; ++panel) {
        const double bottom = piece == 1 ? fmax(left, top - 3. * (hi - top))
                              : panel + 1 >= panels
                                    ? left
                                    : right - (right - left) * (panel + 1) / panels;
        const double width = top - bottom;
        for(int i = 0; i < 16; ++i) {
          /* Square the distance from the upper edge to resolve p_l=0. */
          const double u = nrpyl_decay_nodes[i];
          const double dx = width * u * u;
          const double x = top - dx;
          const double y = (hi - top) + dx;
          const double v = x / hi, w = y / hi, excess = kinetic * w;
          const double phase = (rest + excess) * sqrt(w * (2. * rest + excess));
          const double pref
                = nrpyl_decay_weights[i] * 2. * u * (width / hi) * v * v * phase;
          const double dz = ((c - top) + correction) + dx;
          const double dn = (top - eta) - dx;
          const double lepton = pref / (1. + exp(-fabs(dz)));
          const double m = lepton * exp(fmin(0., ((a - top) + correction) + dx));
          const double distance = k == 0   ? ((edge[1] - top) + low_correction) + dx
                                  : k == 2 ? ((top - edge[2]) - high_correction) - dx
                                           : 0.;
          const double pair = lepton * exp(-distance) / (1. + exp(-fabs(dn)));
          unblocked[0] += m;
          unblocked[1] += m * v;
          paired[0] += pair;
          paired[1] += pair * v;
        }
        top = bottom;
      }
    }
  }
  /* Phase space contributes (gap/T)^(3/2) sqrt(hi), and x^2 dx
   * contributes hi^3. For eta < -40 cancel the inverse fugacity
   * analytically against the dilute F2 and F3 denominators. */
  const double log_hi = log(hi);
  const double scale = 3.5 * log_hi + 1.5 * (log(gap) - log(T));
  const double forward = fmin(c, 0.) + fmin(hi - eta, 0.) - fmax(-separation, 0.);
  const double inverse
        = fmin(-z0, 0.) + (eta < -40. ? 0. : fmin(eta, 0.)) - fmax(separation, 0.);
  for(int i = 0; i < 2; ++i) {
    const double base = scale + i * log_hi;
    const double common = base + log(paired[i]);
    logs[i][nrpyl_cc_decay_material_emission] = base + log(unblocked[i]) + fmin(c, 0.);
    logs[i][nrpyl_cc_decay_blocked_emission] = common + forward;
    logs[i][nrpyl_cc_decay_inverse_absorption] = common + inverse;
  }
}

ghl_error_codes_t nrpyl_cc_decay_integrate(
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      double emission[2],
      double inverse[2],
      double material[2],
      double logs[2][3]) {
  double hi;
  int panels;
  const ghl_error_codes_t error
        = nrpyl_cc_decay_window(T, mu_e, eta, sign, q, decay_step(T), &hi, &panels);
  if(error != ghl_success) {
    return error;
  }
  if(!panels) {
    if(logs) {
      for(int m = 0; m < 3; ++m) {
        logs[0][m] = logs[1][m] = -INFINITY;
      }
    }
    if(!inverse) {
      return ghl_success;
    }
    return nrpyl_decay_publish(0., 0., 0., 0., 0., 0., emission, inverse, material);
  }
  double fd[2] = { 2., 6. };
  if(eta >= -40. && !nrpyl_decay_normalization(eta, &fd[0], &fd[1])) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
#ifdef NRPYL_HAVE_DECAY_AVX2
  if(inverse && !material && T >= .1 && T <= 50. && hi >= 1.e-10 && hi <= 80.
     && NRPyLeakage_cc_quadrature_step <= 2. && eta >= -40. && eta <= 256.) {
    const double z0 = (NRPyLeakage_m_e_c2 + sign * mu_e) / T;
    if(nrpyl_decay_vector_window(z0, hi, __builtin_cpu_supports("avx2"))) {
      nrpyl_cc_decay_avx2(T, z0, eta, hi, panels, fd, emission, inverse);
      if(logs) {
        for(int i = 0; i < 2; ++i) {
          logs[i][2] = log(inverse[i]);
          if(emission) {
            logs[i][1] = log(emission[i]);
          }
        }
      }
      return ghl_success;
    }
  }
#endif
  double local[2][3];
  if(!logs) {
    logs = local;
  }
  decay_scalar(T, mu_e, eta, sign, q, hi, logs);
  for(int i = 0; i < 2; ++i) {
    logs[i][2] -= log(fd[i]);
  }
  if(!inverse) {
    return ghl_success;
  }
  return nrpyl_decay_publish(
        emission ? exp(logs[0][1]) : 0., emission ? exp(logs[1][1]) : 0.,
        exp(logs[0][2]), exp(logs[1][2]), material ? exp(logs[0][0]) : 0.,
        material ? exp(logs[1][0]) : 0., emission, inverse, material);
}
