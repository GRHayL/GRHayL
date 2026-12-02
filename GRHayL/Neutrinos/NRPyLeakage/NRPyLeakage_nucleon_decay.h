#ifndef NRPYLEAKAGE_NUCLEON_DECAY_H_
#define NRPYLEAKAGE_NUCLEON_DECAY_H_

#include "ghl_radiation.h"

#include "NRPyLeakage_nucleon_blocking.h"
#include <limits.h>

#ifndef NRPyLeakage_cc_quadrature_step
#define NRPyLeakage_cc_quadrature_step 2.0
#endif

static inline double nrpyl_cc_log_vacancy(const double z) {
  return z > 0.0 ? -z - log1p(exp(-z)) : -log1p(exp(z));
}

static inline double nrpyl_cc_log_add(const double a, const double b) {
  if(a == -INFINITY) {
    return b;
  }
  return fmax(a, b) + log1p(exp(-fabs(a - b)));
}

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

/* Dimensionless E_l*p_l/scale^2 from L-m_e, also used to inspect
 * spectral coefficients. Factoring the excess resolves the endpoint root. */
static inline double
nrpyl_cc_decay_phase_scaled(const double excess, const double scale) {
  if(excess <= 0.) {
    return 0.;
  }
  const double mass = NRPyLeakage_m_e_c2;
  return ((mass + excess) / scale)
         * sqrt((excess / scale) * ((2. * mass + excess) / scale));
}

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

static inline ghl_error_codes_t nrpyl_cc_decay_window(
      const double T,
      const double mu_e,
      const double eta_nu,
      const int sign,
      const double q,
      double *hi,
      int *panels) {
  const double step = NRPyLeakage_cc_quadrature_step;
  if(!(T > 0.0) || !isfinite(T) || !isfinite(mu_e) || !isfinite(eta_nu) || !isfinite(q)
     || (sign != 1 && sign != -1) || !(step > 0.0) || !isfinite(step)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *hi = (-sign * q - NRPyLeakage_m_e_c2) / T;
  *panels = 0;
  if(*hi <= 0.0) {
    return ghl_success;
  }
  const double count = ceil(*hi / step);
  if(!isfinite(*hi) || *hi > 1.e6 || !isfinite(count) || count > INT_MAX || count < 1.) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *panels = (int)count;
  return ghl_success;
}

typedef enum {
  nrpyl_cc_decay_material_emission = 0,
  nrpyl_cc_decay_blocked_emission = 1,
  nrpyl_cc_decay_inverse_absorption = 2
} nrpyl_cc_decay_mode;

/* Elastic decay and inverse decay, complementary to ordinary capture.
 * sign=+1: p -> n e+ nu; sign=-1: n -> p e- antinu.
 * L=-E-sign*q > m_e. The selected mode gives a dimensionless moment.
 * Nucleon response factors and weak normalization belong to the caller.
 * No capture weak-magnetism/recoil factor is applied to this branch (nuX).
 */
static inline ghl_error_codes_t nrpyl_cc_decay_moments(
      const double T,
      const double mu_e,
      const double eta_nu,
      const int sign,
      const double q,
      const nrpyl_cc_decay_mode mode,
      double *number,
      double *energy) {
  if(mode < nrpyl_cc_decay_material_emission
     || mode > nrpyl_cc_decay_inverse_absorption) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  double hi;
  int panels;
  const ghl_error_codes_t err
        = nrpyl_cc_decay_window(T, mu_e, eta_nu, sign, q, &hi, &panels);
  if(err != ghl_success) {
    return err;
  }
  if(panels == 0) {
    *number = *energy = 0.0;
    return ghl_success;
  }
  const double width = hi / panels;
  const int dilute = mode == nrpyl_cc_decay_inverse_absorption && eta_nu < -40.;
  double N = 0., E = 0., log_N = -INFINITY, log_E = -INFINITY;
  for(int panel = 0; panel < panels; ++panel) {
    for(int i = 0; i < 16; ++i) {
      /* Square the distance from each panel's upper edge. At the physical
       * endpoint this resolves sqrt(L-m_e) without threshold cancellation. */
      const double u = nrpyl_decay_nodes[i], x = hi - panel * width - width * u * u;
      const double excess = T * (panel * width + width * u * u);
      const double phase = nrpyl_cc_decay_phase_scaled(excess, T);
      const double z = (NRPyLeakage_m_e_c2 + sign * mu_e + excess) / T;
      const double pref = nrpyl_decay_weights[i] * 2. * width * u * x * x * phase;
      double occupation;
      if(mode == nrpyl_cc_decay_inverse_absorption) {
        occupation = (dilute ? exp(-x) : nrpyl_fermi_vacancy(x - eta_nu))
                     * nrpyl_fermi_vacancy(z);
      }
      else {
        occupation = nrpyl_fermi_vacancy(-z);
        if(mode == nrpyl_cc_decay_blocked_emission) {
          occupation *= nrpyl_fermi_vacancy(eta_nu - x);
        }
      }
      if(occupation < 1.e-250 && pref > 0.) {
        double log_occ = mode == nrpyl_cc_decay_inverse_absorption
                               ? (dilute ? -x : nrpyl_cc_log_vacancy(x - eta_nu))
                                       + nrpyl_cc_log_vacancy(z)
                               : nrpyl_cc_log_vacancy(-z)
                                       + (mode == nrpyl_cc_decay_blocked_emission
                                                ? nrpyl_cc_log_vacancy(eta_nu - x)
                                                : 0.);
        const double value = log(pref) + log_occ;
        log_N = nrpyl_cc_log_add(log_N, value);
        log_E = nrpyl_cc_log_add(log_E, value + log(x));
      }
      else {
        const double value = pref * occupation;
        N += value;
        E += value * x;
      }
    }
  }
  if(mode == nrpyl_cc_decay_inverse_absorption) {
    double F2 = 2., F3 = 6.;
    if(!dilute) {
      if(NRPyLeakage_Fermi_Dirac_integrals(2, eta_nu, &F2)
         || NRPyLeakage_Fermi_Dirac_integrals(3, eta_nu, &F3)) {
        return ghl_error_nrpyleakage_medium_invalid;
      }
    }
    N /= F2;
    E /= F3;
    log_N -= log(F2);
    log_E -= log(F3);
  }
  N += exp(log_N);
  E += exp(log_E);
  if(!isfinite(N) || !isfinite(E) || N < 0. || E < 0.) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *number = N;
  *energy = E;
  return ghl_success;
}
/* f(z) and f(-z) share exp(-|z|). Form the small occupation directly
 * rather than subtracting a rounded large occupation from one. */
static inline void
nrpyl_cc_decay_occupations(const double z, double *occupation, double *complement) {
  const double e = exp(-fabs(z)), denominator = 1.0 + e;
  if(z > 0.0) {
    *occupation = e / denominator;
    *complement = 1.0 / denominator;
  }
  else {
    *occupation = 1.0 / denominator;
    *complement = e / denominator;
  }
}

#ifdef NRPYL_HAVE_DECAY_AVX2
/* Eight Gauss-Legendre nodes on [0,1], with the scalar endpoint transform.
 * Dispatch calls this only for ordinary scalar leakage moments. */
static __attribute__((target("avx2"), noinline)) ghl_error_codes_t nrpyl_cc_decay_avx2(
      const double T,
      const double lepton_edge_over_T,
      const double eta_nu,
      const double hi,
      const int panels,
      double emission[2],
      double inverse[2]) {
  static const double nodes[8]
        = { .0198550717512319, .1016667612931866, .2372337950418355, .4082826787521751,
            .5917173212478249, .7627662049581645, .8983332387068134, .9801449282487681 };
  static const double weights[8]
        = { .0506142681451881, .1111905172266872, .1568533229389436, .1813418916891810,
            .1813418916891810, .1568533229389436, .1111905172266872, .0506142681451881 };
  const double width = hi / panels;
  const __m256d one = _mm256_set1_pd(1.0), zero = _mm256_setzero_pd();
  const __m256d negative = _mm256_set1_pd(-0.0);
  const __m256d eta = _mm256_set1_pd(eta_nu);
  const __m256d mass = _mm256_set1_pd(NRPyLeakage_m_e_c2 / T);
  const __m256d twice_mass = mass + mass;
  double en = 0.0, ee = 0.0, in = 0.0, ie = 0.0;
  for(int panel = 0; panel < panels; ++panel) {
    const double start = panel * width;
    for(int i = 0; i < 8; i += 4) {
      const __m256d u = _mm256_loadu_pd(nodes + i);
      const __m256d offset = _mm256_set1_pd(width) * u * u;
      const __m256d x = _mm256_set1_pd(hi - start) - offset;
      const __m256d excess = _mm256_set1_pd(start) + offset;
      /* Phase space and both FD arguments are dimensionless here. */
      const __m256d z = _mm256_set1_pd(lepton_edge_over_T) + excess, y = x - eta;
      const __m256d phase
            = (mass + excess) * _mm256_sqrt_pd(excess * (twice_mass + excess));
      const __m256d pref = _mm256_loadu_pd(weights + i) * _mm256_set1_pd(2.0)
                           * _mm256_set1_pd(width) * u * x * x * phase;

      /* Set the sign bit to evaluate both exponentials at -abs(argument).
       * Build the occupation and vacancy without subtracting from one. */
      const __m256d exp_z = _ZGVdN4v_exp(_mm256_or_pd(z, negative));
      const __m256d exp_y = _ZGVdN4v_exp(_mm256_or_pd(y, negative));
      const __m256d pos_z = _mm256_cmp_pd(z, zero, _CMP_GT_OQ);
      const __m256d pos_y = _mm256_cmp_pd(y, zero, _CMP_GT_OQ);
      const __m256d norm_z = one / (one + exp_z), norm_y = one / (one + exp_y);
      const __m256d lepton = _mm256_blendv_pd(one, exp_z, pos_z) * norm_z;
      const __m256d neutrino = _mm256_blendv_pd(one, exp_y, pos_y) * norm_y;
      const __m256d absorb = pref * (neutrino * lepton);

      double absorb_N[4], absorb_E[4];
      _mm256_storeu_pd(absorb_N, absorb);
      _mm256_storeu_pd(absorb_E, absorb * x);
      for(int lane = 0; lane < 4; ++lane) {
        in += absorb_N[lane];
        ie += absorb_E[lane];
      }
      if(emission != NULL) {
        const __m256d lepton_vacancy = _mm256_blendv_pd(exp_z, one, pos_z) * norm_z;
        const __m256d neutrino_vacancy = _mm256_blendv_pd(exp_y, one, pos_y) * norm_y;
        const __m256d emit = pref * (lepton_vacancy * neutrino_vacancy);
        double emit_N[4], emit_E[4];
        _mm256_storeu_pd(emit_N, emit);
        _mm256_storeu_pd(emit_E, emit * x);
        for(int lane = 0; lane < 4; ++lane) {
          en += emit_N[lane];
          ee += emit_E[lane];
        }
      }
    }
  }
  double F2, F3;
  if(NRPyLeakage_Fermi_Dirac_integrals(2, eta_nu, &F2)
     || NRPyLeakage_Fermi_Dirac_integrals(3, eta_nu, &F3)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  in /= F2;
  ie /= F3;
  if(!isfinite(en) || !isfinite(ee) || !isfinite(in) || !isfinite(ie) || en < 0.0
     || ee < 0.0 || in < 0.0 || ie < 0.0) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  if(emission != NULL) {
    emission[0] = en;
    emission[1] = ee;
  }
  inverse[0] = in;
  inverse[1] = ie;
  return ghl_success;
}
#endif

/* Shared traversal of inverse decay and optional blocked or material emission.
 * Retain the dilute inverse normalization and use the single-mode log-domain
 * evaluator when a product enters its extreme-tail regime. */
static inline ghl_error_codes_t nrpyl_cc_decay_joint_scalar(
      const double T,
      const double mu_e,
      const double eta_nu,
      const int sign,
      const double q,
      double emission[2],
      double inverse[2],
      double material[2]) {
  double hi;
  int panels;
  ghl_error_codes_t err = nrpyl_cc_decay_window(T, mu_e, eta_nu, sign, q, &hi, &panels);
  if(err != ghl_success) {
    return err;
  }
  if(panels == 0) {
    inverse[0] = inverse[1] = 0.0;
    if(emission != NULL) {
      emission[0] = emission[1] = 0.0;
    }
    if(material != NULL) {
      material[0] = material[1] = 0.0;
    }
    return ghl_success;
  }

  const bool dilute = eta_nu < -40.0;
  const double width = hi / panels;
  double en = 0.0, ee = 0.0, in = 0.0, ie = 0.0, mn = 0.0, me = 0.0;
  for(int panel = 0; panel < panels; ++panel) {
    for(int i = 0; i < 16; ++i) {
      const double u = nrpyl_decay_nodes[i];
      const double x = hi - panel * width - width * u * u;
      const double excess = T * (panel * width + width * u * u);
      const double phase = nrpyl_cc_decay_phase_scaled(excess, T);
      const double z = (NRPyLeakage_m_e_c2 + sign * mu_e + excess) / T;
      const double pref = nrpyl_decay_weights[i] * 2. * width * u * x * x * phase;
      double lepton, vacancy, fnu, vnu;
      nrpyl_cc_decay_occupations(z, &lepton, &vacancy);
      if(dilute) {
        fnu = exp(-x);
        vnu = nrpyl_fermi_vacancy(eta_nu - x);
      }
      else {
        nrpyl_cc_decay_occupations(x - eta_nu, &fnu, &vnu);
      }
      const double emit = vacancy * vnu, absorb = fnu * lepton;
      /* Keep the inverse calculation on the same arithmetic path even
       * when the caller does not request emission. */
      if(pref > 0.0 && (emit < 1.e-250 || absorb < 1.e-250)) {
        if(emission != NULL) {
          err = nrpyl_cc_decay_moments(
                T, mu_e, eta_nu, sign, q, nrpyl_cc_decay_blocked_emission, &en, &ee);
        }
        if(err == ghl_success) {
          err = nrpyl_cc_decay_moments(
                T, mu_e, eta_nu, sign, q, nrpyl_cc_decay_inverse_absorption, &in, &ie);
        }
        if(err == ghl_success && material != NULL) {
          err = nrpyl_cc_decay_moments(
                T, mu_e, 0.0, sign, q, nrpyl_cc_decay_material_emission, &mn, &me);
        }
        if(err != ghl_success) {
          return err;
        }
        goto publish;
      }
      const double a = pref * absorb;
      in += a;
      ie += a * x;
      if(emission != NULL) {
        const double e = pref * emit;
        en += e;
        ee += e * x;
      }
      if(material != NULL) {
        const double j = pref * vacancy;
        mn += j;
        me += j * x;
      }
    }
  }
  double F2 = 2.0, F3 = 6.0;
  if(!dilute
     && (NRPyLeakage_Fermi_Dirac_integrals(2, eta_nu, &F2)
         || NRPyLeakage_Fermi_Dirac_integrals(3, eta_nu, &F3))) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  in /= F2;
  ie /= F3;

publish:
  if(!isfinite(en) || !isfinite(ee) || !isfinite(in) || !isfinite(ie) || !isfinite(mn)
     || !isfinite(me) || en < 0.0 || ee < 0.0 || in < 0.0 || ie < 0.0 || mn < 0.0
     || me < 0.0) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  if(emission != NULL) {
    emission[0] = en;
    emission[1] = ee;
  }
  inverse[0] = in;
  inverse[1] = ie;
  if(material != NULL) {
    material[0] = mn;
    material[1] = me;
  }
  return ghl_success;
}

/* Keep the vector dispatcher and its scalar fallback out of the leakage
 * caller. The decay-off path does not enter this function. */
#ifdef NRPYL_HAVE_DECAY_AVX2
static __attribute__((noinline, unused))
#else
static inline
#endif
ghl_error_codes_t nrpyl_cc_decay_joint_moments(
      const double T,
      const double mu_e,
      const double eta_nu,
      const int sign,
      const double q,
      double emission[2],
      double inverse[2],
      double material[2]) {
#ifdef NRPYL_HAVE_DECAY_AVX2
  double hi;
  int panels;
  const ghl_error_codes_t err
        = nrpyl_cc_decay_window(T, mu_e, eta_nu, sign, q, &hi, &panels);
  if(err != ghl_success) {
    return err;
  }
  if(panels == 0) {
    inverse[0] = inverse[1] = 0.0;
    if(emission != NULL) {
      emission[0] = emission[1] = 0.0;
    }
    if(material != NULL) {
      material[0] = material[1] = 0.0;
    }
    return ghl_success;
  }
  /* Stay within the sampled window and temperature range. Both FD
   * arguments are bounded at the endpoints, so their product never enters
   * the scalar logarithmic path. Preserve the dilute inverse convention. */
  if(material == NULL && T >= 0.1 && T <= 50.0 && hi <= 80.0
     && NRPyLeakage_cc_quadrature_step <= 2.0 && eta_nu >= -40.0 && eta_nu <= 256.0) {
    const double edge = NRPyLeakage_m_e_c2 + sign * mu_e;
    const double z0 = edge / T;
    if(fabs(z0) <= 256.0 && fabs(z0 + hi) <= 256.0 && __builtin_cpu_supports("avx2")) {
      return nrpyl_cc_decay_avx2(T, z0, eta_nu, hi, panels, emission, inverse);
    }
  }
#undef NRPYL_HAVE_DECAY_AVX2
#endif
  return nrpyl_cc_decay_joint_scalar(
        T, mu_e, eta_nu, sign, q, emission, inverse, material);
}
/* Add the scalar decay contributions to the prepared capture moments. */
static inline ghl_error_codes_t nrpyl_add_decay_pair(
      const double T,
      const double mu_e,
      const double eta,
      const int sign,
      const double q,
      nrpyl_beta_moments *emission,
      nrpyl_beta_moments *absorption,
      nrpyl_beta_moments *material) {
  double forward[2], inverse[2], unblocked[2] = { 0.0, 0.0 };
  const ghl_error_codes_t err = nrpyl_cc_decay_joint_moments(
        T, mu_e, eta, sign, q, forward, inverse, material != NULL ? unblocked : NULL);
  if(err != ghl_success) {
    return err;
  }
  forward[0] += emission->number;
  forward[1] += emission->energy;
  inverse[0] += absorption->number;
  inverse[1] += absorption->energy;
  if(material != NULL) {
    unblocked[0] += material->number;
    unblocked[1] += material->energy;
  }
  if(!isfinite(forward[0]) || !isfinite(forward[1]) || !isfinite(inverse[0])
     || !isfinite(inverse[1]) || !isfinite(unblocked[0]) || !isfinite(unblocked[1])) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *emission = (nrpyl_beta_moments){ forward[0], forward[1] };
  *absorption = (nrpyl_beta_moments){ inverse[0], inverse[1] };
  if(material != NULL) {
    *material = (nrpyl_beta_moments){ unblocked[0], unblocked[1] };
  }
  return ghl_success;
}

#endif // NRPYLEAKAGE_NUCLEON_DECAY_H_
