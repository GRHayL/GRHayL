#include "ghl_m1_nrpyleakage_kernel.h"

#include "ghl_neutrino_rate_provider.h"

#include "../../Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_decay.h"
#include "../../Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h"
#include "../../Neutrinos/NRPyLeakage/NRPyLeakage_coherent_scattering.h"

#include <fenv.h> /* fegetround()/FE_TONEAREST, as in ghl_m1_neutrino_rates.c */

static double
ghl_m1_nrpyleakage_record_nonfinite_rate(const double x, bool *const rate_failure) {
  *rate_failure |= !isfinite(x);
  return x;
}

/* The generated approximation is positive for every finite argument.  Do not
 * replace a caller's finite degeneracy with a tail value: a finite positive
 * polynomial can still be evaluated accurately at large positive arguments.
 * Conversely, an overflow or an underflow to zero means that the required
 * positive intermediate is not representable, so report the rate failure. */
static ghl_error_codes_t
evaluate_fermi_dirac_integral(const int k, const double z, double *const integral) {
  if(!isfinite(z)) {
    return ghl_error_m1_microphysics_failure;
  }
  /* Call sites supply a local output and one of the supported keys 2--5. */
  (void)NRPyLeakage_Fermi_Dirac_integrals(k, z, integral);
  const bool invalid_integral = !isfinite(*integral) || (*integral <= 0.0);
  if(invalid_integral) {
    return ghl_error_m1_microphysics_failure;
  }
  return ghl_success;
}

/* Evaluate 1/(exp(x)+1) without forming an overflowing exp(x).  A positive
 * finite x whose reciprocal tail underflows cannot be represented as a
 * nonzero binary64 result; return an explicit microphysics failure instead of
 * silently turning that tail into a different rate. */
static ghl_error_codes_t evaluate_fermi_factor(const double x, double *const factor) {
  /* All callers provide a local output. With finite x, these exponentials
   * have nonpositive arguments and cannot overflow. */
  *factor = 0.0;
  if(!isfinite(x)) {
    return ghl_error_m1_microphysics_failure;
  }
  if(x > 0.0) {
    const double exp_neg_x = exp(-x);
    if(exp_neg_x == 0.0) {
      return ghl_error_m1_microphysics_failure;
    }
    *factor = exp_neg_x / (1.0 + exp_neg_x);
  }
  else {
    *factor = 1.0 / (1.0 + exp(x));
  }
  return ghl_success;
}

/* The opposite electron blocking factor is <= 1. For x > 0, the failed
 * factor is < exp(-x) < 2^-x. Bound both final products using powers of
 * two above the already computed positive channel coefficients. A loss of
 * the blocking factor alone is insufficient, since its prefactor can
 * amplify it into a representable final emissivity. */
static bool electron_blocking_rounds_to_zero(
      const double x_nue,
      const double x_anue,
      const double factor_nue,
      const double factor_anue,
      const double factor_nux,
      const double unblocked_number,
      const double channel_coefficient,
      const double mean_energy) {
#if FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MIN_EXP == -1021 && DBL_MAX_EXP == 1024 \
      && !defined(__FAST_MATH__)
  if(!isfinite(x_nue) || !isfinite(x_anue) || !(factor_nux > 0.0)
     || !(unblocked_number > 0.0) || !isnormal(unblocked_number)
     || !(channel_coefficient > 0.0) || !isnormal(channel_coefficient)
     || !(mean_energy > 0.0) || !isnormal(mean_energy) || fegetround() != FE_TONEAREST) {
    return false;
  }
  double exponent = 0.0;
  if(factor_nue == 0.0 && x_nue > 0.0) {
    exponent = x_nue;
  }
  if(factor_anue == 0.0 && x_anue > exponent) {
    exponent = x_anue;
  }
  if(!(exponent > 0.0)) {
    return false;
  }

  int number_exp, channel_exp, energy_exp;
  (void)frexp(unblocked_number, &number_exp);
  (void)frexp(channel_coefficient, &channel_exp);
  (void)frexp(fmax(1.0, mean_energy), &energy_exp);
  return exponent
         > number_exp + channel_exp + energy_exp - (DBL_MIN_EXP - DBL_MANT_DIG - 1);
#else
  (void)x_nue;
  (void)x_anue;
  (void)factor_nue;
  (void)factor_anue;
  (void)factor_nux;
  (void)unblocked_number;
  (void)channel_coefficient;
  (void)mean_energy;
  return false;
#endif
}

/* Preserve the original evaluation whenever its target is nonzero. A zero
 * product before division by hc3 can discard a representable final density;
 * move that fixed conversion ahead of the positive FD moment only then.
 * Do not substitute a floor or make a zero FD integral admissible. */
static double nrpyl_equilibrium_density(
      const double direct,
      const double prefactor,
      const double moment) {
  if(direct == 0.0 && prefactor > 0.0 && moment > 0.0) {
    return (prefactor / NRPyLeakage_hc3) * moment;
  }
  return direct;
}

/* ------------------------------------------------------------------------
 * Scaled reconstruction of the pair block after an exact moment underflow
 * or an overflowed reciprocal.
 *
 * The direct expression refuses in exactly two intermediate-representation
 * failure modes at extreme degeneracy:
 *
 * (a) Exact-zero moment underflow. The positive-argument pair Fermi
 * moments F3/F4(mu_e/T) stay finite far beyond the range in which the
 * negative-argument moments F3/F4(-mu_e/T) (or vice versa) underflow
 * binary64 to an exact +0.0, and the established code refuses whenever
 * any of the four moments is not positive and finite. An exact-zero
 * underflow is not a singularity: the true moment is a small positive
 * number.
 *
 * (b) Reciprocal overflow. The moments can all pass the positive gate
 * while F3 or F4 falls below 1/DBL_MAX, so the established expression's
 * 1/F3 reciprocal overflows to +inf and the wbar average and blocking
 * factors become nonfinite, forcing the refusal. The same formulas can
 * be evaluated without forming that reciprocal first.
 *
 * This group of helpers evaluates the SAME published formulas: each
 * moment whose binary64 production value is subnormal or underflowed is
 * reconstructed from THE SAME production expression of
 * NRPyLeakage_Fermi_Dirac_integrals (its z <= 1e-3 rational branch,
 * evaluated in long double from the identical binary64 argument -- the
 * binary64 subnormal grid quantizes such values by up to ~75% relative
 * error near DBL_TRUE_MIN, so the raw binary64 value is NOT an accurate
 * production value there), with the reciprocals and blocking factors
 * formed in long double (which holds magnitudes down to ~1e-4932), and
 * classifies every emitted coefficient against half of the smallest
 * subnormal (0.5*DBL_TRUE_MIN).
 *
 * A coefficient whose directed upper bound lies below that half ULP has
 * +0.0 as its correctly rounded binary64 value (CERTIFIED-ZERO: a
 * representability statement, not a heuristic zero). A larger bound is
 * emitted from the scaled evaluation itself (RECOVERED), which recovers
 * exactly those underflow-tail coefficients that stay representable.
 * No floor, tolerance, or iteration rule decides any value; the only
 * zeroing rule is the directed bound. States whose evaluation stays
 * finite with positive moments never enter this path, so their emitted
 * bits are unchanged by construction.
 * ---------------------------------------------------------------------- */

/* ------------------------------------------------------------------------
 * Fail-closed support gate for the scaled (diverted) reconstruction. The
 * gate is compile-time, uses only freestanding float.h properties, and is
 * consulted ONLY by the diverted triggers below. The normal direct path
 * never depends on it and is compiled unchanged on every platform: a 0
 * setting disables exactly the diverted triggers and the scaled block
 * (both fold away at compile time), leaving only the established direct
 * evaluation. No claim is made that a build whose flags were excluded
 * (e.g. __FAST_MATH__) reproduces the bitwise emissions of the certified
 * envelope; the gate's contract is only that the diverted path never
 * executes where its assumptions are not enforced.
 *
 * Justified support conditions (all required):
 *  - FLT_RADIX == 2: every margin derivation here assumes a binary
 *    exponent model (2^-53 / 2^-63 / DBL_TRUE_MIN scale).
 *  - LDBL_MANT_DIG > DBL_MANT_DIG (precision): the long-double
 *    reconstruction strictly
 *    out-resolves the binary64 subnormal quantization it replaces; on a
 *    binary64-width long double it would instead reproduce the same
 *    quantized subnormal factor and could emit a degraded but representable
 *    coefficient (up to ~75% relative error near DBL_TRUE_MIN). The gate
 *    forbids that class rather than degrading silently.
 *  - LDBL_MIN_10_EXP <= -4910 AND LDBL_MAX_10_EXP >= 4910 (exponent,
 *    both sides): the deepest magnitude the diverted value path must
 *    hold WITHOUT falling into the long-double subnormal grid -- which
 *    would reintroduce the quantization this path removes -- is the
 *    reconstructed moment exp(-11300) = 10^-4908.97..., with 11300 the
 *    hard blocking cutoff of nrpyl_fermi_factor_ld; and its reciprocal,
 *    formed as 1/moment in the wbar/energy roundtrip (ld_17/ld_20
 *    below), is 10^+4908.97... and must stay finite. Both bounds are
 *    measured: reconstruction and reciprocal beyond |z| = 11300 never
 *    feed a nonzero emission (states there are certify-zero-or-refuse
 *    by the directed log10 bounds, which evaluate entirely in log10
 *    space and never form exp(+-z) on the value path), so one guard
 *    decade on each side suffices: 10^LDBL_MIN_10_EXP must be NORMAL
 *    down to 1e-4910 and the maximum finite must reach 1e+4910. (A
 *    direct F4/F3 division variant was tried and rejected: it changes
 *    the wbar evaluation rounding, which flips one audited recovered
 *    emission at the half-min-subnormal tie (T=0.01, eta=800) to an
 *    uncertified-zero refusal, with no soundness gain once both
 *    exponent sides are gated.) Measured on this host (x87 80-bit):
 *    LDBL_MIN_10_EXP = -4931 and LDBL_MAX_10_EXP = 4932, i.e. >=21
 *    spare decades on each side of the required envelope.
 *  - !__FAST_MATH__: the exact-zero underflow detection and the directed
 *    certificates assume IEEE round-to-nearest underflow (+0.0 with no
 *    flush/reassociation); -ffast-math/-Ofast define __FAST_MATH__ and
 *    are excluded here at compile time rather than audited. (A runtime
 *    round-to-nearest check additionally guards a changed dynamic
 *    rounding mode at the diverted block entry.)
 *
 * Remaining conditions that are NOT compile-time decidable and are carried
 * as documented assumptions (see the portability notes in
 * nrpyl_pair_moment_ld): libm exp/expl return exact +0.0 when the true
 * result is below half of the smallest subnormal of the result type and
 * are IEEE round-to-nearest correct in the subnormal underflow region;
 * expl/logl/log10l/powl keep <= the eval_err =
 * 64*LDBL_EPSILON*(1+|z|/ln(10)) log10 accuracy margin on |z| in
 * [708, 11360]. */
#define NRPYL_PAIR_SCALED_MAX_POW10 \
  4910 /* guard decade beyond       \
          log10(exp(11300)) = 4908.97 */
#if defined(NRPYL_PAIR_SCALED_FORCE_UNSUPPORTED)
#define NRPYL_PAIR_SCALED_SUPPORTED 0
#elif defined(__FAST_MATH__)
#define NRPYL_PAIR_SCALED_SUPPORTED 0
#elif FLT_RADIX == 2 && LDBL_MANT_DIG > DBL_MANT_DIG     \
      && LDBL_MIN_10_EXP <= -NRPYL_PAIR_SCALED_MAX_POW10 \
      && LDBL_MAX_10_EXP >= NRPYL_PAIR_SCALED_MAX_POW10
#define NRPYL_PAIR_SCALED_SUPPORTED 1
#else
#define NRPYL_PAIR_SCALED_SUPPORTED 0
#endif

/* Detect an exact binary64 underflow of one positive FD moment: the
 * approximation is documented positive for every finite argument, so a
 * finite +0.0 result is an underflowed positive value (never an error
 * and never a negative, nonfinite, or failed evaluation, which keep the
 * established refusal). */
static bool nrpyl_pair_moment_underflowed(const int k, const double z) {
  if(!isfinite(z)) {
    return false;
  }
  double v = -1.0;
  (void)NRPyLeakage_Fermi_Dirac_integrals(k, z, &v);
  return isfinite(v) && (v == 0.0);
}

/* Long-double value of one pair moment F_k(z); the pair block uses k in
 * {3,4} only.
 *
 *  - val >= DBL_MIN (normal binary64): the production binary64 evaluation
 *    of NRPyLeakage_Fermi_Dirac_integrals carries full relative precision;
 *    adopt the validated value unchanged.
 *  - 0 <= val < DBL_MIN (subnormal positive or exact-zero underflow):
 *    reached only for the production z <= 1e-3 branch at z <= ~-708, where
 *    the binary64 production value is either quantized into the subnormal
 *    grid (relative error up to the spacing of binary64 subnormals, ~75%
 *    at z ~ -745) or an exact-zero underflow. Reconstruct THE SAME
 *    production expression (Takahashi-Eid-Hillebrandt 1978 negative branch
 *    of NRPyLeakage_Fermi_Dirac_integrals),
 *        F3(z) = 6  exp(z) / (0.055899999999999998 exp(0.90690000000000004 z) + 1)
 *        F4(z) = 24 exp(z) / (0.0287               exp(0.92569999999999997 z) + 1),
 *    in long double from the identical binary64 argument z. On this host
 *    long double is 80-bit x87 extended (min subnormal ~3.6e-4951), so
 *    exp(z) for z >= -11300 keeps the full 64-bit mantissa and the
 *    reconstruction carries ~1e-19 relative evaluation error instead of
 *    the binary64 subnormal quantization error.
 *
 * Diversion reachability: this helper runs only inside the diverted
 * path, which requires an exact-zero moment or an overflowed (nonfinite)
 * 1/F3 reciprocal, i.e. F3 < 1/DBL_MAX = 5.562684646268003e-309 (within
 * one ulp of DBL_MIN/4 = 5.562684646268004e-309). The remark "every
 * subnormal pair moment overflows the reciprocal" is FALSE: a subnormal
 * F3 in the upper band [1/DBL_MAX, DBL_MIN) has a finite 1/F3
 * (1/F3 <= DBL_MAX), and such states complete in the established code
 * and are NOT diverted; their emitted bits are unchanged (measured
 * unchanged direct routing across |z| in (710.19, 711.57); the measured
 * reciprocal-overflow crossover is |z| = 711.5745 for k=3 and
 * |z| = 712.9610 for k=4). The nonfinite-reciprocal test itself, not any
 * a-priori property of subnormals, selects the diverted lane.
 *
 * Portability: the diverted path is gated by NRPYL_PAIR_SCALED_SUPPORTED
 * (above). On a binary64-width long double, a nonbinary radix, an
 * exponent range below the documented exp(-11300) envelope, or a
 * __FAST_MATH__ build, the gate is 0 and both diverted triggers fold
 * away, leaving only the established direct evaluation (the diverted
 * block, including this helper, is then dead code after constant
 * folding; the direct path's own rounding follows the build's flags
 * and is outside this certificate's envelope on excluded builds). The
 * v2-era claim "a degraded value is never emitted" holds only via that
 * gate: without it, the lane-(b) subnormal-reciprocal-overflow states
 * would reconstruct the same quantized binary64 subnormal factor and
 * could emit a degraded coefficient. The lane-(a) exact-zero underflow
 * fails closed structurally (a nonpositive reconstruction fails the
 * finite-positive gate) regardless of the gate. */
static long double nrpyl_pair_moment_ld(const int k, const double val, const double z) {
  if(val >= DBL_MIN) {
    return (long double)val;
  }
  const long double zl = (long double)z;
  const long double t = expl(zl);
  if(k == 3) {
    return 6.0L * t / (0.055899999999999998L * expl(0.90690000000000004L * zl) + 1.0L);
  }
  if(k == 4) {
    return 24.0L * t / (0.0287L * expl(0.92569999999999997L * zl) + 1.0L);
  }
  return -1.0L; /* unreachable in the pair block; fail the positive gate */
}

/* Directed log10 bound of one pair moment, side s = +1 (upper) or -1
 * (lower), branch-consistent with nrpyl_pair_moment_ld. Every margin is an
 * explicit derived expression, not a claimed rounding:
 *
 *  - val-normal branch (adopted production value; z > ~-708): the
 *    production binary64 evaluation performs <= ~20 correctly rounded
 *    binary64 ops on same-sign quantities (polynomial numerator and the
 *    1 +/- exp(d z) denominator), so the adopted value differs from the
 *    production expression evaluated exactly by <= ~20 * 2^-53 relative
 *    <= 1.1e-15 in log10. PROD_EVAL = 1e-13 is the (derived, ~100x
 *    generous) envelope; eval_err covers this bound's own long-double ops.
 *
 *  - reconstructed branch (z <= -708): the true FD moment obeys the
 *    alternating series F_k(z) = k! e^z (1 + r) with
 *    -e^z/2^(k+1) < r <= 0 for 0 < e^z < 1, and the production rational
 *    form F = k! e^z / (1 + c_k e^(d_k z)) deviates from the leading term
 *    downward by <= c_k e^(d_k z) relative; BOTH are bounded by
 *        k! e^z (1 - trunc - prod_gap) < F < k! e^z,
 *    with trunc = e^(z + z_err)/2^(k+1) and prod_gap = c_k e^(d_k (z+z_err))
 *    (at z <= -708 each is <= e^-81..., and |log10(1-u)| <= 2u/ln(10) for
 *    u <= 1/2). z_true = mu_e/T in exact arithmetic; the code's argument
 *    z = fl(mu_e * fl(1/T)) moves z by <= 2 binary64 roundings of <= 2^-53
 *    relative each, covered with margin by z_err = 4*DBL_EPSILON*|z|.
 *    eval_err = 64*LDBL_EPSILON*(1 + |z|/ln(10)) covers the <= ~8
 *    long-double exp/log/div/add ops of this bound itself at <= 1 ulp of
 *    each own result.
 *
 *  Portability: all margins scale with |z| and the *_EPSILON macros, so
 *  the directions hold on any platform; where long double is
 *  binary64-wide the reconstructed value path already refuses, so these
 *  bounds never certify a value there. */
static long double
nrpyl_pair_moment_log10(const int k, const double val, const double z, const int side) {
  const long double zl = (long double)z;
  const long double z_abs = fabsl(zl);
  const long double ln10 = logl(10.0L);
  const long double prod_eval = 1e-13L; /* derived envelope, see comment */
  const long double z_err = 4.0L * (long double)DBL_EPSILON * z_abs;
  const long double eval_err = 64.0L * (long double)LDBL_EPSILON * (1.0L + z_abs / ln10);
  if(val >= DBL_MIN) {
    return log10l((long double)val) + side * (prod_eval + eval_err);
  }
  long double kf = 1.0L;
  for(int i = 2; i <= k; ++i) {
    kf *= (long double)i;
  }
  const long double trunc = expl(zl + z_err) / (long double)(1u << (k + 1));
  const long double ck = (k == 3) ? 0.055899999999999998L : 0.0287L;
  const long double dk = (k == 3) ? 0.90690000000000004L : 0.92569999999999997L;
  const long double prod_gap = ck * expl(dk * (zl + z_err));
  const long double width = 2.0L * (trunc + prod_gap) / ln10;
  if(side > 0) {
    return log10l(kf) + ((zl + z_err) / ln10) + width + eval_err;
  }
  return log10l(kf) + ((zl - z_err) / ln10) - width - eval_err;
}

/* Blocking factor 1/(1+exp(x)) in long double; mathematically in (0, 1],
 * so no failure mode exists here. Hardcoded x > 11300 cutoff: exp(-11300)
 * ~ 4e-4909 is still representable in 80-bit long double (which reaches
 * ~3.6e-4951 ~ exp(-11351)), but a factor below 6e-4909 reduces the true
 * coefficient by that multiplier, so the product then underflows the
 * long-double range or rounds to +0.0 in binary64. nrpyl_emit_scaled_
 * coefficient refuses every such uncertified zero, and the directed
 * log10 bound independently certifies the cases whose true bound lies
 * below half of DBL_TRUE_MIN, so the cutoff cannot change any emission
 * decision: with or without it the outcome is certify-zero-or-refuse.
 * Porting it to a binary64-wide long double is also safe: expl(-x)
 * underflows to +0.0 there for x > 745 and yields the same 0 factor.
 * Within the diverted envelope |x| <= ~1600, so the branch is never the
 * deciding rule for any documented state. */
static long double nrpyl_fermi_factor_ld(const long double x) {
  if(x > 11300.0L) {
    return 0.0L;
  }
  if(x > 0.0L) {
    const long double e = expl(-x);
    return e / (1.0L + e);
  }
  return 1.0L / (1.0L + expl(x));
}

/* Emit one scaled coefficient: CERTIFIED-ZERO when the directed upper
 * bound on log10|C| lies below half of the smallest binary64 subnormal
 * (the correctly rounded binary64 value of the bounded coefficient is
 * then exactly +0.0), RECOVERED from the long-double value otherwise.
 * Every emitted +0.0 MUST pass the certified branch: if the bound does
 * not lie below that threshold but the computed scaled value itself is
 * an exact +0.0L (a blocking factor or moment underflowed the extended
 * range, e.g. the x > 11300 cutoff) or the binary64 cast rounds to +0.0,
 * the emission would be an UNCERTIFIED zero and is refused instead.
 * An overflowing or nonpositive-finite scaled value likewise refuses. */
static bool nrpyl_emit_scaled_coefficient(
      const long double c,
      const long double log10_ub,
      double *const out) {
  const long double log10_half_denorm
        = log10l(0.5L * ((long double)DBL_MIN * (long double)DBL_EPSILON));
  if(!(c >= 0.0L)) {
    return false;
  }
  if(log10_ub < log10_half_denorm) {
    *out = 0.0;
    return true;
  }
  if(!(c > 0.0L) || !(c <= (long double)DBL_MAX)) {
    return false;
  }
  const double v = (double)c;
  if(!(v > 0.0) || !isfinite(v)) {
    return false;
  }
  *out = v;
  return true;
}

static ghl_error_codes_t
validate_raw_species(const ghl_m1_nrpyleakage_species_raw_rates *restrict r) {
  /* Channel products are nonnegative: their factors are positive constants,
   * positive validated Fermi integrals, nonnegative blocking populations and
   * beta moments, and normalized fractions. EnsureFinite has already rejected
   * every nonfinite channel product before this check. Only the independently
   * formed equilibrium moments and mean underflow still need validation.
   * The mean cannot overflow: for positive degeneracy F2 >= 1 and finite J
   * bounds T*F3 when T >= 1 (T < 1 already bounds it by finite F3). For the
   * exponential tail F3/F2 <= 4, while successful T^5 evaluation bounds T. */
  const bool invalid = !isfinite(r->n_eq_cgs) || !isfinite(r->J_eq_mev_cgs)
                       || r->mean_energy_mev <= 0.0;
  if(invalid) {
    return ghl_error_m1_microphysics_failure;
  }
  return ghl_success;
}

typedef struct {
  ghl_m1_nrpyleakage_raw_rates raw;
  double eta_N[ghl_m1_nrpyleakage_species_count];
  double eta_E[ghl_m1_nrpyleakage_species_count];
  double kappa_N[ghl_m1_nrpyleakage_species_count];
  double kappa_E[ghl_m1_nrpyleakage_species_count];
  double n_eq[ghl_m1_nrpyleakage_species_count];
  double J_eq[ghl_m1_nrpyleakage_species_count];
} ghl_m1_nrpyleakage_kernel_result;

static ghl_error_codes_t
validate_kernel_result(const ghl_m1_nrpyleakage_kernel_result *restrict result) {
  for(int s = 0; s < ghl_m1_nrpyleakage_species_count; ++s) {
    const ghl_error_codes_t err = validate_raw_species(&result->raw.species[s]);
    if(err != ghl_success) {
      return err;
    }
  }
  const double *const arrays[] = { result->eta_N,   result->eta_E, result->kappa_N,
                                   result->kappa_E, result->n_eq,  result->J_eq };
  bool validation_failure = false;
  for(size_t a = 0; a < sizeof(arrays) / sizeof(arrays[0]); ++a) {
    for(int s = 0; s < ghl_m1_nrpyleakage_species_count; ++s) {
      const bool invalid = !isfinite(arrays[a][s]);
      validation_failure |= invalid;
    }
  }
  const ghl_error_codes_t error_codes[]
        = { ghl_success, ghl_error_m1_microphysics_failure };
  return error_codes[validation_failure];
}

ghl_error_codes_t ghl_m1_nrpyleakage_build_thermo_state_from_eos_quantities(
      const double rho,
      const double Ye,
      const double T,
      const double muhat,
      const double mu_e,
      const double mu_p,
      const double mu_n,
      const double X_n,
      const double X_p,
      ghl_m1_nrpyleakage_thermo_state *restrict thermo) {
  if(thermo == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const bool invalid_input = !isfinite(rho) || (rho <= 0.0) || !isfinite(T) || (T <= 0.0)
                             || !isfinite(Ye) || (Ye < 0.0) || (Ye > 1.0);
  if(invalid_input) {
    return ghl_error_m1_microphysics_failure;
  }

  ghl_m1_nrpyleakage_thermo_state candidate = { .rho = rho,
                                                .T = T,
                                                .Ye = Ye,
                                                .muhat = muhat,
                                                .mu_e = mu_e,
                                                .mu_p = mu_p,
                                                .mu_n = mu_n,
                                                .X_n = X_n,
                                                .X_p = X_p };

  const double values[] = { candidate.muhat, candidate.mu_e, candidate.mu_p,
                            candidate.mu_n,  candidate.X_n,  candidate.X_p };
  for(size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
    if(!isfinite(values[i])) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  double normalized_X_n, normalized_X_p;
  if(ghl_m1_nrpyleakage_normalize_nucleon_fractions(
           candidate.X_n, candidate.X_p, &normalized_X_n, &normalized_X_p)
     != ghl_success) {
    return ghl_error_m1_microphysics_failure;
  }
  candidate.X_n = normalized_X_n;
  candidate.X_p = normalized_X_p;
  *thermo = candidate;
  return ghl_success;
}

#define EnsureFinite(value) \
  ghl_m1_nrpyleakage_record_nonfinite_rate((value), &rate_failure)
#define EvaluateFermiDirac(out, k, z)                        \
  do {                                                       \
    (out) = 0.0;                                             \
    const ghl_error_codes_t evaluation_err                   \
          = evaluate_fermi_dirac_integral((k), (z), &(out)); \
    helper_failure |= evaluation_err != ghl_success;         \
  } while(0)
#define EvaluateFermiFactor(out, x)                                              \
  do {                                                                           \
    (out) = 0.0;                                                                 \
    const ghl_error_codes_t evaluation_err = evaluate_fermi_factor((x), &(out)); \
    helper_failure |= evaluation_err != ghl_success;                             \
  } while(0)
static ghl_error_codes_t compute_kernel(
      const ghl_m1_nrpyleakage_thermo_state *restrict thermo,
      const double eta[ghl_m1_nrpyleakage_species_count],
      const int channel_mask,
      ghl_m1_nrpyleakage_kernel_result *restrict result) {
  const int valid_channels
        = ghl_neutrino_rate_channel_charged_current
          | ghl_neutrino_rate_channel_nucleon_scattering | ghl_neutrino_rate_channel_pair
          | ghl_neutrino_rate_channel_bremsstrahlung | ghl_neutrino_rate_channel_plasmon;
  if((channel_mask & ~valid_channels) != 0) {
    return ghl_error_m1_microphysics_failure;
  }
  bool rate_failure = false;
  for(int s = 0; s < ghl_m1_nrpyleakage_species_count; ++s) {
    if(!isfinite(eta[s])) {
      return ghl_error_m1_microphysics_failure;
    }
  }

  const double T = thermo->T;
  const double mu_e = thermo->mu_e;
  const double rho_cgs = thermo->rho * NRPyLeakage_units_geom_to_cgs_D;
  double X_n, X_p, B_n, B_p, Y_np, Y_pn, eta_n_minus_eta_p;
  ghl_error_codes_t err = nrpyl_compute_nucleon_blocking_with_fractions(
        rho_cgs, T, thermo->X_n, thermo->X_p, &B_n, &B_p, &Y_np, &Y_pn,
        &eta_n_minus_eta_p, &X_n, &X_p);
  if(err != ghl_success) {
    return ghl_error_m1_microphysics_failure;
  }
  const bool compute_scattering
        = (channel_mask & ghl_neutrino_rate_channel_nucleon_scattering) != 0;
  const bool disable_nc_recoil = thermo->medium.disable_nc_recoil;
#if NRPyLeakage_enable_nc_recoil_form_factors
  /* The compact heavy group assumes equal nu/antinu spectra at eta=0. */
  const bool has_free_targets = compute_scattering && (B_n > 0.0 || B_p > 0.0);
  if(has_free_targets && !disable_nc_recoil && eta[ghl_m1_nrpyleakage_nux] != 0.0) {
    return ghl_error_m1_microphysics_failure;
  }
#endif
  ghl_nrpyleakage_medium active_medium = thermo->medium;
  if(!compute_scattering) {
    active_medium.use_coherent_scattering = false;
    active_medium.use_alpha_scattering = false;
  }
  if(!(channel_mask & ghl_neutrino_rate_channel_charged_current)) {
    active_medium.use_decay = false;
  }
  const ghl_nrpyleakage_medium *medium = &active_medium;
  double heavy_coefficient = 0.0;
  err = nrpyl_coherent_scattering_coefficient(
        medium, rho_cgs, X_n, X_p, &heavy_coefficient);
  if(err != ghl_success) {
    return err;
  }
  const double reaction_shift
        = X_n > 0.0 && X_p > 0.0
                ? nrpyl_compute_reaction_shift(T, thermo->muhat, eta_n_minus_eta_p)
                : 0.0;
  ghl_m1_nrpyleakage_kernel_result candidate = { 0 };
  candidate.raw.nux_single_species_multiplicity = 1;

  const bool compute_pair = (channel_mask & ghl_neutrino_rate_channel_pair) != 0;
  const bool compute_charged_current
        = (channel_mask & ghl_neutrino_rate_channel_charged_current) != 0;
  const bool compute_plasmon = (channel_mask & ghl_neutrino_rate_channel_plasmon) != 0;
  const bool compute_bremsstrahlung
        = (channel_mask & ghl_neutrino_rate_channel_bremsstrahlung) != 0;

  double tmp_2_fd = 0.0, tmp_16_fd = 0.0, tmp_18_fd = 0.0, tmp_19_fd = 0.0;
  bool helper_failure = false;
  bool pair_moment_scaled = false;
  if(compute_pair) {
    const double tmp_0 = (1.0 / T);
    const double tmp_1 = mu_e * tmp_0;
    EvaluateFermiDirac(tmp_2_fd, 4, tmp_1);
    EvaluateFermiDirac(tmp_16_fd, 3, tmp_1);
    EvaluateFermiDirac(tmp_18_fd, 4, -tmp_1);
    EvaluateFermiDirac(tmp_19_fd, 3, -tmp_1);
    if(helper_failure) {
      /* Established refusal stands for any nonfinite, negative, or failed
       * moment and for a nonfinite argument, and on any unsupported
       * platform: without NRPYL_PAIR_SCALED_SUPPORTED the diverted path is
       * disabled and this established refusal path is taken. An
       * exact +0.0 moment is an underflowed positive intermediate, not a
       * singularity: divert only then, and only after re-reading every
       * moment as finite and nonnegative, to the scaled reconstruction
       * below. */
      if(!NRPYL_PAIR_SCALED_SUPPORTED
         || (!nrpyl_pair_moment_underflowed(4, tmp_1)
             && !nrpyl_pair_moment_underflowed(3, tmp_1)
             && !nrpyl_pair_moment_underflowed(4, -tmp_1)
             && !nrpyl_pair_moment_underflowed(3, -tmp_1))) {
        return ghl_error_m1_microphysics_failure;
      }
      (void)NRPyLeakage_Fermi_Dirac_integrals(4, tmp_1, &tmp_2_fd);
      (void)NRPyLeakage_Fermi_Dirac_integrals(3, tmp_1, &tmp_16_fd);
      (void)NRPyLeakage_Fermi_Dirac_integrals(4, -tmp_1, &tmp_18_fd);
      (void)NRPyLeakage_Fermi_Dirac_integrals(3, -tmp_1, &tmp_19_fd);
      if(!isfinite(tmp_2_fd) || !isfinite(tmp_16_fd) || !isfinite(tmp_18_fd)
         || !isfinite(tmp_19_fd) || tmp_2_fd < 0.0 || tmp_16_fd < 0.0 || tmp_18_fd < 0.0
         || tmp_19_fd < 0.0) {
        return ghl_error_m1_microphysics_failure;
      }
      pair_moment_scaled = true;
      helper_failure = false;
    }
    /* Second form of the same intermediate-representation failure: the
     * moments pass the positive gate but a reciprocal in the established
     * expression is nonfinite (1/F3 overflows for F3 below 1/DBL_MAX),
     * which turns the wbar average and the blocking factors into
     * nonfinite values and forces the established code to refuse. The
     * scaled reconstruction below evaluates the same published formulas
     * without forming that reciprocal first. Both diverted cases are
     * states the established code refuses; any state it completes runs
     * the direct expression with unchanged bits. */
    if(!pair_moment_scaled && compute_pair && NRPYL_PAIR_SCALED_SUPPORTED
       && (!isfinite(1.0 / tmp_16_fd) || !isfinite(1.0 / tmp_19_fd))) {
      pair_moment_scaled = true;
    }
  }
  helper_failure = false;
  const double tmp_6 = eta[ghl_m1_nrpyleakage_nue];
  const double tmp_15 = eta[ghl_m1_nrpyleakage_anue];
#if NRPyLeakage_enable_nc_recoil_form_factors
  double wm_sc[3][2][2];
  if(compute_scattering
     && nrpyl_nc_recoil_for_active_targets(
           has_free_targets, disable_nc_recoil, T, tmp_6, tmp_15, wm_sc)) {
    return ghl_error_m1_microphysics_failure;
  }
#endif
  const double tmp_7 = ((NRPyLeakage_alpha) * (NRPyLeakage_alpha));
  const double tmp_8 = M_PI / NRPyLeakage_hc3;
  const double tmp_10 = 8 * NRPyLeakage_N_A * NRPyLeakage_beta
                        * ((T) * (T) * (T) * (T) * (T)) * rho_cgs * tmp_8
                        * ((3.0 / 8.0) * tmp_7 + 1.0 / 8.0);
  nrpyl_beta_moments beta_nue_emission = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_emission = { 0.0, 0.0 };
  nrpyl_beta_moments beta_nue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_anue_absorption = { 0.0, 0.0 };
  nrpyl_beta_moments beta_unblocked[2] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
  /* At an exact single-species endpoint these moments take their analytic
   * zero-product limit; do not form the divergent reaction shift. */
  if(X_n > 0.0 && X_p > 0.0) {
    bool beta_failure = false;
    // M1 normalization and leakage emissivity share one shifted moment evaluation.
    err = nrpyl_compute_beta_emission_moments_with_unblocked(
          T, mu_e, tmp_6, 1, reaction_shift, &beta_nue_emission,
          compute_charged_current ? &beta_unblocked[0] : NULL);
    beta_failure |= err != ghl_success;
    err = nrpyl_compute_beta_emission_moments_with_unblocked(
          T, mu_e, tmp_15, -1, reaction_shift, &beta_anue_emission,
          compute_charged_current ? &beta_unblocked[1] : NULL);
    beta_failure |= err != ghl_success;
    err = nrpyl_compute_beta_absorption_moments_with_fermi(
          T, mu_e, tmp_6, 1, reaction_shift, NULL, &beta_nue_absorption);
    beta_failure |= err != ghl_success;
    err = nrpyl_compute_beta_absorption_moments_with_fermi(
          T, mu_e, tmp_15, -1, reaction_shift, NULL, &beta_anue_absorption);
    beta_failure |= err != ghl_success;
    /* Material beta emission before final-neutrino blocking. */
    for(int s = 0; compute_charged_current && s < 2; ++s) {
      const int sign = s == 0 ? 1 : -1;
      if(medium->use_decay) {
        err = nrpyl_add_decay_pair(
              T, mu_e, s == 0 ? tmp_6 : tmp_15, sign, reaction_shift,
              s == 0 ? &beta_nue_emission : &beta_anue_emission,
              s == 0 ? &beta_nue_absorption : &beta_anue_absorption, &beta_unblocked[s]);
        beta_failure |= err != ghl_success;
      }
    }
    if(beta_failure) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  const double tmp_11 = NRPyLeakage_enable_beta_nue
                        * EnsureFinite(Y_pn * tmp_10 * beta_nue_emission.number);
  const double tmp_12 = compute_bremsstrahlung
                              ? NRPyLeakage_enable_brems_nui_anui
                                      * EnsureFinite(nrpyl_bremsstrahlung_number_rate(
                                            T, rho_cgs, X_n, X_p))
                              : 0.0;
  const double tmp_22 = ((M_PI) * (M_PI));
  const double tmp_24 = (1.0 / ((NRPyLeakage_hc3) * (NRPyLeakage_hc3)));
  const double tmp_26 = (compute_pair || compute_plasmon) ? pow(T, 8) : 0.0;
  const double tmp_47 = ((NRPyLeakage_C_V - 1) * (NRPyLeakage_C_V - 1));
  double tmp_29 = 0.0, pair_N_nux_factor = 0.0, pair_N_nux = 0.0;
  double pair_energy_coefficient = 0.0;
  double pair_E_diverted = 0.0, pair_E_nux_diverted = 0.0;
  double tmp_37 = 0.0, plasmon_N_nux_factor = 0.0, plasmon_N_nux = 0.0;
  double plasmon_energy_coefficient = 0.0;
  if(compute_pair && pair_moment_scaled) {
    /* Scaled reconstruction of the SAME pair rate expressions (reachable
     * only where the established code refused): each underflowed moment
     * enters through its production-branch form in long double, blocking
     * factors and the energy split are formed in long double, and every
     * emitted coefficient is classified by a directed log10 upper bound.
     * The energy coefficient is regrouped so the underflowed moments
     * appear only inside their ratio (algebraically identical to the
     * established expression, which formed 0 * +inf at the refusal);
     * the deepest value-path magnitudes are the reconstructed moment
     * exp(-11300) at the blocking cutoff and its 1/moment reciprocal
     * (ld_17/ld_20 below), both gated normal by NRPYL_PAIR_SCALED_
     * SUPPORTED. Forming F4/F3 by direct division instead of the
     * audited reciprocal roundtrip was evaluated and rejected: on a
     * gated platform the reciprocal is a normal long double exactly,
     * and the division variant perturbs the wbar rounding enough to
     * flip the (T=0.01, eta=800) recovered min-subnormal emission into
     * an uncertified-zero refusal.
     * The directed bounds assume round-to-nearest evaluation (each
     * long-double op rounds within 1 ulp of its own result, symmetric
     * in log10) and the underflow lanes assume IEEE RN +0.0 semantics;
     * enforce the documented rounding mode at runtime, the same idiom
     * as ghl_m1_neutrino_rates.c -- a diverted refusal then reproduces
     * the established outcome on a changed dynamic rounding mode. */
    if(fegetround() != FE_TONEAREST) {
      return ghl_error_m1_microphysics_failure;
    }
    const double tmp_1 = mu_e * (1.0 / T);
    const long double ld_2 = nrpyl_pair_moment_ld(4, tmp_2_fd, tmp_1);
    const long double ld_16 = nrpyl_pair_moment_ld(3, tmp_16_fd, tmp_1);
    const long double ld_18 = nrpyl_pair_moment_ld(4, tmp_18_fd, -tmp_1);
    const long double ld_19 = nrpyl_pair_moment_ld(3, tmp_19_fd, -tmp_1);
    /* Finite-positive gate on the extended intermediates: > 0 rejects
     * NaN, +-0, negatives and -inf; isfinite additionally rejects the
     * +inf a host without the gate's exponent envelope could produce,
     * so every downstream ratio/emission starts from finite positive
     * long doubles. */
    if(!(ld_2 > 0.0L) || !(ld_16 > 0.0L) || !(ld_18 > 0.0L) || ld_19 < LDBL_MIN
       || !isfinite(ld_2) || !isfinite(ld_16) || !isfinite(ld_18) || !isfinite(ld_19)) {
      /* The positron moment may vanish or be too small to invert safely
       * in long double. Certify the final pair emissivities with the
       * existing directed bound, without dividing by the tail. */
      if(!(tmp_1 > 0.0) || tmp_18_fd != 0.0 || tmp_19_fd != 0.0 || !(ld_18 >= 0.0L)
         || !isfinite(ld_18) || !(ld_19 >= 0.0L && ld_19 < LDBL_MIN) || !(ld_2 > 0.0L)
         || !(ld_16 > 0.0L) || !isfinite(ld_2) || !isfinite(ld_16)
         || !(tmp_26 >= DBL_MIN) || !isfinite(tmp_26)) {
        return ghl_error_m1_microphysics_failure;
      }
      const long double log_f3_e = nrpyl_pair_moment_log10(3, tmp_16_fd, tmp_1, +1);
      const long double log_f4_e = nrpyl_pair_moment_log10(4, tmp_2_fd, tmp_1, +1);
      const long double log_f3_p = nrpyl_pair_moment_log10(3, tmp_19_fd, -tmp_1, +1);
      const long double log_f4_p = nrpyl_pair_moment_log10(4, tmp_18_fd, -tmp_1, +1);
      const long double log_common
            = log10l(16.0L / 9.0L * (long double)NRPyLeakage_beta) + log10l(tmp_22)
              + log10l(tmp_24) + log10l(tmp_26)
              + log10l(fmaxl(NRPyLeakage_C1pC2_nue_anue, NRPyLeakage_C1pC2_nux_anux));
      /* The energy sum is bounded by twice its larger moment product.
       * Apart from roundoff in the inherited constants, this is the same
       * T/2 times sum of energy moments as the positive scaled branch.
       * Enlarge the bound for the short log calculation and the inherited
       * binary64 coefficients. The two branch margins for F_k are already
       * accounted for by nrpyl_pair_moment_log10. */
      const long double margin
            = 64.0L * DBL_EPSILON
              * (1.0L + fabsl(log_common) + fabsl(log_f3_e) + fabsl(log_f4_e)
                 + fabsl(log_f3_p) + fabsl(log_f4_p));
      const long double log_number = log_common + log_f3_e + log_f3_p + margin;
      const long double log_energy = log_common + log10l(T)
                                     + fmaxl(log_f3_e + log_f4_p, log_f4_e + log_f3_p)
                                     + margin;
      if(!isfinite(log_number) || !isfinite(log_energy)
         || !nrpyl_emit_scaled_coefficient(0.0L, log_number, &tmp_29)
         || !nrpyl_emit_scaled_coefficient(0.0L, log_energy, &pair_E_diverted)) {
        return ghl_error_m1_microphysics_failure;
      }
      /* The bounds include both species coefficients. Heavy number and
       * energy are already initialized to their certified zero values. */
      goto pair_emission_ready;
    }
    const long double ld_17 = 1.0L / ld_16;
    const long double ld_20 = 1.0L / ld_19;
    if(!isfinite(ld_17) || !isfinite(ld_20)) {
      return ghl_error_m1_microphysics_failure;
    }
    const long double ld_21 = -0.5L * ld_17 * ld_2 - 0.5L * ld_18 * ld_20;
    const long double ld_22 = (long double)tmp_22;
    const long double ld_24 = (long double)tmp_24;
    const long double ld_25 = ld_16 * ld_22 * ld_24;
    const long double ld_26 = (long double)tmp_26;
    const long double ld_28
          = (16.0L / 9.0L) * (long double)NRPyLeakage_beta * ld_19 * ld_25 * ld_26;
    const long double bf_anue = nrpyl_fermi_factor_ld((long double)tmp_15 + ld_21);
    const long double bf_nue = nrpyl_fermi_factor_ld(ld_21 + (long double)tmp_6);
    const long double bf_nux = nrpyl_fermi_factor_ld(ld_21);
    const long double ld_29 = NRPyLeakage_enable_pair_nue_anue
                              * (long double)NRPyLeakage_C1pC2_nue_anue * ld_28 * bf_anue
                              * bf_nue;
    const long double ld_Npair_nux = NRPyLeakage_enable_pair_nux_anux
                                     * (long double)NRPyLeakage_C1pC2_nux_anux * ld_28
                                     * bf_nux * bf_nux;
    const long double ld_67 = 32.0L * powl((long double)T, 9);
    /* Established expression (v2 grouping kept verbatim): the ld_16
     * factor in ld_25 cancels the 1/ld_16 outside algebraically, so each
     * underflowed moment appears only inside its F4/F3 ratio pair
     * (ld_18*ld_20 with the matching reciprocal factor). The directed
     * bound below is built on exactly this grouping (ub_25 carries
     * +ub_16, ub_energy_coefficient the matching -lb_16). */
    const long double ld_energy_coefficient
          = (1.0L / 64.0L)
            * ((long double)NRPyLeakage_hc3 * (long double)NRPyLeakage_hc3) * ld_17
            * ((ld_18 * ld_20) * ld_25 * ld_67 + ld_2 * ld_22 * ld_24 * ld_67)
            / (ld_22 * ld_26);
    /* Directed log10 upper bounds (blocking factors bounded by 1). */
    const long double ub_2 = nrpyl_pair_moment_log10(4, tmp_2_fd, tmp_1, +1);
    const long double lb_16 = nrpyl_pair_moment_log10(3, tmp_16_fd, tmp_1, -1);
    const long double ub_16 = nrpyl_pair_moment_log10(3, tmp_16_fd, tmp_1, +1);
    const long double ub_18 = nrpyl_pair_moment_log10(4, tmp_18_fd, -tmp_1, +1);
    const long double lb_19 = nrpyl_pair_moment_log10(3, tmp_19_fd, -tmp_1, -1);
    const long double ub_19 = nrpyl_pair_moment_log10(3, tmp_19_fd, -tmp_1, +1);
    const long double lc_22 = log10l(ld_22), lc_24 = log10l(ld_24);
    const long double lc_26 = log10l(ld_26);
    const long double ub_25 = ub_16 + lc_22 + lc_24;
    const long double ub_28 = log10l((16.0L / 9.0L) * (long double)NRPyLeakage_beta)
                              + ub_19 + ub_25 + lc_26;
    const long double ub_29 = log10l((long double)NRPyLeakage_C1pC2_nue_anue) + ub_28;
    const long double ub_Npair_nux
          = log10l((long double)NRPyLeakage_C1pC2_nux_anux) + ub_28;
    const long double lc_67 = log10l(ld_67);
    const long double ub_term1 = (ub_18 - lb_19) + ub_25 + lc_67;
    const long double ub_term2 = ub_2 + lc_22 + lc_24 + lc_67;
    const long double ub_sum = fmaxl(ub_term1, ub_term2)
                               + log10l(1.0L + powl(10.0L, -fabsl(ub_term1 - ub_term2)));
    const long double ub_energy_coefficient
          = log10l(
                  (1.0L / 64.0L)
                  * ((long double)NRPyLeakage_hc3 * (long double)NRPyLeakage_hc3))
            - lb_16 + ub_sum - lc_22 - lc_26;
    double em_N = 0.0, em_N_nux = 0.0, em_E = 0.0, em_E_nux = 0.0;
    if(!nrpyl_emit_scaled_coefficient(ld_29, ub_29, &em_N)
       || !nrpyl_emit_scaled_coefficient(ld_Npair_nux, ub_Npair_nux, &em_N_nux)
       || !nrpyl_emit_scaled_coefficient(
             ld_29 * ld_energy_coefficient, ub_29 + ub_energy_coefficient, &em_E)
       || !nrpyl_emit_scaled_coefficient(
             ld_Npair_nux * ld_energy_coefficient, ub_Npair_nux + ub_energy_coefficient,
             &em_E_nux)) {
      return ghl_error_m1_microphysics_failure;
    }
    tmp_29 = em_N;
    pair_N_nux = em_N_nux;
    pair_E_diverted = em_E;
    pair_E_nux_diverted = em_E_nux;
  }
  else if(compute_pair) {
    const double tmp_2 = tmp_2_fd;
    const double tmp_16 = tmp_16_fd;
    const double tmp_17 = 1.0 / tmp_16;
    const double tmp_18 = tmp_18_fd;
    const double tmp_19 = tmp_19_fd;
    const double tmp_20 = 1.0 / tmp_19;
    const double tmp_21 = -0.5 * tmp_17 * tmp_2 - 0.5 * tmp_18 * tmp_20;
    const double tmp_25 = tmp_16 * tmp_22 * tmp_24;
    const double tmp_28 = (16.0 / 9.0) * NRPyLeakage_beta * tmp_19 * tmp_25 * tmp_26;
    double tmp_29_factor_anue, tmp_29_factor_nue;
    EvaluateFermiFactor(tmp_29_factor_anue, tmp_15 + tmp_21);
    EvaluateFermiFactor(tmp_29_factor_nue, tmp_21 + tmp_6);
    EvaluateFermiFactor(pair_N_nux_factor, tmp_21);
    const double tmp_67 = 32 * pow(T, 9);
    pair_energy_coefficient
          = (1.0 / 64.0) * ((NRPyLeakage_hc3) * (NRPyLeakage_hc3)) * tmp_17 * tmp_20
            * (tmp_18 * tmp_25 * tmp_67 + tmp_19 * tmp_2 * tmp_22 * tmp_24 * tmp_67)
            / (tmp_22 * tmp_26);
    if(helper_failure
       && !electron_blocking_rounds_to_zero(
             tmp_21 + tmp_6, tmp_15 + tmp_21, tmp_29_factor_nue, tmp_29_factor_anue,
             pair_N_nux_factor, tmp_28, NRPyLeakage_C1pC2_nue_anue,
             pair_energy_coefficient)) {
      return ghl_error_m1_microphysics_failure;
    }
    helper_failure = false;
    tmp_29 = NRPyLeakage_enable_pair_nue_anue
             * EnsureFinite(
                   NRPyLeakage_C1pC2_nue_anue * tmp_28 * tmp_29_factor_anue
                   * tmp_29_factor_nue);
    if(tmp_29 > 0.0 && tmp_29_factor_nue > 0.0 && tmp_29_factor_anue > 0.0
       && isfinite(1.0 / (tmp_29_factor_nue * tmp_29_factor_anue))) {
      const double asymmetry
            = NRPyLeakage_pair_vacuum_energy_asymmetry(tmp_17 * tmp_2, tmp_20 * tmp_18);
      if(isfinite(asymmetry)) {
        candidate.raw.annihilation_vacuum = (ghl_nrpyleakage_pair_vacuum){
          .unblocking = { (1.0 - tmp_29_factor_nue) / tmp_29_factor_nue,
                          (1.0 - tmp_29_factor_anue) / tmp_29_factor_anue },
          .energy_asymmetry = asymmetry
        };
      }
    }
    pair_N_nux = NRPyLeakage_enable_pair_nux_anux
                 * EnsureFinite(
                       NRPyLeakage_C1pC2_nux_anux * tmp_28 * pair_N_nux_factor
                       * pair_N_nux_factor);
  }

pair_emission_ready:
  if(compute_plasmon) {
    const double tmp_31 = (1.0 / 3.0) * tmp_22 + (mu_e * mu_e) / (T * T);
    const double tmp_32 = NRPyLeakage_gamma_0 * sqrt(tmp_31);
    const double tmp_34
          = NRPyLeakage_gamma_0 * NRPyLeakage_gamma_0 * tmp_31 / (tmp_32 + 1);
    const double tmp_35 = -0.5 * tmp_34 - 1;
    const double tmp_36 = (1.0 / 3.0) * (M_PI * M_PI * M_PI) * NRPyLeakage_beta
                          * pow(NRPyLeakage_gamma_0, 6) * tmp_24 * tmp_26
                          * (tmp_31 * tmp_31 * tmp_31) * (tmp_32 + 1) * exp(-tmp_32)
                          / NRPyLeakage_alpha_fs;
    plasmon_energy_coefficient = 0.5 * T * (tmp_34 + 2);
    double tmp_37_factor_anue, tmp_37_factor_nue;
    EvaluateFermiFactor(tmp_37_factor_anue, tmp_15 + tmp_35);
    EvaluateFermiFactor(tmp_37_factor_nue, tmp_35 + tmp_6);
    EvaluateFermiFactor(plasmon_N_nux_factor, tmp_35);
    if(helper_failure
       && !electron_blocking_rounds_to_zero(
             tmp_35 + tmp_6, tmp_15 + tmp_35, tmp_37_factor_nue, tmp_37_factor_anue,
             plasmon_N_nux_factor, tmp_36, NRPyLeakage_C_V * NRPyLeakage_C_V,
             plasmon_energy_coefficient)) {
      return ghl_error_m1_microphysics_failure;
    }
    helper_failure = false;
    tmp_37 = NRPyLeakage_enable_plasmon_nue_anue
             * EnsureFinite(
                   ((NRPyLeakage_C_V) * (NRPyLeakage_C_V)) * tmp_36 * tmp_37_factor_anue
                   * tmp_37_factor_nue);
    plasmon_N_nux = NRPyLeakage_enable_plasmon_nux_anux
                    * EnsureFinite(
                          tmp_36 * tmp_47 * plasmon_N_nux_factor * plasmon_N_nux_factor);
  }
  const double tmp_38 = tmp_12 + tmp_29 + tmp_37;
  const double tmp_41 = B_n * ((5.0 / 24.0) * tmp_7 + 1.0 / 24.0);
  const double tmp_42 = NRPyLeakage_N_A * NRPyLeakage_sigma_0 * ((T) * (T)) * rho_cgs
                        / ((NRPyLeakage_m_e_c2) * (NRPyLeakage_m_e_c2));
  double tmp_43_fd = 0.0, tmp_44_fd = 0.0, tmp_51_fd = 0.0, tmp_60_fd = 0.0,
         tmp_61_fd = 0.0, tmp_63_fd = 0.0, tmp_70_fd, tmp_71_fd = 0.0, tmp_78_fd,
         tmp_83_fd, tmp_87_fd4 = 0.0, tmp_87_fd2;
  EvaluateFermiDirac(tmp_43_fd, 2, tmp_6);
  EvaluateFermiDirac(tmp_60_fd, 2, tmp_15);
  EvaluateFermiDirac(tmp_70_fd, 3, 0);
  EvaluateFermiDirac(tmp_78_fd, 3, tmp_6);
  EvaluateFermiDirac(tmp_83_fd, 3, tmp_15);
  EvaluateFermiDirac(tmp_87_fd2, 2, 0);
  if(compute_scattering) {
    EvaluateFermiDirac(tmp_44_fd, 4, tmp_6);
    EvaluateFermiDirac(tmp_51_fd, 5, tmp_6);
    EvaluateFermiDirac(tmp_61_fd, 4, tmp_15);
    EvaluateFermiDirac(tmp_63_fd, 5, tmp_15);
    EvaluateFermiDirac(tmp_71_fd, 5, 0);
    EvaluateFermiDirac(tmp_87_fd4, 4, 0);
  }
  if(helper_failure) {
    return ghl_error_m1_microphysics_failure;
  }
  helper_failure = false;
  const double tmp_43 = tmp_43_fd;
  const double tmp_44 = tmp_44_fd;
  const double tmp_45 = compute_scattering ? tmp_44_fd / tmp_43 : 0.0;
  const double tmp_48 = B_p * ((1.0 / 6.0) * tmp_47 + (5.0 / 24.0) * tmp_7);
  const double tmp_49 = tmp_42 * tmp_48;
  const double tmp_50 = (3.0 / 4.0) * tmp_7 + 1.0 / 4.0;
  const double tmp_51 = tmp_51_fd;
  const double nue_N_p = compute_scattering
                               ? EnsureFinite(NRPYL_WM_SCATTER(tmp_45 * tmp_49, 0, 0, 0))
                               : 0.0;
  const double nue_N_n
        = compute_scattering
                ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_45, 0, 0, 1))
                : 0.0;
  const double nue_N_cc
        = EnsureFinite(tmp_42 * Y_np * tmp_50 * beta_nue_absorption.number);
  const double tmp_53 = nue_N_p + nue_N_n + nue_N_cc;
  const double tmp_55 = 4 * ((T) * (T) * (T)) * tmp_8;
  const double tmp_58 = NRPyLeakage_enable_beta_anue
                        * EnsureFinite(Y_np * tmp_10 * beta_anue_emission.number);
  const double tmp_60 = tmp_60_fd;
  const double tmp_61 = tmp_61_fd;
  const double tmp_62_first = compute_scattering ? tmp_42 * tmp_61_fd : 0.0;
  /* Keep the normal product-first result; only non-normal products need
   * quotient-first evaluation to avoid corrupting a representable average.
   * The disabled channel retains its original unevaluated arithmetic. */
  const double tmp_62 = compute_scattering ? (isnormal(tmp_62_first)
                                                    ? tmp_62_first / tmp_60_fd
                                                    : tmp_42 * (tmp_61_fd / tmp_60_fd))
                                           : 0.0;
  const double tmp_63 = tmp_63_fd;
  const double anue_N_n
        = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_62, 1, 0, 1))
                             : 0.0;
  const double anue_N_p
        = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_48 * tmp_62, 1, 0, 0))
                             : 0.0;
  const double anue_N_cc
        = EnsureFinite(tmp_42 * Y_pn * tmp_50 * beta_anue_absorption.number);
  const double tmp_65 = anue_N_n + anue_N_p + anue_N_cc;
  const double tmp_66 = compute_bremsstrahlung
                              ? EnsureFinite(nrpyl_bremsstrahlung_energy_rate(T, tmp_12))
                              : 0.0;
  const double tmp_70 = tmp_70_fd;
  const double tmp_71 = compute_scattering ? tmp_71_fd / tmp_70_fd : 0.0;
  const double nux_E_p = compute_scattering
                               ? EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_71, 2, 1, 0))
                               : 0.0;
  const double nux_E_n
        = compute_scattering
                ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_71, 2, 1, 1))
                : 0.0;
  const double tmp_73 = nux_E_p + nux_E_n;
  const double tmp_74 = 4 * ((T) * (T) * (T) * (T)) * tmp_8;
  const double pair_E
        = compute_pair
                ? (pair_moment_scaled ? pair_E_diverted
                                      : EnsureFinite(tmp_29 * pair_energy_coefficient))
                : 0.0;
  const double plasmon_E
        = compute_plasmon ? EnsureFinite(tmp_37 * plasmon_energy_coefficient) : 0.0;
  const double tmp_75 = tmp_66 + pair_E + plasmon_E;
  const double beta_E_nue = NRPyLeakage_enable_beta_nue
                            * EnsureFinite(T * Y_pn * tmp_10 * beta_nue_emission.energy);
  const double tmp_76 = tmp_75 + beta_E_nue;
  const double tmp_78 = tmp_78_fd;
  const double tmp_79 = compute_scattering ? tmp_51_fd / tmp_78_fd : 0.0;
  const double nue_E_p = compute_scattering
                               ? EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_79, 0, 1, 0))
                               : 0.0;
  const double nue_E_n
        = compute_scattering
                ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_79, 0, 1, 1))
                : 0.0;
  const double nue_E_cc
        = EnsureFinite(tmp_42 * Y_np * tmp_50 * beta_nue_absorption.energy);
  const double tmp_81 = nue_E_p + nue_E_n + nue_E_cc;
  const double beta_E_anue
        = NRPyLeakage_enable_beta_anue
          * EnsureFinite(T * Y_np * tmp_10 * beta_anue_emission.energy);
  const double tmp_82 = tmp_75 + beta_E_anue;
  const double tmp_83 = tmp_83_fd;
  const double tmp_84 = compute_scattering ? tmp_63_fd / tmp_83_fd : 0.0;
  const double anue_E_p
        = compute_scattering ? EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_84, 1, 1, 0))
                             : 0.0;
  const double anue_E_n
        = compute_scattering
                ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_84, 1, 1, 1))
                : 0.0;
  const double anue_E_cc
        = EnsureFinite(tmp_42 * Y_pn * tmp_50 * beta_anue_absorption.energy);
  const double tmp_86 = anue_E_p + anue_E_n + anue_E_cc;
  const double tmp_87 = compute_scattering ? tmp_87_fd4 / tmp_87_fd2 : 0.0;
  const double nux_N_p = compute_scattering
                               ? EnsureFinite(NRPYL_WM_SCATTER(tmp_49 * tmp_87, 2, 0, 0))
                               : 0.0;
  const double nux_N_n
        = compute_scattering
                ? EnsureFinite(NRPYL_WM_SCATTER(tmp_41 * tmp_42 * tmp_87, 2, 0, 1))
                : 0.0;
  const double nux_N = nux_N_p + nux_N_n;
  const double pair_E_nux
        = compute_pair ? (pair_moment_scaled
                                ? pair_E_nux_diverted
                                : EnsureFinite(pair_energy_coefficient * pair_N_nux))
                       : 0.0;
  const double plasmon_E_nux
        = compute_plasmon ? EnsureFinite(plasmon_energy_coefficient * plasmon_N_nux)
                          : 0.0;

  const double eta_E_nux = tmp_66 + pair_E_nux + plasmon_E_nux;
  ghl_m1_nrpyleakage_species_raw_rates *const nue = &candidate.raw.species[0];
  ghl_m1_nrpyleakage_species_raw_rates *const anue = &candidate.raw.species[1];
  ghl_m1_nrpyleakage_species_raw_rates *const nux = &candidate.raw.species[2];
  const double F2[3] = { tmp_43, tmp_60, tmp_87_fd2 };
  const double F3[3] = { tmp_78, tmp_83, tmp_70 };
  const double F4[3] = { tmp_44, tmp_61, tmp_87_fd4 };
  const double F5[3] = { tmp_51, tmp_63, tmp_71_fd };
  for(int s = 0; s < 3; ++s) {
    ghl_m1_nrpyleakage_species_raw_rates *const r = &candidate.raw.species[s];
    r->neutrino_degeneracy = eta[s];
    r->F2 = F2[s];
    r->F3 = F3[s];
    r->F4 = F4[s];
    r->F5 = F5[s];
    r->n_eq_cgs = nrpyl_equilibrium_density(
          4 * M_PI * ((T) * (T) * (T)) * F2[s] / NRPyLeakage_hc3,
          4 * M_PI * ((T) * (T) * (T)), F2[s]);
    r->J_eq_mev_cgs = nrpyl_equilibrium_density(
          4 * M_PI * ((T) * (T) * (T) * (T)) * F3[s] / NRPyLeakage_hc3,
          4 * M_PI * ((T) * (T) * (T) * (T)), F3[s]);
    const double mean_first = T * F3[s];
    /* A tiny intermediate can round coarsely or to zero although the
     * normalized mean is representable. Preserve normal-product arithmetic. */
    r->mean_energy_mev = isnormal(mean_first) ? mean_first / F2[s] : T * (F3[s] / F2[s]);
    r->eta_N_brems_cgs = tmp_12;
    r->eta_E_brems_mev_cgs = tmp_66;
    r->spectral = (ghl_m1_neutrino_spectral_data){
      .available = !(compute_charged_current && s < 2 && medium->use_decay),
      .use_decay = medium->use_decay,
      .temperature_MeV = T,
      .mu_e_MeV = mu_e,
      .reaction_shift_MeV = reaction_shift,
      .eta = eta[s],
      .target_absorption = compute_charged_current && s < 2
                                       && (s == 0 ? NRPyLeakage_enable_beta_nue
                                                  : NRPyLeakage_enable_beta_anue)
                                 ? (s == 0 ? Y_np : Y_pn)
                                 : 0.0,
      .target_emission = compute_charged_current && s < 2
                                     && (s == 0 ? NRPyLeakage_enable_beta_nue
                                                : NRPyLeakage_enable_beta_anue)
                               ? (s == 0 ? Y_pn : Y_np)
                               : 0.0,
      .sign = s == 0 ? 1 : (s == 1 ? -1 : 0),
    };
    if(heavy_coefficient > 0.0) {
      const double base = heavy_coefficient * T * T;
      r->kappa_s_N_heavy_cgs = nrpyl_coherent_opacity(base, eta[s], F4[s], F2[s], false);
      r->kappa_s_E_heavy_cgs = nrpyl_coherent_opacity(base, eta[s], F5[s], F3[s], true);
      if(!robust_isfinite(r->kappa_s_N_heavy_cgs)
         || !robust_isfinite(r->kappa_s_E_heavy_cgs)) {
        return ghl_error_nrpyleakage_medium_invalid;
      }
    }
  }
  nue->eta_N_beta_cgs = tmp_11;
  anue->eta_N_beta_cgs = tmp_58;
  nue->eta_E_beta_mev_cgs = beta_E_nue;
  anue->eta_E_beta_mev_cgs = beta_E_anue;
  if(compute_charged_current) {
    nue->eta_N_beta_unblocked_cgs
          = NRPyLeakage_enable_beta_nue
            * EnsureFinite(Y_pn * tmp_10 * beta_unblocked[0].number);
    anue->eta_N_beta_unblocked_cgs
          = NRPyLeakage_enable_beta_anue
            * EnsureFinite(Y_np * tmp_10 * beta_unblocked[1].number);
    nue->eta_E_beta_unblocked_mev_cgs
          = NRPyLeakage_enable_beta_nue
            * EnsureFinite(T * Y_pn * tmp_10 * beta_unblocked[0].energy);
    anue->eta_E_beta_unblocked_mev_cgs
          = NRPyLeakage_enable_beta_anue
            * EnsureFinite(T * Y_np * tmp_10 * beta_unblocked[1].energy);
  }
  nue->eta_N_pair_cgs = anue->eta_N_pair_cgs = tmp_29;
  nue->eta_E_pair_mev_cgs = anue->eta_E_pair_mev_cgs = pair_E;
  nue->eta_N_plasmon_cgs = anue->eta_N_plasmon_cgs = tmp_37;
  nue->eta_E_plasmon_mev_cgs = anue->eta_E_plasmon_mev_cgs = plasmon_E;
  nux->eta_N_pair_cgs = pair_N_nux;
  nux->eta_E_pair_mev_cgs = pair_E_nux;
  nux->eta_N_plasmon_cgs = plasmon_N_nux;
  nux->eta_E_plasmon_mev_cgs = plasmon_E_nux;
  nue->kappa_s_N_neutron_cgs = nue_N_n;
  nue->kappa_s_N_proton_cgs = nue_N_p;
  nue->kappa_a_N_cc_cgs = nue_N_cc;
  nue->kappa_s_E_neutron_cgs = nue_E_n;
  nue->kappa_s_E_proton_cgs = nue_E_p;
  nue->kappa_a_E_cc_cgs = nue_E_cc;
  anue->kappa_s_N_neutron_cgs = anue_N_n;
  anue->kappa_s_N_proton_cgs = anue_N_p;
  anue->kappa_a_N_cc_cgs = anue_N_cc;
  anue->kappa_s_E_neutron_cgs = anue_E_n;
  anue->kappa_s_E_proton_cgs = anue_E_p;
  anue->kappa_a_E_cc_cgs = anue_E_cc;
  nux->kappa_s_N_neutron_cgs = nux_N_n;
  nux->kappa_s_N_proton_cgs = nux_N_p;
  nux->kappa_s_E_neutron_cgs = nux_E_n;
  nux->kappa_s_E_proton_cgs = nux_E_p;

  candidate.eta_N[0] = tmp_11 + tmp_38;
  candidate.eta_N[1] = tmp_38 + tmp_58;
  candidate.eta_N[2] = tmp_12 + pair_N_nux + plasmon_N_nux;
  candidate.eta_E[0] = tmp_76;
  candidate.eta_E[1] = tmp_82;
  candidate.eta_E[2] = eta_E_nux;
  candidate.kappa_N[0] = tmp_53;
  candidate.kappa_N[1] = tmp_65;
  candidate.kappa_N[2] = nux_N;
  candidate.kappa_E[0] = tmp_81;
  candidate.kappa_E[1] = tmp_86;
  candidate.kappa_E[2] = tmp_73;
  candidate.n_eq[0] = tmp_43 * tmp_55;
  candidate.n_eq[1] = tmp_55 * tmp_60;
  candidate.n_eq[2] = tmp_87_fd2 * tmp_55;
  candidate.J_eq[0] = tmp_74 * tmp_78;
  candidate.J_eq[1] = tmp_74 * tmp_83;
  candidate.J_eq[2] = tmp_70 * tmp_74;
  if(heavy_coefficient > 0.0) {
    for(int s = 0; s < 3; ++s) {
      candidate.kappa_N[s] += candidate.raw.species[s].kappa_s_N_heavy_cgs;
      candidate.kappa_E[s] += candidate.raw.species[s].kappa_s_E_heavy_cgs;
    }
  }
  if(rate_failure) {
    return ghl_error_m1_microphysics_failure;
  }
  const ghl_error_codes_t validation_err = validate_kernel_result(&candidate);
  if(validation_err != ghl_success) {
    return validation_err;
  }
  *result = candidate;
  return ghl_success;
}
#undef EnsureFinite
#undef EvaluateFermiDirac
#undef EvaluateFermiFactor

ghl_error_codes_t ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
      const ghl_m1_nrpyleakage_thermo_state *restrict thermo,
      const double eta[ghl_m1_nrpyleakage_species_count],
      const int channel_mask,
      ghl_m1_nrpyleakage_raw_rates *restrict raw) {
  ghl_m1_nrpyleakage_kernel_result result;
  if((raw == NULL) || (thermo == NULL) || (eta == NULL)) {
    return ghl_error_m1_null_pointer;
  }
  const double state_values[]
        = { thermo->rho,  thermo->T,    thermo->Ye,  thermo->muhat, thermo->mu_e,
            thermo->mu_p, thermo->mu_n, thermo->X_n, thermo->X_p };
  for(size_t i = 0; i < sizeof(state_values) / sizeof(state_values[0]); ++i) {
    if(!isfinite(state_values[i])) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  const bool invalid_state = (thermo->rho <= 0.0) || (thermo->T <= 0.0)
                             || (thermo->Ye < 0.0) || (thermo->Ye > 1.0);
  if(invalid_state) {
    return ghl_error_m1_microphysics_failure;
  }
  ghl_error_codes_t err = compute_kernel(thermo, eta, channel_mask, &result);
  if(err != ghl_success) {
    return err;
  }
  /* Kernel evaluation validates every published raw species. */
  *raw = result.raw;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_nrpyleakage_compute_raw_rates_from_thermo(
      const ghl_m1_nrpyleakage_thermo_state *restrict thermo,
      const double eta[ghl_m1_nrpyleakage_species_count],
      ghl_m1_nrpyleakage_raw_rates *restrict raw) {
  const int all_channels
        = ghl_neutrino_rate_channel_charged_current
          | ghl_neutrino_rate_channel_nucleon_scattering | ghl_neutrino_rate_channel_pair
          | ghl_neutrino_rate_channel_bremsstrahlung | ghl_neutrino_rate_channel_plasmon;
  return ghl_m1_nrpyleakage_compute_raw_rates_from_thermo_with_mask(
        thermo, eta, all_channels, raw);
}
