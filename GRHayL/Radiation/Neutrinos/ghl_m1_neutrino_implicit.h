#ifndef GHL_M1_NEUTRINO_IMPLICIT_H_
#define GHL_M1_NEUTRINO_IMPLICIT_H_

/*
 * Generic private Radiation header for grey three-species neutrino M1
 * number-current, interaction-source, and implicit-solve helpers.
 *
 * This header declares helpers used by
 * ghl_m1_solve_neutrino_implicit_homogeneous_update across translation units.
 * The residual, Jacobian, trial-state, and admissibility helpers are private
 * implementation/test boundaries here, alongside the explicit-base variants:
 *
 *   - The neutrino residual and Jacobian use frozen rates and frozen
 *     primitives.
 *   - The neutrino frozen-rate solve uses the shared Newton driver but keeps
 *     its rate residual, Jacobian, and solver helpers in this subdirectory.
 *
 * Its scope includes the shared number-current helper, interaction sources,
 * and the local implicit solve. It is listed in the neutrino build manifest's
 * private include line (#! INCS =).
 */

#include "ghl_m1.h"
#include "ghl_pair_number_blocking.h"
#include "ghl_m1_neutrino_inelastic.h"

/* The helpers below use isfinite directly, so this header states that
 * dependency rather than relying on a transitive include. */
#include <math.h>

/* Identical public source operator with solve-owned exact NEPS reuse. */
ghl_error_codes_t ghl_m1_neutrino_sources_with_workspace(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_sources *restrict EF_sources,
      double *restrict N_source,
      ghl_m1_neutrino_inelastic_workspace *workspace);

/* Preserve the direct source subtraction in range. Fuse the product and
 * subtraction when the separate absorption would overflow. */
static inline double ghl_m1_neutrino_energy_source(
      const double emission,
      const double opacity,
      const double J) {
  const double absorption = opacity * J;
  return isfinite(absorption) ? emission - absorption : fma(-opacity, J, emission);
}

/* Pair emission may exceed binary64 even when Q is representable. */
static inline double ghl_m1_pair_energy_source(
      const ghl_m1_neutrino_rates *rates,
      const double J,
      const ghl_scaled_positive *emission) {
  if(emission->mantissa == 0.0) {
    return ghl_m1_neutrino_energy_source(rates->eta_E, rates->kappa_a_E, J);
  }
  const ghl_scaled_positive absorption = ghl_scaled_positive_multiply(
        ghl_scaled_positive_from_double(rates->kappa_a_E),
        ghl_scaled_positive_from_double(J));
  return ghl_scaled_positive_difference(*emission, absorption);
}

/* Project already-evaluated moments into physical E/F interaction sources.
 * Caller supplies Q=eta_E-kappa_a_E*J, preserving its ordinary or compensated
 * evaluation policy. Inputs have crossed their owning validation boundary. */
ghl_error_codes_t ghl_m1_neutrino_project_EF_sources(
      const ghl_m1_comoving *restrict comoving,
      const double V_cov[3],
      double W,
      const ghl_m1_neutrino_rates *restrict rates,
      double Q,
      ghl_m1_sources *restrict EF_sources);

/* Public single-species source boundaries additionally require that electron
 * rates contain no reaction requiring the missing partner state. */
ghl_error_codes_t ghl_m1_neutrino_validate_single_species_rates(
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_neutrino_diagnostics *restrict diagnostics);

typedef struct {
  double J;
  double h_n;
  double HU[3];
  double Gamma_N;
  double n_com;
  double number_flux[3];
  double number_transport_velocity[3];
} ghl_m1_neutrino_current;

/* Assemble the same source from moments and a current already evaluated for
 * this trial. The caller owns validation of the immutable rate packet. */
ghl_error_codes_t ghl_m1_neutrino_project_interaction_sources_validated(
      const ghl_m1_neutrino_parameters *nu_params,
      const ghl_m1_neutrino_state *state,
      const ghl_m1_neutrino_rates *rates,
      const ghl_m1_comoving *comoving,
      const ghl_m1_neutrino_current *current,
      const double V_cov[3],
      double W,
      ghl_m1_sources *EF_sources,
      double *N_source,
      ghl_m1_neutrino_inelastic_workspace *workspace);

/* Each electron-flavor pair process uses one number emissivity. */
static inline bool ghl_m1_pair_number_rates_agree(const ghl_m1_neutrino_rates rates[2]) {
  const ghl_pair_inverse_material *a = &rates[0].inverse_annihilation;
  const ghl_pair_inverse_material *b = &rates[1].inverse_annihilation;
  if(a->unblocked_number != b->unblocked_number
     || (a->unblocked_number != 0.0
         && (a->mu_e != b->mu_e || a->temperature != b->temperature
             || a->degenerate_fraction != b->degenerate_fraction))) {
    return false;
  }
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    if(rates[ghl_m1_neutrino_nue].eta_N_pair[process]
       != rates[ghl_m1_neutrino_anue].eta_N_pair[process]) {
      return false;
    }
  }
  return true;
}

/* Validate the species-indexed rate array used by the collision RHS and
 * its radiation Jacobian. Both must reject the same frozen coefficients. */
ghl_error_codes_t ghl_m1_neutrino_validate_collision_rates(
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count]);

/* An inactive electron-positron channel requires no spectral moments. */
static inline ghl_error_codes_t
ghl_m1_check_pair_annihilation(const ghl_m1_neutrino_rates rates[2], bool *active) {
  const int ann = ghl_m1_neutrino_pair_process_pair;
  *active = rates[0].inverse_annihilation.unblocked_number != 0.0
            || rates[0].eta_N_pair[ann] != 0.0 || rates[1].eta_N_pair[ann] != 0.0
            || rates[0].eta_E_pair[ann] != 0.0 || rates[1].eta_E_pair[ann] != 0.0;
  if(*active
     && (!isfinite(rates[0].annihilation_number_unblocking_excess)
         || rates[0].annihilation_number_unblocking_excess < 0.0
         || !isfinite(rates[0].annihilation_number_blocking_scale)
         || rates[0].annihilation_number_blocking_scale < 0.0
         || ghl_pair_number_blocking_scale_missing(
               rates[0].eta_N_pair[ann], rates[0].annihilation_number_unblocking_excess,
               rates[0].annihilation_number_blocking_scale))) {
    return ghl_error_m1_invalid_state;
  }
  return ghl_success;
}

typedef struct {
  double normal;
  double inverse_emissivity;
  bool separate_inverse;
  /* A zero normal value delegates to the extended-range representation. */
  ghl_scaled_positive scaled;
} ghl_m1_pair_weight;

static inline ghl_scaled_positive
ghl_m1_pair_weight_scaled(const ghl_m1_pair_weight *weight) {
  return weight->normal == 0.0 ? weight->scaled
                               : ghl_scaled_positive_from_double(weight->normal);
}

static inline ghl_pair_inverse_bound ghl_m1_pair_number_bound(
      const ghl_m1_neutrino_parameters nu[2],
      const ghl_m1_neutrino_current current[2],
      const ghl_m1_neutrino_rates rates[2],
      double hard) {
  const double n[2] = { current[0].n_com, current[1].n_com };
  const double J[2] = { current[0].J, current[1].J };
  const double peak[2] = { nu[0].pair_max_occupation, nu[1].pair_max_occupation };
  return ghl_pair_inverse_number_bound(
        rates[0].annihilation_number_blocking_scale, n, J, peak,
        rates[0].annihilation_number_unblocking_excess, hard);
}

static inline void ghl_m1_pair_unblock_number(
      const ghl_m1_neutrino_parameters nu[2],
      const ghl_m1_neutrino_current current[2],
      const ghl_m1_neutrino_rates rates[2],
      ghl_m1_pair_weight *weight) {
  if(weight->separate_inverse
     || rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_pair] == 0.0
     || rates[0].annihilation_number_unblocking_excess == 0.0) {
    return;
  }
  const double hard = weight->normal != 0.0
                            ? ghl_pair_hard_fraction(1.0, weight->normal)
                            : ghl_pair_scaled_hard_fraction(weight->scaled);
  const double factor = ghl_m1_pair_number_bound(nu, current, rates, hard).factor;
  if(factor == 1.0) {
    return;
  }
  const double corrected = weight->normal * factor;
  if(isnormal(corrected)) {
    weight->normal = corrected;
  }
  else {
    weight->scaled = ghl_scaled_positive_multiply(
          ghl_m1_pair_weight_scaled(weight), ghl_scaled_positive_from_double(factor));
    weight->normal = 0.0;
  }
}

ghl_error_codes_t ghl_m1_pair_annihilation_dilation(
      const ghl_m1_neutrino_parameters nu_params[2],
      const ghl_m1_neutrino_current current[2],
      const ghl_m1_neutrino_rates rates[2],
      ghl_m1_pair_weight dilation[3],
      double forward[3],
      ghl_pair_inverse_slopes *slopes);

ghl_error_codes_t ghl_m1_pair_energy_extinction_with_dilation(
      const ghl_m1_neutrino_rates *rates,
      double partner_n_com,
      double partner_n_eq,
      const ghl_m1_pair_weight *dilation,
      double *kappa_a_E);

/* Immutable inputs shared by all Newton residual and Jacobian evaluations in
 * one neutrino solve. The solve entry point validates this context before it
 * is handed to the private callbacks. */
typedef struct {
  const ghl_m1_parameters *restrict m1_params;
  const ghl_metric_quantities *restrict metric;
  const ghl_primitive_quantities *restrict prims_frozen;
  const ghl_m1_neutrino_rates *restrict rates;
  bool use_analytic_jacobian;
  const ghl_scaled_positive *pair_emission;
} ghl_m1_neutrino_implicit_context;

/* Diagnostic helpers that expose internal stages of the neutrino implicit
 * solve to its focused tests without installing them as public API. */
ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in,
      const double dt,
      const double U[4],
      double residual[4]);

ghl_error_codes_t ghl_m1_neutrino_compute_implicit_jacobian(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in,
      const double dt,
      const double U[4],
      const double residual_0[4],
      double jacobian[4][4]);

ghl_error_codes_t ghl_m1_neutrino_build_trial_state(
      const ghl_metric_quantities *restrict metric,
      const double U[4],
      ghl_m1_rad_state *restrict rad_state);

ghl_error_codes_t ghl_m1_neutrino_check_trial_admissibility(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state);

/* Build the number current from moments and velocity quantities that have
 * already been evaluated for the same radiation state. */
ghl_error_codes_t ghl_m1_neutrino_build_current_from_moments(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_comoving *restrict comoving,
      const double V_con[3],
      const double W,
      ghl_m1_neutrino_current *restrict current);

/* Radiation-private transactional exchange assembly. */
ghl_error_codes_t ghl_m1_neutrino_assemble_exchange(
      const ghl_m1_neutrino_state *restrict state_in,
      const ghl_m1_neutrino_state *restrict state_out,
      const ghl_m1_neutrino_rates *restrict rates,
      double dL_rad_cc,
      double sqrt_detgamma,
      double baryon_density_conserved,
      ghl_m1_neutrino_exchange *restrict exchange);

ghl_error_codes_t ghl_m1_neutrino_derive_current(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      ghl_m1_neutrino_current *restrict current);

/* Apply the shared endpoint-number policy used by source shortcuts and the
 * implicit fallback. A negative threshold preserves endpoint-Gamma
 * backward-Euler behavior; a nonnegative threshold selects the equilibrium
 * mean-energy projection when dt_alpha*kappa_a_N reaches it. The rate bundle
 * and endpoint current are expected to have crossed their owning validation
 * boundaries. */
ghl_error_codes_t ghl_m1_neutrino_update_endpoint_number_with_policy(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double dt_alpha,
      const double thermalized_number_threshold,
      const ghl_m1_neutrino_state *restrict state_base,
      const ghl_m1_neutrino_current *restrict endpoint_current,
      double *restrict N_out,
      bool *restrict number_projected);

/* A nonnegative product/ratio represented with a double mantissa and a
 * separate exponent. The mantissa is normalized to [0.5, 1), except for zero.
 * Backward-Euler endpoints and pair effective opacities can be finite even
 * when their intermediate products are not; the source-update regressions
 * exercise those public callers. The same representation compares stiffness
 * thresholds without materializing their products. This extends intermediate
 * range, not significand precision; final endpoint checks still apply. */
typedef ghl_scaled_positive ghl_m1_scaled_positive;

/* Internal conversion after finite/nonnegative validation; output is nonnull. */
static inline void ghl_m1_scaled_positive_from_validated_double(
      const double value,
      ghl_m1_scaled_positive *restrict scaled) {
  *scaled = ghl_scaled_positive_from_double(value);
}

bool ghl_m1_scaled_positive_from_double(
      const double value,
      ghl_m1_scaled_positive *restrict scaled);

/* Ordinary backward-Euler charged-current exchange is the signed number
 * change. Its validated caller has finite nonnegative endpoint numbers and a
 * lepton weight in {-1, 0, +1}, so this operation cannot overflow. The checked
 * helper and the validated thin-solve path share this exact arithmetic. */
static inline double ghl_m1_neutrino_backward_euler_lepton_delta_validated(
      const double lepton_weight,
      const double number_initial,
      const double number_endpoint) {
  return lepton_weight == 0.0 ? 0.0 : lepton_weight * (number_endpoint - number_initial);
}

/* Return the actual representable finite-difference displacement. */
ghl_error_codes_t ghl_m1_neutrino_finite_difference_delta(
      const double U,
      const double U_perturbed,
      double *restrict used_delta);

static inline bool ghl_m1_scaled_positive_multiply(
      const ghl_m1_scaled_positive *restrict left,
      const ghl_m1_scaled_positive *restrict right,
      ghl_m1_scaled_positive *restrict product) {
  if(left == NULL || right == NULL || product == NULL) {
    return false;
  }
  *product = ghl_scaled_positive_multiply(*left, *right);
  return true;
}

static inline bool ghl_m1_scaled_positive_add(
      const ghl_m1_scaled_positive *restrict left,
      const ghl_m1_scaled_positive *restrict right,
      ghl_m1_scaled_positive *restrict sum) {
  if(left == NULL || right == NULL || sum == NULL) {
    return false;
  }
  *sum = ghl_scaled_positive_add(*left, *right);
  return true;
}

static inline bool ghl_m1_scaled_positive_divide(
      const ghl_m1_scaled_positive *restrict numerator,
      const ghl_m1_scaled_positive *restrict denominator,
      double *restrict quotient) {
  if(numerator == NULL || denominator == NULL || quotient == NULL
     || denominator->mantissa == 0.0) {
    return false;
  }
  if(numerator->mantissa == 0.0) {
    *quotient = 0.0;
    return true;
  }
  *quotient = scalbn(
        numerator->mantissa / denominator->mantissa,
        numerator->exponent - denominator->exponent);
  /* Normalized scaled-positive operands cannot produce a negative quotient. */
  return isfinite(*quotient);
}

static inline int ghl_m1_scaled_positive_compare(
      const ghl_m1_scaled_positive *restrict left,
      const ghl_m1_scaled_positive *restrict right) {
  if(left->mantissa == 0.0) {
    return right->mantissa == 0.0 ? 0 : -1;
  }
  if(right->mantissa == 0.0) {
    return 1;
  }
  if(left->exponent != right->exponent) {
    return left->exponent < right->exponent ? -1 : 1;
  }
  return left->mantissa < right->mantissa ? -1
                                          : (left->mantissa > right->mantissa ? 1 : 0);
}

static inline bool ghl_m1_scaled_positive_product(
      const double *restrict values,
      const int value_count,
      ghl_m1_scaled_positive *restrict product) {
  if(values == NULL || value_count <= 0 || product == NULL) {
    return false;
  }
  ghl_m1_scaled_positive_from_validated_double(1.0, product);
  for(int i = 0; i < value_count; ++i) {
    ghl_m1_scaled_positive factor;
    ghl_m1_scaled_positive next_product;
    if(!ghl_m1_scaled_positive_from_double(values[i], &factor)) {
      return false;
    }
    ghl_m1_scaled_positive_multiply(product, &factor, &next_product);
    *product = next_product;
  }
  return true;
}

static inline bool ghl_m1_scaled_positive_sqrt(
      const ghl_m1_scaled_positive *restrict value,
      ghl_m1_scaled_positive *restrict root) {
  if(value == NULL || root == NULL) {
    return false;
  }
  if(value->mantissa == 0.0) {
    *root = (ghl_m1_scaled_positive){ .mantissa = 0.0, .exponent = 0 };
    return true;
  }

  double mantissa = value->mantissa;
  int exponent = value->exponent;
  if(exponent % 2 != 0) {
    mantissa *= 2.0;
    --exponent;
  }
  int normalization = 0;
  root->mantissa = frexp(sqrt(mantissa), &normalization);
  root->exponent = exponent / 2 + normalization;
  return true;
}

/* Evaluate (product of numerator_values) / (product of denominator_values)
 * without materializing an intermediate that overflows or underflows.  Returns
 * false when the true quotient is itself not representable as a finite
 * nonnegative binary64, so a genuinely nonrepresentable result stays an error.
 * Callers retain their direct expression for the normal range and fall back
 * here only when it is not representable, so ordinary results keep their
 * established evaluation order exactly. */
static inline bool ghl_m1_neutrino_scaled_ratio_of_products(
      const double *restrict numerator_values,
      const int numerator_count,
      const double *restrict denominator_values,
      const int denominator_count,
      double *restrict quotient) {
  ghl_m1_scaled_positive numerator;
  ghl_m1_scaled_positive denominator;
  if(quotient == NULL
     || !ghl_m1_scaled_positive_product(numerator_values, numerator_count, &numerator)
     || !ghl_m1_scaled_positive_product(
           denominator_values, denominator_count, &denominator)) {
    return false;
  }
  double candidate = 0.0;
  if(!ghl_m1_scaled_positive_divide(&numerator, &denominator, &candidate)) {
    return false;
  }
  /* A nonzero positive quotient that rounds to zero is below binary64's
   * representable range, not a valid zero result. */
  if(candidate == 0.0 && numerator.mantissa != 0.0) {
    return false;
  }
  *quotient = candidate;
  return true;
}

/* Evaluate kappa*N/Gamma_N. Preserve the legacy left-to-right expression whenever its
 * intermediates are representable. For product overflow, try dividing first;
 * the scaled product-ratio path handles remaining range failures. The factors
 * are nonnegative and Gamma_N is positive at the caller's validation boundary. */
static inline bool ghl_m1_neutrino_absorption_number(
      const double kappa,
      const double number,
      const double Gamma_N,
      double *restrict absorption) {
  if(absorption == NULL || !isfinite(kappa) || kappa < 0.0 || !isfinite(number)
     || number < 0.0 || !isfinite(Gamma_N) || Gamma_N <= 0.0) {
    return false;
  }
  if(kappa == 0.0 || number == 0.0) {
    *absorption = (kappa * number) / Gamma_N;
    return true;
  }
  const double product = kappa * number;
  const double direct = product / Gamma_N;
  if(isfinite(product) && isfinite(direct) && product != 0.0 && direct != 0.0) {
    *absorption = direct;
    return true;
  }
  /* When kappa*number overflows, divide first if the reordered result is
   * representable. In particular, number == Gamma_N then gives kappa exactly. */
  if(!isfinite(product)) {
    const double number_over_gamma = number / Gamma_N;
    /* Product overflow implies kappa*number > DBL_MAX. With finite
     * positive kappa and Gamma_N, neither reordered value can underflow. */
    if(isfinite(number_over_gamma)) {
      const double reordered = kappa * number_over_gamma;
      if(isfinite(reordered)) {
        *absorption = reordered;
        return true;
      }
    }
  }
  const double numerator_values[2] = { kappa, number };
  const double denominator_values[1] = { Gamma_N };
  ghl_m1_scaled_positive numerator;
  ghl_m1_scaled_positive denominator;
  double candidate = 0.0;
  ghl_m1_scaled_positive_product(numerator_values, 2, &numerator);
  ghl_m1_scaled_positive_product(denominator_values, 1, &denominator);
  if(!ghl_m1_scaled_positive_divide(&numerator, &denominator, &candidate)) {
    return false;
  }
  /* Preserve the legacy IEEE result when a positive absorption rounds to
   * zero. The source equations historically accepted that underflow result. */
  *absorption = candidate;
  return true;
}

/* Signed flux divided by 1 + dtau*opacity, including overflowing products. */
void ghl_m1_neutrino_compute_be_damping(
      double initial, double dtau, double opacity, double *restrict damped);

/* Compare two nonnegative finite products without forming a range-limited
 * intermediate. This is shared by source-policy selection and endpoint-number
 * policy selection; inclusive controls whether equality selects the policy. */
bool ghl_m1_neutrino_scaled_product_meets_threshold(
      const double *restrict left_values,
      int left_count,
      const double *restrict right_values,
      int right_count,
      bool inclusive);

/* Signed charged-current radiation lepton-number increment for validated
 * single-species rates. Ordinary backward Euler uses the un-repaired number
 * change; the optional thermalized projection uses dt_alpha times the
 * charged-current source at its physical endpoint. number_projected is the
 * decision returned by update_endpoint_number_with_policy. Endpoint Gamma_N
 * must be the normalization that selected physical_number_endpoint. */
ghl_error_codes_t ghl_m1_neutrino_charged_current_lepton_delta(
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_alpha,
      const double number_initial,
      const bool number_projected,
      const double physical_number_endpoint,
      const double physical_number_gamma,
      double *restrict dL_rad_cc);

/* Private final-endpoint validation shared by all local source routes. */
ghl_error_codes_t ghl_m1_neutrino_check_EN_bounds(
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_current *restrict current);

/* Derive the current and retain its checked closure for an exact-state
 * predictor. Both outputs are published only on success. */
ghl_error_codes_t ghl_m1_neutrino_derive_current_with_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      ghl_m1_neutrino_current *restrict current,
      ghl_m1_closure *restrict closure);

/* Closure-supplied localization layer. Production callers use
 * ghl_m1_neutrino_derive_current, which first evaluates the configured
 * primitive-aware closure. Direct verifiers may use this boundary to compare
 * the downstream current algebra from one independently generated tensor. */
ghl_error_codes_t ghl_m1_neutrino_derive_current_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_neutrino_current *restrict current);

ghl_error_codes_t ghl_m1_neutrino_physical_number_flux_from_current(
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_neutrino_current *restrict current,
      const ghl_m1_direction_t direction,
      double *restrict physical_number_flux);

/* Solver-observability variant. This private entry point only reports whether
 * the selected closure used a finite nonordinary fallback candidate. */
ghl_error_codes_t ghl_m1_neutrino_compute_EF_interaction_sources_diagnostics(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_neutrino_rates *restrict rates,
      bool *restrict closure_fallback_observed,
      ghl_m1_sources *restrict EF_sources);

/* Internal solve path. The metric and immutable M1 configuration are checked
 * once by the solve entry point; this variant retains trial-state and closure
 * output checks without repeating that boundary validation. */
ghl_error_codes_t ghl_m1_neutrino_compute_EF_interaction_sources_with_closure_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_neutrino_rates *restrict rates,
      bool *restrict closure_fallback_observed,
      ghl_m1_sources *restrict EF_sources,
      ghl_m1_closure *restrict closure_out,
      const ghl_scaled_positive *pair_emission);

ghl_error_codes_t ghl_m1_neutrino_compute_EF_interaction_sources_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_neutrino_rates *restrict rates,
      bool *restrict closure_fallback_observed,
      ghl_m1_sources *restrict EF_sources);

/* Frozen-rate trial for the coupled spectral solver. */
ghl_error_codes_t ghl_m1_neutrino_frozen_spectral_predictor(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      double dt,
      const ghl_m1_neutrino_state *restrict initial,
      ghl_m1_neutrino_state *restrict guess);

/* Private production entry point for the branched source dispatcher. The
 * installed public solver remains the compatibility wrapper below in the
 * implementation and passes a negative threshold, preserving ordinary
 * backward-Euler number integration. */
ghl_error_codes_t ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const double thermalized_number_threshold,
      const ghl_m1_neutrino_state *restrict state_in,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_implicit_solve_diagnostics *restrict solve_diagnostics,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics);

/**
 * Compute the same residual using an explicit densitized substep base U_base.
 *
 * This is used by the fallback substepping driver so substep k solves
 * U_{k+1} - U_k - dt_sub*S(U_{k+1}) = 0 instead of repeatedly subtracting
 * the original full-step input state. The public-like wrapper above passes
 * U_base derived from state_in for single-step tests.
 */
ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_with_base(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double U_base[4],
      const double U[4],
      double residual[4]);

ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_with_base_diagnostics(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double U_base[4],
      const double U[4],
      bool *restrict closure_fallback_observed,
      double residual[4]);

/* Private callback core. The context's metric/configuration/rates have
 * already crossed their public validation boundary. */
ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_validated(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U_base[4],
      const double U[4],
      bool *restrict closure_fallback_observed,
      double residual[4]);

/* Same computation, additionally publishing the trial closure that the source
 * evaluation already solved, so a Jacobian for this exact trial state can
 * reuse it instead of solving the identical closure again. closure_out is
 * written only on success and remains untouched otherwise. */
ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_validated_with_closure(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U_base[4],
      const double U[4],
      bool *restrict closure_fallback_observed,
      ghl_m1_closure *restrict closure_out,
      double residual[4]);

/**
 * Finite-difference Jacobian for the explicit-base residual variant.
 */
ghl_error_codes_t ghl_m1_neutrino_compute_implicit_jacobian_with_base(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double U_base[4],
      const double U[4],
      const double residual_0[4],
      double jacobian[4][4]);

ghl_error_codes_t ghl_m1_neutrino_compute_implicit_jacobian_validated(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U_base[4],
      const double U[4],
      const double residual_0[4],
      double jacobian[4][4]);

/**
 * Analytic Jacobian of the E/F_i residual at a trial state, assembled from
 * the regular-branch Minerbo pressure derivatives via the implicit-function
 * theorem: jacobian = Id - lapse*dt*dS with the sqrt_detgamma factor
 * cancelling exactly. No perturbed residual evaluations are needed.
 * Returns false without touching jacobian when the regular-branch derivative
 * is unavailable or unrepresentable (non-regular closure branch, nonfinite
 * assembly); callers then use the finite-difference entry points above.
 */
bool ghl_m1_neutrino_compute_implicit_jacobian_analytic(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U[4],
      double jacobian[4][4]);

/* Variant reusing the closure already solved for this exact trial state
 * (for example the one published by the residual evaluation immediately
 * above in the Newton driver): pass the solved struct as closure_in, or NULL
 * to solve it internally. The bit-identical closure is reused, not rechecked;
 * callers must not pass a closure from any other state or branch. */
bool ghl_m1_neutrino_compute_implicit_jacobian_analytic_with_closure(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U[4],
      const ghl_m1_closure *restrict closure_in,
      double jacobian[4][4]);

/* Construct the optional isotropic initial guess for one validated E/F
 * substep. Predictor failures fall back to U_in and do not replace Newton's
 * own acceptance or failure decision. */
ghl_error_codes_t ghl_m1_neutrino_build_EF_initial_guess(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      double dt_sub,
      const double U_in[4],
      double U_initial[4],
      bool *restrict closure_fallback_observed);

/* Run one validated E/F Newton substep. Pair-source code supplies an
 * internally constructed effective rate bundle after validating the original
 * provider rates; this bridge deliberately does not repeat public rate
 * validation. */
ghl_error_codes_t ghl_m1_neutrino_attempt_EF_newton_step(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_sub,
      const double U_in[4],
      double U_out[4],
      ghl_m1_newton_diagnostics *restrict diagnostics,
      bool *restrict closure_fallback_observed);

ghl_error_codes_t ghl_m1_neutrino_attempt_EF_newton_step_with_predictor(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_sub,
      const double U_in[4],
      const double *U_predictor,
      const ghl_scaled_positive *pair_emission,
      double U_out[4],
      ghl_m1_newton_diagnostics *restrict diagnostics,
      bool *restrict closure_fallback_observed);

/* Populate endpoint mean-energy observability fields after a paired solve. */
void ghl_m1_neutrino_populate_mean_energy_diagnostics(
      const ghl_m1_neutrino_state *restrict state_out,
      const ghl_m1_neutrino_current *restrict current,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics);

/* Private injectable boundary around the production retry schedule. */
typedef ghl_error_codes_t (*ghl_m1_neutrino_step_callback)(
      const void *context,
      double dt_sub,
      const double U_in[4],
      double U_out[4],
      ghl_m1_newton_diagnostics *diagnostics,
      bool *closure_fallback_observed);

typedef struct {
  double U_final[4];
  int successful_substeps;
  int last_schedule_substeps;
  int total_iterations;
  int total_backtracks;
  double residual_max_norm;
  double residual_scaled_norm;
  unsigned int solution_path_flags;
} ghl_m1_neutrino_schedule_result;

ghl_error_codes_t ghl_m1_neutrino_run_step_schedules(
      double dt,
      const double U_in[4],
      ghl_m1_neutrino_step_callback step_callback,
      const void *step_context,
      ghl_m1_neutrino_schedule_result *result);

ghl_error_codes_t ghl_m1_neutrino_prepare_species_sources(
      const ghl_m1_parameters *params,
      const ghl_m1_neutrino_parameters *nu,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_state *state,
      const ghl_m1_neutrino_rates *rates,
      bool pair_current,
      ghl_m1_collision_geometry *geometry,
      ghl_m1_collision_species_prepared *species,
      ghl_m1_neutrino_current *current,
      ghl_m1_sources *EF,
      double *N);

#endif // GHL_M1_NEUTRINO_IMPLICIT_H_
