#include "ghl_pair_forward_blocking.h"
#include "../ghl_m1_utils.h"
#include "ghl_m1.h"
#include "ghl_radiation.h"
#include "ghl_m1_neutrino_implicit.h"
#include "ghl_m1_neutrino_pair_extinction.h"
#include "ghl_pair_inverse_width.h"

#include <math.h>

/*
 * Coupled grey electron-neutrino pair source.
 *
 * The number reaction is solved analytically as one scalar backward-Euler
 * extent shared by nu_e and anti-nu_e. Optional mean-energy correction
 * factors are frozen per substep. E/F is then solved for both species
 * with the same substep schedule as the ordinary implicit source route.  The
 * effective E/F rates are internal: the public rate validator is
 * intentionally applied only to the provider bundle, before this spectral
 * projection is constructed.
 */

enum { ghl_m1_pair_species_count = 2 };

static void ghl_m1_pair_zero_source_diagnostics(
      ghl_m1_neutrino_source_diagnostics *restrict diagnostics) {
  *diagnostics = (ghl_m1_neutrino_source_diagnostics){ 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(&diagnostics->implicit);
}

static bool ghl_m1_pair_rates_are_active(
      const ghl_m1_neutrino_rates rates[ghl_m1_pair_species_count]) {
  if(rates[0].inverse_annihilation.unblocked_number != 0.0) {
    return true;
  }
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
      if(rates[species].eta_N_pair[process] != 0.0
         || rates[species].eta_E_pair[process] != 0.0) {
        return true;
      }
    }
  }
  return false;
}

ghl_error_codes_t ghl_m1_pair_annihilation_dilation(
      const ghl_m1_neutrino_parameters nu_params[2],
      const ghl_m1_neutrino_current current[2],
      const ghl_m1_neutrino_rates rates[2],
      ghl_m1_pair_weight dilation[3],
      double forward[3],
      ghl_pair_inverse_slopes *slopes) {
  for(int m = 0; m < 3; ++m) {
    dilation[m] = (ghl_m1_pair_weight){ .normal = 1.0 };
  }
  if(forward != NULL) {
    forward[0] = forward[1] = forward[2] = 1.0;
  }
  bool annihilation_active;
  const ghl_error_codes_t error
        = ghl_m1_check_pair_annihilation(rates, &annihilation_active);
  if(error != ghl_success || !annihilation_active) {
    return error;
  }

  double numerator[4], denominator[4];
  int n = 0;
  for(int s = 0; s < 2; ++s) {
    if(!(isfinite(rates[s].J_eq) && rates[s].J_eq > 0.0 && isfinite(rates[s].n_eq)
         && rates[s].n_eq > 0.0)
       || !(nu_params[s].pair_max_occupation >= 0.0
            && nu_params[s].pair_max_occupation <= 1.0)
       || (current[s].n_com > 0.0 && !(current[s].J > 0.0))) {
      return ghl_error_m1_invalid_state;
    }
    /* The exact self-vacuum extinction limit uses the equilibrium mean. */
    if(current[s].n_com == 0.0) {
      continue;
    }
    numerator[n] = current[s].J;
    denominator[n++] = rates[s].J_eq;
    numerator[n] = rates[s].n_eq;
    denominator[n++] = current[s].n_com;
  }
  double product = 1.0;
  bool normal_product = true;
  for(int i = 0; i < n; ++i) {
    const double ratio = numerator[i] / denominator[i];
    product *= ratio;
    if(!isnormal(ratio) || !isnormal(product)) {
      normal_product = false;
      break;
    }
  }
  const double width[2]
        = { nu_params[0].pair_spectral_width, nu_params[1].pair_spectral_width };
  const bool direct = rates[0].inverse_annihilation.unblocked_number != 0.0;
  if(direct) {
    const double n_com[2] = { current[0].n_com, current[1].n_com };
    const double J[2] = { current[0].J, current[1].J };
    const double n_eq[2] = { rates[0].n_eq, rates[1].n_eq };
    const double J_eq[2] = { rates[0].J_eq, rates[1].J_eq };
    const double peak[2]
          = { nu_params[0].pair_max_occupation, nu_params[1].pair_max_occupation };
    const double lte_width[2] = { rates[0].annihilation_equilibrium_width,
                                  rates[1].annihilation_equilibrium_width };
    const double anchor[3]
          = { rates[0].eta_N_pair[0], rates[0].eta_E_pair[0], rates[1].eta_E_pair[0] };
    double inverse[3];
    if(ghl_pair_inverse_coefficients(
             &rates[0].inverse_annihilation, rates[0].annihilation_number_blocking_scale,
             n_com, J, n_eq, J_eq, peak, width, lte_width, anchor, inverse, slopes)
       != ghl_success) {
      return ghl_error_m1_invalid_state;
    }
    for(int m = 0; m < 3; ++m) {
      dilation[m].inverse_emissivity = inverse[m];
      dilation[m].separate_inverse = true;
    }
  }
  const bool supplied_width = !direct && (width[0] != 0.0 || width[1] != 0.0);
  if(forward != NULL) {
    const ghl_nrpyleakage_pair_vacuum *vacuum = &rates[0].annihilation_vacuum;
    if(vacuum->unblocking[0] != 0.0 || vacuum->unblocking[1] != 0.0
       || vacuum->energy_asymmetry != 0.0) {
      const double u[2]
            = { current[0].n_com / rates[0].n_eq, current[1].n_com / rates[1].n_eq };
      const double bounds[2]
            = { nu_params[0].pair_max_occupation, nu_params[1].pair_max_occupation };
      ghl_pair_forward_ratios(vacuum, u, bounds, forward);
      for(int m = 0; m < 3; ++m) {
        if(!isfinite(forward[m]) || !(forward[m] > 0.0)) {
          return ghl_error_m1_invalid_state;
        }
      }
    }
  }
  if(!supplied_width && normal_product) {
    dilation[0].normal = dilation[1].normal = dilation[2].normal = product;
    return ghl_success;
  }
  if(supplied_width) {
    double equilibrium_sum = 0.0, actual_sum = 0.0;
    for(int s = 0; s < 2; ++s) {
      const double equilibrium_mean = rates[s].J_eq / rates[s].n_eq;
      equilibrium_sum += equilibrium_mean;
      actual_sum += current[s].n_com == 0.0 ? equilibrium_mean
                                            : current[s].J / current[s].n_com;
    }
    for(int s = 0; s < 2; ++s) {
      if(width[s] == 0.0) {
        continue;
      }
      if(!isfinite(width[s]) || width[s] < 1.0) {
        return ghl_error_m1_invalid_state;
      }
      if(current[s].n_com == 0.0) {
        continue;
      }
      const double reference_width = rates[s].annihilation_equilibrium_width;
      if(!isfinite(reference_width) || reference_width < 1.0) {
        return ghl_error_m1_invalid_state;
      }
      const double width_factor = NRPyLeakage_pair_inverse_width_factor(
            width[s], reference_width, rates[s].annihilation_unblocked_energy_ratio,
            equilibrium_sum, actual_sum);
      if(isnormal(width_factor) && isnormal(equilibrium_sum) && isnormal(actual_sum)) {
        dilation[s + 1].normal = width_factor;
      }
      else {
        dilation[s + 1].normal = 0.0;
        const double J[2] = { current[0].J, current[1].J };
        const double n[2] = { current[0].n_com, current[1].n_com };
        const double J_eq[2] = { rates[0].J_eq, rates[1].J_eq };
        const double n_eq[2] = { rates[0].n_eq, rates[1].n_eq };
        dilation[s + 1].scaled = ghl_pair_inverse_width_scaled(
              width[s], reference_width, rates[s].annihilation_unblocked_energy_ratio, J,
              n, J_eq, n_eq);
      }
    }
  }
  ghl_scaled_positive scaled_product = { 0.0, 0 };
  for(int m = 0; m < 3; ++m) {
    const double width_factor = dilation[m].normal;
    const double value = normal_product ? product * width_factor : 0.0;
    if(normal_product && isnormal(value)) {
      dilation[m].normal = value;
      continue;
    }
    if(scaled_product.mantissa == 0.0) {
      scaled_product = ghl_scaled_positive_from_double(1.0);
      for(int i = 0; i < n; ++i) {
        const ghl_scaled_positive ratio = ghl_scaled_positive_ratio(
              ghl_scaled_positive_from_double(numerator[i]),
              ghl_scaled_positive_from_double(denominator[i]));
        scaled_product = ghl_scaled_positive_multiply(scaled_product, ratio);
      }
    }
    dilation[m].scaled = ghl_scaled_positive_multiply(
          scaled_product, ghl_m1_pair_weight_scaled(&dilation[m]));
    dilation[m].normal = 0.0;
  }
  return ghl_success;
}

/* Evaluate the positive quadratic root with scaled coefficients. */
static bool ghl_m1_pair_number_extent_scaled(
      const ghl_scaled_positive H,
      const ghl_scaled_positive D,
      const double h,
      const ghl_m1_scaled_positive *q,
      const double smaller,
      const double difference,
      double *endpoint) {
  const ghl_scaled_positive ratio = ghl_scaled_positive_ratio(D, H);

  ghl_m1_scaled_positive step, emission, start, sum, B, C;
  ghl_m1_scaled_positive_from_validated_double(h, &step);
  ghl_m1_scaled_positive_from_validated_double(smaller, &start);
  ghl_m1_scaled_positive_multiply(&step, q, &emission);
  ghl_m1_scaled_positive_add(&start, &emission, &sum);
  ghl_m1_scaled_positive_multiply(&ratio, &sum, &C);
  ghl_m1_scaled_positive_from_validated_double(difference, &start);
  ghl_m1_scaled_positive_add(&start, &ratio, &B);

  ghl_m1_scaled_positive B_sq, discriminant, root, denominator;
  ghl_m1_scaled_positive four_C = C, two_C = C;
  four_C.exponent += 2;
  two_C.exponent += 1;
  ghl_m1_scaled_positive_multiply(&B, &B, &B_sq);
  ghl_m1_scaled_positive_add(&B_sq, &four_C, &discriminant);
  ghl_m1_scaled_positive_sqrt(&discriminant, &root);
  ghl_m1_scaled_positive_add(&B, &root, &denominator);
  return ghl_m1_scaled_positive_divide(&two_C, &denominator, endpoint)
         && (*endpoint > 0.0 || C.mantissa == 0.0);
}

/* Solve the shared extent equation by evolving the smaller endpoint number.
 * Forming N+d directly loses all digits when a large population undergoes a
 * nearly complete inverse reaction.  With m=min(N_e,N_a), M=max(...),
 * delta=M-m, H=h*q, and D=Gamma_e*Gamma_a*n_eq_e*n_eq_a, the smaller new
 * population y satisfies
 *
 *   y^2 + (delta + D/H)y - D(q/absorption + m/H) = 0.
 *
 * Here H=h*absorption. The emission q and the inverse coefficient agree
 * in the usual grey model and differ with frozen mean-energy weighting.
 *
 * The positive root is evaluated in scaled form and the original difference
 * is restored exactly in the other endpoint. */
static ghl_error_codes_t ghl_m1_pair_number_extent(
      const ghl_m1_neutrino_rates rates[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_current current[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_state state[ghl_m1_pair_species_count],
      const double h,
      const ghl_m1_pair_weight *dilation,
      const double forward,
      double new_number[ghl_m1_pair_species_count]) {
  /* The schedule supplies local output storage and a validated step size;
   * the public pair entry has already checked matching emissivities. */
  const int ann = ghl_m1_neutrino_pair_process_pair;
  const double annihilation = rates[0].eta_N_pair[ann];
  const double inverse
        = dilation->separate_inverse ? dilation->inverse_emissivity : annihilation;
  double q = forward * annihilation;
  for(int process = ghl_m1_neutrino_pair_process_plasmon;
      process < ghl_m1_neutrino_pair_process_count; ++process) {
    q += rates[0].eta_N_pair[process];
  }
  if(!isfinite(q) && annihilation == 0.0) {
    return ghl_error_m1_microphysics_failure;
  }
  if(h == 0.0
     || (q == 0.0 && (inverse == 0.0 || state[0].N == 0.0 || state[1].N == 0.0))) {
    new_number[0] = state[0].N;
    new_number[1] = state[1].N;
    return ghl_success;
  }

  const double gamma_e = current[0].Gamma_N;
  const double gamma_a = current[1].Gamma_N;
  const double n_eq_e = rates[0].n_eq;
  const double n_eq_a = rates[1].n_eq;
  const double N_e = state[0].N;
  const double N_a = state[1].N;
  /* Successful current derivation guarantees finite positive Gamma_N and
   * finite nonnegative N. Validated active pair emissivities
   * guarantee finite positive equilibrium numbers for both species. */

  const bool equal_weights = dilation->normal == forward && inverse == annihilation;
  const double absorption
        = equal_weights
                ? q
                : dilation->normal * inverse
                        + rates[0].eta_N_pair[ghl_m1_neutrino_pair_process_plasmon]
                        + rates[0]
                                .eta_N_pair[ghl_m1_neutrino_pair_process_bremsstrahlung];
  const double H = h * absorption;
  const double D = gamma_e * gamma_a * n_eq_e * n_eq_a;
  const double smaller = N_e < N_a ? N_e : N_a;
  const double difference = fabs(N_e - N_a);
  /* Keep the ordinary-grey coefficient range policy. Weighted annihilation
   * can combine an out-of-range dilation with compensating factors. */
  const bool scalar_coefficients = isfinite(H) && H > 0.0 && isfinite(D) && D > 0.0;
  if(!scalar_coefficients && inverse == 0.0) {
    return ghl_error_m1_implicit_admissibility;
  }

  double y = 0.0;
  if(dilation->normal != 0.0 && scalar_coefficients && q > 0.0
     && (annihilation == 0.0
         || (isnormal(q) && isnormal(absorption) && isnormal(H) && isnormal(D)))) {
    const double ratio = D / H;
    const double C = D * ((equal_weights ? 1.0 : q / absorption) + smaller / H);
    const double B = difference + ratio;
    if(ratio > 0.0 && isfinite(B) && isfinite(C) && C > 0.0
       && (annihilation == 0.0 || isnormal(C))) {
      const double scale = fmax(B, sqrt(C));
      const double b_scaled = B / scale;
      const double c_over_scale = C / scale;
      const double discriminant = b_scaled * b_scaled + 4.0 * c_over_scale / scale;
      y = 2.0 * c_over_scale / (b_scaled + sqrt(discriminant));
    }
  }
  if(!isfinite(y) || y <= 0.0) {
    const ghl_scaled_positive ann_rate = ghl_scaled_positive_from_double(annihilation);
    ghl_scaled_positive scaled_q = ghl_scaled_positive_multiply(
          ann_rate, ghl_scaled_positive_from_double(forward));
    ghl_scaled_positive scaled_H = ghl_scaled_positive_multiply(
          ghl_scaled_positive_from_double(inverse), ghl_m1_pair_weight_scaled(dilation));
    for(int process = ghl_m1_neutrino_pair_process_plasmon;
        process < ghl_m1_neutrino_pair_process_count; ++process) {
      const ghl_scaled_positive term
            = ghl_scaled_positive_from_double(rates[0].eta_N_pair[process]);
      scaled_q = ghl_scaled_positive_add(scaled_q, term);
      scaled_H = ghl_scaled_positive_add(scaled_H, term);
    }
    scaled_H
          = ghl_scaled_positive_multiply(scaled_H, ghl_scaled_positive_from_double(h));
    const double factors[] = { gamma_e, gamma_a, n_eq_e, n_eq_a };
    ghl_scaled_positive scaled_D;
    if(scaled_H.mantissa == 0.0 || !ghl_m1_scaled_positive_product(factors, 4, &scaled_D)
       || !ghl_m1_pair_number_extent_scaled(
             scaled_H, scaled_D, h, &scaled_q, smaller, difference, &y)) {
      return ghl_error_m1_implicit_admissibility;
    }
  }
  const double larger = y + difference;
  if(!isfinite(larger)) {
    return ghl_error_m1_implicit_admissibility;
  }
  if(N_e <= N_a) {
    new_number[0] = y;
    new_number[1] = larger;
  }
  else {
    new_number[0] = larger;
    new_number[1] = y;
  }
  return ghl_success;
}

/* Energy extinction of one electron pair process, K_c =
 * eta_E_pair/J_eq * partner_n_com/partner_n_eq. The caller has validated the
 * actual partner number and supplies local output storage. */
static ghl_error_codes_t ghl_m1_pair_process_energy_extinction(
      const double eta_E_pair,
      const double J_eq,
      const double partner_n_com,
      const double partner_n_eq,
      const double weight,
      double *restrict kappa_a_E) {
  if(eta_E_pair == 0.0) {
    /* Inactive channel: contributes zero with no division by the equilibrium
     * targets, including zero targets. */
    *kappa_a_E = 0.0;
    return ghl_success;
  }
  /* Active channel: require finite positive equilibrium targets so no
   * zero/negative denominator can manufacture a negative or NaN opacity. */
  if(!isfinite(J_eq) || J_eq <= 0.0 || !isfinite(partner_n_eq) || partner_n_eq <= 0.0) {
    return ghl_error_m1_invalid_state;
  }
  /* Zero partner occupancy contributes no absorption.  Short-circuit it so
   * an overflowing eta_E_pair / J_eq cannot turn inf * 0 into a NaN and
   * reject the required zero-timestep no-op.  The direct expression is
   * retained for normal-range intermediates so ordinary opacities keep
   * their established evaluation order. */
  if(partner_n_com == 0.0) {
    *kappa_a_E = 0.0;
    return ghl_success;
  }
  const double eta_over_equilibrium = eta_E_pair / J_eq;
  const double partner_weighted = eta_over_equilibrium * partner_n_com;
  const double base = partner_weighted / partner_n_eq;
  const double direct = base * weight;
  if(isfinite(direct) && direct != 0.0
     && !ghl_m1_pair_extinction_intermediate_lost(eta_over_equilibrium)
     && !ghl_m1_pair_extinction_intermediate_lost(partner_weighted)
     && (weight == 1.0 || base >= DBL_MIN)) {
    *kappa_a_E = direct;
    return ghl_success;
  }
  const double numerator[3] = { eta_E_pair, partner_n_com, weight };
  const double denominator[2] = { J_eq, partner_n_eq };
  /* Recover a representable quotient after intermediate range loss.
   * The scaled evaluator retains the existing failure for an
   * unrepresentable result. */
  if(!ghl_m1_neutrino_scaled_ratio_of_products(
           numerator, weight == 1.0 ? 2 : 3, denominator, 2, kappa_a_E)) {
    return ghl_error_m1_invalid_state;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_pair_energy_extinction_with_dilation(
      const ghl_m1_neutrino_rates *restrict rates,
      const double partner_n_com,
      const double partner_n_eq,
      const ghl_m1_pair_weight *dilation,
      double *restrict kappa_a_E) {
  if(rates == NULL || kappa_a_E == NULL || !isfinite(partner_n_com)
     || partner_n_com < 0.0) {
    return ghl_error_m1_invalid_state;
  }
  /* Rate validation requires J_eq > 0 whenever a pair emissivity is active. */
  double kappa = 0.0;
  int first = 0;
  const double weight = dilation->normal;
  const double ann = dilation->separate_inverse
                           ? dilation->inverse_emissivity
                           : rates->eta_E_pair[ghl_m1_neutrino_pair_process_pair];
  if(weight == 0.0) {
    first = ghl_m1_neutrino_pair_process_plasmon;
    const double eta_E = ann;
    if(eta_E != 0.0 && partner_n_com != 0.0) {
      if(!(isfinite(rates->J_eq) && rates->J_eq > 0.0 && isfinite(partner_n_eq)
           && partner_n_eq > 0.0)) {
        return ghl_error_m1_invalid_state;
      }
      const double numerator[] = { eta_E, partner_n_com };
      ghl_scaled_positive top;
      if(!ghl_m1_scaled_positive_product(numerator, 2, &top)) {
        return ghl_error_m1_invalid_state;
      }
      ghl_scaled_positive energy, number;
      ghl_m1_scaled_positive_from_validated_double(rates->J_eq, &energy);
      ghl_m1_scaled_positive_from_validated_double(partner_n_eq, &number);
      const ghl_scaled_positive bottom = ghl_scaled_positive_multiply(energy, number);
      const ghl_scaled_positive weighted_top
            = ghl_scaled_positive_multiply(top, dilation->scaled);
      if(!ghl_m1_scaled_positive_divide(&weighted_top, &bottom, &kappa)) {
        return ghl_error_m1_invalid_state;
      }
    }
  }
  for(int process = first; process < ghl_m1_neutrino_pair_process_count; ++process) {
    double kappa_c = 0.0;
    const ghl_error_codes_t error = ghl_m1_pair_process_energy_extinction(
          process == ghl_m1_neutrino_pair_process_pair ? ann
                                                       : rates->eta_E_pair[process],
          rates->J_eq, partner_n_com, partner_n_eq,
          process == ghl_m1_neutrino_pair_process_pair ? weight : 1.0, &kappa_c);
    if(error != ghl_success) {
      return error;
    }
    kappa += kappa_c;
  }
  if(!isfinite(kappa)) {
    return ghl_error_m1_invalid_state;
  }
  *kappa_a_E = kappa;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_pair_energy_extinction(
      const ghl_m1_neutrino_rates *restrict rates,
      const double partner_n_com,
      const double partner_n_eq,
      double *restrict kappa_a_E) {
  if(rates && partner_n_com > 0.0
     && (rates->eta_E_pair[ghl_m1_neutrino_pair_process_pair] != 0.0
         || rates->inverse_annihilation.unblocked_number != 0.0)) {
    return ghl_error_m1_invalid_state;
  }
  const ghl_m1_pair_weight ordinary = { .normal = 1.0 };
  return ghl_m1_pair_energy_extinction_with_dilation(
        rates, partner_n_com, partner_n_eq, &ordinary, kappa_a_E);
}

ghl_error_codes_t ghl_m1_pair_make_effective_rates(
      const ghl_m1_neutrino_rates *restrict pair_rates,
      const double partner_n_com,
      const double partner_n_eq,
      const ghl_m1_pair_weight *dilation,
      const double forward,
      ghl_m1_neutrino_rates *restrict effective_rates,
      ghl_scaled_positive *restrict scaled_emission) {
  /* The schedule derives partner_n_com from an accepted finite state and a
   * validated positive Gamma_N; active pair bundles have positive n_eq. */
  double eta_E = forward * pair_rates->eta_E_pair[ghl_m1_neutrino_pair_process_pair];
  /* Rate validation requires J_eq > 0 whenever a pair emissivity is active. */
  for(int process = ghl_m1_neutrino_pair_process_plasmon;
      process < ghl_m1_neutrino_pair_process_count; ++process) {
    eta_E += pair_rates->eta_E_pair[process];
  }
  double kappa_a_E = 0.0;
  const ghl_error_codes_t extinction_error = ghl_m1_pair_energy_extinction_with_dilation(
        pair_rates, partner_n_com, partner_n_eq, dilation, &kappa_a_E);
  if(extinction_error != ghl_success) {
    return extinction_error;
  }
  *scaled_emission = (ghl_scaled_positive){ 0.0, 0 };
  if(!isfinite(eta_E)) {
    *scaled_emission = ghl_scaled_positive_multiply(
          ghl_scaled_positive_from_double(forward),
          ghl_scaled_positive_from_double(
                pair_rates->eta_E_pair[ghl_m1_neutrino_pair_process_pair]));
    for(int process = ghl_m1_neutrino_pair_process_plasmon;
        process < ghl_m1_neutrino_pair_process_count; ++process) {
      *scaled_emission = ghl_scaled_positive_add(
            *scaled_emission,
            ghl_scaled_positive_from_double(pair_rates->eta_E_pair[process]));
    }
    eta_E = 0.0;
  }

  *effective_rates = *pair_rates;
  effective_rates->eta_N = 0.0;
  effective_rates->kappa_a_N = 0.0;
  effective_rates->eta_E = eta_E;
  effective_rates->kappa_a_E = kappa_a_E;
  effective_rates->kappa_s = 0.0;
  effective_rates->kappa_tr = kappa_a_E;
  effective_rates->eta_N_cc = 0.0;
  effective_rates->kappa_a_N_cc = 0.0;
  /* The independent species stage already includes inelastic scattering.
   * This E/F-only packet describes just the pair contribution. */
  effective_rates->inelastic_scattering = false;
  ghl_m1_pair_zero_fields(effective_rates);
  return ghl_success;
}

static void ghl_m1_pair_record_ef_repair(
      const ghl_m1_neutrino_state *restrict before,
      const ghl_m1_neutrino_state *restrict after,
      ghl_m1_neutrino_diagnostics *restrict diagnostics) {
  bool changed = before->E != after->E;
  diagnostics->repair_dE += fabs(after->E - before->E);
  for(int i = 0; i < 3; ++i) {
    changed |= before->F[i] != after->F[i];
    diagnostics->repair_dF[i] += fabs(after->F[i] - before->F[i]);
  }
  if(changed) {
    diagnostics->EF_repairs++;
  }
}

/* For equal energy and momentum extinction, the J terms cancel in the
 * absorption four-force. Holding the start-of-step pressure fixed then
 * gives a triangular backward-Euler predictor. At Eulerian rest it is the
 * exact diagonal solution. The nonlinear solve still evaluates its own P. */
static bool ghl_m1_pair_EF_predictor(
      const ghl_metric_quantities *metric,
      const ghl_m1_neutrino_rates *rates,
      const ghl_scaled_positive *scaled_emission,
      double h,
      const double U[4],
      double W,
      const double V[3],
      const double VD[3],
      const ghl_m1_closure *closure,
      double guess[4]) {
  const double damping = (h * W) * rates->kappa_a_E;
  double emission = (h * W) * rates->eta_E * metric->sqrt_detgamma;
  if(scaled_emission->mantissa != 0.0) {
    /* The schedule has validated the timestep, velocity and volume. */
    const ghl_scaled_positive step = ghl_scaled_positive_from_double(h);
    const ghl_scaled_positive lorentz = ghl_scaled_positive_from_double(W);
    const ghl_scaled_positive volume = ghl_scaled_positive_from_double(metric->sqrt_detgamma);
    const ghl_scaled_positive scale
          = ghl_scaled_positive_multiply(ghl_scaled_positive_multiply(step, lorentz), volume);
    const ghl_scaled_positive product
          = ghl_scaled_positive_multiply(scale, *scaled_emission);
    emission = scalbn(product.mantissa, product.exponent);
  }
  const double denominator = 1.0 + damping;
  if(!isfinite(denominator) || denominator <= 0.0 || !isfinite(emission)) {
    return false;
  }
  double FdotV = 0.0;
  if(closure == NULL) {
    for(int i = 0; i < 3; ++i) {
      guess[i + 1] = U[i + 1] / denominator;
    }
  }
  else {
    double P[3][3];
    ghl_m1_lower_spatial_tensor(metric, closure->P, P);
    for(int i = 0; i < 3; ++i) {
      const double PV = P[i][0] * V[0] + P[i][1] * V[1] + P[i][2] * V[2];
      guess[i + 1] = (U[i + 1] + emission * VD[i] + damping * PV * metric->sqrt_detgamma)
                     / denominator;
      FdotV += guess[i + 1] * V[i];
    }
  }
  guess[0] = (U[0] + emission + damping * FdotV) / denominator;
  return isfinite(guess[0]) && isfinite(guess[1]) && isfinite(guess[2])
         && isfinite(guess[3]);
}

static ghl_error_codes_t ghl_m1_pair_attempt_schedule(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_pair_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates rates[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_state base_state[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_diagnostics base_diagnostics[ghl_m1_pair_species_count],
      const double dt,
      const int num_substeps,
      ghl_m1_neutrino_state output_state[ghl_m1_pair_species_count],
      ghl_m1_neutrino_diagnostics output_diagnostics[ghl_m1_pair_species_count],
      ghl_m1_implicit_solve_diagnostics
            pair_solve_diagnostics[ghl_m1_pair_species_count]) {
  /* Called only after public input validation, with a positive entry from
   * fallback_schedule and local state/diagnostic storage. */

  ghl_m1_neutrino_state current_state[ghl_m1_pair_species_count]
        = { base_state[0], base_state[1] };
  ghl_m1_neutrino_diagnostics current_diagnostics[ghl_m1_pair_species_count]
        = { base_diagnostics[0], base_diagnostics[1] };
  ghl_m1_implicit_solve_diagnostics totals[ghl_m1_pair_species_count];
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    ghl_m1_initialize_implicit_solve_diagnostics(&totals[species]);
  }

  const double dt_sub = dt / (double)num_substeps;
  const double h = metric->lapse * dt_sub;
  /* Both independent updates accepted lapse*dt as finite; dividing dt first
   * keeps every scheduled h finite as well. */

  const bool rest = prims_frozen->vU[0] + metric->betaU[0] == 0.0
                    && prims_frozen->vU[1] + metric->betaU[1] == 0.0
                    && prims_frozen->vU[2] + metric->betaU[2] == 0.0;
  double V[3], VD[3], W = 1.0;
  const bool use_pressure
        = !rest
          && ghl_m1_compute_eulerian_velocity_validated(metric, prims_frozen, V, VD, &W)
                   == ghl_success;

  for(int step = 0; step < num_substeps; ++step) {
    ghl_m1_neutrino_current current[ghl_m1_pair_species_count];
    ghl_m1_closure closure[ghl_m1_pair_species_count];
    for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
      const ghl_error_codes_t error
            = use_pressure ? ghl_m1_neutrino_derive_current_with_closure(
                                   m1_params, &nu_params[species], metric, prims_frozen,
                                   &current_state[species], &current[species],
                                   &closure[species])
                           : ghl_m1_neutrino_derive_current(
                                   m1_params, &nu_params[species], metric, prims_frozen,
                                   &current_state[species], &current[species]);
      if(error != ghl_success) {
        return error;
      }
    }

    ghl_m1_pair_weight dilation[3];
    double forward[3];
    ghl_m1_neutrino_state candidate_state[ghl_m1_pair_species_count]
          = { current_state[0], current_state[1] };
    ghl_error_codes_t error;
    if(h != 0.0) {
      error = ghl_m1_pair_annihilation_dilation(
            nu_params, current, rates, dilation, forward, NULL);
      if(error != ghl_success) {
        return error;
      }
      double new_number[ghl_m1_pair_species_count];
      ghl_m1_pair_unblock_number(nu_params, current, rates, &dilation[0]);
      error = ghl_m1_pair_number_extent(
            rates, current, current_state, h, &dilation[0], forward[0], new_number);
      if(error != ghl_success) {
        return error;
      }
      candidate_state[0].N = new_number[0];
      candidate_state[1].N = new_number[1];
    }
    for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
      if(candidate_state[species].N < nu_params[species].N_floor) {
        return ghl_error_m1_implicit_admissibility;
      }
    }

    for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
      ghl_m1_neutrino_rates effective_rates;
      ghl_scaled_positive scaled_emission = { 0.0, 0 };
      if(h != 0.0) {
        const int partner = 1 - species;
        const double partner_n_com
              = candidate_state[partner].N / current[partner].Gamma_N;
        error = ghl_m1_pair_make_effective_rates(
              &rates[species], partner_n_com, rates[partner].n_eq,
              &dilation[species + 1], forward[species + 1], &effective_rates,
              &scaled_emission);
        if(error != ghl_success) {
          return error;
        }
      }
      else {
        /* The zero-step E/F solve still records its densitization repair. */
        effective_rates = (ghl_m1_neutrino_rates){ 0 };
      }

      const double sqrt_detgamma = metric->sqrt_detgamma;
      const double U_in[4] = { current_state[species].E * sqrt_detgamma,
                               current_state[species].F[0] * sqrt_detgamma,
                               current_state[species].F[1] * sqrt_detgamma,
                               current_state[species].F[2] * sqrt_detgamma };
      double U_out[4];
      ghl_m1_newton_diagnostics newton_diagnostics;
      bool closure_fallback_observed = false;
      double guess[4];
      const double *predictor = NULL;
      if((rest || use_pressure)
         && ghl_m1_pair_EF_predictor(
               metric, &effective_rates, &scaled_emission, h, U_in, W, V, VD,
               use_pressure ? &closure[species] : NULL, guess)) {
        predictor = guess;
      }
      error = ghl_m1_neutrino_attempt_EF_newton_step_with_predictor(
            m1_params, metric, prims_frozen, &effective_rates, dt_sub, U_in, predictor,
            &scaled_emission, U_out, &newton_diagnostics, &closure_fallback_observed);
      if(error != ghl_success) {
        return error;
      }

      totals[species].newton_iterations += newton_diagnostics.iterations;
      totals[species].line_search_backtracks += newton_diagnostics.backtracks;
      totals[species].residual_max_norm = newton_diagnostics.residual_max_norm;
      totals[species].residual_scaled_norm = newton_diagnostics.residual_weighted_merit;
      totals[species].used_fallback_substepping |= num_substeps > 1;
      totals[species].solution_path_flags
            |= num_substeps > 1 ? ghl_m1_solution_path_substepping
                                : ghl_m1_solution_path_primary_convergence;
      if(newton_diagnostics.used_projection) {
        totals[species].solution_path_flags |= ghl_m1_solution_path_projection;
      }
      if(newton_diagnostics.backtracks > 0) {
        totals[species].solution_path_flags
              |= ghl_m1_solution_path_line_search_backtracking;
      }
      if(closure_fallback_observed) {
        totals[species].solution_path_flags |= ghl_m1_solution_path_closure_fallback;
      }

      ghl_m1_neutrino_state repaired_state = candidate_state[species];
      repaired_state.E = U_out[0] / sqrt_detgamma;
      for(int i = 0; i < 3; ++i) {
        repaired_state.F[i] = U_out[i + 1] / sqrt_detgamma;
      }
      /* Newton publishes only finite, admissible U_out values. This division
       * is the same round trip checked on its success path; the energy repair
       * below handles its allowed one-ULP floor rounding. */
      const ghl_m1_neutrino_state before_repair = repaired_state;
      ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(&repaired_state);
      /* Public validation and Newton's accepted-state check establish the
       * same configuration, SPD metric, finite flux, and positive energy
       * required by realizability_repair. Its error exits cannot occur here. */
      (void)ghl_m1_realizability_repair(m1_params, metric, &rad_state);
      repaired_state.E = rad_state.E;
      for(int i = 0; i < 3; ++i) {
        repaired_state.F[i] = rad_state.F[i];
      }
      ghl_m1_pair_record_ef_repair(
            &before_repair, &repaired_state, &current_diagnostics[species]);
      /* A zero step can expose a round-trip repair without changing the
       * already validated source base or publishing a pair exchange. */
      if(h != 0.0) {
        candidate_state[species] = repaired_state;
      }
    }

    current_state[0] = candidate_state[0];
    current_state[1] = candidate_state[1];
  }

  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    output_state[species] = current_state[species];
    output_diagnostics[species] = current_diagnostics[species];
    pair_solve_diagnostics[species] = totals[species];
    pair_solve_diagnostics[species].fallback_substeps = num_substeps;
  }
  return ghl_success;
}

static ghl_error_codes_t ghl_m1_pair_publish_abort(
      const ghl_error_codes_t error,
      const ghl_m1_neutrino_state state_transport[ghl_m1_pair_species_count],
      ghl_m1_neutrino_state state_out[ghl_m1_pair_species_count],
      ghl_m1_neutrino_exchange exchange[ghl_m1_pair_species_count],
      ghl_m1_neutrino_source_diagnostics diagnostics[ghl_m1_pair_species_count],
      ghl_m1_neutrino_diagnostics neutrino_diagnostics[ghl_m1_pair_species_count],
      const bool terminal_no_update) {
  /* All callers are below the public entry's required-pointer checks. */
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    state_out[species] = state_transport[species];
    exchange[species] = (ghl_m1_neutrino_exchange){ 0 };
    ghl_m1_pair_zero_source_diagnostics(&diagnostics[species]);
    diagnostics[species].path = terminal_no_update
                                      ? ghl_m1_neutrino_source_path_terminal_no_update
                                      : ghl_m1_neutrino_source_path_hard_failure;
    diagnostics[species].terminal_no_update = terminal_no_update;
    if(terminal_no_update) {
      neutrino_diagnostics[species].source_terminal_fallbacks++;
    }
    else {
      neutrino_diagnostics[species].source_failures++;
    }
  }
  return error;
}

static ghl_error_codes_t ghl_m1_pair_publish_failure(
      const ghl_error_codes_t error,
      const ghl_m1_neutrino_state state_transport[ghl_m1_pair_species_count],
      ghl_m1_neutrino_state state_out[ghl_m1_pair_species_count],
      ghl_m1_neutrino_exchange exchange[ghl_m1_pair_species_count],
      ghl_m1_neutrino_source_diagnostics diagnostics[ghl_m1_pair_species_count],
      ghl_m1_neutrino_diagnostics neutrino_diagnostics[ghl_m1_pair_species_count]) {
  return ghl_m1_pair_publish_abort(
        error, state_transport, state_out, exchange, diagnostics, neutrino_diagnostics,
        false);
}

static ghl_error_codes_t ghl_m1_pair_publish_terminal(
      const ghl_error_codes_t error,
      const ghl_m1_neutrino_state state_transport[ghl_m1_pair_species_count],
      ghl_m1_neutrino_state state_out[ghl_m1_pair_species_count],
      ghl_m1_neutrino_exchange exchange[ghl_m1_pair_species_count],
      ghl_m1_neutrino_source_diagnostics diagnostics[ghl_m1_pair_species_count],
      ghl_m1_neutrino_diagnostics neutrino_diagnostics[ghl_m1_pair_species_count]) {
  return ghl_m1_pair_publish_abort(
        error, state_transport, state_out, exchange, diagnostics, neutrino_diagnostics,
        true);
}

ghl_error_codes_t ghl_m1_solve_neutrino_pair_source_update(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_pair_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates rates[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_state state_input[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_state state_transport[ghl_m1_pair_species_count],
      const double dt,
      const double n_b_cons,
      ghl_m1_neutrino_state state_out[ghl_m1_pair_species_count],
      ghl_m1_neutrino_exchange exchange[ghl_m1_pair_species_count],
      ghl_m1_neutrino_source_diagnostics diagnostics[ghl_m1_pair_species_count],
      ghl_m1_neutrino_diagnostics neutrino_diagnostics[ghl_m1_pair_species_count]) {
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims_frozen == NULL
     || rates == NULL || state_input == NULL || state_transport == NULL
     || state_out == NULL || exchange == NULL || diagnostics == NULL
     || neutrino_diagnostics == NULL) {
    return ghl_error_m1_null_pointer;
  }

  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    state_out[species] = state_transport[species];
    exchange[species] = (ghl_m1_neutrino_exchange){ 0 };
    ghl_m1_pair_zero_source_diagnostics(&diagnostics[species]);
  }

  if(!isfinite(dt) || dt < 0.0 || !isfinite(n_b_cons) || n_b_cons <= 0.0) {
    return ghl_m1_pair_publish_failure(
          ghl_error_m1_invalid_state, state_transport, state_out, exchange, diagnostics,
          neutrino_diagnostics);
  }
  if(rates[0].species != ghl_m1_neutrino_nue
     || rates[1].species != ghl_m1_neutrino_anue) {
    return ghl_m1_pair_publish_failure(
          ghl_error_m1_microphysics_failure, state_transport, state_out, exchange,
          diagnostics, neutrino_diagnostics);
  }

  ghl_error_codes_t error;
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    error = ghl_m1_validate_neutrino_rates(&rates[species], NULL);
    if(error != ghl_success) {
      return ghl_m1_pair_publish_failure(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
  }
  if(!ghl_m1_pair_number_rates_agree(rates)) {
    return ghl_m1_pair_publish_failure(
          ghl_error_m1_microphysics_failure, state_transport, state_out, exchange,
          diagnostics, neutrino_diagnostics);
  }

  /* Remove pair fields before crossing the established single-species source
   * boundary. This is the independent CC/scattering stage required by the
   * canonical paired contract. */
  ghl_m1_neutrino_rates base_rates[ghl_m1_pair_species_count] = { rates[0], rates[1] };
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    ghl_m1_pair_zero_fields(&base_rates[species]);
  }
  ghl_m1_neutrino_state nonpair_state[ghl_m1_pair_species_count];
  ghl_m1_neutrino_exchange nonpair_exchange[ghl_m1_pair_species_count];
  ghl_m1_neutrino_source_diagnostics stage_source_diagnostics[ghl_m1_pair_species_count];
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    ghl_m1_pair_zero_source_diagnostics(&stage_source_diagnostics[species]);
  }
  ghl_m1_neutrino_diagnostics stage_diagnostics[ghl_m1_pair_species_count]
        = { neutrino_diagnostics[0], neutrino_diagnostics[1] };
  const bool pair_rates_active = ghl_m1_pair_rates_are_active(rates);
  if(pair_rates_active && dt == 0.0) {
    bool annihilation_active;
    error = ghl_m1_check_pair_annihilation(rates, &annihilation_active);
    if(error != ghl_success) {
      return ghl_m1_pair_publish_failure(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
  }
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    ghl_m1_neutrino_parameters independent_params = nu_params[species];
    /* With an active pair stage this endpoint is intermediate. Keep the
     * caller's bounds for the final pair endpoint check below. */
    if(pair_rates_active) {
      independent_params.enforce_mean_energy_bounds = 0;
    }
    error = ghl_m1_solve_neutrino_source_update(
          NULL, m1_params, &independent_params, metric, prims_frozen,
          &base_rates[species], &state_input[species], &state_transport[species], dt,
          n_b_cons, &nonpair_state[species], &nonpair_exchange[species],
          &stage_source_diagnostics[species], &stage_diagnostics[species]);
    if(error != ghl_success) {
      if(error == ghl_error_m1_implicit_terminal_fallback) {
        return ghl_m1_pair_publish_terminal(
              error, state_transport, state_out, exchange, diagnostics,
              neutrino_diagnostics);
      }
      return ghl_m1_pair_publish_failure(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
    if(stage_diagnostics[species].N_floor_repairs
       != neutrino_diagnostics[species].N_floor_repairs) {
      return ghl_m1_pair_publish_failure(
            ghl_error_m1_invalid_state, state_transport, state_out, exchange,
            diagnostics, neutrino_diagnostics);
    }
  }

  if(!pair_rates_active) {
    /* The independent updates already validated these exact exchange packets;
     * without a pair stage neither endpoint nor charged-current policy changes. */
    for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
      state_out[species] = nonpair_state[species];
      exchange[species] = nonpair_exchange[species];
      diagnostics[species] = stage_source_diagnostics[species];
      neutrino_diagnostics[species] = stage_diagnostics[species];
    }
    return ghl_success;
  }

  const int fallback_schedule[] = { 1, 2, 4, 8, 16 };
  const int num_schedules
        = (int)(sizeof(fallback_schedule) / sizeof(fallback_schedule[0]));
  ghl_m1_neutrino_state pair_state[ghl_m1_pair_species_count];
  ghl_m1_neutrino_diagnostics pair_diagnostics[ghl_m1_pair_species_count];
  ghl_m1_implicit_solve_diagnostics pair_solve_diagnostics[ghl_m1_pair_species_count];
  int successful_substeps = 0;
  for(int schedule = 0; schedule < num_schedules; ++schedule) {
    error = ghl_m1_pair_attempt_schedule(
          m1_params, nu_params, metric, prims_frozen, rates, nonpair_state,
          stage_diagnostics, dt, fallback_schedule[schedule], pair_state,
          pair_diagnostics, pair_solve_diagnostics);
    if(error == ghl_success) {
      successful_substeps = fallback_schedule[schedule];
      break;
    }
    if(!ghl_m1_schedule_error_allows_retry(error)) {
      return ghl_m1_pair_publish_failure(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
  }
  if(successful_substeps == 0) {
    return ghl_m1_pair_publish_terminal(
          ghl_error_m1_implicit_terminal_fallback, state_transport, state_out, exchange,
          diagnostics, neutrino_diagnostics);
  }

  ghl_m1_neutrino_state final_state[ghl_m1_pair_species_count]
        = { pair_state[0], pair_state[1] };
  ghl_m1_neutrino_exchange final_exchange[ghl_m1_pair_species_count];
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    ghl_m1_neutrino_current endpoint_current;
    error = ghl_m1_neutrino_derive_current(
          m1_params, &nu_params[species], metric, prims_frozen, &final_state[species],
          &endpoint_current);
    if(error != ghl_success) {
      return ghl_m1_pair_publish_failure(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
    error = ghl_m1_neutrino_check_EN_bounds(
          &final_state[species], &nu_params[species], &endpoint_current);
    if(error != ghl_success) {
      return ghl_m1_pair_publish_failure(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
    ghl_m1_neutrino_populate_mean_energy_diagnostics(
          &final_state[species], &endpoint_current, &nu_params[species], &rates[species],
          &pair_diagnostics[species]);

    error = ghl_m1_neutrino_assemble_exchange(
          &state_transport[species], &final_state[species], &base_rates[species],
          nonpair_exchange[species].dL_rad_cc, metric->sqrt_detgamma, n_b_cons,
          &final_exchange[species]);
    if(error != ghl_success) {
      /* Validated endpoints do not by themselves prove representability of
       * their differences and densitized exchange. Retain rollback on failure;
       * this defense remains part of the coverage denominator. */
      return ghl_m1_pair_publish_failure(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
  }
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    state_out[species] = final_state[species];
    exchange[species] = final_exchange[species];
    diagnostics[species] = stage_source_diagnostics[species];
    diagnostics[species].path = ghl_m1_neutrino_source_path_general_implicit;
    diagnostics[species].closure_fallback_used
          = diagnostics[species].closure_fallback_used
            || ((pair_solve_diagnostics[species].solution_path_flags
                 & ghl_m1_solution_path_closure_fallback)
                != 0u);
    diagnostics[species].implicit = pair_solve_diagnostics[species];
    /* A fallback observed outside the schedule (endpoint/current derivation)
     * is already reflected in closure_fallback_used; keep the implicit path
     * flags in sync with that documented diagnostic. */
    if(diagnostics[species].closure_fallback_used) {
      diagnostics[species].implicit.solution_path_flags
            |= ghl_m1_solution_path_closure_fallback;
    }
    diagnostics[species].implicit.solution_path_flags
          |= ghl_m1_solution_path_endpoint_acceptance;
    pair_diagnostics[species].source_converged++;
    neutrino_diagnostics[species] = pair_diagnostics[species];
  }
  return ghl_success;
}
