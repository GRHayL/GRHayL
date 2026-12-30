#include "../ghl_m1_utils.h"
#include "ghl_m1.h"
#include "ghl_m1_neutrino_implicit.h"
#include "ghl_m1_neutrino_pair_extinction.h"
#include "ghl_pair_forward_blocking.h"
#include "ghl_pair_number_source.h"
#include "ghl_radiation.h"

#include <math.h>

/*
 * Compute the coupled grey pair source for electron neutrinos and antineutrinos.
 *
 * Solve one backward-Euler equation for the number change shared by both
 * species. Freeze the forward vacancy factors during each substep and use
 * the same implicit substeps for both energy and flux updates. Validate
 * the supplied rates before projecting them onto the transported spectra.
 */

enum { ghl_m1_pair_species_count = 2 };

static void ghl_m1_pair_zero_source_diagnostics(
      ghl_m1_neutrino_source_diagnostics *restrict diagnostics) {
  *diagnostics = (ghl_m1_neutrino_source_diagnostics){ 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(&diagnostics->implicit);
}

ghl_error_codes_t ghl_m1_pair_prepare_log_rates(
      const ghl_m1_neutrino_parameters nu[2],
      const ghl_m1_neutrino_current current[2],
      const ghl_m1_neutrino_rates rates[2],
      ghl_m1_neutrino_rates corrected[2]) {
  const ghl_m1_neutrino_log_annihilation *log_rates = &rates[0].log_annihilation;
  double dilution[2];
  const bool trial = log_rates->use_trial_vacancy;
  double factors[2];
  for(int s = 0; s < 2; ++s) {
    const double bound = nu[s].pair_max_occupation;
    if(!(bound >= 0.0 && bound <= 1.0)
       || (current[s].n_com > 0.0 && !(current[s].J > 0.0))) {
      return ghl_error_m1_invalid_state;
    }
    dilution[s] = ghl_pair_dilution(current[s].n_com, rates[s].n_eq);
    factors[s] = ghl_pair_log_vacancy(
          log_rates->log_odds[s], trial ? dilution[s] : 0.0, trial ? bound : 0.0);
  }
  const double log_weight = factors[0] + factors[1];
  double log_gain = 0.0;
  if(trial) {
    for(int s = 0; s < 2; ++s) {
      log_gain += factors[s] - ghl_pair_log_vacancy(log_rates->log_odds[s], 0.0, 0.0);
    }
  }
  const double split
        = dilution[0] * dilution[1] * rates[0].annihilation_vacuum.energy_asymmetry;
  const int ann = ghl_m1_neutrino_pair_process_pair;
  const double gain = log_gain < log(DBL_MAX) ? exp(log_gain) : INFINITY;
  const double blocked_number = rates[0].eta_N_pair[ann];
  const double number = isfinite(gain) && isnormal(blocked_number)
                              ? blocked_number * gain
                              : exp(log_rates->log_number + log_weight);
  for(int s = 0; s < 2; ++s) {
    const double signed_split = s == 0 ? split : -split;
    const double blocked_energy = rates[s].eta_E_pair[ann];
    const double energy
          = isfinite(gain) && isnormal(blocked_energy)
                  ? blocked_energy * gain * (1.0 + signed_split)
                  : exp(log_rates->log_energy + log_weight + log1p(signed_split));
    if(!isfinite(number) || !isfinite(energy)) {
      return ghl_error_m1_invalid_state;
    }
    corrected[s] = rates[s];
    corrected[s].eta_N_pair[ann] = number;
    corrected[s].eta_E_pair[ann] = energy;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_pair_forward_factors(
      const ghl_m1_neutrino_parameters nu_params[2],
      const ghl_m1_neutrino_current current[2],
      const ghl_m1_neutrino_rates rates[2],
      double forward[3]) {
  forward[0] = forward[1] = forward[2] = 1.0;
  if(!ghl_m1_pair_annihilation_active(rates)) {
    return ghl_success;
  }
  for(int s = 0; s < 2; ++s) {
    if(!isfinite(rates[s].J_eq) || rates[s].J_eq < 0.0
       || (!rates[s].dilute_lte && rates[s].J_eq == 0.0)
       || !(nu_params[s].pair_max_occupation >= 0.0
            && nu_params[s].pair_max_occupation <= 1.0)
       || (current[s].n_com > 0.0 && !(current[s].J > 0.0))) {
      return ghl_error_m1_invalid_state;
    }
  }
  const ghl_nrpyleakage_pair_vacuum *vacuum = &rates[0].annihilation_vacuum;
  if(vacuum->unblocking[0] != 0.0 || vacuum->unblocking[1] != 0.0
     || vacuum->energy_asymmetry != 0.0) {
    const double dilution[2] = { ghl_pair_dilution(current[0].n_com, rates[0].n_eq),
                                 ghl_pair_dilution(current[1].n_com, rates[1].n_eq) };
    const double bounds[2]
          = { nu_params[0].pair_max_occupation, nu_params[1].pair_max_occupation };
    double vacancy[2];
    const double split = ghl_pair_forward_factors(vacuum, dilution, bounds, vacancy);
    forward[0] = vacancy[0] * vacancy[1];
    forward[1] = forward[0] * (1.0 + split);
    forward[2] = forward[0] * (1.0 - split);
    for(int m = 0; m < 3; ++m) {
      if(!isfinite(forward[m]) || !(forward[m] > 0.0)) {
        return ghl_error_m1_invalid_state;
      }
    }
  }
  return ghl_success;
}

/* Evaluate the positive quadratic root with scaled coefficients. */
static bool ghl_m1_pair_number_extent_scaled(
      const ghl_scaled_positive H,
      const ghl_scaled_positive D,
      const double h,
      const ghl_scaled_positive *q,
      const double smaller,
      const double difference,
      double *endpoint) {
  const ghl_scaled_positive ratio = ghl_scaled_positive_ratio(D, H);

  const ghl_scaled_positive step = ghl_scaled_positive_from_double(h);
  const ghl_scaled_positive initial = ghl_scaled_positive_from_double(smaller);
  const ghl_scaled_positive emission = ghl_scaled_positive_multiply(step, *q);
  const ghl_scaled_positive sum = ghl_scaled_positive_add(initial, emission);
  const ghl_scaled_positive C = ghl_scaled_positive_multiply(ratio, sum);
  const ghl_scaled_positive delta = ghl_scaled_positive_from_double(difference);
  const ghl_scaled_positive B = ghl_scaled_positive_add(delta, ratio);

  ghl_scaled_positive four_C = C, two_C = C;
  four_C.exponent += 2;
  two_C.exponent += 1;
  const ghl_scaled_positive B_sq = ghl_scaled_positive_multiply(B, B);
  const ghl_scaled_positive discriminant = ghl_scaled_positive_add(B_sq, four_C);
  ghl_scaled_positive root;
  ghl_m1_scaled_positive_sqrt(&discriminant, &root);
  const ghl_scaled_positive denominator = ghl_scaled_positive_add(B, root);
  // Reaching the quadratic requires emission or a nonempty smaller leg.
  // Its scaled constant is positive, so a zero root would lose number.
  return ghl_m1_scaled_positive_divide(&two_C, &denominator, endpoint)
         && *endpoint > 0.0;
}

/*
 * Solve the shared extent equation by evolving the smaller endpoint number.
 * Forming N+d directly loses all digits when a large population undergoes a
 * nearly complete inverse reaction.  With m=min(N_e,N_a), M=max(...),
 * delta=M-m, H=h*absorption, and D=Gamma_e*Gamma_a*n_eq_e*n_eq_a, the smaller new
 * population y satisfies
 *
 *   y^2 + (delta + D/H)y - D(q/absorption + m/H) = 0.
 *
 * The gain q includes forward pair emission. The selected reciprocal
 * processes determine absorption.
 *
 * The positive root is evaluated in scaled form and the original difference
 * is restored exactly in the other endpoint.
 */
static ghl_error_codes_t ghl_m1_pair_number_extent(
      const ghl_m1_neutrino_rates rates[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_current current[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_state state[ghl_m1_pair_species_count],
      const double h,
      const double forward,
      double new_number[ghl_m1_pair_species_count]) {
  /*
   * The schedule supplies local output storage and a validated step size;
   * the public pair entry has already checked matching emissivities.
   * The only caller is ghl_m1_pair_attempt_schedule, which reaches this
   * routine strictly inside its h != 0.0 guard, so h is never zero here
   * and no zero-step arm is needed or possible.
   */
  const double *emission = rates[0].eta_N_pair;
  double selected[3];
  for(int c = 0; c < 3; ++c) {
    selected[c]
          = nrpyl_pair_inverse_enabled(rates[0].pair_inverse, c) ? emission[c] : 0.0;
  }
  const double *inverse = selected;
  const bool dilute = ghl_m1_precomputed_inverse(rates);
  if(dilute ? rates[0].inverse_number == 0.0
            : (inverse[ghl_m1_neutrino_pair_process_plasmon] == 0.0
               && inverse[ghl_m1_neutrino_pair_process_bremsstrahlung] == 0.0)) {
    const double gain = ghl_m1_pair_forward_number(rates[0].eta_N_pair, forward, h);
    new_number[0] = state[0].N + gain;
    new_number[1] = state[1].N + gain;
    return isfinite(new_number[0]) && isfinite(new_number[1])
                 ? ghl_success
                 : ghl_error_m1_implicit_admissibility;
  }
  const double annihilation = emission[ghl_m1_neutrino_pair_process_pair];
  double q = forward * annihilation;
  for(int process = ghl_m1_neutrino_pair_process_plasmon;
      process < ghl_m1_neutrino_pair_process_count; ++process) {
    q += rates[0].eta_N_pair[process];
  }
  if(!isfinite(q) && annihilation == 0.0) {
    return ghl_error_m1_microphysics_failure;
  }
  const double gamma_e = current[0].Gamma_N;
  const double gamma_a = current[1].Gamma_N;
  const double n_eq_e = rates[0].n_eq;
  const double n_eq_a = rates[1].n_eq;
  const double N_e = state[0].N;
  const double N_a = state[1].N;
  // Successful current derivation guarantees finite positive Gamma_N and
  // finite nonnegative N. Validated active pair emissivities
  // guarantee finite positive equilibrium numbers for both species.

  const double absorption = inverse[1] + inverse[2];
  const double H = h * absorption;
  const double D = gamma_e * gamma_a * n_eq_e * n_eq_a;
  const double smaller = N_e < N_a ? N_e : N_a;
  const double difference = fabs(N_e - N_a);
  // The ordinary plasmon/bremsstrahlung solver requires representable H and D.
  // Mixed emission can still have a finite endpoint when either loses range.
  const bool scalar_coefficients = isfinite(H) && H > 0.0 && isfinite(D) && D > 0.0;
  if(!dilute && !scalar_coefficients && annihilation == 0.0) {
    return ghl_error_m1_implicit_admissibility;
  }
  double y = 0.0;
  if(!dilute && scalar_coefficients
     && (annihilation == 0.0
         || (isnormal(q) && isnormal(absorption) && isnormal(H) && isnormal(D)))) {
    const double ratio = D / H;
    const double C = D * ((q / absorption) + smaller / H);
    const double B = difference + ratio;
    // The forward sum includes every term in absorption, so q/absorption
    // is at least one and the positive constant is at least D.
    if(ratio > 0.0 && isfinite(B) && isfinite(C)) {
      const double scale = fmax(B, sqrt(C));
      const double b_scaled = B / scale;
      const double c_over_scale = C / scale;
      const double discriminant = b_scaled * b_scaled + 4.0 * c_over_scale / scale;
      y = 2.0 * c_over_scale / (b_scaled + sqrt(discriminant));
    }
  }
  // The positive, finite B and C in the direct calculation give a finite
  // root. Scaling by max(B,sqrt(C)) keeps one denominator term of order
  // one, and the numerator is at most twice sqrt(C).
  if(y <= 0.0) {
    const ghl_scaled_positive ann_rate = ghl_scaled_positive_from_double(annihilation);
    ghl_scaled_positive scaled_q = ghl_scaled_positive_multiply(
          ann_rate, ghl_scaled_positive_from_double(forward));
    ghl_scaled_positive scaled_H = { 0 };
    for(int process = ghl_m1_neutrino_pair_process_plasmon;
        process < ghl_m1_neutrino_pair_process_count; ++process) {
      const ghl_scaled_positive term
            = ghl_scaled_positive_from_double(rates[0].eta_N_pair[process]);
      scaled_q = ghl_scaled_positive_add(scaled_q, term);
      scaled_H = ghl_scaled_positive_add(
            scaled_H, ghl_scaled_positive_from_double(inverse[process]));
    }
    // The dilute coefficient already contains both LTE denominators.
    if(dilute) {
      scaled_H = ghl_m1_inverse_number(rates);
      if(smaller == 0.0 && scaled_q.mantissa == 0.0) {
        new_number[0] = N_e;
        new_number[1] = N_a;
        return ghl_success;
      }
    }
    scaled_H
          = ghl_scaled_positive_multiply(scaled_H, ghl_scaled_positive_from_double(h));
    const double factors[] = { gamma_e, gamma_a, n_eq_e, n_eq_a };
    ghl_scaled_positive scaled_D;
    // The validated rates and currents supplied finite nonnegative factors.
    (void)ghl_m1_scaled_positive_product(factors, dilute ? 2 : 4, &scaled_D);
    if(!ghl_m1_pair_number_extent_scaled(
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

/* Each reciprocal channel contributes to the same energy extinction. */
ghl_error_codes_t ghl_m1_neutrino_pair_energy_extinction(
      const ghl_m1_neutrino_rates *restrict rates,
      const double partner_n_com,
      const double partner_n_eq,
      double *restrict kappa_a_E) {
  if(rates == NULL || kappa_a_E == NULL || !isfinite(partner_n_com)
     || partner_n_com < 0.0 || !ghl_pair_inverse_valid(rates->pair_inverse)) {
    return ghl_error_m1_invalid_state;
  }
  if(ghl_m1_precomputed_inverse(rates)) {
    if(rates->pair_inverse != rates->dilute_pair_inverse
       || (rates->pair_inverse == ghl_pair_inverse_off && !rates->inverse_annihilation
           && rates->inverse_energy != 0.0)) {
      return ghl_error_m1_invalid_state;
    }
    if(rates->scaled_inverse || rates->block_brems || rates->inverse_annihilation) {
      // Round only the final opacity. In cold matter even this product
      // can be smaller than half the smallest binary64 subnormal.
      double kappa;
      if(rates->scaled_inverse) {
        int exponent;
        const double mantissa = frexp(rates->inverse_energy, &exponent);
        kappa = ghl_scaled_to_double_times(
              mantissa, exponent - DBL_MAX_EXP, partner_n_com);
      }
      else {
        kappa = rates->inverse_energy * partner_n_com;
      }
      if(!isfinite(kappa) || kappa < 0.0) {
        return ghl_error_m1_invalid_state;
      }
      *kappa_a_E = kappa;
      return ghl_success;
    }
    return ghl_m1_pair_dilute_product(rates->inverse_energy, partner_n_com, kappa_a_E)
                 ? ghl_success
                 : ghl_error_m1_invalid_state;
  }
  double kappa = 0.0;
  for(int p = ghl_m1_neutrino_pair_process_plasmon;
      p < ghl_m1_neutrino_pair_process_count; ++p) {
    if(!nrpyl_pair_inverse_enabled(rates->pair_inverse, p)
       || rates->eta_E_pair[p] == 0.0) {
      continue;
    }
    if(!(isfinite(rates->eta_E_pair[p]) && rates->eta_E_pair[p] >= 0.0
         && isfinite(rates->J_eq) && rates->J_eq > 0.0 && isfinite(partner_n_eq)
         && partner_n_eq > 0.0)) {
      return ghl_error_m1_invalid_state;
    }
    double contribution;
    const ghl_error_codes_t error = ghl_m1_pair_extinction_arithmetic(
          rates->eta_E_pair[p], rates->J_eq, partner_n_com, partner_n_eq, &contribution);
    if(error != ghl_success) {
      return error;
    }
    kappa += contribution;
  }
  if(!isfinite(kappa)) {
    return ghl_error_m1_invalid_state;
  }
  *kappa_a_E = kappa;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_pair_make_effective_rates(
      const ghl_m1_neutrino_rates *restrict pair_rates,
      const double partner_n_com,
      const double partner_n_eq,
      const double forward,
      ghl_m1_neutrino_rates *restrict effective_rates,
      ghl_m1_pair_emission *restrict emission) {
  // The schedule derives partner_n_com from an accepted finite state and a
  // verified positive Gamma_N.
  double eta_E = forward * pair_rates->eta_E_pair[ghl_m1_neutrino_pair_process_pair];
  for(int process = ghl_m1_neutrino_pair_process_plasmon;
      process < ghl_m1_neutrino_pair_process_count; ++process) {
    eta_E += pair_rates->eta_E_pair[process];
  }
  double kappa_a_E = 0.0;
  const ghl_error_codes_t extinction_error = ghl_m1_neutrino_pair_energy_extinction(
        pair_rates, partner_n_com, partner_n_eq, &kappa_a_E);
  if(extinction_error != ghl_success) {
    return extinction_error;
  }
  *emission = (ghl_m1_pair_emission){ .rates = pair_rates,
                                      .partner = partner_n_com,
                                      .partner_eq = partner_n_eq,
                                      .forward = forward };
  // Validated packets have zero inverse_energy outside the precomputed channels.
  if(kappa_a_E < DBL_MIN && pair_rates->inverse_energy > 0.0 && partner_n_com > 0.0) {
    emission->tiny_extinction = ghl_scaled_positive_multiply(
          ghl_scaled_positive_from_double(pair_rates->inverse_energy),
          ghl_scaled_positive_from_double(partner_n_com));
    if(pair_rates->scaled_inverse) {
      emission->tiny_extinction.exponent -= DBL_MAX_EXP;
    }
  }
  ghl_scaled_positive *scaled_emission = &emission->scaled;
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
  effective_rates->kappa_s_energy_squared = effective_rates->kappa_s_fixed = 0.0;
  effective_rates->opacities_are_energy_squared = false;
  effective_rates->kappa_tr
        = emission->tiny_extinction.mantissa != 0.0 ? 0.0 : kappa_a_E;
  effective_rates->eta_N_cc = 0.0;
  effective_rates->kappa_a_N_cc = 0.0;
  // The independent species stage already includes inelastic scattering.
  // This E/F-only packet describes just the pair contribution.
  effective_rates->inelastic_scattering = false;
  ghl_m1_pair_zero_fields(effective_rates);
  return ghl_success;
}

/*
 * For equal energy and momentum extinction, the J terms cancel in the
 * absorption four-force. Holding the start-of-step pressure fixed then
 * gives a triangular backward-Euler predictor. At Eulerian rest it is the
 * exact diagonal solution. The nonlinear solve still evaluates its own P.
 */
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
    // The schedule has validated the timestep, velocity and volume.
    const ghl_scaled_positive step = ghl_scaled_positive_from_double(h);
    const ghl_scaled_positive lorentz = ghl_scaled_positive_from_double(W);
    const ghl_scaled_positive volume
          = ghl_scaled_positive_from_double(metric->sqrt_detgamma);
    const ghl_scaled_positive scale = ghl_scaled_positive_multiply(
          ghl_scaled_positive_multiply(step, lorentz), volume);
    const ghl_scaled_positive product
          = ghl_scaled_positive_multiply(scale, *scaled_emission);
    emission = scalbn(product.mantissa, product.exponent);
  }
  const double denominator = 1.0 + damping;
  // The timestep, Lorentz factor and extinction coefficient are nonnegative.
  if(!isfinite(denominator) || !isfinite(emission)) {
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
  for(int i = 0; i < 4; ++i) {
    if(!isfinite(guess[i])) {
      return false;
    }
  }
  return true;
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
  // Called only after public input validation, with a positive entry from
  // fallback_schedule and local state/diagnostic storage.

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
  // Both independent updates accepted lapse*dt as finite; dividing dt first
  // keeps every scheduled h finite as well.

  const bool rest = prims_frozen->vU[0] + metric->betaU[0] == 0.0
                    && prims_frozen->vU[1] + metric->betaU[1] == 0.0
                    && prims_frozen->vU[2] + metric->betaU[2] == 0.0;
  double V[3], VD[3], W = 1.0;

  for(int step = 0; step < num_substeps; ++step) {
    ghl_m1_neutrino_current current[ghl_m1_pair_species_count];
    ghl_m1_closure closure[ghl_m1_pair_species_count];
    for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
      // The predictor can reuse the closure and the checked velocity from
      // the current. The velocity is common to both species.
      const ghl_error_codes_t error = ghl_m1_neutrino_derive_current_with_velocity(
            m1_params, &nu_params[species], metric, prims_frozen,
            &current_state[species], NULL, &current[species],
            rest ? NULL : &closure[species], V, VD, &W);
      if(error != ghl_success) {
        return error;
      }
    }

    double forward[3] = { 1., 1., 1. };
    ghl_m1_neutrino_rates corrected[2];
    const ghl_m1_neutrino_rates *trial = rates;
    ghl_m1_neutrino_state candidate_state[ghl_m1_pair_species_count]
          = { current_state[0], current_state[1] };
    ghl_error_codes_t error;
    if(h != 0.0) {
      if(rates[0].log_annihilation.active) {
        error = ghl_m1_pair_prepare_log_rates(nu_params, current, rates, corrected);
        trial = corrected;
      }
      else {
        error = ghl_m1_pair_forward_factors(nu_params, current, rates, forward);
      }
      if(error != ghl_success) {
        return error;
      }
      if(rates[0].block_brems) {
        ghl_m1_block_brems(current, rates, corrected);
        trial = corrected;
      }
      double new_number[ghl_m1_pair_species_count];
      error = ghl_m1_pair_number_extent(
            trial, current, current_state, h, forward[0], new_number);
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
      ghl_m1_pair_emission emission = { 0 };
      if(h != 0.0) {
        const int partner = 1 - species;
        const double partner_n_com
              = candidate_state[partner].N / current[partner].Gamma_N;
        error = ghl_m1_pair_make_effective_rates(
              &trial[species], partner_n_com, trial[partner].n_eq, forward[species + 1],
              &effective_rates, &emission);
        if(error != ghl_success) {
          return error;
        }
      }
      else {
        // The zero-step E/F solve still records its densitization repair.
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
      if(ghl_m1_pair_EF_predictor(
               metric, &effective_rates, &emission.scaled, h, U_in, W, V, VD,
               rest ? NULL : &closure[species], guess)) {
        predictor = guess;
      }
      error = ghl_m1_neutrino_attempt_EF_newton_step_with_predictor(
            m1_params, metric, prims_frozen, &effective_rates, dt_sub, U_in, predictor,
            &emission, U_out, &newton_diagnostics, &closure_fallback_observed);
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
      // The number-floor veto above guarantees an E/F-only repair. Use
      // the same checked diagnostic accumulation as the independent stage.
      error = ghl_m1_repair_neutrino_state(
            m1_params, &nu_params[species], metric, &repaired_state,
            &current_diagnostics[species]);
      if(error != ghl_success) {
        return error;
      }
      // A zero step can expose a round-trip repair without changing the
      // validated initial state or returning an exchange from the pair reaction.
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
      ghl_m1_neutrino_diagnostics neutrino_diagnostics[ghl_m1_pair_species_count]) {
  const bool terminal_no_update = error == ghl_error_m1_implicit_terminal_fallback;
  // All callers are below the public entry's required-pointer checks.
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

  if(!isfinite(dt) || dt < 0.0 || !isfinite(n_b_cons) || n_b_cons <= 0.0) {
    return ghl_m1_pair_publish_abort(
          ghl_error_m1_invalid_state, state_transport, state_out, exchange, diagnostics,
          neutrino_diagnostics);
  }
  if(rates[0].species != ghl_m1_neutrino_nue
     || rates[1].species != ghl_m1_neutrino_anue) {
    return ghl_m1_pair_publish_abort(
          ghl_error_m1_microphysics_failure, state_transport, state_out, exchange,
          diagnostics, neutrino_diagnostics);
  }

  ghl_error_codes_t error;
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    error = ghl_m1_validate_neutrino_rates(&rates[species], NULL);
    if(error != ghl_success) {
      return ghl_m1_pair_publish_abort(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
  }
  if(!ghl_m1_pair_number_rates_agree(rates)) {
    return ghl_m1_pair_publish_abort(
          ghl_error_m1_microphysics_failure, state_transport, state_out, exchange,
          diagnostics, neutrino_diagnostics);
  }

  // Solve charged-current reactions and scattering separately for each
  // species before applying the coupled pair source.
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
  const bool pair_rates_active = ghl_m1_pair_number_active(&rates[0])
                                 || ghl_m1_pair_energy_active(&rates[0])
                                 || ghl_m1_pair_energy_active(&rates[1]);
  for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
    ghl_m1_neutrino_parameters independent_params = nu_params[species];
    // With an active pair stage this endpoint is intermediate. Keep the
    // caller's bounds for the final pair endpoint check below.
    if(pair_rates_active) {
      independent_params.enforce_mean_energy_bounds = 0;
    }
    error = ghl_m1_solve_neutrino_source_update(
          NULL, m1_params, &independent_params, metric, prims_frozen,
          &base_rates[species], &state_input[species], &state_transport[species], dt,
          n_b_cons, &nonpair_state[species], &nonpair_exchange[species],
          &stage_source_diagnostics[species], &stage_diagnostics[species]);
    if(error != ghl_success) {
      return ghl_m1_pair_publish_abort(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
    if(pair_rates_active
       && stage_diagnostics[species].N_floor_repairs
                != neutrino_diagnostics[species].N_floor_repairs) {
      return ghl_m1_pair_publish_abort(
            ghl_error_m1_invalid_state, state_transport, state_out, exchange,
            diagnostics, neutrino_diagnostics);
    }
  }

  if(!pair_rates_active) {
    // The independent updates already validated these exact exchange packets;
    // without a pair stage neither endpoint nor charged-current policy changes.
    for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
      state_out[species] = nonpair_state[species];
      exchange[species] = nonpair_exchange[species];
      diagnostics[species] = stage_source_diagnostics[species];
      neutrino_diagnostics[species] = stage_diagnostics[species];
    }
    return ghl_success;
  }

  const int limit = ghl_m1_neutrino_max_substeps(m1_params->host_owns_source_retries);
  ghl_m1_neutrino_state pair_state[ghl_m1_pair_species_count];
  ghl_m1_neutrino_diagnostics pair_diagnostics[ghl_m1_pair_species_count];
  ghl_m1_implicit_solve_diagnostics pair_solve_diagnostics[ghl_m1_pair_species_count];
  int successful_substeps = 0;
  for(int count = 1; count <= limit; count *= 2) {
    error = ghl_m1_pair_attempt_schedule(
          m1_params, nu_params, metric, prims_frozen, rates, nonpair_state,
          stage_diagnostics, dt, count, pair_state, pair_diagnostics,
          pair_solve_diagnostics);
    if(error == ghl_success) {
      successful_substeps = count;
      break;
    }
    if(!ghl_m1_schedule_error_allows_retry(error)) {
      return ghl_m1_pair_publish_abort(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
  }
  if(successful_substeps == 0) {
    return ghl_m1_pair_publish_abort(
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
      return ghl_m1_pair_publish_abort(
            error, state_transport, state_out, exchange, diagnostics,
            neutrino_diagnostics);
    }
    error = ghl_m1_neutrino_check_EN_bounds(
          &final_state[species], &nu_params[species], &endpoint_current);
    if(error != ghl_success) {
      return ghl_m1_pair_publish_abort(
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
      // Validated endpoints do not by themselves prove representability of
      // their differences and densitized exchange. Roll back both species on failure.
      return ghl_m1_pair_publish_abort(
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
    // A fallback observed outside the schedule (endpoint/current derivation)
    // is already reflected in closure_fallback_used; keep the implicit path
    // flags in sync with that documented diagnostic.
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
