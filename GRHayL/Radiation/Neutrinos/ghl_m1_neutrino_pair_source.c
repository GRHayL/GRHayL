#include "../ghl_m1_utils.h"
#include "ghl_m1.h"
#include "ghl_m1_neutrino_implicit.h"

#include <math.h>

/*
 * Coupled grey electron-neutrino pair source.
 *
 * The number reaction is solved analytically as one scalar backward-Euler
 * extent shared by nu_e and anti-nu_e.  E/F is then solved for both species
 * with the same substep schedule as the ordinary implicit source route.  The
 * effective E/F rates are private to this file: the public rate validator is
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

static void ghl_m1_pair_zero_fields(ghl_m1_neutrino_rates *restrict rates) {
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    rates->eta_N_pair[process] = 0.0;
    rates->eta_E_pair[process] = 0.0;
  }
}

/* Solve the shared extent equation by evolving the smaller endpoint number.
 * Forming N+d directly loses all digits when a large population undergoes a
 * nearly complete inverse reaction.  With m=min(N_e,N_a), M=max(...),
 * delta=M-m, H=h*q, and D=Gamma_e*Gamma_a*n_eq_e*n_eq_a, the smaller new
 * population y satisfies
 *
 *   y^2 + (delta + D/H)y - D(1 + m/H) = 0.
 *
 * The positive root is evaluated in scaled form and the original difference
 * is restored exactly in the other endpoint. */
static ghl_error_codes_t ghl_m1_pair_number_extent(
      const ghl_m1_neutrino_rates rates[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_current current[ghl_m1_pair_species_count],
      const ghl_m1_neutrino_state state[ghl_m1_pair_species_count],
      const double h,
      double new_number[ghl_m1_pair_species_count]) {
  /* The schedule supplies local output storage and a validated step size;
   * the public pair entry has already checked matching emissivities. */
  double q = 0.0;
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    q += rates[0].eta_N_pair[process];
  }
  if(!isfinite(q)) {
    return ghl_error_m1_microphysics_failure;
  }
  if(q == 0.0 || h == 0.0) {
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
   * finite nonnegative N. With q > 0, validated matching pair emissivities
   * guarantee finite positive equilibrium numbers for both species. */

  const double H = h * q;
  const double D = gamma_e * gamma_a * n_eq_e * n_eq_a;
  const double smaller = N_e < N_a ? N_e : N_a;
  const double difference = fabs(N_e - N_a);
  /* The products can leave double range for extreme factors; reject them
   * rather than publish an inaccurate endpoint. h*q and
   * every D factor are validated positive upstream, and any range failure
   * here is indistinguishable through the public API from the terminal
   * no-update fallback the pair schedule already publishes for unreachable
   * endpoints (cases 4830/4831/4833 cover that aggregate endpoint). */
  if(!isfinite(H) || H <= 0.0 || !isfinite(D) || D <= 0.0) {
    return ghl_error_m1_implicit_admissibility;
  }

  const double D_over_H = D / H;
  const double C = D * (1.0 + smaller / H);
  const double B = difference + D_over_H;
  if(!isfinite(B) || !isfinite(C)) {
    return ghl_error_m1_implicit_admissibility;
  }
  const double scale = fmax(B, sqrt(C));
  /* B is nonnegative and C is positive, so scale is finite and positive. */
  const double b_scaled = B / scale;
  const double c_over_scale = C / scale;
  const double discriminant_scaled = b_scaled * b_scaled + 4.0 * c_over_scale / scale;
  /* Scaling bounds B/scale and C/scale^2 by one, keeping the
   * nonnegative discriminant finite. */
  const double y = 2.0 * c_over_scale / (b_scaled + sqrt(discriminant_scaled));
  /* Both validated rate bundles require FE_TONEAREST. Here C is finite
   * positive and B is finite nonnegative. If scale == B, b_scaled == 1;
   * otherwise scale == sqrt(C), and (C/scale)/scale is near one, including
   * subnormal C. Thus the denominator is >= 1 in either case and
   * c_over_scale < 2^513, so the numerator and y are finite (< 2^515). */
  const double larger = y + difference;
  /* The difference of two finite nonnegative numbers is <= DBL_MAX.
   * Adding y < 2^515 cannot overflow it under FE_TONEAREST: at the upper
   * end the half-ulp overflow distance is 2^970; away from that end there
   * is still more headroom. No state or rounding-mode mutation occurs
   * between public rate validation and this private scalar solve, so
   * larger is finite. */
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
 * eta_E_pair/J_eq * partner_n_com/partner_n_eq, with the provider-validation
 * preconditions below. */
static ghl_error_codes_t ghl_m1_pair_process_energy_extinction(
      const double eta_E_pair,
      const double J_eq,
      const double partner_n_com,
      const double partner_n_eq,
      double *restrict kappa_a_E) {
  if(kappa_a_E == NULL || !isfinite(partner_n_com) || partner_n_com < 0.0) {
    return ghl_error_m1_invalid_state;
  }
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
   * retained whenever it is nonzero and representable so normal-range
   * opacities keep their established evaluation order; a finite zero with
   * nonzero factors may have lost a positive quotient to underflow. */
  if(partner_n_com == 0.0) {
    *kappa_a_E = 0.0;
    return ghl_success;
  }
  const double direct = eta_E_pair / J_eq * partner_n_com / partner_n_eq;
  if(isfinite(direct) && direct != 0.0) {
    *kappa_a_E = direct;
    return ghl_success;
  }
  const double numerator[2] = { eta_E_pair, partner_n_com };
  const double denominator[2] = { J_eq, partner_n_eq };
  /* With a nonzero partner occupancy the direct expression is kept whenever
   * it is finite and nonzero, and a representable scaled fallback recovers a
   * quotient lost to subnormal rounding (case 4846).  Unrepresentable
   * quotients still fail closed through the accompanying rejection tests. */
  if(!ghl_m1_neutrino_scaled_ratio_of_products(
           numerator, 2, denominator, 2, kappa_a_E)) {
    return ghl_error_m1_invalid_state;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_pair_energy_extinction(
      const ghl_m1_neutrino_rates *restrict rates,
      const double partner_n_com,
      const double partner_n_eq,
      double *restrict kappa_a_E) {
  if(rates == NULL || kappa_a_E == NULL || !isfinite(partner_n_com)
     || partner_n_com < 0.0) {
    return ghl_error_m1_invalid_state;
  }
  /* Rate validation requires J_eq > 0 whenever a pair emissivity is active. */
  double kappa = 0.0;
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    double kappa_c = 0.0;
    const ghl_error_codes_t error = ghl_m1_pair_process_energy_extinction(
          rates->eta_E_pair[process], rates->J_eq, partner_n_com, partner_n_eq,
          &kappa_c);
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

static ghl_error_codes_t ghl_m1_pair_make_effective_rates(
      const ghl_m1_neutrino_rates *restrict pair_rates,
      const double partner_n_com,
      const double partner_n_eq,
      ghl_m1_neutrino_rates *restrict effective_rates) {
  /* The schedule derives partner_n_com from an accepted finite state and a
   * validated positive Gamma_N; active pair bundles have positive n_eq. */
  double eta_E = 0.0;
  /* Rate validation requires J_eq > 0 whenever a pair emissivity is active. */
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    eta_E += pair_rates->eta_E_pair[process];
  }
  double kappa_a_E = 0.0;
  const ghl_error_codes_t extinction_error = ghl_m1_neutrino_pair_energy_extinction(
        pair_rates, partner_n_com, partner_n_eq, &kappa_a_E);
  if(extinction_error != ghl_success) {
    return extinction_error;
  }
  if(!isfinite(eta_E)) {
    return ghl_error_m1_invalid_state;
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

  for(int step = 0; step < num_substeps; ++step) {
    ghl_m1_neutrino_current current[ghl_m1_pair_species_count];
    for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
      const ghl_error_codes_t error = ghl_m1_neutrino_derive_current(
            m1_params, &nu_params[species], metric, prims_frozen,
            &current_state[species], &current[species]);
      if(error != ghl_success) {
        return error;
      }
    }

    double new_number[ghl_m1_pair_species_count];
    ghl_error_codes_t error
          = ghl_m1_pair_number_extent(rates, current, current_state, h, new_number);
    if(error != ghl_success) {
      return error;
    }

    ghl_m1_neutrino_state candidate_state[ghl_m1_pair_species_count]
          = { current_state[0], current_state[1] };
    candidate_state[0].N = new_number[0];
    candidate_state[1].N = new_number[1];
    for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
      if(candidate_state[species].N < nu_params[species].N_floor) {
        return ghl_error_m1_implicit_admissibility;
      }
    }

    for(int species = 0; species < ghl_m1_pair_species_count; ++species) {
      const int partner = 1 - species;
      const double partner_n_com = candidate_state[partner].N / current[partner].Gamma_N;
      ghl_m1_neutrino_rates effective_rates;
      error = ghl_m1_pair_make_effective_rates(
            &rates[species], partner_n_com, rates[partner].n_eq, &effective_rates);
      if(error != ghl_success) {
        return error;
      }

      const double sqrt_detgamma = metric->sqrt_detgamma;
      const double U_in[4] = { current_state[species].E * sqrt_detgamma,
                               current_state[species].F[0] * sqrt_detgamma,
                               current_state[species].F[1] * sqrt_detgamma,
                               current_state[species].F[2] * sqrt_detgamma };
      double U_out[4];
      ghl_m1_newton_diagnostics newton_diagnostics;
      bool closure_fallback_observed = false;
      error = ghl_m1_neutrino_attempt_EF_newton_step(
            m1_params, metric, prims_frozen, &effective_rates, dt_sub, U_in, U_out,
            &newton_diagnostics, &closure_fallback_observed);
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
      candidate_state[species] = repaired_state;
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
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    if(rates[0].eta_N_pair[process] != rates[1].eta_N_pair[process]) {
      return ghl_m1_pair_publish_failure(
            ghl_error_m1_microphysics_failure, state_transport, state_out, exchange,
            diagnostics, neutrino_diagnostics);
    }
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
    diagnostics[species].implicit.solution_path_flags
          |= ghl_m1_solution_path_endpoint_acceptance;
    pair_diagnostics[species].source_converged++;
    neutrino_diagnostics[species] = pair_diagnostics[species];
  }
  return ghl_success;
}

/* q*(1-R), R=n_e*n_a/(n_eq_e*n_eq_a), evaluated without materializing
 * range-limited q, R or q*R. The caller has validated the emissivities and
 * positive equilibrium targets and derived finite nonnegative currents.
 * Scaled products retain ordinary double rounding, not extra precision.
 * Align before subtraction so representable cancellation survives even when
 * q or absorption is outside double range. Final underflow may round to zero. */
static ghl_error_codes_t ghl_m1_collision_pair_number_source(
      const double eta_number[ghl_m1_neutrino_pair_process_count],
      const double nue_n_com, const double anue_n_com,
      const double nue_n_eq, const double anue_n_eq,
      double *restrict source) {
  ghl_m1_scaled_positive q = { 0 };
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    ghl_m1_scaled_positive term, sum;
    ghl_m1_scaled_positive_from_validated_double(eta_number[process], &term);
    ghl_m1_scaled_positive_add(&q, &term, &sum);
    q = sum;
  }
  const double numbers[2] = { nue_n_com, anue_n_com };
  const double equilibria[2] = { nue_n_eq, anue_n_eq };
  ghl_m1_scaled_positive numerator, denominator, ratio, absorption;
  ghl_m1_scaled_positive_product(numbers, 2, &numerator);
  ghl_m1_scaled_positive_product(equilibria, 2, &denominator);
  int normalization = 0;
  ratio.mantissa = frexp(numerator.mantissa / denominator.mantissa, &normalization);
  ratio.exponent = numerator.exponent - denominator.exponent + normalization;
  ghl_m1_scaled_positive_multiply(&q, &ratio, &absorption);
  const int exponent = q.exponent > absorption.exponent ? q.exponent : absorption.exponent;
  const double difference = scalbn(q.mantissa, q.exponent - exponent)
                            - scalbn(absorption.mantissa, absorption.exponent - exponent);
  const double value = scalbn(difference, exponent);
  if(!isfinite(value)) {
    return ghl_error_m1_invalid_state;
  }
  *source = value;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_collision_rhs(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs rhs[ghl_m1_neutrino_species_count]) {
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || state == NULL || rates == NULL || rhs == NULL) {
    return ghl_error_m1_null_pointer;
  }

  /* Validate the complete frozen provider bundles before deriving any output.
   * The pair number emissivity is one shared reaction coefficient, so exact
   * species agreement is part of the coupled rate contract. */
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    const ghl_error_codes_t error
          = ghl_m1_validate_neutrino_rates(&rates[species], NULL);
    if(error != ghl_success) {
      return error;
    }
    if(rates[species].species != (ghl_m1_neutrino_species_t)species) {
      return ghl_error_m1_microphysics_failure;
    }
  }
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    if(rates[ghl_m1_neutrino_nue].eta_N_pair[process]
       != rates[ghl_m1_neutrino_anue].eta_N_pair[process]) {
      return ghl_error_m1_microphysics_failure;
    }
  }

  bool pair_number_active = false;
  bool pair_energy_active = false;
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    pair_number_active |= rates[ghl_m1_neutrino_nue].eta_N_pair[process] != 0.0;
    pair_energy_active
          |= rates[ghl_m1_neutrino_nue].eta_E_pair[process] != 0.0
             || rates[ghl_m1_neutrino_anue].eta_E_pair[process] != 0.0;
  }

  ghl_m1_neutrino_current current[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_collision_rhs candidate[ghl_m1_neutrino_species_count]
        = { { 0 } };
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    /* Ordinary (charged-current plus scattering) sources use species-local
     * rates with the coupled pair fields excluded; the shared pair number
     * reaction and the pair energy absorption are added below for the electron
     * flavors.  nux carries only its ordinary channels. */
    ghl_m1_neutrino_rates ordinary_rates = rates[species];
    if(species != ghl_m1_neutrino_nux) {
      ghl_m1_pair_zero_fields(&ordinary_rates);
    }
    if((pair_number_active || pair_energy_active) && species != ghl_m1_neutrino_nux) {
      const ghl_error_codes_t error = ghl_m1_neutrino_derive_current(
            m1_params, &nu_params[species], metric, prims, &state[species],
            &current[species]);
      if(error != ghl_success) {
        return error;
      }
    }
    ghl_m1_sources ordinary_EF = { 0 };
    double ordinary_N = 0.0;
    const ghl_error_codes_t error = ghl_m1_compute_neutrino_interaction_sources(
          m1_params, &nu_params[species], metric, prims, &state[species],
          &ordinary_rates, &ordinary_EF, &ordinary_N);
    if(error != ghl_success) {
      return error;
    }

    candidate[species].N_rad_rhs = ordinary_N;
    candidate[species].E_rad_rhs = ordinary_EF.S_E;
    /* The single-species ordinary call rejects non-CC electron number
     * coefficients. After clearing pair fields, ordinary_N is exactly the
     * unsigned charged-current source for electron flavors. The validated
     * nux lepton weight is zero. Reuse that finite result before adding pairs
     * instead of repeating closure/current/absorption evaluation. */
    candidate[species].L_rad_cc_rhs = species == ghl_m1_neutrino_nux
                                          ? 0.0 : rates[species].lepton_weight * ordinary_N;
    for(int direction = 0; direction < 3; ++direction) {
      candidate[species].F_rad_rhs[direction] = ordinary_EF.S[direction];
    }
  }

  /* One shared pair production/annihilation number reaction is applied to both
   * electron flavors.  The scaled mantissa/exponent evaluation keeps q, its
   * ratio product, and the absorption scaled while recovering the representable
   * signed equilibrium source q * (1 - ratio). */
  if(pair_number_active) {
    double pair_number_source = 0.0;
    const ghl_error_codes_t error = ghl_m1_collision_pair_number_source(
          rates[ghl_m1_neutrino_nue].eta_N_pair,
          current[ghl_m1_neutrino_nue].n_com, current[ghl_m1_neutrino_anue].n_com,
          rates[ghl_m1_neutrino_nue].n_eq, rates[ghl_m1_neutrino_anue].n_eq,
          &pair_number_source);
    if(error != ghl_success) {
      return error;
    }
    const double nue_number = candidate[ghl_m1_neutrino_nue].N_rad_rhs
                              + pair_number_source;
    const double anue_number = candidate[ghl_m1_neutrino_anue].N_rad_rhs
                               + pair_number_source;
    if(!isfinite(nue_number) || !isfinite(anue_number)) {
      return ghl_error_m1_invalid_state;
    }
    candidate[ghl_m1_neutrino_nue].N_rad_rhs = nue_number;
    candidate[ghl_m1_neutrino_anue].N_rad_rhs = anue_number;
  }

  /* Pair spectra affect E and F through the partner-dependent effective
   * absorption; they have no one-species number or charged-current lepton
   * contribution. */
  if(pair_energy_active) {
    for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
      const int partner = species == ghl_m1_neutrino_nue ? ghl_m1_neutrino_anue
                                                         : ghl_m1_neutrino_nue;
      ghl_m1_neutrino_rates effective_rates;
      const ghl_error_codes_t error = ghl_m1_pair_make_effective_rates(
            &rates[species], current[partner].n_com, rates[partner].n_eq,
            &effective_rates);
      if(error != ghl_success) {
        return error;
      }
      const ghl_m1_rad_state rad_state
            = ghl_m1_neutrino_project_rad_state(&state[species]);
      ghl_m1_sources pair_EF = { 0 };
      const ghl_error_codes_t source_error
            = ghl_m1_neutrino_compute_EF_interaction_sources_validated(
                  m1_params, metric, prims, &rad_state, &effective_rates, NULL,
                  &pair_EF);
      if(source_error != ghl_success) {
        return source_error;
      }
      const double pair_energy = candidate[species].E_rad_rhs + pair_EF.S_E;
      if(!isfinite(pair_energy)) {
        return ghl_error_m1_invalid_state;
      }
      candidate[species].E_rad_rhs = pair_energy;
      for(int direction = 0; direction < 3; ++direction) {
        const double pair_momentum
              = candidate[species].F_rad_rhs[direction] + pair_EF.S[direction];
        if(!isfinite(pair_momentum)) {
          return ghl_error_m1_invalid_state;
        }
        candidate[species].F_rad_rhs[direction] = pair_momentum;
      }
    }
  }

  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    /* Ordinary sources and every pair addition were checked before storing
     * them above. Negation preserves their finite representability. */
    candidate[species].E_matter_rhs = -candidate[species].E_rad_rhs;
    candidate[species].L_matter_cc_rhs = -candidate[species].L_rad_cc_rhs;
    for(int direction = 0; direction < 3; ++direction) {
      candidate[species].S_matter_rhs[direction]
            = -candidate[species].F_rad_rhs[direction];
    }
  }

  /* Publish the three species together; every earlier return preserves rhs. */
  for(int species = 0; species < ghl_m1_neutrino_species_count; ++species) {
    rhs[species] = candidate[species];
  }
  return ghl_success;
}
