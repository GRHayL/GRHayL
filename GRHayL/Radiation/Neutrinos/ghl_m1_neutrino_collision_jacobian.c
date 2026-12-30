#include "../ghl_m1_closure_private.h"
#include "../ghl_m1_utils.h"
#include "ghl_m1_neutrino_implicit.h"
#include "ghl_m1_neutrino_pair_extinction.h"
#include "ghl_pair_forward_blocking.h"
#include "ghl_pair_number_source.h"
#include "ghl_radiation.h"
#include <string.h>

typedef struct {
  double forward_n[2][3];
  bool blocking_kink[2];
} forward_pair_derivatives;

/* Density derivatives of the two forward neutrino vacancy factors. */
typedef struct {
  double gain;
  bool limited, kink;
} ghl_pair_forward_leg;

static ghl_pair_forward_leg forward_leg(double odds, double dilution, double bound) {
  // Compare the gains used by the RHS. Subtracting bound*(1+odds)
  // from odds can erase the unit term near full occupation.
  const double gain = ghl_pair_forward_vacancy(odds, dilution, bound);
  const double free_gain = ghl_pair_forward_vacancy(odds, dilution, 0.0);
  const bool kink
        = bound > 0.0 && odds > 0.0 && free_gain == (1.0 - bound) * (1.0 + odds);
  return (ghl_pair_forward_leg){ gain, gain > free_gain, kink };
}

static bool prepare_forward_pair_derivatives(
      const ghl_m1_neutrino_parameters nu[2],
      const ghl_m1_neutrino_rates rates[2],
      const ghl_m1_neutrino_current current[2],
      forward_pair_derivatives *pair) {
  // A finite forward source can still require numerical derivatives when
  // the occupation ratio overflows.
  for(int s = 0; s < 2; ++s) {
    if(!(rates[s].n_eq > 0.0) || !isfinite(current[s].n_com / rates[s].n_eq)) {
      return false;
    }
  }

  const ghl_nrpyleakage_pair_vacuum *vacuum = &rates[0].annihilation_vacuum;
  double odds[2] = { vacuum->unblocking[0], vacuum->unblocking[1] };
  if(rates[0].log_annihilation.active) {
    // In the ordinary range the log vacancy divided by its equilibrium
    // value exponentiates to max(1+d*b, (1-bound)*(1+b)), b=exp(log_odds).
    // Keep the numerical fallback for the logarithmic tails.
    const ghl_m1_neutrino_log_annihilation *log_rate = &rates[0].log_annihilation;
    const int ann = ghl_m1_neutrino_pair_process_pair;
    for(int s = 0; s < 2; ++s) {
      if(!(fabs(log_rate->log_odds[s]) < 40.0) || !isnormal(rates[s].eta_E_pair[ann])
         || !isnormal(rates[s].eta_N_pair[ann])) {
        return false;
      }
      odds[s] = log_rate->use_trial_vacancy ? exp(log_rate->log_odds[s]) : 0.0;
    }
  }
  const double dilute[2] = { ghl_pair_dilution(current[0].n_com, rates[0].n_eq),
                             ghl_pair_dilution(current[1].n_com, rates[1].n_eq) };
  const ghl_pair_forward_leg leg[2]
        = { forward_leg(odds[0], dilute[0], nu[0].pair_max_occupation),
            forward_leg(odds[1], dilute[1], nu[1].pair_max_occupation) };
  const double number = leg[0].gain * leg[1].gain;
  const double split = dilute[0] * dilute[1] * vacuum->energy_asymmetry;
  for(int s = 0; s < 2; ++s) {
    const int partner = 1 - s;
    const double dn_gain = leg[s].limited ? 0.0 : -leg[partner].gain * odds[s];
    const double dn_split = -dilute[partner] * vacuum->energy_asymmetry;
    pair->blocking_kink[s] = (current[s].n_com <= rates[s].n_eq && leg[s].kink)
                             || (current[s].n_com == rates[s].n_eq
                                 && (dn_gain != 0.0 || dn_split != 0.0));
    if(current[s].n_com < rates[s].n_eq) {
      pair->forward_n[s][0] = dn_gain / rates[s].n_eq;
      pair->forward_n[s][1]
            = (dn_gain * (1.0 + split) + number * dn_split) / rates[s].n_eq;
      pair->forward_n[s][2]
            = (dn_gain * (1.0 - split) - number * dn_split) / rates[s].n_eq;
    }
  }
  return true;
}

/*
 * Differentiate the complete instantaneous grey collision RHS, at fixed
 * metric, fluid primitives and provider rates. Columns are species-major
 * (N,E,F_i). Pair number and partner-dependent pair energy absorption are
 * differentiated together; the lepton derivative contains only CC sources.
 * No differentiation of the closure iteration sequence is needed: its
 * regular branch is differentiated by the implicit-function theorem.
 */
static void compute_analytic_columns(
      const ghl_m1_parameters *restrict params,
      const ghl_m1_neutrino_parameters nu[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs candidate[ghl_m1_neutrino_radiation_unknown_count]
                                             [ghl_m1_neutrino_species_count],
      bool valid[ghl_m1_neutrino_radiation_unknown_count],
      const bool annihilation_active,
      const ghl_m1_neutrino_collision_prepared *prepared) {
  // These interactions depend on trial radiation moments through opacity
  // and scattering responses absent from the grey derivative below. The
  // host finite-differences the same checked full source in those modes.
  for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    if(ghl_m1_uses_transported_opacity(&nu[s], &rates[s])
       || rates[s].inelastic_scattering || rates[s].scaled_inverse) {
      return;
    }
  }
  ghl_m1_neutrino_current current[ghl_m1_neutrino_species_count];
  double V[3], VD[3], W;
  double W2;
  if(prepared) {
    if(!prepared->geometry.valid || !prepared->geometry.moments_valid) {
      return;
    }
    memcpy(V, prepared->geometry.VU, sizeof V);
    memcpy(VD, prepared->geometry.VD, sizeof VD);
    W = prepared->geometry.W;
    W2 = prepared->geometry.W2;
  }
  else {
    if(ghl_m1_compute_eulerian_velocity_validated(metric, prims, V, VD, &W)
       != ghl_success) {
      return;
    }
    W2 = W * W;
  }
  double dJ[3][5] = { { 0 } }, dHn[3][5] = { { 0 } }, dHD[3][5][3] = { { { 0 } } },
         dn[3][5] = { { 0 } };
  bool regular[3] = { false };
  for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    ghl_m1_closure closure;
    if(prepared) {
      const ghl_m1_collision_species_prepared *ps = &prepared->species[s];
      closure = ps->closure;
      current[s] = (ghl_m1_neutrino_current){ 0 };
      current[s].J = ps->comoving.J;
      current[s].h_n = ps->comoving.Hn;
      memcpy(current[s].HU, ps->comoving.HU, sizeof current[s].HU);
      current[s].Gamma_N = ps->Gamma_N;
      current[s].n_com = ps->n_com;
    }
    else {
      const ghl_m1_rad_state radiation = ghl_m1_neutrino_project_rad_state(state + s);
      if(ghl_m1_compute_closure_with_primitives(
               params, metric, prims, &radiation, &closure)
               != ghl_success
         || ghl_m1_neutrino_derive_current_from_closure(
                  params, nu + s, metric, prims, state + s, &closure, current + s)
                  != ghl_success) {
        return;
      }
    }
    const double floor
          = nu[s].Gamma_N_floor == 0 ? 64 * DBL_EPSILON : nu[s].Gamma_N_floor;
    // At exact vacuum there is no differentiable current normalization.
    if(current[s].J == 0.0) {
      return;
    }
    const double gamma = W - current[s].h_n / current[s].J;
    // The special N=0/singular-Gamma convention has no admissible N slope.
    if(!(gamma > floor) || !isfinite(gamma)) {
      return;
    }
    dn[s][0] = 1 / current[s].Gamma_N;
    double dp[4][3][3];
    const ghl_m1_rad_state radiation = ghl_m1_neutrino_project_rad_state(state + s);
    regular[s] = prepared ? ghl_m1_closure_private_prepared_derivatives(
                                  metric, prims, &radiation, &prepared->geometry,
                                  &prepared->species[s], dp)
                          : ghl_m1_closure_private_radiation_derivatives(
                                  metric, prims, &radiation, &closure, dp);
    if(!regular[s]) {
      continue;
    }
    for(int q = 1; q < 5; ++q) {
      double lower[3][3], pv = 0, vf = q > 1 ? V[q - 2] : 0;
      ghl_m1_lower_spatial_tensor(metric, (const double (*)[3])dp[q - 1], lower);
      for(int i = 0; i < 3; ++i) {
        for(int j = 0; j < 3; ++j) {
          pv += lower[i][j] * V[i] * V[j];
        }
      }
      dJ[s][q] = W2 * ((q == 1 ? 1 : 0) - 2 * vf + pv);
      double hu[3];
      for(int i = 0; i < 3; ++i) {
        double pvi = 0;
        for(int j = 0; j < 3; ++j) {
          pvi += dp[q - 1][i][j] * VD[j];
        }
        hu[i] = W * ((q > 1 ? metric->gammaUU[i][q - 2] : 0) - pvi - dJ[s][q] * V[i]);
        dHn[s][q] -= VD[i] * hu[i];
      }
      ghl_raise_lower_vector_3D(metric->gammaDD, hu, dHD[s][q]);
      const double dgamma
            = (-dHn[s][q] + current[s].h_n * (dJ[s][q] / current[s].J)) / current[s].J;
      dn[s][q] = -current[s].n_com * (dgamma / current[s].Gamma_N);
    }
  }
  forward_pair_derivatives forward_pair = { 0 };
  if(annihilation_active
     && !prepare_forward_pair_derivatives(nu, rates, current, &forward_pair)) {
    return;
  }
  // For n < n_eq the trial vacancy is 1 - f_eq n/n_eq.
  double brems_slope[2] = { 0 };
  if(rates[0].block_brems) {
    const double a = NRPyLeakage_Brems_C2 / NRPyLeakage_Brems_C1;
    for(int s = 0; s < 2; ++s) {
      if(current[s].n_com == rates[s].n_eq) {
        forward_pair.blocking_kink[s] = true;
      }
      if(current[s].n_com >= rates[s].n_eq) {
        continue;
      }
      const int other = 1 - s;
      const double dilution = ghl_pair_dilution(current[other].n_com, rates[other].n_eq);
      const double log_partner
            = ghl_pair_log_vacancy(rates[other].spectral.eta - a, dilution, 0);
      const double log_f = ghl_pair_log_vacancy(a - rates[s].spectral.eta, 0, 0);
      brems_slope[s] = -exp(log_partner + log_f - log(rates[s].n_eq));
    }
  }
  // Frozen coefficients and base lowered moments do not depend on which
  // derivative column is being assembled. Keep per-process products in their
  // original order and retain per-column range refusal for unused slopes.
  double number_coeff[2][ghl_m1_neutrino_pair_process_count] = { { 0 } };
  double energy_coeff[2][ghl_m1_neutrino_pair_process_count] = { { 0 } },
         extinction[2] = { 0.0, 0.0 };
  bool number_ok[2] = { true, true }, extinction_ok = true;
  // Precomputed inverse coefficients already include all selected reactions.
  const int first_inverse = ghl_m1_neutrino_pair_process_plasmon;
  bool energy_ok[2][ghl_m1_neutrino_pair_process_count];
  double HD[2][3];
  for(int s = 0; s < 2; ++s) {
    if(prepared) {
      memcpy(HD[s], prepared->species[s].comoving.HD, sizeof HD[s]);
    }
    else {
      ghl_raise_lower_vector_3D(metric->gammaDD, current[s].HU, HD[s]);
    }
  }
  for(int s = 0; s < 2; ++s) {
    for(int p = first_inverse; p < ghl_m1_neutrino_pair_process_count; ++p) {
      const int partner = 1 - s;
      energy_ok[s][p] = true;
      if(ghl_m1_precomputed_inverse(rates + s)) {
        // The normalized sum is shared by all enabled inverse channels.
        if(p == first_inverse) {
          number_ok[s] = ghl_m1_pair_dilute_product(
                rates[s].inverse_number, current[partner].n_com, &number_coeff[s][p]);
          energy_coeff[s][p] = rates[s].inverse_energy;
          extinction_ok &= ghl_m1_pair_dilute_product(
                rates[s].inverse_energy, current[partner].n_com, &extinction[s]);
          if(extinction[s] > 0.0 && extinction[s] < DBL_MIN) {
            extinction_ok = false;
          }
        }
        continue;
      }
      if(!nrpyl_pair_inverse_enabled(rates[s].pair_inverse, p)) {
        continue;
      }
      if(rates[s].eta_N_pair[p] != 0
         && ghl_m1_pair_extinction_arithmetic(
                  rates[s].eta_N_pair[p], rates[s].n_eq, current[partner].n_com,
                  rates[partner].n_eq, &number_coeff[s][p])
                  != ghl_success) {
        number_ok[s] = false;
      }
      const double eta = rates[s].eta_E_pair[p];
      if(eta == 0) {
        continue;
      }
      double absorption;
      if(ghl_m1_pair_extinction_arithmetic(
               eta, rates[s].J_eq, current[partner].n_com, rates[partner].n_eq,
               &absorption)
         != ghl_success) {
        extinction_ok = false;
      }
      else {
        extinction[s] += absorption;
      }
      energy_ok[s][p]
            = ghl_m1_pair_extinction_arithmetic(
                    eta, rates[s].J_eq, 1, rates[partner].n_eq, &energy_coeff[s][p])
              == ghl_success;
    }
  }
  for(int origin = 0; origin < 3; ++origin) {
    for(int q = 0; q < 5; ++q) {
      const int col = 5 * origin + q;
      if(q != 0 && !regular[origin]) {
        continue;
      }
      double number_pair = 0, dk[2] = { 0 }, de[2] = { 0 };
      bool representable = extinction_ok && (origin == 2 || number_ok[origin]);
      if(!representable) {
        continue;
      }
      if(origin < 2) {
        for(int p = first_inverse; p < ghl_m1_neutrino_pair_process_count; ++p) {
          number_pair -= number_coeff[origin][p] * dn[origin][q];
        }
      }
      for(int s = 0; s < 2; ++s) {
        if(origin == 1 - s && dn[origin][q] != 0) {
          for(int p = first_inverse; p < ghl_m1_neutrino_pair_process_count; ++p) {
            if(!energy_ok[s][p]) {
              representable = false;
              break;
            }
            dk[s] += energy_coeff[s][p] * dn[origin][q];
          }
        }
      }
      if(!representable) {
        continue;
      }
      if((annihilation_active || rates[0].block_brems) && origin < 2) {
        const double number_slope = dn[origin][q];
        if(forward_pair.blocking_kink[origin] && number_slope != 0.0) {
          continue;
        }

        const int ann = ghl_m1_neutrino_pair_process_pair;
        const int br = ghl_m1_neutrino_pair_process_bremsstrahlung;
        const double dB = brems_slope[origin] * number_slope;
        number_pair += rates[origin].eta_N_pair[br] * dB;
        number_pair += rates[origin].eta_N_pair[ann]
                       * (forward_pair.forward_n[origin][0] * number_slope);
        for(int s = 0; s < 2; ++s) {
          de[s] = rates[s].eta_E_pair[br] * dB
                  + rates[s].eta_E_pair[ann]
                          * (forward_pair.forward_n[origin][s + 1] * number_slope);
        }
      }
      ghl_m1_neutrino_collision_rhs *packet = candidate[col];
      for(int s = 0; s < 3; ++s) {
        const bool own = s == origin;
        const double j = own ? dJ[s][q] : 0, hn = own ? dHn[s][q] : 0;
        const double ordinary_Q = -rates[s].kappa_a_E * j;
        const double ordinary_N = own ? -rates[s].kappa_a_N * dn[s][q] : 0;
        packet[s].N_rad_rhs = ordinary_N + (s < 2 ? number_pair : 0);
        packet[s].L_rad_cc_rhs
              = s == ghl_m1_neutrino_nux ? 0 : rates[s].lepton_weight * ordinary_N;
        packet[s].E_rad_rhs = W * ordinary_Q + rates[s].kappa_tr * hn;
        for(int i = 0; i < 3; ++i) {
          packet[s].F_rad_rhs[i]
                = W * VD[i] * ordinary_Q - rates[s].kappa_tr * (own ? dHD[s][q][i] : 0);
        }
        if(s < 2) {
          const double pair_Q = de[s] - extinction[s] * j - current[s].J * dk[s];
          packet[s].E_rad_rhs
                += W * pair_Q + extinction[s] * hn + current[s].h_n * dk[s];
          for(int i = 0; i < 3; ++i) {
            packet[s].F_rad_rhs[i] += W * VD[i] * pair_Q
                                      - extinction[s] * (own ? dHD[s][q][i] : 0)
                                      - HD[s][i] * dk[s];
          }
        }
        packet[s].E_matter_rhs = -packet[s].E_rad_rhs;
        packet[s].L_matter_cc_rhs = -packet[s].L_rad_cc_rhs;
        // A finite number sum requires finite ordinary_N. The validated
        // lepton weight is -1, 0, or 1, so its product is finite too.
        if(!isfinite(packet[s].N_rad_rhs) || !isfinite(packet[s].E_rad_rhs)) {
          representable = false;
        }
        for(int i = 0; i < 3; ++i) {
          packet[s].S_matter_rhs[i] = -packet[s].F_rad_rhs[i];
          if(!isfinite(packet[s].F_rad_rhs[i])) {
            representable = false;
          }
        }
      }
      valid[col] = representable;
    }
  }
}

static ghl_error_codes_t collision_jacobian_core(
      const ghl_m1_parameters *restrict params,
      const ghl_m1_neutrino_parameters nu[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs derivatives[ghl_m1_neutrino_radiation_unknown_count]
                                               [ghl_m1_neutrino_species_count],
      bool column_valid[ghl_m1_neutrino_radiation_unknown_count],
      const ghl_m1_neutrino_collision_prepared *prepared) {
  if(!params || !nu || !metric || !prims || !state || !rates || !derivatives
     || !column_valid) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_error_codes_t error = ghl_m1_neutrino_validate_collision_rates(rates);
  if(error != ghl_success) {
    return error;
  }
  const bool annihilation_active = ghl_m1_pair_annihilation_active(rates);
  ghl_m1_neutrino_collision_rhs candidate[ghl_m1_neutrino_radiation_unknown_count]
                                         [ghl_m1_neutrino_species_count] = { { { 0 } } };
  bool valid[ghl_m1_neutrino_radiation_unknown_count] = { false };
  compute_analytic_columns(
        params, nu, metric, prims, state, rates, candidate, valid, annihilation_active,
        prepared);
  memcpy(derivatives, candidate, sizeof candidate);
  memcpy(column_valid, valid, sizeof valid);
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_collision_radiation_jacobian(
      const ghl_m1_parameters *restrict params,
      const ghl_m1_neutrino_parameters nu[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      ghl_m1_neutrino_collision_rhs derivatives[ghl_m1_neutrino_radiation_unknown_count]
                                               [ghl_m1_neutrino_species_count],
      bool column_valid[ghl_m1_neutrino_radiation_unknown_count]) {
  return collision_jacobian_core(
        params, nu, metric, prims, state, rates, derivatives, column_valid, NULL);
}

ghl_error_codes_t ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared(
      const ghl_m1_parameters *restrict params,
      const ghl_m1_neutrino_parameters nu[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_collision_prepared *restrict prepared,
      ghl_m1_neutrino_collision_rhs derivatives[ghl_m1_neutrino_radiation_unknown_count]
                                               [ghl_m1_neutrino_species_count],
      bool column_valid[ghl_m1_neutrino_radiation_unknown_count]) {
  if(!prepared) {
    return ghl_error_m1_null_pointer;
  }
  return collision_jacobian_core(
        params, nu, metric, prims, state, rates, derivatives, column_valid, prepared);
}
