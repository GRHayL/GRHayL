#include "ghl_pair_forward_blocking.h"
#include "ghl_pair_number_blocking.h"
#include "ghl_radiation.h"
#include <float.h>

double NRPyLeakage_pair_vacuum_energy_asymmetry(
      const double mean_e_minus,
      const double mean_e_plus) {
  /* The angle average of the chiral final-state distribution puts half
   * of the electron-positron mean-energy difference into the pair split. */
  const double weight
        = 2.0 * NRPyLeakage_C_V * NRPyLeakage_C_A / NRPyLeakage_C1pC2_nue_anue;
  return weight * ((mean_e_minus - mean_e_plus) / (mean_e_minus + mean_e_plus));
}

void NRPyLeakage_pair_vacuum_forward_ratios(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double number_ratios[2],
      double forward[3]) {
  const double no_bounds[2] = { 0.0, 0.0 };
  ghl_pair_forward_ratios(vacuum, number_ratios, no_bounds, forward);
}

double NRPyLeakage_pair_inverse_width_factor(
      const double width,
      const double lte_width,
      const double unblocked_ratio,
      const double lte_mean_sum,
      const double actual_mean_sum) {
  const double width_factor = width / lte_width;
  if(!(unblocked_ratio > 0.0 && actual_mean_sum > lte_mean_sum)) {
    return width_factor;
  }
  /* Continue the compact inverse blocking model from the LTE anchor to
   * the analytic unblocked kernel in the hard-spectrum limit. */
  const double r = lte_mean_sum / actual_mean_sum;
  const double r2 = r * r;
  return width_factor / (r2 + (1.0 - r2) / unblocked_ratio);
}

double ghl_pair_number_blocking_scale_cgs(double T, double mu_e) {
  const double energy = fmax(T, fabs(mu_e));
  const double t = T / energy, m = fabs(mu_e) / energy;
  const double t2 = t * t, m2 = m * m;
  const double pi2 = (double)M_PI * (double)M_PI;
  /* Taylor upper bound on T^4 F3(|mu_e|/T), divided by energy^4.
   * The linear coefficient is (9/2) zeta(3) and the cubic one is ln(2). */
  const double upper = (7 * pi2 * pi2 / 120) * t2 * t2 + 5.4092560642181743 * m * t * t2
                       + (pi2 / 4) * m2 * t2 + 0.6931471805599453 * m2 * m * t
                       + 0.25 * m2 * m2;
  const double phase = 4 * (double)M_PI / NRPyLeakage_hc3;
  return energy * (sqrt(sqrt(upper)) * sqrt(cbrt(9 * phase)));
}

ghl_pair_inverse_material ghl_pair_prepare_inverse_material(
      double T,
      double mu_e,
      double free_number,
      double number_anchor) {
  /* The low-temperature expansion is in pi*T/|mu|. Interpolate across
   * the onset of degeneracy, with zero slope at both ends. */
  if(free_number == 0.0) {
    return (ghl_pair_inverse_material){ 0 };
  }
  const bool use_absolute = number_anchor <= free_number / DBL_MAX;
  const double x = fabs(mu_e) / ((double)M_PI * T);
  if(x <= 1.0 && !use_absolute) {
    return (ghl_pair_inverse_material){ 0 };
  }
  /* If the ratio to forward emission has lost range, use the direct
   * kinetic endpoint even when the forward coefficient rounded to zero. */
  const double t = use_absolute ? 1.0 : fmin(1.0, x - 1.0);
  return (ghl_pair_inverse_material){ .unblocked_number = free_number,
                                      .mu_e = mu_e,
                                      .temperature = T,
                                      .degenerate_fraction = t * t * (3.0 - 2.0 * t) };
}

/* Equal monochromatic incident energies. Integrate the crossed kernel over
 * relative angle and final-state direction at a sharp Fermi surface. */
static double monochromatic_vacancy(double threshold) {
  if(threshold <= 0.0) {
    return 1.0;
  }
  if(threshold >= 2.0) {
    return 0.0;
  }
  const double y = fabs(threshold - 1.0), u = 1.0 - y, u2 = u * u;
  const double tail = u2 * u2 * (y * y + 4.0 * y + 10.0) / 20.0;
  return threshold < 1.0 ? 1.0 - tail : tail;
}

ghl_error_codes_t ghl_pair_inverse_coefficients(
      const ghl_pair_inverse_material *material,
      double blocking_scale,
      const double n[2],
      const double J[2],
      const double n_eq[2],
      const double J_eq[2],
      const double peak[2],
      const double width[2],
      const double lte_width[2],
      const double anchor[3],
      double inverse[3],
      ghl_pair_inverse_slopes *slopes) {
  const double free_number = material->unblocked_number;
  const double d = material->degenerate_fraction;
  if(!isfinite(free_number) || !(free_number > 0.0) || !isfinite(material->mu_e)
     || !(isfinite(material->temperature) && material->temperature > 0.0)
     || !(d >= 0.0 && d <= 1.0) || !(isfinite(blocking_scale) && blocking_scale > 0.0)) {
    return ghl_error_nrpyleakage_pair_invalid;
  }

  double mean[2], eq[2], shape[2];
  for(int s = 0; s < 2; ++s) {
    if(!(isfinite(width[s]) && (width[s] == 0.0 || width[s] >= 1.0))
       || !(isfinite(lte_width[s]) && lte_width[s] >= 1.0)) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
    eq[s] = J_eq[s] / n_eq[s];
    mean[s] = n[s] > 0.0 ? J[s] / n[s] : eq[s];
    shape[s] = width[s] != 0.0 && n[s] > 0.0 ? width[s] : lte_width[s];
  }
  const double r = (eq[0] / mean[0]) * (eq[1] / mean[1]);
  const double h = fmax(0.0, 1.0 - r);
  if(h == 0.0 && width[0] == 0.0 && width[1] == 0.0 && slopes == NULL) {
    const ghl_pair_inverse_bound bound = ghl_pair_inverse_number_floor(
          blocking_scale, n, J, peak, anchor[0], free_number);
    inverse[0] = bound.factor;
    inverse[1] = anchor[1];
    inverse[2] = anchor[2];
    return ghl_success;
  }
  const double h2 = h * h, hard = h2 * (3.0 - 2.0 * h);
  /* For equal-temperature Boltzmann spectra, crossing the massless kernel
   * gives independent E^3 exp(-E/T_nu) spectra for the charged leptons.
   * Q4 and Q5 are their number- and energy-weighted vacancies above the
   * dominant Fermi surface. Match the first reaction-weighted energy using
   * the zero-degeneracy FD width F2*F4/F3^2 for the moments-only closure. */
  const double fd_width = 1.3029109493450055;
  const double chirality = copysign(
        2.0 * NRPyLeakage_C_V * NRPyLeakage_C_A / NRPyLeakage_C1pC2_nue_anue,
        material->mu_e);
  const double share[2] = { 0.5 * (1.0 + chirality), 0.5 * (1.0 - chirality) };
  double vacancy = 1.0, energy_tail = 0.0, vacancy_slope[2] = { 0.0, 0.0 };
  double tail_slope[2] = { 0.0, 0.0 };
  if(h > 0.0 && d > 0.0) {
    const double charged_mean = fd_width * (share[0] * mean[0] + share[1] * mean[1]);
    const double x = 4.0 * (fabs(material->mu_e) / charged_mean);
    if(x < 800.0) {
      /* Halving the exponent retains representable polynomial-weighted tails. */
      const double e = exp(-0.5 * x);
      vacancy = (e * (1.0 + x * (1.0 + x * (0.5 + x / 6.0)))) * e;
      const double x2 = x * x;
      energy_tail = (e * (x2 * x2 / 24.0)) * e;
      if(slopes != NULL) {
        for(int s = 0; s < 2; ++s) {
          const double part = (fd_width * share[s]) * (mean[s] / charged_mean);
          vacancy_slope[s] = 4.0 * energy_tail * part;
          tail_slope[s] = (x - 4.0) * energy_tail * part;
        }
      }
    }
    else {
      vacancy = energy_tail = 0.0;
    }
    if(width[0] > 0.0 && width[1] > 0.0 && n[0] > 0.0 && n[1] > 0.0) {
      const double pair_mean = 0.5 * mean[0] + 0.5 * mean[1];
      const double a = mean[0] / pair_mean, b = mean[1] / pair_mean;
      /* Variance of the equal mixture in units of its squared mean. The
       * monochromatic limit requires both narrow spectra and similar means. */
      const double variance
            = fmax(0.0, 0.5 * (width[0] * a * a + width[1] * b * b) - 1.0);
      const double narrow = fmax(0.0, 1.0 - variance / (fd_width - 1.0));
      if(narrow > 0.0) {
        const double threshold = fabs(material->mu_e) / pair_mean;
        /* Two-point smearing matches the variance of the Fermi surface. */
        const double smear = (M_PI / sqrt(3.0)) * (material->temperature / pair_mean);
        const double mono = 0.5
                            * (monochromatic_vacancy(threshold - smear)
                               + monochromatic_vacancy(threshold + smear));
        vacancy += narrow * (mono - vacancy);
        energy_tail *= 1.0 - narrow;
      }
    }
  }
  const double thermal_number = anchor[0] + fmax(0.0, free_number - anchor[0]) * h2;
  const double degenerate_number
        = (1.0 - hard) * anchor[0] + (hard * vacancy) * free_number;
  const double proposed = thermal_number == degenerate_number
                                ? thermal_number
                                : (1.0 - d) * thermal_number + d * degenerate_number;
  const ghl_pair_inverse_bound bound = ghl_pair_inverse_number_floor(
        blocking_scale, n, J, peak, proposed, free_number);
  inverse[0] = bound.factor;
  const double dhard = 6.0 * h * (1.0 - h) * (1.0 - h);
  if(slopes != NULL) {
    slopes->kink = bound.kink;
    for(int s = 0; s < 2; ++s) {
      if(bound.limited) {
        slopes->number_J[s] = free_number;
        slopes->number_n[s] = free_number * (bound.term[s] + bound.term[1 - s] / 3.0);
      }
      else {
        const double thermal_slope
              = 2.0 * h * (1.0 - h) * fmax(0.0, free_number - anchor[0]);
        const double degenerate_slope = dhard * (vacancy * free_number - anchor[0])
                                        + (hard * vacancy_slope[s]) * free_number;
        slopes->number_n[s] = (1.0 - d) * thermal_slope + d * degenerate_slope;
        slopes->number_J[s] = inverse[0] + slopes->number_n[s];
      }
    }
  }
  for(int s = 0; s < 2; ++s) {
    const double width_ratio = shape[s] / lte_width[s];
    const double soft = anchor[s + 1] * width_ratio;
    const double actual_width = width[s] != 0.0 && n[s] > 0.0 ? width[s] : fd_width;
    /* External density factors replace the LTE mean here by the actual mean.
     * Mixing the absolute inverse coefficients also works for zero emission. */
    const double free_energy = free_number * (eq[s] * actual_width);
    const double degenerate_energy
          = (1.0 - hard) * soft
            + (hard * (vacancy + share[s] * energy_tail)) * free_energy;
    double thermal_energy = soft;
    if(d < 1.0 && width[s] != 0.0 && n[s] > 0.0 && anchor[s + 1] > 0.0) {
      const double unblocked = free_number * (eq[s] * lte_width[s]) / anchor[s + 1];
      thermal_energy
            = anchor[s + 1]
              * NRPyLeakage_pair_inverse_width_factor(
                    width[s], lte_width[s], unblocked, eq[0] + eq[1], mean[0] + mean[1]);
    }
    inverse[s + 1] = thermal_energy == degenerate_energy
                           ? thermal_energy
                           : (1.0 - d) * thermal_energy + d * degenerate_energy;
    if(slopes != NULL) {
      const double endpoint = free_energy * (vacancy + share[s] * energy_tail);
      for(int j = 0; j < 2; ++j) {
        slopes->energy[s][j]
              = d
                * (dhard * (endpoint - soft)
                   + (hard * (vacancy_slope[j] + share[s] * tail_slope[j]))
                           * free_energy);
      }
    }
  }
  return isfinite(inverse[0]) && isfinite(inverse[1]) && isfinite(inverse[2])
               ? ghl_success
               : ghl_error_nrpyleakage_nonfinite_output;
}
