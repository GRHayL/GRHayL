#include "NRPyLeakage_interactions.h"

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

/*
 * The charged-lepton mass introduces a second small scale near the
 * endpoint for hot, narrow windows.
 */
static double decay_step(double T) {
  return fmin(NRPyLeakage_cc_quadrature_step, T > 10. ? .5 : 2.);
}

/*
 * With x=E_nu/T, y=hi-x, the charged-lepton and neutrino arguments
 * are c-x and x-eta. Extract the largest exponential from each product
 * before integration. Both paired products then have the same shape:
 * exp(-distance from [min(a,b),max(a,b)]) divided by the FD denominators,
 * where a and b are the two Fermi edges clipped to [0,hi]. This preserves
 * the forward/inverse ratio even when either direction rounds to zero.
 */
static void decay_scalar(
      double T,
      double mu_e,
      double eta,
      int sign,
      double q,
      double hi,
      bool need_material,
      double logs[2][3]) {
  const double step = decay_step(T);
  const double mass = NRPyLeakage_m_e_c2;
  const double z0 = (mass + sign * mu_e) / T;
  const double c = hi + z0;
  const double a = fmin(hi, fmax(0., c));
  const double b = fmin(hi, fmax(0., eta));
  // Keep the low bits of the lepton edge near the upper endpoint.
  const double correction = a > hi * .5 ? (hi - a) + fmin(z0, 0.) : 0.;
  const double separation = (a - b) + correction;
  // On short windows use one exponential per node. Normalize each
  // vacancy by its maximum and recover the paired normalization below.
  // No edge splits are needed when the entire window fits in exp(x).
  const bool short_window = hi <= 32.;
  const double edge[]
        = { 0., short_window ? 0. : fmin(a, b), short_window ? hi : fmax(a, b), hi };
  double l0 = 0., l1 = 0., n0 = 0., n1 = 0.;
  if(short_window) {
    l0 = exp(fmin(c, 0.));
    l1 = exp(-fmax(c, 0.));
    n0 = exp(fmin(hi - eta, 0.));
    n1 = exp(fmin(hi, eta));
  }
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
    /*
     * Resolve both edges and the physical endpoints. Beyond 48 thermal
     * widths the remaining FD correction is below binary64 precision.
     * Limit the ratio of endpoint distances on long smooth intervals
     * to resolve the square root even for a very wide window.
     */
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
        // Integrate in sqrt(hi-x) across every panel, including the neighbor of a Fermi
        // edge arbitrarily close to threshold.
        const double root = sqrt(hi - top);
        const double dr = (top - bottom) / (sqrt(hi - bottom) + root);
        for(int i = 0; i < 16; ++i) {
          const double u = nrpyl_decay_nodes[i];
          const double du = dr * u;
          const double dx = du * (2. * root + du);
          const double x = top - dx;
          const double y = (hi - top) + dx;
          const double v = x / hi, w = y / hi, excess = kinetic * w;
          const double phase = (rest + excess) * sqrt(w * (2. * rest + excess));
          const double pref
                = nrpyl_decay_weights[i] * 2. * (root + du) * (dr / hi) * v * v * phase;
          double pair;
          if(short_window) {
            const double ex = exp(x);
            const double lepton = l0 + l1 * ex;
            pair = pref * ex / (lepton * (n0 * ex + n1));
            if(need_material) {
              const double m = pref / lepton;
              unblocked[0] += m;
              unblocked[1] += m * v;
            }
          }
          else {
            const double dz = ((c - top) + correction) + dx;
            const double dn = (top - eta) - dx;
            const double lepton = pref / (1. + exp(-fabs(dz)));
            if(need_material) {
              const double m = lepton * exp(fmin(0., ((a - top) + correction) + dx));
              unblocked[0] += m;
              unblocked[1] += m * v;
            }
            const double distance = k == 0   ? ((edge[1] - top) + low_correction) + dx
                                    : k == 2 ? ((top - edge[2]) - high_correction) - dx
                                             : 0.;
            pair = lepton * exp(-distance) / (1. + exp(-fabs(dn)));
          }
          paired[0] += pair;
          paired[1] += pair * v;
        }
        top = bottom;
      }
    }
  }
  // Phase space contributes (gap/T)^(3/2) sqrt(hi), and x^2 dx
  // contributes hi^3. For eta < -40 cancel the inverse fugacity
  // analytically against the dilute F2 and F3 denominators.
  const double log_hi = log(hi);
  const double scale = 3.5 * log_hi + 1.5 * (log(gap) - log(T));
  const double forward = fmin(c, 0.) + fmin(hi - eta, 0.) - fmax(-separation, 0.);
  const double inverse
        = fmin(-z0, 0.) + (eta < -40. ? 0. : fmin(eta, 0.)) - fmax(separation, 0.);
  for(int i = 0; i < 2; ++i) {
    const double base = scale + i * log_hi;
    const double common
          = base + log(paired[i]) + (short_window ? fmax(-separation, 0.) : 0.);
    if(need_material) {
      logs[i][nrpyl_cc_decay_material_emission] = base + log(unblocked[i]) + fmin(c, 0.);
    }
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
      double logs[2][3]) {
  double hi;
  int panels;
  const ghl_error_codes_t error
        = nrpyl_cc_decay_window(T, mu_e, eta, sign, q, decay_step(T), &hi, &panels);
  if(error != ghl_success) {
    return error;
  }
  if(!panels) {
    for(int m = 0; m < 3; ++m) {
      logs[0][m] = logs[1][m] = -INFINITY;
    }
    if(!inverse) {
      return ghl_success;
    }
    return nrpyl_decay_publish(0., 0., 0., 0., emission, inverse);
  }
  double fd[2] = { 2., 6. };
  if(eta >= -40. && !nrpyl_decay_normalization(eta, &fd[0], &fd[1])) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  decay_scalar(T, mu_e, eta, sign, q, hi, !inverse, logs);
  for(int i = 0; i < 2; ++i) {
    logs[i][2] -= log(fd[i]);
  }
  if(!inverse) {
    return ghl_success;
  }
  return nrpyl_decay_publish(
        emission ? exp(logs[0][1]) : 0., emission ? exp(logs[1][1]) : 0.,
        exp(logs[0][2]), exp(logs[1][2]), emission, inverse);
}

ghl_error_codes_t nrpyl_recover_decay_tail(
      const ghl_nrpyleakage_medium *medium,
      const nrpyl_material_state *state,
      double T,
      int sign,
      bool include_emission,
      double logs[2][3],
      nrpyl_decay_tail *tail) {
  double log_targets[2];
  if(nrpyl_isnormal(state->Y_np) && nrpyl_isnormal(state->Y_pn)) {
    log_targets[0] = log(state->Y_np);
    log_targets[1] = log(state->Y_pn);
  }
  else {
    double B_n, B_p, Y_np, Y_pn, degeneracy_difference;
    const ghl_error_codes_t error = nrpyl_prepare_nucleon_targets(
          medium, state->rho_cgs, T, state->X_n, state->X_p, &B_n, &B_p, &Y_np, &Y_pn,
          &degeneracy_difference, NULL, NULL, log_targets, NULL);
    if(error != ghl_success) {
      return error;
    }
  }

  const double log_opacity
        = log(NRPyLeakage_N_A * NRPyLeakage_sigma_0 * nrpyl_cc_strength()
              / (NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2))
          + log(state->rho_cgs) + 2.0 * log(T);
  const double scale = log_opacity + log_targets[sign < 0];
  const double units = NRPyLeakage_units_geom_to_cgs_L;
  // Compute both moments even if one overflows. The leakage routines replace
  // only nonfinite outputs, so the other moment can still contribute.
  ghl_error_codes_t status = ghl_success;
  double opacity[2], correction[2];
  for(int k = 0; k < 2; ++k) {
    const double value = scale + logs[k][2];
    tail->log_opacity[k] = value;
    opacity[k] = nrpyl_pair_exp(value);
    const double geometric = nrpyl_pair_exp(value + log(units));
    if(!robust_isfinite(opacity[k]) || !robust_isfinite(geometric)) {
      status = ghl_error_nrpyleakage_nonfinite_output;
      correction[k] = 0.0;
      continue;
    }
    correction[k] = nrpyl_isnormal(opacity[k]) ? 0.0 : geometric - units * opacity[k];
  }
  tail->opacity = (nrpyl_beta_moments){ opacity[0], opacity[1] };
  tail->recovered = true;
  tail->geom_correction = (nrpyl_beta_moments){ correction[0], correction[1] };
  if(include_emission) {
    const double log_T = log(T);
    const double log_emission
          = log_opacity + log_targets[sign > 0] + 3.0 * log_T
            + log(4.0 * M_PI * NRPyLeakage_c_light / NRPyLeakage_hc3);
    tail->emission
          = (nrpyl_beta_moments){ nrpyl_pair_exp(log_emission + logs[0][1]),
                                  nrpyl_pair_exp(log_emission + log_T + logs[1][1]) };
    if(!robust_isfinite(tail->emission.number)
       || !robust_isfinite(tail->emission.energy)) {
      status = ghl_error_nrpyleakage_nonfinite_output;
    }
  }
  return status;
}
