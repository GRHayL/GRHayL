#include "ghl_m1.h"
#include "ghl_m1_closure_private.h"
#include "ghl_m1_minerbo_root.h"
#include "ghl_m1_utils.h"
#include <float.h>
#include <string.h>

typedef struct minerbo_workspace {
  const ghl_metric_quantities *metric;
  const ghl_primitive_quantities *prims;
  const ghl_m1_rad_state *rad_state;
  double VU[3];
  double VD[3];
  double W;
  double gDD[4][4];
  double nD[4];
  double vD[4];
  double FD[4];
  double FU[3];
  double PthinDD[4][4];
  double PthickDD[4][4];
  bool scaled_residual;
  bool aligned_boost, isotropic_flux;
  double energy_gap, flux_deficit, thick_pressure;
} minerbo_workspace;

static double minerbo_chi(const double xi) {
  const double xi2 = xi * xi;
  return 1.0 / 3.0 + xi2 * (6.0 - 2.0 * xi + 6.0 * xi2) / 15.0;
}

static double minerbo_thin_pressure_component(
      const double energy,
      const double F_mu,
      const double F_nu,
      const double flux_norm_sq) {
  const double numerator = energy * F_mu * F_nu;
  if(fabs(numerator) >= DBL_MIN || F_mu == 0.0 || F_nu == 0.0) {
    return numerator / flux_norm_sq;
  }

  /* Delay subnormal rounding until after dividing by the flux shape norm. */
  return ghl_m1_scaled_product_ratio(energy, F_mu, F_nu, flux_norm_sq, false);
}

static ghl_error_codes_t build_minerbo_workspace(
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      minerbo_workspace *restrict ws,
      const ghl_m1_collision_geometry *geometry,
      const bool spatial_only) {
  ws->metric = metric;
  ws->prims = prims;
  ws->rad_state = rad_state;
  if(geometry && geometry->valid) {
    memcpy(ws->VU, geometry->VU, sizeof ws->VU);
    memcpy(ws->VD, geometry->VD, sizeof ws->VD);
    memcpy(ws->gDD, geometry->gDD, sizeof ws->gDD);
    memcpy(ws->nD, geometry->nD, sizeof ws->nD);
    memcpy(ws->vD, geometry->vD, sizeof ws->vD);
    ws->W = geometry->W;
  }
  else {
    ghl_error_codes_t error = ghl_m1_compute_eulerian_velocity_validated(
          metric, prims, ws->VU, ws->VD, &ws->W);
    if(error != ghl_success) {
      return error;
    }

    double betaD[3];
    ghl_raise_lower_vector_3D(metric->gammaDD, metric->betaU, betaD);
    double beta2 = 0.0;
    for(int i = 0; i < 3; ++i) {
      beta2 += betaD[i] * metric->betaU[i];
    }

    const double alpha = metric->lapse;
    /* Store the spatial projector directly. Its 00 component is
     * beta^i beta_i even when alpha^2 exceeds the double range. */
    ws->gDD[0][0] = beta2;
    for(int i = 0; i < 3; ++i) {
      ws->gDD[0][i + 1] = betaD[i];
      ws->gDD[i + 1][0] = betaD[i];
      for(int j = 0; j < 3; ++j) {
        ws->gDD[i + 1][j + 1] = metric->gammaDD[i][j];
      }
    }

    ws->nD[0] = -alpha;
    for(int i = 1; i < 4; ++i) {
      ws->nD[i] = 0.0;
    }
    ws->vD[0] = 0.0;
    for(int i = 0; i < 3; ++i) {
      ws->vD[i + 1] = ws->VD[i];
      ws->vD[0] += betaD[i] * ws->VU[i];
    }
  }
  const bool spatial_beam = spatial_only && 1.0 / (ws->W * ws->W) > DBL_EPSILON;
  for(int i = 0; i < 3; ++i) {
    ws->FD[i + 1] = rad_state->F[i];
  }
  /* F_mu is Eulerian-spatial, so n^mu F_mu = 0 fixes the time component:
   * F_0 = beta^i F_i.  Establish it before any spacetime norm is formed. */
  ws->FD[0] = 0.0;
  for(int i = 0; !spatial_beam && i < 3; ++i) {
    ws->FD[0] += metric->betaU[i] * ws->FD[i + 1];
  }
  if(!isfinite(ws->FD[0])) {
    return ghl_error_m1_invalid_state;
  }

  double F_scale = 0.0;
  for(int mu = 0; mu < 4; ++mu) {
    F_scale = fmax(F_scale, fabs(ws->FD[mu]));
  }

  /* At exact four-dimensional zero flux, the dyadic thin tensor is zero.
   * Test the flux itself so norm underflow cannot select this policy. */
  if(F_scale == 0.0) {
    for(int mu = 0; mu < 4; ++mu) {
      for(int nu = 0; nu < 4; ++nu) {
        ws->PthinDD[mu][nu] = 0.0;
      }
    }
  }
  else {
    /* The thin tensor depends on direction, not flux magnitude. Normalize
     * before squaring to avoid both norm under/overflow and E/F^2 overflow
     * for otherwise representable pressure tensors. */
    double F_shape[4] = { 0.0 };
    for(int mu = 0; mu < 4; ++mu) {
      F_shape[mu] = ws->FD[mu] / F_scale;
    }
    /* F_mu is Eulerian-spatial. Contract only its spatial components with
     * gamma^ij; the equivalent four-dimensional expression subtracts large
     * beta^i beta^j / alpha^2 terms and loses precision at small lapse. */
    double F2_shape_acc = 0.0;
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        F2_shape_acc += metric->gammaUU[i][j] * F_shape[i + 1] * F_shape[j + 1];
      }
    }
    const double F2_shape = F2_shape_acc;
    /* The validated finite SPD metric and nonzero normalized covector make
     * this quadratic form strictly positive and representable. */
    for(int mu = 0; mu < 4; ++mu) {
      for(int nu = 0; nu < 4; ++nu) {
        if((ws->FD[mu] != 0.0 && fabs(F_shape[mu]) < DBL_MIN)
           || (ws->FD[nu] != 0.0 && fabs(F_shape[nu]) < DBL_MIN)) {
          /* A normalized component may underflow even though the
           * energy-weighted dyad is normal. Combine all exponents first. */
          int ee, em, en, es, ef;
          const double scale = frexp(F_scale, &es);
          const double numerator = frexp(rad_state->E, &ee) * frexp(ws->FD[mu], &em)
                                   * frexp(ws->FD[nu], &en);
          const double denominator = scale * scale * frexp(F2_shape, &ef);
          ws->PthinDD[mu][nu]
                = scalbn(numerator / denominator, ee + em + en - 2 * es - ef);
        }
        else {
          ws->PthinDD[mu][nu] = minerbo_thin_pressure_component(
                rad_state->E, F_shape[mu], F_shape[nu], F2_shape);
        }
      }
    }
  }
  /* Eliminate the comoving flux before constructing P_thick. With
   * p = J_thick/3 the V_mu V_nu coefficient reduces to -(E + p).
   * This avoids subtracting two terms of order W^2 E. */
  const int exponent = ghl_m1_energy_exponent(rad_state->E);
  const double E = scalbn(rad_state->E, -exponent);
  double F[4], shifted[4];
  for(int mu = 0; mu < 4; ++mu) {
    F[mu] = scalbn(ws->FD[mu], -exponent);
  }
  const double isotropic_J
        = ws->W > 2.0 ? ghl_m1_isotropic_energy_from_flux(rad_state, ws->VD, ws->W)
                      : 0.0;
  ws->isotropic_flux = isotropic_J > 0.0;
  const double p
        = ws->isotropic_flux
                ? scalbn(isotropic_J, -exponent) / 3.0
                : ghl_m1_thick_energy(metric, prims, ws->VU, ws->W, E, F + 1) / 3.0;
  ws->thick_pressure = E > 0.0 ? p / E : 0.0;
  for(int mu = 0; mu < 4; ++mu) {
    shifted[mu] = fma(-0.5 * (E + p), ws->vD[mu], F[mu]);
  }
  for(int mu = spatial_beam; mu < 4; ++mu) {
    for(int nu = spatial_beam; nu < 4; ++nu) {
      ws->PthickDD[mu][nu] = scalbn(
            p * ws->gDD[mu][nu] + (shifted[mu] * ws->vD[nu] + shifted[nu] * ws->vD[mu]),
            exponent);
      if(!isfinite(ws->PthinDD[mu][nu]) || !isfinite(ws->PthickDD[mu][nu])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }

  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_minerbo_decomposition(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      double Pthin[3][3],
      double Pthick[3][3]) {
  if(m1_params == NULL || metric == NULL || prims == NULL || rad_state == NULL
     || Pthin == NULL || Pthick == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(m1_params, metric, rad_state, 128.0, NULL);
  if(error != ghl_success) {
    return error;
  }
  minerbo_workspace ws;
  error = build_minerbo_workspace(metric, prims, rad_state, &ws, NULL, false);
  if(error != ghl_success) {
    return error;
  }
  double thin_candidate[3][3], thick_candidate[3][3];
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      thin_candidate[i][j] = 0.0;
      thick_candidate[i][j] = 0.0;
      for(int k = 0; k < 3; ++k) {
        for(int l = 0; l < 3; ++l) {
          thin_candidate[i][j] += ghl_m1_tensor_term(
                metric->gammaUU[i][k], metric->gammaUU[j][l], ws.PthinDD[k + 1][l + 1]);
          thick_candidate[i][j] += ghl_m1_tensor_term(
                metric->gammaUU[i][k], metric->gammaUU[j][l], ws.PthickDD[k + 1][l + 1]);
        }
      }
    }
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      Pthin[i][j] = thin_candidate[i][j];
      Pthick[i][j] = thick_candidate[i][j];
    }
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_closure_private_evaluate_invariant(
      const double J,
      const double H2,
      const double scale,
      const double xi,
      double *const H2_clipped,
      double *const residual,
      double *const normalized_residual,
      double *const physical_xi) {
  if(!isfinite(J) || J <= 0.0) {
    return ghl_error_m1_invalid_state;
  }
  const double h2_tolerance = 1024.0 * DBL_EPSILON * scale;
  if(!isfinite(H2) || H2 < -h2_tolerance) {
    return ghl_error_m1_invalid_state;
  }
  const double clipped_H2 = fmax(H2, 0.0);
  if(!isfinite(scale) || !(scale > 0.0)) {
    return ghl_error_m1_invalid_state;
  }

  const double candidate_residual = J * J * xi * xi - clipped_H2;
  /* In production, scale=max(J^2,abs(H2)) and xi is in [0,1], so both
   * residual terms are bounded by scale and this quotient cannot overflow. */
  const double candidate_normalized_residual = fabs(candidate_residual) / scale;
  const double candidate_physical_xi = sqrt(clipped_H2) / J;
  if(!isfinite(candidate_physical_xi)) {
    return ghl_error_m1_invalid_state;
  }
  *H2_clipped = clipped_H2;
  *residual = candidate_residual;
  *normalized_residual = candidate_normalized_residual;
  *physical_xi = candidate_physical_xi;
  return ghl_success;
}

static ghl_error_codes_t evaluate_lowered_pressure(
      const double PDD[4][4],
      const double J,
      const double H2,
      const double scale,
      const double xi,
      const double chi,
      ghl_m1_closure_evaluation *const evaluation) {
  ghl_m1_closure_evaluation candidate = { 0 };
  double H2_clipped;
  const ghl_error_codes_t error = ghl_m1_closure_private_evaluate_invariant(
        J, H2, scale, xi, &H2_clipped, &candidate.residual,
        &candidate.normalized_residual, &candidate.physical_xi);
  if(error != ghl_success) {
    return error;
  }
  (void)H2_clipped;
  candidate.chi = chi;
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      candidate.P[i][j] = PDD[i + 1][j + 1];
    }
  }
  *evaluation = candidate;
  return ghl_success;
}

/* The scalar root search carries the covariant spatial pressure with its
 * residual. Only the selected trial needs a raised, trace-checked tensor.
 * Keep the original contraction order, including for endpoint fallbacks. */
static void raise_minerbo_pressure(
      const ghl_metric_quantities *metric,
      double energy_scale,
      double W,
      ghl_m1_closure_evaluation *evaluation) {
  double P[3][3];
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      P[i][j] = 0.0;
      for(int k = 0; k < 3; ++k) {
        for(int l = 0; l < 3; ++l) {
          P[i][j] += ghl_m1_tensor_term(
                metric->gammaUU[i][k], metric->gammaUU[j][l], evaluation->P[k][l]);
        }
      }
    }
  }
  /* Restore the energy trace within the boost-dependent roundoff
   * allowance. The tensor validator checks larger discrepancies. */
  double trace_acc = 0.0;
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      trace_acc += metric->gammaDD[i][j] * P[i][j];
    }
  }
  const double trace_error = energy_scale - trace_acc;
  const double trace_envelope = 256.0 * DBL_EPSILON * (1.0 + 4.0 * W * W)
                                * fmax(fabs(trace_acc), energy_scale);
  /* Adding a one-ulp trace error isotropically can overwhelm the small
   * transverse pressure of a narrow beam. Keep those components intact. */
  if(fabs(trace_error) > 4.0 * DBL_EPSILON * energy_scale
     && fabs(trace_error) <= trace_envelope) {
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        P[i][j] += (trace_error / 3.0) * metric->gammaUU[i][j];
      }
    }
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = i + 1; j < 3; ++j) {
      const double symmetric = 0.5 * (P[i][j] + P[j][i]);
      P[i][j] = symmetric;
      P[j][i] = symmetric;
    }
  }
  memcpy(evaluation->P, P, sizeof P);
}

ghl_error_codes_t ghl_m1_closure_private_finish_evaluation(
      const ghl_metric_quantities *const metric,
      const double PDD[4][4],
      const double energy_scale,
      const double W,
      const double J,
      const double H2,
      const double scale,
      const double xi,
      const double chi,
      ghl_m1_closure_evaluation *const evaluation) {
  const ghl_error_codes_t error
        = evaluate_lowered_pressure(PDD, J, H2, scale, xi, chi, evaluation);
  if(error == ghl_success) {
    raise_minerbo_pressure(metric, energy_scale, W, evaluation);
  }
  return error;
}

/* Orthogonality gives H_n = -V_i H^i. For a large boost the
 * longitudinal part of H_i H^i survives with weight 1/W^2. Evaluate
 * it separately to avoid subtracting two nearly equal squares. */
static double boosted_flux_norm_squared(
      const ghl_metric_quantities *metric,
      const double VU[3],
      const double VD[3],
      double W,
      const double HU[3]) {
  const double v2 = 1.0 - 1.0 / SQR(W);
  const double parallel = ghl_m1_compensated_dot3(VD, HU) / v2;
  double transverse[3];
  for(int i = 0; i < 3; ++i) {
    transverse[i] = fma(-parallel, VU[i], HU[i]);
  }
  return ghl_compute_vec2_from_vec3D(metric->gammaDD, transverse)
         + v2 * SQR(parallel / W);
}

static double
minerbo_flux_norm_squared(const minerbo_workspace *ws, const double HU[3]) {
  /* Keep the primary root's residual gate at the binary64 light cone. */
  if(ws->W > 2.0 && 1.0 / SQR(ws->W) > DBL_EPSILON) {
    return boosted_flux_norm_squared(ws->metric, ws->VU, ws->VD, ws->W, HU);
  }
  double Hn = 0.0, H2 = 0.0;
  for(int i = 0; i < 3; ++i) {
    Hn -= ws->VD[i] * HU[i];
    for(int j = 0; j < 3; ++j) {
      H2 += ws->metric->gammaDD[i][j] * HU[i] * HU[j];
    }
  }
  return H2 - Hn * Hn;
}

static ghl_error_codes_t evaluate_minerbo(
      minerbo_workspace *restrict ws,
      const double xi,
      ghl_m1_closure_evaluation *restrict evaluation) {
  /* Every caller supplies an endpoint or an iterate inside [0,1]. */
  const double chi = minerbo_chi(xi);
  /* minerbo_chi maps that closed interval into [1/3,1]. */
  const double dthin = 0.5 * (3.0 * chi - 1.0);
  const double dthick = 1.5 * (1.0 - chi);

  double PDD[4][4] = { { 0.0 } };
  const double energy_scale = ws->rad_state->E;
  for(int mu = 0; mu < 4; ++mu) {
    for(int nu = 0; nu < 4; ++nu) {
      const double thin = ws->PthinDD[mu][nu], thick = ws->PthickDD[mu][nu];
      PDD[mu][nu] = ws->aligned_boost && dthin > 0.5 ? fma(dthick, thick - thin, thin)
                                                     : dthin * thin + dthick * thick;
      const double stress = energy_scale * ws->nD[mu] * ws->nD[nu]
                            + ws->FD[mu] * ws->nD[nu] + ws->nD[mu] * ws->FD[nu]
                            + PDD[mu][nu];
      if(!isfinite(stress)) {
        return ghl_error_m1_invalid_state;
      }
    }
  }

  const bool scaled_energy = ws->scaled_residual;
  double J = 0.0;
  double H2 = 0.0;
  double scale = 0.0;
  double F_con[3];
  memcpy(F_con, ws->FU, sizeof F_con);
  if(ws->FD[1] == 0.0 && ws->FD[2] == 0.0 && ws->FD[3] == 0.0 && ws->W * ws->W > 1.5) {
    /* At zero flux H is parallel to V. With q=1/W^2 the thick
     * longitudinal pressure is E(3q-2)/(2+q) and the thin dyad vanishes.
     * Form H^2 = v^2 (J + P_parallel)^2 without subtracting O(W^2 J^2). */
    const double q = 1.0 / (ws->W * ws->W);
    const double E = scaled_energy ? 1.0 : energy_scale;
    J = E * (dthin / q + dthick * 3.0 * (2.0 - q) / (2.0 + q));
    H2 = (1.0 - q) * SQR(E * (dthin / q + dthick * 4.0 / (2.0 + q)));
    scale = fmax(J * J, H2);
  }
  else if(ws->aligned_boost) {
    /* Boost each basis before interpolation. Contracting a rounded
     * pressure loses the small E - 2 F.V + P(V,V) in a fast flow.
     * In units of E let A = 1 - F.V/E and D = 1 - F^2/E^2.
     * Then q J_thin = A^2 + D (1-A)^2/(1-D), q = 1/W^2. */
    const double A = ws->energy_gap, D = ws->flux_deficit;
    const double q = 1.0 / SQR(ws->W);
    const double thin_J = (SQR(A) + D * SQR(1.0 - A) / (1.0 - D)) / q;
    const double thick_Jo3 = ws->thick_pressure;
    J = dthin * thin_J + dthick * 3.0 * thick_Jo3;
    double HU[3];
    for(int i = 0; i < 3; ++i) {
      const double F = F_con[i] / energy_scale;
      const double thin_H = ws->W * fma(F, (A - D) / (1.0 - D), -thin_J * ws->VU[i]);
      const double thick_H = fma(-ws->W * ws->VU[i], A + thick_Jo3, F / ws->W);
      HU[i] = dthin * thin_H + dthick * thick_H;
    }
    /* At the thick endpoint, cancellation in H can otherwise send
     * an isotropic state to the streaming root at large W. */
    H2 = xi == 0.0 && ws->isotropic_flux ? 0.0 : minerbo_flux_norm_squared(ws, HU);
    scale = fmax(J * J, fabs(H2));
  }
  else if(xi == 0.0) {
    /* Recover the thick moments directly from E/F, not by boosting the
     * rounded pressure back: that contraction amplifies pressure roundoff
     * by W^2 and can miss an otherwise acceptable zero endpoint. Work in
     * units of E so both energy-square limits use the same endpoint rule. */
    double FdotV_over_E = 0.0;
    for(int i = 0; i < 3; ++i) {
      FdotV_over_E += (ws->FD[i + 1] / energy_scale) * ws->VU[i];
    }
    const double inverse_W2 = 1.0 / (ws->W * ws->W);
    const double E_minus_FdotV_over_E = 1.0 - FdotV_over_E;
    const double Jo3_over_E
          = (2.0 * E_minus_FdotV_over_E - inverse_W2) / (2.0 + inverse_W2);
    J = 3.0 * Jo3_over_E;
    double HU_over_E[3];
    for(int i = 0; i < 3; ++i) {
      HU_over_E[i]
            = fma(-ws->W * ws->VU[i], E_minus_FdotV_over_E + Jo3_over_E,
                  F_con[i] / energy_scale / ws->W);
    }
    H2 = minerbo_flux_norm_squared(ws, HU_over_E);
    if(!scaled_energy) {
      /* Brent compares signed residuals from different trial points. Keep
       * the same physical units as the non-endpoint evaluations. */
      J *= energy_scale;
      H2 = (H2 * energy_scale) * energy_scale;
    }
    scale = fmax(J * J, fabs(H2));
  }
  else if(!scaled_energy) {
    double FdotV_acc = 0.0;
    double PVV_acc = 0.0;
    for(int i = 0; i < 3; ++i) {
      FdotV_acc += ws->FD[i + 1] * ws->VU[i];
      for(int j = 0; j < 3; ++j) {
        PVV_acc += PDD[i + 1][j + 1] * ws->VU[i] * ws->VU[j];
      }
    }
    const double FdotV = FdotV_acc;
    const double PVV = PVV_acc;
    const double W2 = ws->W * ws->W;
    J = W2 * (energy_scale - 2.0 * FdotV + PVV);

    double HU[3] = { 0.0, 0.0, 0.0 };
    for(int i = 0; i < 3; ++i) {
      double PijVj_acc = 0.0;
      for(int j = 0; j < 3; ++j) {
        for(int k = 0; k < 3; ++k) {
          PijVj_acc += ws->metric->gammaUU[i][k] * PDD[k + 1][j + 1] * ws->VU[j];
        }
      }
      HU[i] = ws->W * (F_con[i] - PijVj_acc - J * ws->VU[i]);
    }
    H2 = minerbo_flux_norm_squared(ws, HU);
    /* The residual J^2 xi^2 - H^2 is bounded by J^2 (H <= J), and J can be
     * far below E for flux along a fast flow, so J^2 is the natural scale. */
    scale = fmax(J * J, fabs(H2));
  }
  else {
    /* The comoving consistency equation is homogeneous in radiation energy.
     * Evaluate it after dividing the stress tensor by E so its residual scale
     * remains representable when E^2 underflows or overflows. */
    for(int i = 0; i < 3; ++i) {
      F_con[i] /= energy_scale;
    }
    double FdotV_over_E_acc = 0.0;
    double PVV_over_E_acc = 0.0;
    for(int i = 0; i < 3; ++i) {
      FdotV_over_E_acc += F_con[i] * ws->VD[i];
      for(int j = 0; j < 3; ++j) {
        PVV_over_E_acc += (PDD[i + 1][j + 1] / energy_scale) * ws->VU[i] * ws->VU[j];
      }
    }
    const double W2 = ws->W * ws->W;
    J = W2 * (1.0 - 2.0 * FdotV_over_E_acc + PVV_over_E_acc);

    double HU_over_E[3] = { 0.0, 0.0, 0.0 };
    for(int i = 0; i < 3; ++i) {
      double PijVj_over_E_acc = 0.0;
      for(int j = 0; j < 3; ++j) {
        for(int k = 0; k < 3; ++k) {
          PijVj_over_E_acc += ws->metric->gammaUU[i][k]
                              * (PDD[k + 1][j + 1] / energy_scale) * ws->VU[j];
        }
      }
      HU_over_E[i] = ws->W * (F_con[i] - PijVj_over_E_acc - J * ws->VU[i]);
    }
    H2 = minerbo_flux_norm_squared(ws, HU_over_E);
    scale = fmax(J * J, fabs(H2));
  }
  /* A boost can make J^2 subnormal even when E^2 is normal. Restart
   * in units of E before a rounded-zero H^2 selects the thick endpoint. */
  if(!scaled_energy
     && (!isfinite(J) || !isfinite(H2) || !isfinite(scale) || scale < DBL_MIN)) {
    ws->scaled_residual = true;
    return ghl_error_m1_invalid_state;
  }
  return evaluate_lowered_pressure(PDD, J, H2, scale, xi, chi, evaluation);
}

ghl_error_codes_t ghl_m1_closure_private_eulerian_pressure(
      const ghl_metric_quantities *metric,
      const ghl_m1_rad_state *rad_state,
      const double flux_factor,
      double P[3][3],
      double *restrict chi_out) {
  /* This is an admissibility fallback only. The primary closure remains the
   * covariant four-dimensional Minerbo construction above. The public closure
   * entry validated this metric and realizability state and supplied that
   * validation's flux factor, already bounded by the tolerated cone. */

  double direction[3] = { 0.0, 0.0, 0.0 };
  double F_scale = 0.0;
  for(int i = 0; i < 3; ++i) {
    F_scale = fmax(F_scale, fabs(rad_state->F[i]));
  }
  if(F_scale > 0.0) {
    double F_scaled[3], F_scaled_con[3];
    for(int i = 0; i < 3; ++i) {
      F_scaled[i] = rad_state->F[i] / F_scale;
    }
    ghl_raise_lower_vector_3D(metric->gammaUU, F_scaled, F_scaled_con);
    double scaled_norm_sq = 0.0;
    for(int i = 0; i < 3; ++i) {
      scaled_norm_sq += F_scaled[i] * F_scaled_con[i];
    }
    /* The validated finite SPD metric makes this normalized norm positive. */
    const double scaled_norm = sqrt(scaled_norm_sq);
    for(int i = 0; i < 3; ++i) {
      direction[i] = F_scaled_con[i] / scaled_norm;
    }
  }

  return ghl_m1_closure_private_construct_eulerian_pressure(
        rad_state->E, metric->gammaUU, flux_factor, direction, P, chi_out);
}

ghl_error_codes_t ghl_m1_closure_private_construct_eulerian_pressure(
      const double energy,
      const double gammaUU[3][3],
      const double flux_factor,
      const double direction[3],
      double P[3][3],
      double *const chi_out) {
  const double chi = minerbo_chi(fmin(flux_factor, 1.0));
  const double dthin = 0.5 * (3.0 * chi - 1.0);
  const double dthick = 1.5 * (1.0 - chi);
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      /* Parenthesize the dyad. Multiplication associates left to right, so
       * dthin*d[i]*d[j] evaluates as (dthin*d[i])*d[j], which does not equal
       * (dthin*d[j])*d[i]. Grouping the commutative factor first keeps this
       * term bit-identical under an index swap. */
      P[i][j] = energy
                * (dthin * (direction[i] * direction[j]) + dthick * gammaUU[i][j] / 3.0);
      if(!isfinite(P[i][j])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }
  /* Symmetrize exactly, as the primary construction in evaluate_minerbo does.
   * The grouping above removes the association-order asymmetry, but the metric
   * validator accepts a gammaUU that is symmetric only to its 64*DBL_EPSILON
   * bound, so a caller metric can still leak asymmetry into the thick term.
   * The published tensor must satisfy the symmetry invariant exactly. */
  for(int i = 0; i < 3; ++i) {
    for(int j = i + 1; j < 3; ++j) {
      const double symmetric = 0.5 * (P[i][j] + P[j][i]);
      P[i][j] = symmetric;
      P[j][i] = symmetric;
    }
  }
  *chi_out = chi;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_closure_private_finalize_fallback(
      const ghl_error_codes_t conversion_error,
      const ghl_m1_comoving *const comoving,
      const ghl_m1_closure *const candidate,
      ghl_m1_closure *const closure) {
  if(conversion_error != ghl_success || comoving->J <= 0.0) {
    return ghl_error_m1_invalid_state;
  }

  double xi;
  if(comoving->J >= sqrt(DBL_MIN) && comoving->J <= sqrt(DBL_MAX)) {
    double H2_acc = -comoving->Hn * comoving->Hn;
    for(int i = 0; i < 3; ++i) {
      H2_acc += comoving->HD[i] * comoving->HU[i];
    }
    const double H2 = H2_acc;
    const double scale = fmax(comoving->J * comoving->J, fabs(H2));
    const double tolerance = 1024.0 * DBL_EPSILON * scale;
    /* The bounded J range and finite H2 imply a finite, positive scale. */
    if(!isfinite(H2) || H2 < -tolerance) {
      return ghl_error_m1_invalid_state;
    }
    xi = sqrt(fmax(H2, 0.0)) / comoving->J;
  }
  else {
    /* The fallback uses the same homogeneous normalization as the primary
     * residual, avoiding J^2 underflow or overflow in its admissibility check. */
    const double Hn_over_J = comoving->Hn / comoving->J;
    double H2_scaled_acc = -Hn_over_J * Hn_over_J;
    for(int i = 0; i < 3; ++i) {
      const double HD_over_J = comoving->HD[i] / comoving->J;
      const double HU_over_J = comoving->HU[i] / comoving->J;
      H2_scaled_acc += HD_over_J * HU_over_J;
    }
    const double H2_scaled = H2_scaled_acc;
    const double scale = fmax(1.0, fabs(H2_scaled));
    const double tolerance = 1024.0 * DBL_EPSILON * scale;
    /* Once H2_scaled is finite, max(1,abs(H2_scaled)) is finite and positive. */
    if(!isfinite(Hn_over_J) || !isfinite(H2_scaled) || H2_scaled < -tolerance) {
      return ghl_error_m1_invalid_state;
    }
    xi = sqrt(fmax(H2_scaled, 0.0));
  }
  /* The two guarded square-root paths produce a finite xi: ordinary J is at
   * least sqrt(DBL_MIN), while scaled xi is the square root of finite H2. */
  if(xi > 1.0 + 1024.0 * DBL_EPSILON) {
    return ghl_error_m1_invalid_state;
  }

  /* Keep failed fallback construction transactional for the public caller. */
  ghl_m1_closure result = *candidate;
  result.xi = fmin(xi, 1.0);
  *closure = result;
  return ghl_success;
}

static ghl_error_codes_t publish_eulerian_minerbo_fallback(
      const ghl_m1_parameters *restrict m1_params,
      const minerbo_workspace *restrict ws,
      const double flux_factor,
      ghl_m1_closure *restrict closure) {
  ghl_m1_closure candidate = { 0 };
  ghl_error_codes_t error = ghl_m1_closure_private_eulerian_pressure(
        ws->metric, ws->rad_state, flux_factor, candidate.P, &candidate.chi);
  if(error != ghl_success) {
    return error;
  }

  return ghl_m1_closure_private_publish_fallback(
        m1_params, ws->metric, ws->prims, ws->rad_state, &candidate, closure);
}

ghl_error_codes_t ghl_m1_closure_private_publish_fallback(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure *restrict candidate,
      ghl_m1_closure *restrict closure) {
  ghl_error_codes_t error
        = ghl_m1_validate_closure_covariance_psd(metric, rad_state, candidate);
  if(error != ghl_success) {
    return error;
  }

  /* The fallback has no scalar four-dimensional root. The endpoint status and
   * compatibility bit make that fact observable to source/update callers. */
  candidate->root_residual = 0.0;
  candidate->root_iterations = 0;
  candidate->solve_status = ghl_m1_closure_solve_endpoint_fallback;
  candidate->four_point_compatibility = false;

  ghl_m1_comoving comoving;
  double V_con[3], V_cov[3], W;
  error = ghl_m1_compute_comoving_moments_validated(
        m1_params, metric, prims, rad_state, candidate, &comoving, V_con, V_cov, &W);
  /* At high W the separate terms H_i H^i and Hn^2 are much larger
   * than their difference. Normalize first so J^2 need not fit. */
  if(error == ghl_success && comoving.J > 0.0 && W > 2.0) {
    double reduced[3];
    for(int i = 0; i < 3; ++i) {
      reduced[i] = comoving.HU[i] / comoving.J;
    }
    const double xi = sqrt(boosted_flux_norm_squared(metric, V_con, V_cov, W, reduced));
    if(!isfinite(xi) || xi > 1.0 + 1024.0 * DBL_EPSILON) {
      return ghl_error_m1_invalid_state;
    }
    candidate->xi = fmin(xi, 1.0);
    *closure = *candidate;
    return ghl_success;
  }
  /* The comoving-moment call already validated this unchanged tensor. */
  return ghl_m1_closure_private_finalize_fallback(error, &comoving, candidate, closure);
}

ghl_error_codes_t ghl_m1_closure_private_check_residual_gate(
      const double normalized_residual,
      const double residual_tolerance) {
  if(normalized_residual > residual_tolerance) {
    return ghl_error_m1_closure_residual_too_large;
  }
  return ghl_success;
}

static ghl_error_codes_t publish_minerbo(
      const ghl_m1_parameters *restrict m1_params,
      const minerbo_workspace *restrict ws,
      const double flux_factor,
      const ghl_m1_closure_evaluation *restrict evaluation,
      const int iterations,
      const ghl_m1_closure_solve_status_t status,
      const double residual_tolerance,
      ghl_m1_closure *restrict closure) {
  ghl_m1_closure candidate = { 0 };
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      candidate.P[i][j] = evaluation->P[i][j];
    }
  }
  candidate.chi = evaluation->chi;
  candidate.root_residual = evaluation->normalized_residual;
  candidate.root_iterations = iterations;
  candidate.solve_status = status;
  candidate.four_point_compatibility = true;
  ghl_error_codes_t error = ghl_m1_closure_private_check_residual_gate(
        candidate.root_residual, residual_tolerance);
  if(error != ghl_success) {
    return error;
  }
  /* For v^2 > 1/3 the zero-flux thick longitudinal pressure is
   * negative. No blend with the zero thin dyad can be admissible,
   * even if the high-W trace correction masks the missing trace. */
  if(ws->W * ws->W > 1.5 && ws->FD[1] == 0.0 && ws->FD[2] == 0.0 && ws->FD[3] == 0.0) {
    return publish_eulerian_minerbo_fallback(m1_params, ws, flux_factor, closure);
  }
  error = ghl_m1_validate_closure_tensor_psd(ws->metric, &candidate);
  if(error != ghl_success) {
    return publish_eulerian_minerbo_fallback(m1_params, ws, flux_factor, closure);
  }
  error = ghl_m1_validate_closure_covariance_psd(ws->metric, ws->rad_state, &candidate);
  if(error != ghl_success) {
    return publish_eulerian_minerbo_fallback(m1_params, ws, flux_factor, closure);
  }
  error = ghl_m1_validate_closure_tensor(ws->metric, ws->rad_state, &candidate);
  if(error != ghl_success) {
    /* With an exactly zero Eulerian flux, the covariant thin dyad is exactly
     * zero.  A moving fluid can then make the primary candidate fail the
     * pressure-trace invariant even though the Eulerian Minerbo tensor is
     * admissible.  Reuse that established admissibility fallback for this
     * exceptional state; no finite-flux cutoff belongs here. */
    if(ws->rad_state->F[0] == 0.0 && ws->rad_state->F[1] == 0.0
       && ws->rad_state->F[2] == 0.0) {
      error = publish_eulerian_minerbo_fallback(m1_params, ws, flux_factor, closure);
      if(error == ghl_success) {
        return ghl_success;
      }
    }
    return error;
  }
  /* Use the same roundoff allowance as the fallback closure. */
  if(evaluation->physical_xi > 1.0 + 1024.0 * DBL_EPSILON) {
    return ghl_error_m1_invalid_state;
  }
  candidate.xi = fmin(evaluation->physical_xi, 1.0);
  *closure = candidate;
  return ghl_success;
}

/* Project the two pressure bases once. For B_i = (F_i - P_ij V^j)/E,
 * J/E = W^2 (1 - F.V/E - B.V), H_i/E = W (B_i - J V_i/E).
 * Both projections are affine in the thin weight. Contract H with
 * gamma^ij - V^i V^j to retain accuracy near the diffusion limit. */
static ghl_m1_minerbo_polynomial minerbo_polynomial(const minerbo_workspace *ws) {
  const double E = ws->rad_state->E;
  double B[3], dB[3], a = 1.0, b = 0.0;
  for(int i = 0; i < 3; ++i) {
    double thick = 0.0, thin = 0.0;
    for(int j = 0; j < 3; ++j) {
      thick += ws->PthickDD[i + 1][j + 1] * ws->VU[j];
      thin += ws->PthinDD[i + 1][j + 1] * ws->VU[j];
    }
    B[i] = (ws->FD[i + 1] - thick) / E;
    dB[i] = (thick - thin) / E;
    a -= (ws->FD[i + 1] / E + B[i]) * ws->VU[i];
    b -= dB[i] * ws->VU[i];
  }
  ghl_m1_minerbo_polynomial p = { a * SQR(ws->W), b * SQR(ws->W), 0, 0, 0 };
  double H[3], dH[3];
  for(int i = 0; i < 3; ++i) {
    H[i] = ws->W * (B[i] - p.j * ws->VD[i]);
    dH[i] = ws->W * (dB[i] - p.dj * ws->VD[i]);
  }
  for(int i = 0; i < 3; ++i) {
    double u = 0.0, du = 0.0;
    for(int j = 0; j < 3; ++j) {
      const double g = ws->metric->gammaUU[i][j] - ws->VU[i] * ws->VU[j];
      u += g * H[j];
      du += g * dH[j];
    }
    p.h += H[i] * u;
    p.dh += 2.0 * dH[i] * u;
    p.hh += dH[i] * du;
  }
  return p;
}

static bool minerbo_regular_root(
      const ghl_m1_parameters *params,
      minerbo_workspace *ws,
      double flux_factor,
      ghl_m1_closure_root_result *root) {
  if(ws->scaled_residual || ws->W > 1.25 || params->closure_root_max_iterations != 100
     || params->closure_root_tolerance != 1.e-12
     || params->closure_root_residual_tolerance != 1.e-10
     || flux_factor >= 1.0 - 1.e-10) {
    return false;
  }
  double xi = flux_factor;
  int iterations = 0;
  if(ws->VU[0] != 0.0 || ws->VU[1] != 0.0 || ws->VU[2] != 0.0 || ws->W != 1.0) {
    iterations = ghl_m1_minerbo_propose(minerbo_polynomial(ws), &xi);
    if(!iterations) {
      return false;
    }
  }
  else if(xi < 1.e-5 && (ws->FD[1] != 0 || ws->FD[2] != 0 || ws->FD[3] != 0)) {
    return false;
  }
  /* Check the original tensor equation independently before publication.
   * A failed trial must not change the scale used at the Brent endpoints. */
  const ghl_error_codes_t error = evaluate_minerbo(ws, xi, &root->evaluation);
  ws->scaled_residual = false;
  if(error != ghl_success
     || !(root->evaluation.normalized_residual
          <= fmin(params->closure_root_residual_tolerance, 1.e-14 * xi))) {
    return false;
  }
  root->xi = xi;
  root->iterations = iterations;
  root->status = ghl_m1_closure_solve_converged;
  return true;
}

ghl_error_codes_t ghl_m1_closure_private_solve_root(
      const ghl_m1_parameters *const params,
      const ghl_m1_closure_evaluator evaluate,
      void *const context,
      ghl_m1_closure_root_result *const root) {
  ghl_m1_closure_evaluation evaluation0, evaluation1;
  ghl_error_codes_t error = evaluate(context, 0.0, &evaluation0);
  if(error != ghl_success) {
    return error;
  }
  error = evaluate(context, 1.0, &evaluation1);
  if(error != ghl_success) {
    return error;
  }

  ghl_m1_closure_root_result candidate = { 0 };
  /* Endpoint roots are judged on the residual normalized by max(J^2, |H2|). */
  const double endpoint_roundoff = 1024.0 * DBL_EPSILON;
  if(evaluation0.normalized_residual <= endpoint_roundoff
     || evaluation1.normalized_residual <= endpoint_roundoff) {
    const bool use_first = evaluation0.normalized_residual <= endpoint_roundoff;
    candidate.xi = use_first ? 0.0 : 1.0;
    candidate.status = ghl_m1_closure_solve_converged;
    candidate.evaluation = use_first ? evaluation0 : evaluation1;
  }
  else if(signbit(evaluation0.residual) == signbit(evaluation1.residual)) {
    const bool use_first
          = evaluation0.normalized_residual <= evaluation1.normalized_residual;
    candidate.xi = use_first ? 0.0 : 1.0;
    candidate.status = ghl_m1_closure_solve_endpoint_fallback;
    candidate.evaluation = use_first ? evaluation0 : evaluation1;
  }
  else {
    /* Use the canonical bracketed root contract for the full
     * four-dimensional closure. */
    double a = 0.0, b = 1.0, c = 1.0;
    double fa = evaluation0.residual;
    double fb = evaluation1.residual;
    double fc = evaluation1.residual;
    ghl_m1_closure_evaluation evaluation_a = evaluation0;
    ghl_m1_closure_evaluation evaluation_b = evaluation1;
    ghl_m1_closure_evaluation evaluation_c = evaluation1;
    double d = b - a, e = d;
    candidate.status = ghl_m1_closure_solve_iteration_exhausted;
    for(candidate.iterations = 0;
        candidate.iterations < params->closure_root_max_iterations;
        ++candidate.iterations) {
      if((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {
        c = a;
        fc = fa;
        evaluation_c = evaluation_a;
        d = b - a;
        e = d;
      }
      if(fabs(fc) < fabs(fb)) {
        /* Sequential updates preserve Brent's a=b; b=c; c=a invariant. */
        a = b;
        fa = fb;
        evaluation_a = evaluation_b;
        b = c;
        fb = fc;
        evaluation_b = evaluation_c;
        c = a;
        fc = fa;
        evaluation_c = evaluation_a;
      }
      const double tol
            = 2.0 * DBL_EPSILON * fabs(b) + 0.5 * params->closure_root_tolerance;
      const double midpoint = 0.5 * (c - b);
      /* A requested interval tolerance below the double spacing near b
       * cannot be met; accept the bracket once it reaches that spacing. */
      if(fabs(midpoint) <= params->closure_root_tolerance
         || fabs(midpoint) <= 2.0 * DBL_EPSILON * fabs(b) || fb == 0.0) {
        candidate.xi = b;
        candidate.status = ghl_m1_closure_solve_converged;
        ++candidate.iterations;
        candidate.evaluation = evaluation_b;
        break;
      }
      if(fabs(e) >= tol && fabs(fa) > fabs(fb)) {
        const double s = fb / fa;
        double p, q;
        if(a == c) {
          p = 2.0 * midpoint * s;
          q = 1.0 - s;
        }
        else {
          const double q1 = fa / fc;
          const double r = fb / fc;
          p = s * (2.0 * midpoint * q1 * (q1 - r) - (b - a) * (r - 1.0));
          q = (q1 - 1.0) * (r - 1.0) * (s - 1.0);
        }
        if(p > 0.0) {
          q = -q;
        }
        else {
          p = -p;
        }
        const double accept_bound = 3.0 * midpoint * q - fabs(tol * q);
        const double interpolation_bound = fmin(accept_bound, fabs(e * q));
        /* q == 0 makes the bound zero; nonnegative 2*p already rejects it. */
        if(2.0 * p < interpolation_bound) {
          e = d;
          d = p / q;
        }
        else {
          d = midpoint;
          e = midpoint;
        }
      }
      else {
        d = midpoint;
        e = midpoint;
      }
      a = b;
      fa = fb;
      evaluation_a = evaluation_b;
      /* Splitting the ternary keeps the branch record honest: both arms add
       * to b in the same order, and the optimized merged ternary edges are
       * not separately executable. */
      if(fabs(d) > tol) {
        b += d;
      }
      else {
        b += copysign(tol, midpoint);
      }
      ghl_m1_closure_evaluation next_evaluation;
      error = evaluate(context, b, &next_evaluation);
      if(error != ghl_success) {
        return error;
      }
      evaluation_b = next_evaluation;
      fb = evaluation_b.residual;
    }
    if(candidate.status == ghl_m1_closure_solve_iteration_exhausted) {
      candidate.xi = b;
      candidate.evaluation = evaluation_b;
    }
  }

  *root = candidate;
  return ghl_success;
}

static ghl_error_codes_t evaluate_workspace_minerbo(
      void *const context,
      const double xi,
      ghl_m1_closure_evaluation *const evaluation) {
  return evaluate_minerbo(context, xi, evaluation);
}

static ghl_error_codes_t ghl_m1_compute_closure_minerbo_internal(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure *restrict closure,
      ghl_m1_collision_geometry *geometry,
      ghl_m1_collision_species_prepared *species) {
  if(m1_params == NULL || metric == NULL || prims == NULL || rad_state == NULL
     || closure == NULL) {
    return ghl_error_m1_null_pointer;
  }
  double flux_factor = 0.0;
  ghl_error_codes_t error = ghl_m1_validate_realizability_state_flux(
        m1_params, metric, rad_state, 128.0, NULL, &flux_factor);
  if(error != ghl_success) {
    return error;
  }

  minerbo_workspace ws;
  /* The exact beam endpoint uses only spatial pressures. Its time
   * components can overflow even when the spatial dyad is finite. */
  const bool null_beam = fabs(flux_factor - 1.0) <= 8.0 * DBL_EPSILON
                         && ghl_m1_is_null_beam(metric, rad_state);
  error = build_minerbo_workspace(metric, prims, rad_state, &ws, geometry, null_beam);
  if(error != ghl_success) {
    return error;
  }

  if(rad_state->E == 0.0) {
    /* Realizability established zero flux. The stress tensor is exactly
     * zero, and a normalized Minerbo root is undefined at J=0. */
    *closure = (ghl_m1_closure){ .chi = minerbo_chi(0.0),
                                 .solve_status = ghl_m1_closure_solve_converged,
                                 .four_point_compatibility = true };
  }
  else if(null_beam && 1.0 / (ws.W * ws.W) > DBL_EPSILON) {
    /* The thin dyad is the exact endpoint. Boosting it back to form
     * E - 2 F.V + P(V,V) loses (1 - |V|)^2 for a fast aligned flow.
     * Retain the full comoving admissibility check when 1 - V^2 is
     * within machine epsilon of the light cone. */
    ghl_m1_closure_evaluation beam = { .chi = 1.0, .physical_xi = 1.0 };
    /* For a null beam P^ij = F^i F^j/E. Normalizing the spatial dyad
     * by F_0 introduces shift-dependent rounding amplified by W^2. */
    double F_con[3];
    for(int i = 0; i < 3; ++i) {
      F_con[i] = ghl_m1_compensated_dot3(metric->gammaUU[i], rad_state->F);
    }
    for(int i = 0; i < 3; ++i) {
      for(int j = i; j < 3; ++j) {
        const double component = F_con[i] * (F_con[j] / rad_state->E);
        beam.P[i][j] = beam.P[j][i] = component;
      }
    }
    error = publish_minerbo(
          m1_params, &ws, flux_factor, &beam, 0, ghl_m1_closure_solve_converged,
          m1_params->closure_root_residual_tolerance, closure);
    if(error != ghl_success) {
      return error;
    }
  }
  else {
    /* Select one residual representation for the entire bracket. */
    const double q = 1.0 / SQR(ws.W);
    ws.aligned_boost = false;
    if(q > DBL_EPSILON && q < 0.25 && flux_factor > 0.5) {
      ws.energy_gap = ghl_m1_beam_factor(metric, prims, rad_state, ws.VU);
      if(ws.energy_gap < 0.125) {
        ws.flux_deficit = ghl_m1_flux_squared_deficit(metric, rad_state);
        ws.aligned_boost = true;
      }
    }
    const bool initially_scaled = ws.aligned_boost || rad_state->E < sqrt(DBL_MIN)
                                  || rad_state->E > sqrt(DBL_MAX);
    /* The raised Eulerian flux is independent of the trial pressure. */
    for(int i = 0; i < 3; ++i) {
      ws.FU[i] = ghl_m1_compensated_dot3(metric->gammaUU[i], rad_state->F);
    }
    ws.scaled_residual = initially_scaled;
    ghl_m1_closure_root_result root;
    /* Preserve Brent rounding in the public stress-energy and transport
     * tensors. The prepared collision operator checks its own residual. */
    if(!geometry || !species
       || !minerbo_regular_root(m1_params, &ws, flux_factor, &root)) {
      error = ghl_m1_closure_private_solve_root(
            m1_params, evaluate_workspace_minerbo, &ws, &root);
    }
    if(error != ghl_success && !initially_scaled && ws.scaled_residual) {
      /* Restart at both endpoints so Brent compares residuals in one scale. */
      error = ghl_m1_closure_private_solve_root(
            m1_params, evaluate_workspace_minerbo, &ws, &root);
    }
    if(error != ghl_success) {
      return error;
    }

    raise_minerbo_pressure(metric, rad_state->E, ws.W, &root.evaluation);
    error = publish_minerbo(
          m1_params, &ws, flux_factor, &root.evaluation, root.iterations, root.status,
          m1_params->closure_root_residual_tolerance, closure);
    if(error != ghl_success) {
      return error;
    }
  }
  if(geometry && !geometry->valid) {
    memcpy(geometry->VU, ws.VU, sizeof geometry->VU);
    memcpy(geometry->VD, ws.VD, sizeof geometry->VD);
    memcpy(geometry->gDD, ws.gDD, sizeof geometry->gDD);
    memcpy(geometry->nD, ws.nD, sizeof geometry->nD);
    memcpy(geometry->vD, ws.vD, sizeof geometry->vD);
    geometry->W = ws.W;
    geometry->W2 = ws.W * ws.W;
    geometry->valid = true;
  }
  if(species) {
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        species->thinDD[i][j] = ws.PthinDD[i + 1][j + 1];
        species->thickDD[i][j] = ws.PthickDD[i + 1][j + 1];
      }
    }
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_closure_with_primitives(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure *restrict closure) {
  return ghl_m1_compute_closure_minerbo_internal(
        m1_params, metric, prims, rad_state, closure, NULL, NULL);
}

ghl_error_codes_t ghl_m1_compute_closure_minerbo_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure *restrict closure) {
  return ghl_m1_compute_closure_minerbo_internal(
        m1_params, metric, prims, rad_state, closure, NULL, NULL);
}

ghl_error_codes_t ghl_m1_closure_private_prepare(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      ghl_m1_collision_geometry *geometry,
      ghl_m1_collision_species_prepared *species) {
  return ghl_m1_compute_closure_minerbo_internal(
        params, metric, prims, state, &species->closure, geometry, species);
}

/* For A = E - V.F and B_i = F_i - P_ij V^j, the comoving moments
 * obey J = W^2 (A - V.B) and H^2 = J^2 + W^2 (B^2 - A^2).
 * Differentiate the latter identity to avoid subtracting terms of
 * order W^2 J dJ in the boosted flux contraction. */
typedef struct {
  double A, B[3], J;
} minerbo_projection;

static minerbo_projection minerbo_project(
      const minerbo_workspace *ws,
      double E,
      const double F[3],
      const double P[3][3]) {
  ghl_m1_compensated_pair gap = { E, 0.0 };
  minerbo_projection result;
  for(int i = 0; i < 3; ++i) {
    ghl_m1_add_product(&gap, -ws->VU[i], F[i]);
    ghl_m1_compensated_pair flux = { F[i], 0.0 };
    for(int j = 0; j < 3; ++j) {
      ghl_m1_add_product(&flux, -P[i][j], ws->VU[j]);
    }
    result.B[i] = flux.hi + flux.lo;
  }
  result.A = gap.hi + gap.lo;
  /* In a nearly parallel beam the low bits of the longitudinal
   * pressure follow from the trace, including for dP/dw. */
  if(ws->aligned_boost) {
    const double remainder = ghl_m1_pressure_trace_gap(E, ws->metric->gammaUU, P);
    for(int i = 0; i < 3; ++i) {
      result.B[i] = fma(-ws->VD[i], remainder, result.B[i]);
    }
  }
  for(int i = 0; i < 3; ++i) {
    ghl_m1_add_product(&gap, -ws->VU[i], result.B[i]);
  }
  result.J = SQR(ws->W) * (gap.hi + gap.lo);
  return result;
}

/* Differential of J^2 z - H^2, divided by J^2 at the root. */
static double minerbo_root_differential(
      const minerbo_workspace *ws,
      double z,
      const minerbo_projection *base,
      const minerbo_projection *change) {
  const double J = base->J;
  ghl_m1_compensated_pair contraction = { 0 };
  ghl_m1_add_product(&contraction, base->A / J, change->A / J);
  for(int i = 0; i < 3; ++i) {
    const double B = ghl_m1_compensated_dot3(ws->metric->gammaUU[i], base->B);
    ghl_m1_add_product(&contraction, -B / J, change->B[i] / J);
  }
  return 2.0
         * ((z - 1.0) * (change->J / J)
            + SQR(ws->W) * (contraction.hi + contraction.lo));
}

/* Analytic derivative of the regular covariant Minerbo closure with respect
 * to (E,F_i), at fixed geometry and fluid velocity. Differentiate in z=xi^2:
 * w(z)=(3z-z*sqrt(z)+3z^2)/5, R=J(w)^2*z-H(w)^2=0.
 * This avoids the removable 0/0 of dxi at an isotropic root. Branch-selected
 * Eulerian fallbacks and unfinished roots do not have this derivative.
 * Unsupported/nonrepresentable derivatives leave the output unchanged. */
static bool radiation_derivatives(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const ghl_m1_closure *closure,
      double dP[4][3][3],
      const ghl_m1_collision_geometry *geometry,
      const ghl_m1_collision_species_prepared *species) {
  if(!metric || !prims || !state || !closure || !dP || !closure->four_point_compatibility
     || state->E == 0.0 || closure->solve_status != ghl_m1_closure_solve_converged
     || !isfinite(closure->xi) || closure->xi < 0 || closure->xi > 1) {
    return false;
  }
  minerbo_workspace ws;
  if(geometry && species) {
    ws.metric = metric;
    ws.W = geometry->W;
    memcpy(ws.VU, geometry->VU, sizeof ws.VU);
    memcpy(ws.VD, geometry->VD, sizeof ws.VD);
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        ws.PthinDD[i + 1][j + 1] = species->thinDD[i][j];
        ws.PthickDD[i + 1][j + 1] = species->thickDD[i][j];
      }
    }
  }
  else if(
        build_minerbo_workspace(metric, prims, state, &ws, NULL, false) != ghl_success) {
    return false;
  }
  const double xi = closure->xi, z = xi * xi;
  const double w = 0.5 * (3.0 * minerbo_chi(xi) - 1.0);
  const double wz = (3 - 1.5 * xi + 6 * z) / 5;
  double thin[3][3], thick[3][3], pressure[3][3], change[3][3];
  double fscale = 0;
  for(int i = 0; i < 3; ++i) {
    fscale = fmax(fscale, fabs(state->F[i]));
  }
  if(fscale == 0 && w != 0) {
    return false; /* Thin direction is undefined here. */
  }
  double f[3] = { 0 }, fup[3] = { 0 }, norm = 0;
  if(fscale != 0) {
    for(int i = 0; i < 3; ++i) {
      f[i] = state->F[i] / fscale;
    }
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        fup[i] += metric->gammaUU[i][j] * f[j];
      }
      norm += f[i] * fup[i];
    }
    if(!(norm > 0) || !isfinite(norm)) {
      return false;
    }
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      thin[i][j] = ws.PthinDD[i + 1][j + 1];
      thick[i][j] = ws.PthickDD[i + 1][j + 1];
      change[i][j] = thin[i][j] - thick[i][j];
      pressure[i][j] = fma(w, thin[i][j], (1 - w) * thick[i][j]);
    }
  }
  const double zero[3] = { 0 };
  ws.aligned_boost
        = ws.W > 2.0 && ghl_m1_beam_factor(metric, prims, state, ws.VU) < 0.125;
  const minerbo_projection base
        = minerbo_project(&ws, state->E, state->F, (const double (*)[3])pressure);
  if(!(base.J > 0) || !isfinite(base.J)) {
    return false;
  }
  const minerbo_projection weight
        = minerbo_project(&ws, 0, zero, (const double (*)[3])change);
  const double denominator = 1 + wz * minerbo_root_differential(&ws, z, &base, &weight);
  if(denominator == 0 || !isfinite(denominator)) {
    return false;
  }
  double candidate[4][3][3];
  const double W = ws.W, invW2 = 1 / (W * W);
  for(int q = 0; q < 4; ++q) {
    const double de = q == 0 ? 1 : 0;
    double df[3] = { 0 };
    if(q > 0) {
      df[q - 1] = 1;
    }
    const double dvf = q > 0 ? ws.VU[q - 1] : 0;
    const double dj3 = ((2 - invW2) * de - 2 * dvf) / (2 + invW2);
    double shifted[3], partial[3][3];
    for(int i = 0; i < 3; ++i) {
      shifted[i] = fma(-0.5 * (de + dj3), ws.VD[i], df[i]);
    }
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        const double dthick = dj3 * metric->gammaDD[i][j]
                              + (shifted[i] * ws.VD[j] + shifted[j] * ws.VD[i]);
        double dthin = 0;
        if(fscale != 0) {
          const double shape = f[i] * f[j] / norm;
          dthin = q == 0 ? shape
                         : (state->E / fscale)
                                 * ((i == q - 1 ? f[j] : 0) + (j == q - 1 ? f[i] : 0)
                                    - 2 * shape * fup[q - 1])
                                 / norm;
        }
        partial[i][j] = (1 - w) * dthick + w * dthin;
      }
    }
    const minerbo_projection column
          = minerbo_project(&ws, de, df, (const double (*)[3])partial);
    const double dw
          = -wz * minerbo_root_differential(&ws, z, &base, &column) / denominator;
    double covariant[3][3];
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        covariant[i][j] = partial[i][j] + dw * change[i][j];
      }
    }
    double trace = 0;
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        candidate[q][i][j] = 0;
        for(int k = 0; k < 3; ++k) {
          for(int l = 0; l < 3; ++l) {
            candidate[q][i][j] += ghl_m1_tensor_term(
                  metric->gammaUU[i][k], metric->gammaUU[j][l], covariant[k][l]);
          }
        }
        trace += metric->gammaDD[i][j] * candidate[q][i][j];
      }
    }
    /* The published pressure enforces its exact energy trace and symmetry. */
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        candidate[q][i][j] += (de - trace) * metric->gammaUU[i][j] / 3;
        if(!isfinite(candidate[q][i][j])) {
          return false;
        }
      }
    }
    for(int i = 0; i < 3; ++i) {
      for(int j = i + 1; j < 3; ++j) {
        const double symmetric = 0.5 * candidate[q][i][j] + 0.5 * candidate[q][j][i];
        candidate[q][i][j] = candidate[q][j][i] = symmetric;
      }
    }
  }
  for(int q = 0; q < 4; ++q) {
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        dP[q][i][j] = candidate[q][i][j];
      }
    }
  }
  return true;
}

bool ghl_m1_closure_private_radiation_derivatives(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const ghl_m1_closure *closure,
      double dP[4][3][3]) {
  return radiation_derivatives(metric, prims, state, closure, dP, NULL, NULL);
}

bool ghl_m1_closure_private_prepared_derivatives(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_rad_state *state,
      const ghl_m1_collision_geometry *geometry,
      const ghl_m1_collision_species_prepared *species,
      double dP[4][3][3]) {
  if(!geometry || !geometry->valid || !species) {
    return false;
  }
  return radiation_derivatives(
        metric, prims, state, &species->closure, dP, geometry, species);
}
