#ifndef GHL_M1_MINERBO_PRESSURE_H_
#define GHL_M1_MINERBO_PRESSURE_H_

#include "ghl_m1_closure_private.h"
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

static inline double minerbo_thin_pressure_component(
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

static inline ghl_error_codes_t build_minerbo_workspace(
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

static inline ghl_error_codes_t evaluate_lowered_pressure(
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
static inline void raise_minerbo_pressure(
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

#endif // GHL_M1_MINERBO_PRESSURE_H_
