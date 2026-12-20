#include "../../utils_Palenzuela1D.h"

// Normalize by a(P=0). Since S^2 <= (tau+D)^2 and B^2/a <= 2,
// neither d/a^3 nor the scaled Gram products need a density cutoff.
typedef struct {
  double a0, d0, gram_error;
} newman_cubic;

static ghl_error_codes_t cubic_root(
      const newman_cubic *c,
      const ghl_tabulated_primitive_guess_aux *aux,
      double pressure,
      double max_W,
      double *z,
      double *W) {
  const double a = c->a0 + pressure;
  if(!isfinite(a) || a <= 0.0) {
    return ghl_error_newman_invalid_discriminant;
  }
  const double ratio = c->a0 / a;
  const double factor = 6.75 * ratio * ratio * ratio;
  const double R = factor * c->d0;
  if(!isfinite(R) || R > 1.0 + factor * c->gram_error + 16.0 * DBL_EPSILON) {
    return ghl_error_newman_invalid_discriminant;
  }
  double E = a;
  if(R > 0.0) {
    const double phi = acos(sqrt(fmin(1.0, R)));
    E = a * ((1.0 - 2.0 * cos((2.0 / 3.0) * (phi + M_PI))) / 3.0);
  }
  *z = E - aux->B_squared;
  if(!isfinite(E) || *z <= 0.0) {
    return ghl_error_invalid_Z;
  }
  const double v2
        = aux->S_squared / E / E + (1.0 + *z / E) * SQR((aux->BdotS / *z) / sqrt(E));
  if(!isfinite(v2) || v2 < 0.0 || v2 >= 1.0) {
    return ghl_error_invalid_utsq;
  }
  *W = fmin(max_W, 1.0 / sqrt(1.0 - v2));
  if(!isfinite(*W) || *W < 1.0) {
    return ghl_error_invalid_utsq;
  }
  return ghl_success;
}

// Check the physical EOS state independently of pressure convergence. The
// entropy variant still uses energy in the cubic, which can give the wrong Z.
static bool closes_conservatives(
      const ghl_eos_parameters *eos,
      const ghl_metric_quantities *metric,
      const ghl_conservative_quantities *cons,
      const ghl_primitive_quantities *p,
      const ghl_tabulated_primitive_guess_aux *aux,
      bool entropy) {
  const double W = metric->lapse * p->u0;
  const double Z = (p->rho * (1.0 + p->eps) + p->press) * W * W;
  double V[3], VD[3], BD[3], delta[3];
  for(int i = 0; i < 3; ++i) {
    V[i] = (p->vU[i] + metric->betaU[i]) * metric->lapseinv;
  }
  ghl_raise_lower_vector_3D(metric->gammaDD, V, VD);
  ghl_raise_lower_vector_3D(metric->gammaDD, p->BU, BD);
  const double BV = p->BU[0] * VD[0] + p->BU[1] * VD[1] + p->BU[2] * VD[2];
  const double B2 = aux->B_squared;
  const double E = Z + B2;
  if(!isfinite(E) || Z <= 0.0) {
    return false;
  }
  for(int i = 0; i < 3; ++i) {
    delta[i] = E * VD[i] - BV * BD[i] - cons->SD[i];
  }
  const double dS2 = ghl_compute_vec2_from_vec3D(metric->gammaUU, delta);
  const double v2 = ghl_compute_vec2_from_vec3D(metric->gammaDD, V);
  // W has relative condition W^2 with respect to velocity. Propagate
  // shifted-energy inversion error through Z, including the absolute scale.
  const double roundoff = 256.0 * DBL_EPSILON * W * W;
  const double dZ = p->rho * W * W * eos->root_finding_precision
                    * fabs(p->eps + eos->energy_shift);
  // The forward magnetic terms b^2 u^0 u_i and b^0 b_i can each be
  // O(W^2 B^2) even for parallel fields. In the entropy solve a relative
  // error in velocity propagates through W with condition W^2.
  const double magnetic_error = entropy ? 4.0 * DBL_EPSILON * SQR(W * W) * B2 : 0.0;
  const double dS = magnetic_error + roundoff * (E + fabs(BV) * sqrt(B2)) + dZ * sqrt(v2)
                    + eos->root_finding_precision * sqrt(aux->S_squared);
  if(!isfinite(dS2) || dS2 < 0.0 || !isfinite(dS) || sqrt(dS2) > dS
     || fabs(p->rho * W - cons->rho) > roundoff * cons->rho) {
    return false;
  }
  if(entropy) {
    const double weight = eos->use_mass_weighted_entropy ? cons->rho : W;
    return fabs(p->entropy * weight - cons->entropy)
           <= (eos->root_finding_precision + roundoff) * fmax(weight, fabs(cons->entropy));
  }
  const double energy = Z - p->press + 0.5 * (B2 * (1.0 + v2) - BV * BV);
  return fabs(energy - (cons->rho + cons->tau)) <= dZ + roundoff * (E + p->press);
}

static ghl_error_codes_t newman_pressure(
      bool entropy,
      const ghl_eos_parameters *eos,
      const ghl_conservative_quantities *cons,
      const ghl_tabulated_primitive_guess_aux *aux,
      double Ye,
      double W,
      double z,
      ghl_primitive_quantities *p,
      double *pressure,
      double *target,
      bool *projected) {
  ghl_error_codes_t error;
  const double rho = cons->rho / W;
  p->rho = rho;
  p->Y_e = Ye;
  *target = entropy
                  ? cons->entropy / (eos->use_mass_weighted_entropy ? cons->rho : W)
                  : ghl_palenzuela_eps(z / cons->rho, W, aux->q, aux->r, aux->s, aux->t);
  if(!isfinite(*target) || !isfinite(rho) || rho <= 0.0) {
    return ghl_error_c2p_singular;
  }
  double bounded = *target;
  if(entropy) {
    ghl_tabulated_enforce_bounds_rho_Ye_S(eos, &p->rho, &p->Y_e, &bounded);
    error = ghl_tabulated_compute_P_T_from_S(
          eos, p->rho, p->Y_e, bounded, pressure, &p->temperature);
  }
  else {
    ghl_tabulated_enforce_bounds_rho_Ye_eps(eos, &p->rho, &p->Y_e, &bounded);
    error = ghl_tabulated_compute_P_T_from_eps(
          eos, p->rho, p->Y_e, bounded, pressure, &p->temperature);
  }
  if(error) {
    return error;
  }
  if(!isfinite(*pressure) || *pressure < 0.0 || !isfinite(p->temperature)
     || p->temperature <= 0.0) {
    return ghl_error_c2p_singular;
  }
  // Composition clipping alone cannot change the momentum constraint.
  *projected = bounded != *target || p->rho != rho;
  return ghl_success;
}

static ghl_error_codes_t newman_attempt(
      bool entropy,
      const ghl_parameters *params,
      const ghl_eos_parameters *eos,
      const ghl_metric_quantities *metric,
      const ghl_conservative_quantities *cons,
      const ghl_tabulated_primitive_guess_aux *aux,
      const newman_cubic *c,
      double Ye,
      ghl_primitive_quantities *p,
      ghl_con2prim_diagnostics *diagnostics) {
  double pressure = 0.0, previous = 0.0;
  unsigned history = 0;
  double W, z, target = 0.0;
  bool projected = false, cycle = false;
  for(int step = 1;; ++step) {
    const double old = pressure;
    ghl_error_codes_t error
          = cubic_root(c, aux, old, params->max_Lorentz_factor, &z, &W);
    if(error) {
      return error;
    }
    error = newman_pressure(
          entropy, eos, cons, aux, Ye, W, z, p, &pressure, &target, &projected);
    if(error) {
      return error;
    }

    // Aitken needs only the last two iterates, even on the last step.
    const double diff = old - previous;
    bool accelerated = false;
    if(++history >= 2 && fabs(diff) > 8.0 * DBL_EPSILON * fmax(old, previous)) {
      const double ratio = (pressure - old) / diff;
      if(ratio > 0.0 && 1.0 - ratio > 8.0 * DBL_EPSILON) {
        const double trial = old + (pressure - old) / (1.0 - ratio);
        if(isfinite(trial) && trial >= 0.0 && isfinite(c->a0 + trial)
           && (eos->press_max <= 0.0 || trial <= eos->press_max)) {
          pressure = trial;
          history = 0;
          accelerated = true;
        }
      }
    }
    // Two representable pressures can alternate when adding either to
    // a0 changes the cubic coefficient by only a few rounding units.
    // Require the final forward conservative check for this exit.
    cycle = !accelerated && history >= 2 && pressure == previous
            && fabs(pressure - old) <= 2.0 * DBL_EPSILON * (c->a0 + old);
    previous = old;
    if(step >= 300) {
      return ghl_error_c2p_max_iter;
    }
    if(cycle || fabs(pressure - old) <= 1e-15 * pressure + 1e-15 * old) {
      if(accelerated) {
        error = cubic_root(c, aux, pressure, params->max_Lorentz_factor, &z, &W);
        if(error) {
          return error;
        }
        const double rho_final = cons->rho / W;
        p->rho = ghl_clamp(rho_final, eos->rho_min, eos->rho_max);
        projected |= p->rho != rho_final;
      }
      diagnostics->n_iter = step;
      break;
    }
  }

  double u[3];
  for(int i = 0; i < 3; ++i) {
    u[i] = W * ((aux->SU[i] + (aux->BdotS / z) * p->BU[i]) / (z + aux->B_squared));
  }
  ghl_error_codes_t error = ghl_limit_utilde_and_compute_v_checked(
        params, metric, u, p, &diagnostics->speed_limited);
  if(error) {
    return error;
  }
  if(diagnostics->speed_limited) {
    W = metric->lapse * p->u0;
    error = newman_pressure(
          entropy, eos, cons, aux, Ye, W, z, p, &pressure, &target, &projected);
    if(error) {
      return error;
    }
  }
  error = ghl_finish_tabulated_1D(
        eos, entropy ? ghl_palenzuela_entropy : ghl_palenzuela_energy, target, p,
        &projected);
  if(error) {
    return error;
  }
  if((cycle || (!projected && !diagnostics->speed_limited))
     && !closes_conservatives(eos, metric, cons, p, aux, entropy)) {
    return ghl_error_c2p_singular;
  }
  diagnostics->thermodynamic_limited = projected || p->Y_e != Ye;
  return ghl_success;
}

ghl_error_codes_t ghl_newman_1D(
      bool entropy,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_conservative_quantities *restrict cons,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {
  diagnostics->speed_limited = false;
  ghl_conservative_quantities local = *cons;
  ghl_tabulated_primitive_guess_aux aux;
  ghl_error_codes_t error = ghl_prepare_1D_conservatives(
        eos, metric, prims, true, &local, &aux, diagnostics);
  if(error) {
    return error;
  }
  const double Ye = local.Y_e / local.rho;
  if(!isfinite(Ye) || (entropy && !isfinite(local.entropy))) {
    return ghl_error_c2p_singular;
  }

  newman_cubic c;
  c.a0 = local.rho + local.tau + 0.5 * aux.B_squared;
  if(!isfinite(c.a0) || c.a0 <= 0.0) {
    return ghl_error_newman_invalid_discriminant;
  }
  const double product = (aux.B_squared / c.a0) * (aux.S_squared / c.a0 / c.a0);
  const double dot2 = SQR(aux.BdotS / c.a0 / sqrt(c.a0));
  c.d0 = 0.5 * (product - dot2);
  c.gram_error = 16.0 * DBL_EPSILON * fmax(product, dot2);
  if(!isfinite(c.d0) || (c.d0 < -c.gram_error
                         && !ghl_gram_roundoff(metric, -c.d0, 0.5 * dot2))) {
    return ghl_error_newman_invalid_discriminant;
  }
  if(c.d0 < 0.0) {
    c.d0 = 0.0;
  }

  ghl_primitive_quantities p = *prims;
  if(!isfinite(p.temperature) || p.temperature <= 0.0) {
    p.temperature = eos->T_max;
  }
  const double seed = p.temperature;
  error = newman_attempt(
        entropy, params, eos, metric, &local, &aux, &c, Ye, &p, diagnostics);
  if(error && (seed != eos->T_min || !ghl_builtin_1D_inversion(entropy, true)
               || ghl_tabulated_enforce_bounds_rho_Ye_T != NRPyEOS_enforce_table_bounds_rho_Ye_T
               || ghl_tabulated_compute_P_eps_S_from_T != NRPyEOS_P_eps_and_S_from_rho_Ye_T)) {
    p = *prims;
    p.temperature = eos->T_min;
    error = newman_attempt(
          entropy, params, eos, metric, &local, &aux, &c, Ye, &p, diagnostics);
  }
  if(error) {
    return error;
  }
  *prims = p;
  diagnostics->which_routine
        = entropy ? ghl_con2prim_id_Newman1D_entropy : ghl_con2prim_id_Newman1D;
  return ghl_success;
}

/**
 * @ingroup tab_c2p
 * @brief Recovers tabulated primitives with the Newman1D energy method.
 *
 * Uses the specific internal energy to recover temperature. After density
 * validation, a failed recovery is retried with the EOS minimum temperature
 * as the initial guess.
 *
 * @param[in] params recovery parameters
 * @param[in] eos initialized tabulated EOS parameters
 * @param[in] metric_adm ADM metric quantities
 * @param[in] metric_aux unused; retained for the common solver interface
 * @param[in] cons_undens undensitized conservatives with finite positive density
 * @param[in,out] prims supplies the magnetic field and temperature guess;
 *                     receives recovered primitives on success
 * @param[in,out] diagnostics initialized recovery diagnostics; speed_limited
 *                           records this call's result and which_routine is
 *                           assigned only on success
 *
 * @retval ghl_error_neg_rho conservative density is nonfinite or nonpositive
 * @returns ghl_success on success, or a recovery or EOS error code on failure
 */
ghl_error_codes_t ghl_tabulated_Newman1D_energy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  return ghl_newman_1D(false, params, eos, metric_adm, cons_undens, prims, diagnostics);
}
