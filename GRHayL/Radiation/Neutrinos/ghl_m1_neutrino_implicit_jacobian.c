#include "../ghl_m1_closure_private.h"
#include "../ghl_m1_utils.h"
#include "ghl_m1.h"
#include "ghl_m1_neutrino_implicit.h"

ghl_error_codes_t ghl_m1_neutrino_finite_difference_delta(
      const double U,
      const double U_perturbed,
      double *restrict used_delta) {
  if(used_delta == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const double candidate = U_perturbed - U;
  if(!isfinite(candidate)) {
    return ghl_error_m1_invalid_implicit_jacobian;
  }
  *used_delta = candidate;
  return ghl_success;
}

/*
 * Analytic Jacobian for the same E/F_i residual. With frozen metric,
 * primitives, and rates,
 *
 *   residual = U - U_base - lapse*dt*sqrt(gamma) * S(U/sqrt(gamma))
 *
 * so the sqrt_detgamma factor cancels exactly and, componentwise,
 *
 *   jacobian[i][q] = (i==q) - lapse*dt * dS[i][q].
 *
 * dS is assembled from the regular-branch Minerbo pressure derivatives via
 * the implicit-function theorem (ghl_m1_closure_private_radiation_derivatives),
 * sharing the collision-linearization formulas for the differentiated comoving
 * moments and frozen-rate source terms:
 *
 *   dJ    = W2*(de - 2 dF.V + dP:(V x V))
 *   dHU   = W*(dF^i - dP^m_i V_m - dJ V^i),  dHn = -V_m dHU^m,  dHD = gammaDD dHU
 *   dS_E  = -kappa_a_E W dJ + kappa_tr dHn
 *   dS_i  = -kappa_a_E W V_i dJ - kappa_tr dHD_i
 *
 * At exact Eulerian rest this reduces to the diagonal frozen-rate matrix
 * (1 + lapse*dt*kappa_a_E on the energy row, 1 + lapse*dt*kappa_tr on the
 * flux rows), matching the grouped energy residual's preserved derivative.
 *
 * closure_in may supply the closure already solved for this exact trial
 * state (deterministic: the residual entry points and this routine use the
 * identical minerbo core), avoiding a repeated closure solve per Newton
 * iteration. NULL solves it here instead.
 *
 * false requests the finite-difference path: a non-regular closure branch
 * (endpoint or admissibility fallback), a nonrepresentable derivative, or a
 * nonfinite assembly. There is no partial use of derivative columns, and the
 * published matrix is unchanged when false is returned.
 */
bool ghl_m1_neutrino_compute_implicit_jacobian_analytic_with_closure(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U[4],
      const ghl_m1_closure *restrict closure_in,
      double jacobian[4][4]) {
  if(context == NULL || context->m1_params == NULL || context->metric == NULL
     || context->prims_frozen == NULL || context->rates == NULL || U == NULL
     || jacobian == NULL) {
    return false;
  }

  const ghl_metric_quantities *restrict metric = context->metric;
  const ghl_primitive_quantities *restrict prims = context->prims_frozen;
  const ghl_m1_neutrino_rates *restrict rates = context->rates;

  ghl_m1_rad_state rad_state = { 0 };
  if(ghl_m1_neutrino_build_trial_state(metric, U, &rad_state) != ghl_success) {
    return false;
  }

  ghl_m1_closure closure;
  if(closure_in != NULL) {
    closure = *closure_in;
  }
  else if(
        ghl_m1_compute_closure_with_primitives(
              context->m1_params, metric, prims, &rad_state, &closure)
        != ghl_success) {
    return false;
  }

  double dP[4][3][3];
  if(!ghl_m1_closure_private_radiation_derivatives(
           metric, prims, &rad_state, &closure, dP)) {
    return false;
  }

  double V[3], VD[3], W;
  /* The pressure derivatives already validated this Eulerian velocity. */
  if(ghl_m1_compute_eulerian_velocity_validated(metric, prims, V, VD, &W)
     != ghl_success) {
    return false;
  }
  const double W2 = W * W;

  if(!isfinite(dt) || dt < 0.0) {
    return false;
  }
  const double dt_alpha = metric->lapse * dt;

  double candidate[4][4];
  for(int q = 0; q < 4; ++q) {
    /* J = W2*(E - 2 F.V + P:(V x V)) */
    double lower[3][3], pv = 0.0;
    ghl_m1_lower_spatial_tensor(metric, (const double (*)[3])dP[q], lower);
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        pv += lower[i][j] * V[i] * V[j];
      }
    }
    const double dJ = W2 * ((q == 0 ? 1.0 : 0.0) - 2.0 * (q > 0 ? V[q - 1] : 0.0) + pv);

    /* HU[i] = W*(F^i - P^m_i V_m - J V^i); Hn = -V_m HU^m; HD = gammaDD HU */
    double hu[3], dHn = 0.0, dHD[3];
    for(int i = 0; i < 3; ++i) {
      double pvi = 0.0;
      for(int j = 0; j < 3; ++j) {
        pvi += dP[q][i][j] * VD[j];
      }
      hu[i] = W * ((q > 0 ? metric->gammaUU[i][q - 1] : 0.0) - pvi - dJ * V[i]);
    }
    for(int i = 0; i < 3; ++i) {
      dHn -= VD[i] * hu[i];
    }
    ghl_raise_lower_vector_3D(metric->gammaDD, hu, dHD);

    const double dQ = -rates->kappa_a_E * dJ;
    const double dS_E = dQ * W + rates->kappa_tr * dHn;
    candidate[0][q] = (q == 0 ? 1.0 : 0.0) - dt_alpha * dS_E;
    for(int i = 0; i < 3; ++i) {
      const double dS_i = dQ * W * VD[i] - rates->kappa_tr * dHD[i];
      candidate[i + 1][q] = (q == i + 1 ? 1.0 : 0.0) - dt_alpha * dS_i;
    }
  }

  for(int i = 0; i < 4; ++i) {
    for(int q = 0; q < 4; ++q) {
      if(!isfinite(candidate[i][q])) {
        return false;
      }
    }
  }
  for(int i = 0; i < 4; ++i) {
    for(int q = 0; q < 4; ++q) {
      jacobian[i][q] = candidate[i][q];
    }
  }
  return true;
}

/* No pre-solved closure: solve it internally (the common verifier path). */
bool ghl_m1_neutrino_compute_implicit_jacobian_analytic(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U[4],
      double jacobian[4][4]) {
  return ghl_m1_neutrino_compute_implicit_jacobian_analytic_with_closure(
        context, dt, U, NULL, jacobian);
}

/*
 * Finite-difference Jacobian for the neutrino implicit E/F_i residual.
 * The step-size and one-sided fallback policies are shared by the M1 Jacobian.
 *
 * Uses the shared relative/absolute step-size policy
 * (m1_params->fd_epsilon_rel, m1_params->fd_epsilon_abs) and preserves the
 * one-sided fallback behavior for admissibility failures. The Jacobian is 4x4
 * and matches the residual ordering (tildeE, tildeF_i).
 *
 * Because the neutrino residual uses frozen rates and frozen primitives (no
 * Con2Prim, no opacity callback), the finite-difference perturbation only
 * changes the trial rad_state, closure, comoving moments, and source terms.
 * Hard failures (non-admissibility errors that are not
 * ghl_error_m1_implicit_admissibility) are propagated directly instead of
 * being re-labeled as Jacobian failures.
 */

static ghl_error_codes_t ghl_m1_neutrino_compute_implicit_jacobian_core(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U_base[4],
      const double U[4],
      const double residual_0[4],
      const bool use_checked_residual,
      double jacobian[4][4]) {

  if(context == NULL || context->m1_params == NULL || context->metric == NULL
     || context->prims_frozen == NULL || context->rates == NULL || U_base == NULL
     || U == NULL || residual_0 == NULL || jacobian == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const ghl_m1_parameters *restrict m1_params = context->m1_params;
  const ghl_metric_quantities *restrict metric = context->metric;

  for(int i = 0; i < 4; i++) {
    if(!isfinite(U_base[i]) || !isfinite(U[i]) || !isfinite(residual_0[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  for(int n = 0; n < 4; n++) {
    const double delta
          = ghl_m1_compute_fd_delta(m1_params, metric, U_base[n], U[n], U_base[0], U[0]);
    if(!isfinite(delta) || delta <= 0.0) {
      return ghl_error_m1_invalid_state;
    }

    double U_perturbed[4] = { U[0], U[1], U[2], U[3] };
    U_perturbed[n] = U[n] + delta;
    if(U_perturbed[n] == U[n]) {
      U_perturbed[n] = nextafter(U[n], INFINITY);
    }

    double residual_perturbed[4] = { 0.0, 0.0, 0.0, 0.0 };
    ghl_error_codes_t fd_error
          = use_checked_residual
                  ? ghl_m1_neutrino_compute_implicit_residual_with_base(
                          m1_params, metric, context->prims_frozen, context->rates, dt,
                          U_base, U_perturbed, residual_perturbed)
                  : ghl_m1_neutrino_compute_implicit_residual_validated(
                          context, dt, U_base, U_perturbed, NULL, residual_perturbed);

    double used_delta = 0.0;
    if(fd_error == ghl_success) {
      fd_error
            = ghl_m1_neutrino_finite_difference_delta(U[n], U_perturbed[n], &used_delta);
    }
    if(fd_error != ghl_success) {
      if(!ghl_m1_fd_error_allows_one_sided_fallback(fd_error)) {
        return fd_error;
      }

      /* One-sided backward difference when the forward perturbation leaves the
       * admissible domain. */
      U_perturbed[n] = U[n] - delta;
      if(U_perturbed[n] == U[n]) {
        U_perturbed[n] = nextafter(U[n], -INFINITY);
      }
      fd_error
            = use_checked_residual
                    ? ghl_m1_neutrino_compute_implicit_residual_with_base(
                            m1_params, metric, context->prims_frozen, context->rates, dt,
                            U_base, U_perturbed, residual_perturbed)
                    : ghl_m1_neutrino_compute_implicit_residual_validated(
                            context, dt, U_base, U_perturbed, NULL, residual_perturbed);
      if(fd_error == ghl_success) {
        fd_error = ghl_m1_neutrino_finite_difference_delta(
              U[n], U_perturbed[n], &used_delta);
      }
      if(fd_error != ghl_success) {
        if(ghl_m1_fd_error_allows_one_sided_fallback(fd_error)) {
          return ghl_error_m1_invalid_implicit_jacobian;
        }
        return fd_error;
      }
    }

    for(int i = 0; i < 4; i++) {
      jacobian[i][n] = (residual_perturbed[i] - residual_0[i]) / used_delta;
      if(!isfinite(jacobian[i][n])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }

  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_compute_implicit_jacobian_with_base(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double U_base[4],
      const double U[4],
      const double residual_0[4],
      double jacobian[4][4]) {

  if(m1_params == NULL || metric == NULL || prims_frozen == NULL || rates == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_m1_neutrino_implicit_context context = { .m1_params = m1_params,
                                                     .metric = metric,
                                                     .prims_frozen = prims_frozen,
                                                     .rates = rates };
  return ghl_m1_neutrino_compute_implicit_jacobian_core(
        &context, dt, U_base, U, residual_0, true, jacobian);
}

ghl_error_codes_t ghl_m1_neutrino_compute_implicit_jacobian_validated(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U_base[4],
      const double U[4],
      const double residual_0[4],
      double jacobian[4][4]) {
  return ghl_m1_neutrino_compute_implicit_jacobian_core(
        context, dt, U_base, U, residual_0, false, jacobian);
}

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
      double jacobian[4][4]) {

  if(metric == NULL || state_in == NULL) {
    return ghl_error_m1_null_pointer;
  }

  if(!isfinite(metric->sqrt_detgamma) || metric->sqrt_detgamma <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }

  if(nu_params == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const double sqrt_detgamma = metric->sqrt_detgamma;
  const double U_base[4]
        = { state_in->E * sqrt_detgamma, state_in->F[0] * sqrt_detgamma,
            state_in->F[1] * sqrt_detgamma, state_in->F[2] * sqrt_detgamma };

  return ghl_m1_neutrino_compute_implicit_jacobian_with_base(
        m1_params, metric, prims_frozen, rates, dt, U_base, U, residual_0, jacobian);
}
