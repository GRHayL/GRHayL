#include <float.h>

#include "../../utils_Noble.h"

// The spatial projection is independent of the energy equation, including
// in shifted coordinates. Subtracting two large time components loses S^2.
static ghl_error_codes_t project_momentum(
      const ghl_metric_quantities *metric,
      const ghl_conservative_quantities *cons,
      const ghl_primitive_quantities *prims,
      harm_aux_vars_struct *aux) {
  if(!isfinite(cons->rho) || cons->rho <= 0.0) {
    return ghl_error_neg_rho;
  }
  aux->D = cons->rho;
  aux->Bsq = ghl_compute_vec2_from_vec3D(metric->gammaDD, prims->BU);
  ghl_raise_lower_vector_3D(metric->gammaUU, cons->SD, aux->QtU);
  aux->QdotB = 0.0;
  aux->Qtsq = 0.0;
  for(int i = 0; i < 3; i++) {
    aux->QdotB += prims->BU[i] * cons->SD[i];
    aux->Qtsq += aux->QtU[i] * cons->SD[i];
  }
  aux->QdotBsq = aux->QdotB * aux->QdotB;
  if(!isfinite(aux->Qtsq) || !isfinite(aux->QdotBsq) || !isfinite(aux->Bsq)
     || aux->Bsq < 0.0) {
    return ghl_error_c2p_singular;
  }
  return aux->Qtsq < 0.0 ? ghl_error_neg_vsq : ghl_success;
}

ghl_error_codes_t ghl_initialize_Noble(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const ghl_primitive_quantities *restrict prims,
      harm_aux_vars_struct *restrict harm_aux,
      double *restrict Z_ptr) {

  harm_aux->n_iter = 0;
  harm_aux->max_iterations = params->con2prim_max_iterations;
  harm_aux->solver_tolerance = params->con2prim_solver_tolerance;

  (void)metric_aux;
  const ghl_error_codes_t error
        = project_momentum(metric_adm, cons_undens, prims, harm_aux);
  if(error) {
    return error;
  }
  harm_aux->Qdotn = -(cons_undens->rho + cons_undens->tau);
  if(!isfinite(harm_aux->Qdotn)) {
    return ghl_error_c2p_singular;
  }

  /* calculate Z from last timestep and use for guess */
  const double utU_guess[3] = {prims->u0*(prims->vU[0] + metric_adm->betaU[0]),
                               prims->u0*(prims->vU[1] + metric_adm->betaU[1]),
                               prims->u0*(prims->vU[2] + metric_adm->betaU[2])};
  const double utsq = ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, utU_guess);

  if(!isfinite(utsq) || utsq < 0.0) {
    return ghl_error_invalid_utsq;
  }

  if(!Z_ptr) {
    // Tabulated Noble computes Z from its own temperature lookup.
    return ghl_success;
  }

  const double Wsq = 1.0 + utsq;   // Lorentz factor squared
  const double W = sqrt(Wsq);

  // Always calculate rho from D and W so that using D in EOS remains consistent
  //   i.e. you don't get positive values for dP/d(utsq).
  const double rho0 = harm_aux->D / W;

  /*  Assumes hybrid EOS */
  double w = rho0*(1.0 + prims->eps) + prims->press;
  /*  Assumes hybrid EOS */

  double Z_last = w*Wsq;

  // Make sure that Z is large enough so that v^2 < 1 :
  int i_increase = 0;
  while( (( Z_last*Z_last*Z_last * ( Z_last + 2.*harm_aux->Bsq )
            - harm_aux->QdotBsq*(2.*Z_last + harm_aux->Bsq) ) <= Z_last*Z_last*(harm_aux->Qtsq-harm_aux->Bsq*harm_aux->Bsq))
         && (i_increase < 10) ) {
    Z_last *= 10.;
    i_increase++;
  }
  *Z_ptr = Z_last;
  return ghl_success;
}

ghl_error_codes_t ghl_initialize_Noble_entropy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const ghl_primitive_quantities *restrict prims,
      const double max_lorentz_factor,
      harm_aux_vars_struct *restrict harm_aux,
      double *restrict rho_ptr,
      double *restrict Z_ptr) {

  harm_aux->n_iter = 0;
  harm_aux->max_iterations = params->con2prim_max_iterations;
  harm_aux->solver_tolerance = params->con2prim_solver_tolerance;

  (void)metric_aux;
  const ghl_error_codes_t error
        = project_momentum(metric_adm, cons_undens, prims, harm_aux);
  if(error) {
    return error;
  }
  harm_aux->W_times_S = cons_undens->entropy;
  if(!isfinite(harm_aux->W_times_S)) {
    return ghl_error_c2p_singular;
  }

  /* calculate Z from last timestep and use for guess */
  const double utU_guess[3] = {prims->u0*(prims->vU[0] + metric_adm->betaU[0]),
                               prims->u0*(prims->vU[1] + metric_adm->betaU[1]),
                               prims->u0*(prims->vU[2] + metric_adm->betaU[2])};
  const double utsq = ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, utU_guess);

  if(!isfinite(utsq) || utsq < 0.0) {
    return ghl_error_invalid_utsq;
  }

  const double Wsq = 1.0 + utsq;   // Lorentz factor squared
  const double W = sqrt(Wsq);
  if(W > max_lorentz_factor * (1.0 + 32.0 * DBL_EPSILON)) {
    return ghl_error_invalid_utsq;
  }

  // Always calculate rho from D and W so that using D in EOS remains consistent
  //   i.e. you don't get positive values for dP/d(vsq).
  const double rho0 = harm_aux->D / W;
  const double Gamma_ppoly = eos->Gamma_ppoly[ghl_hybrid_find_polytropic_index(eos, rho0)];
  const double Gm1 = Gamma_ppoly - 1.0;

  const double rho_Gm1 = pow(rho0,Gm1);     // HARM auxiliary variable

  /* The definition of the entropy density, S, is
   *
   * S = P / rho^(Gamma - 1)
   *
   * Thus we have
   * .-------------------------.
   * | P = rho^(Gamma - 1) * S |
   * .-------------------------.
   */
  const double p = cons_undens->entropy * rho_Gm1/W;
  const double w = rho0 + p/Gm1 + p;

  *rho_ptr = rho0;
  *Z_ptr = w*Wsq;
  return ghl_success;
}
