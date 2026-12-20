#include "../../utils_Noble.h"
#include "../../recovery.h"

ghl_error_codes_t ghl_finalize_Noble(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const harm_aux_vars_struct *restrict harm_aux,
      const double Z,
      const double vsq,
      ghl_primitive_quantities *restrict prims,
      bool *restrict limited) {

  const double gtmp = sqrt(1. - vsq);
  const double W = 1.0/gtmp;

  (void)metric_aux;

  const double g_o_ZBsq = W/(Z+harm_aux->Bsq);
  const double QdB_o_Z  = harm_aux->QdotB / Z;

  double utU[3] = { g_o_ZBsq * (harm_aux->QtU[0] + QdB_o_Z * prims->BU[0]),
                    g_o_ZBsq * (harm_aux->QtU[1] + QdB_o_Z * prims->BU[1]),
                    g_o_ZBsq * (harm_aux->QtU[2] + QdB_o_Z * prims->BU[2]) };

  const ghl_error_codes_t err = ghl_limit_utilde_and_compute_v_checked(
        params, metric_adm, utU, prims, limited);
  if(err) {
    return err;
  }

  prims->rho = harm_aux->D * gtmp;
  double w = Z * (1.0 - vsq);
  if(*limited) {
    const double W_final = metric_adm->lapse * prims->u0;
    prims->rho = cons_undens->rho / W_final;
    w = Z / (W_final * W_final);
  }

  /*  Assumes hybrid EOS */
  prims->press = ghl_pressure_rho0_w(eos, prims->rho, w);
  prims->eps = ghl_hybrid_compute_epsilon(eos, prims->rho, prims->press);
  prims->entropy = ghl_hybrid_compute_entropy_function(eos, prims->rho, prims->press);
  /*  Assumes hybrid EOS */

  if(!isfinite(prims->rho) || prims->rho <= 0.0 || !isfinite(prims->eps)
     || !isfinite(prims->entropy)) {
    return ghl_error_c2p_singular;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_finalize_Noble_entropy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const harm_aux_vars_struct *restrict harm_aux,
      const double Z,
      const double W,
      ghl_primitive_quantities *restrict prims,
      bool *restrict limited) {

  (void)metric_aux;

  const double g_o_ZBsq = W/(Z+harm_aux->Bsq);
  const double QdB_o_Z  = harm_aux->QdotB / Z;

  double utU[3] = { g_o_ZBsq * (harm_aux->QtU[0] + QdB_o_Z * prims->BU[0]),
                    g_o_ZBsq * (harm_aux->QtU[1] + QdB_o_Z * prims->BU[1]),
                    g_o_ZBsq * (harm_aux->QtU[2] + QdB_o_Z * prims->BU[2]) };

  const ghl_error_codes_t err = ghl_limit_utilde_and_compute_v_checked(
        params, metric_adm, utU, prims, limited);
  if(err) {
    return err;
  }

  double W_final = W;
  if(*limited) {
    W_final = metric_adm->lapse * prims->u0;
    prims->rho = cons_undens->rho / W_final;
  }

  /*  Assumes hybrid EOS */
  const double Gamma_ppoly = eos->Gamma_ppoly[ghl_hybrid_find_polytropic_index(eos, prims->rho)];
  const double Gm1 = Gamma_ppoly - 1.0;
  const double rho_Gm1 = pow(prims->rho,Gm1);
  prims->press = cons_undens->entropy * rho_Gm1 / W_final;
  prims->eps = ghl_hybrid_compute_epsilon(eos, prims->rho, prims->press);
  prims->entropy = ghl_hybrid_compute_entropy_function(eos, prims->rho, prims->press);
  /*  Assumes hybrid EOS */

  if(!isfinite(prims->rho) || prims->rho <= 0.0 || !isfinite(prims->eps)
     || !isfinite(prims->entropy)) {
    return ghl_error_c2p_singular;
  }
  return ghl_success;
}
