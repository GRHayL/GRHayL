#include "recovery.h"

/*
 * Function     : ghl_con2prim_hybrid_select_method()
 * Description  : Calls the Con2Prim routine designated by c2p_key
 * Documentation: https://github.com/GRHayL/GRHayL/wiki/ghl_con2prim_hybrid_select_method
*/

ghl_error_codes_t ghl_con2prim_hybrid_select_method(
      const ghl_con2prim_id_t c2p_key,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  switch(c2p_key) {
    // Noble routines (see https://arxiv.org/pdf/astro-ph/0512420.pdf)
    case ghl_con2prim_id_Noble2D:
      return ghl_hybrid_Noble2D(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    case ghl_con2prim_id_Noble1D:
      return ghl_hybrid_Noble1D(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    // Font routine (see https://arxiv.org/abs/gr-qc/9811015)
    case ghl_con2prim_id_Font1D:
      return ghl_hybrid_Font1D(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    // Palenzuela1D routine (see https://arxiv.org/pdf/1712.07538.pdf)
    case ghl_con2prim_id_Palenzuela1D:
      return ghl_hybrid_Palenzuela1D_energy(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    // Entropy routines (see https://arxiv.org/abs/2208.14487)
    case ghl_con2prim_id_Noble1D_entropy:
      return ghl_hybrid_Noble1D_entropy(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    case ghl_con2prim_id_Noble1D_entropy2:
      return ghl_hybrid_Noble1D_entropy2(
            params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    case ghl_con2prim_id_Palenzuela1D_entropy:
      return ghl_hybrid_Palenzuela1D_entropy(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    default:
      return ghl_error_invalid_c2p_key;
  }
}

/*
 * Function     : ghl_con2prim_tabulated_select_method()
 * Description  : Calls the Con2Prim routine designated by c2p_key
 * Documentation: https://github.com/GRHayL/GRHayL/wiki/ghl_con2prim_tabulated_select_method
*/

ghl_error_codes_t ghl_con2prim_tabulated_select_method(
      const ghl_con2prim_id_t c2p_key,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

#ifdef GHL_DISABLE_HDF5
  return ghl_error_used_disabled_hdf5;
#else
  switch(c2p_key) {
    // Noble routine (see https://arxiv.org/pdf/astro-ph/0512420.pdf)
    case ghl_con2prim_id_Noble2D:
      return ghl_tabulated_Noble2D(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    // Palenzuela1D routine (see https://arxiv.org/pdf/1712.07538.pdf)
    case ghl_con2prim_id_Palenzuela1D:
      return ghl_tabulated_Palenzuela1D_energy(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    // Newman 1D routine (see https://escholarship.org/uc/item/0s53f84b)
    case ghl_con2prim_id_Newman1D:
      return ghl_tabulated_Newman1D_energy(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    // Entropy routines (see https://arxiv.org/abs/2208.14487)
    case ghl_con2prim_id_Palenzuela1D_entropy:
      return ghl_tabulated_Palenzuela1D_entropy(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    case ghl_con2prim_id_Newman1D_entropy:
      return ghl_tabulated_Newman1D_entropy(params, eos, metric_adm, metric_aux, cons_undens, prims, diagnostics);
    default:
      return ghl_error_invalid_c2p_key;
  }
#endif
}

/*
 * Function    : ghl_con2prim_hybrid_multi_method()
 * Description : Tries the configured hybrid main routine, then configured
 *               backups in order until one succeeds.
 */
ghl_error_codes_t ghl_con2prim_hybrid_multi_method(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  if(!isfinite(cons_undens->rho) || cons_undens->rho <= 0.0) {
    return ghl_error_neg_rho;
  }
  ghl_primitive_quantities seed = *prims;
  if(params->calc_prim_guess) {
    ghl_guess_primitives(params, eos, metric_adm, cons_undens, &seed);
  }
  ghl_error_codes_t error = ghl_error_invalid_c2p_key;
  for(int n = 0; n <= 3; ++n) {
    const ghl_con2prim_id_t method
          = n ? params->backup_routine[n - 1] : params->main_routine;
    if(n && method == ghl_con2prim_id_None) {
      break;
    }
    if(n) {
      diagnostics->backup[n - 1] = true;
    }
    ghl_primitive_quantities candidate = seed;
    const bool limited = diagnostics->speed_limited;
    error = ghl_con2prim_hybrid_select_method(
          method, params, eos, metric_adm, metric_aux, cons_undens, &candidate,
          diagnostics);
    diagnostics->speed_limited |= limited;
    if(!error) {
      *prims = candidate;
      break;
    }
  }
  return error;
}

/*
 * Function    : ghl_con2prim_tabulated_multi_method()
 * Description : Tries the configured tabulated main routine, its optional
 *               neural-network retry, then configured backups in order.
 */

ghl_error_codes_t ghl_con2prim_tabulated_multi_method(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

#ifdef GHL_DISABLE_HDF5
  return ghl_error_used_disabled_hdf5;
#else
  const double D = cons_undens->rho;
  if(!isfinite(D) || D <= 0.0) {
    return ghl_error_neg_rho;
  }
  const double Ye = params->calc_prim_guess ? cons_undens->Y_e / D : 0.0;
  if(!isfinite(Ye)) {
    return ghl_error_c2p_singular;
  }
  ghl_primitive_quantities seed = *prims, nn_seed;
  bool have_seed = !params->calc_prim_guess, have_nn_seed = false;
  ghl_error_codes_t error = ghl_error_invalid_c2p_key;
  for(int n = 0; n <= 3; ++n) {
    const ghl_con2prim_id_t method
          = n ? params->backup_routine[n - 1] : params->main_routine;
    if(n && method == ghl_con2prim_id_None) {
      break;
    }
    if(n) {
      diagnostics->backup[n - 1] = true;
    }
    const bool fixed = !params->evolve_temp
                       && (method == ghl_con2prim_id_Palenzuela1D
                           || method == ghl_con2prim_id_Palenzuela1D_entropy);
    const bool entropy = method == ghl_con2prim_id_Palenzuela1D_entropy
                         || method == ghl_con2prim_id_Newman1D_entropy;
    const bool energy_guess = !fixed && !entropy
                              && (method == ghl_con2prim_id_Noble2D
                                  || method == ghl_con2prim_id_Palenzuela1D
                                  || method == ghl_con2prim_id_Newman1D);
    ghl_primitive_quantities candidate = *prims;
    if(params->calc_prim_guess && (fixed || entropy)) {
      candidate.Y_e = ghl_clamp(Ye, eos->Y_e_min, eos->Y_e_max);
      if(!fixed) {
        candidate.temperature = eos->T_max;
      }
    }
    else if(energy_guess) {
      if(!have_seed) {
        ghl_guess_primitives(params, eos, metric_adm, cons_undens, &seed);
        have_seed = true;
      }
      candidate = seed;
    }

    for(int retry = 0; retry < 2; ++retry) {
      if(retry) {
        if(!energy_guess || !eos->enable_neural_net_c2p
           || !isfinite(D + cons_undens->tau) || D + cons_undens->tau <= 0.0
           || cons_undens->tau < ghl_1D_tau_floor(eos, D)) {
          break;
        }
        if(!have_nn_seed) {
          nn_seed = *prims;
          ghl_c2p_nn_guess_primitives(params, eos, metric_adm, cons_undens, &nn_seed);
          have_nn_seed = true;
        }
        candidate = nn_seed;
        diagnostics->nn_guess_used = true;
      }
      const bool limited = diagnostics->speed_limited;
      error = ghl_con2prim_tabulated_select_method(
            method, params, eos, metric_adm, metric_aux, cons_undens, &candidate,
            diagnostics);
      diagnostics->speed_limited |= limited;
      if(!error) {
        if(params->calc_prim_guess) {
          diagnostics->thermodynamic_limited |= Ye < eos->Y_e_min || Ye > eos->Y_e_max;
        }
        *prims = candidate;
        return ghl_success;
      }
    }
  }
  return error;
#endif
}
