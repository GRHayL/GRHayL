#include <math.h>

#include "cctk.h"
#include "cctk_Arguments.h"
#include "cctk_Parameters.h"

#include "GRHayLib.h"

ghl_parameters *ghl_params;
ghl_eos_parameters *ghl_eos;

static ghl_con2prim_id_t parse_C2P_routine_keyword(const char *restrict routine_name);
static int parse_eos_table_type_keyword(const char *restrict table_type);

void GRHayLib_paramcheck() {
  DECLARE_CCTK_PARAMETERS;

  if(!isfinite(max_Lorentz_factor) || max_Lorentz_factor < 1.0) {
    CCTK_ERROR("Parameter max_Lorentz_factor must be finite and at least 1.");
  }

  if(rho_b_atm < 0) {
    CCTK_ERROR(
          "Parameter rho_b_atm must be set in the parameter file and be non-negative.");
  }

  if(rho_b_min < 0 && rho_b_min != -1) {
    CCTK_ERROR("Parameter rho_b_min must be non-negative.");
  }

  if(rho_b_max < 0 && rho_b_max != -1) {
    CCTK_ERROR("Parameter rho_b_max must be non-negative.");
  }

  if(CCTK_EQUALS(EOS_type, "Simple")) {
    if(!isfinite(Gamma) || Gamma <= 1.0) {
      CCTK_ERROR("Parameter Gamma must be finite and greater than 1.");
    }

    if(P_atm < 0) {
      CCTK_ERROR(
            "Parameter P_atm must be set in the parameter file and be non-negative.");
    }

    if(P_min < 0 && P_min != -1) {
      CCTK_ERROR("Parameter P_min must be non-negative.");
    }

    if(P_max < 0 && P_max != -1) {
      CCTK_ERROR("Parameter P_max must be non-negative.");
    }

    if(CCTK_EQUALS(con2prim_routine, "Newman1D")
       || CCTK_EQUALS(con2prim_routine, "Font1D")
       || CCTK_EQUALS(con2prim_routine, "Newman1D_entropy")) {
      CCTK_VERROR(
            "Selected parameter option for con2prim_routine %s is incompatible with\n"
            "simple EOS. Please change the routine.",
            con2prim_routine);
    }
    for(int i = 0; i < 3; i++) {
      if(CCTK_EQUALS(con2prim_backup_routines[i], "Newman1D")
         || CCTK_EQUALS(con2prim_backup_routines[i], "Font1D")
         || CCTK_EQUALS(con2prim_backup_routines[i], "Newman1D_entropy")) {
        CCTK_VERROR(
              "Selected parameter option for con2prim_backup_routines[%d] = %s is "
              "incompatible with\n"
              "simple EOS. Please change the routine.",
              i, con2prim_backup_routines[i]);
      }
    }
  }
  else if(CCTK_EQUALS(EOS_type, "Hybrid")) {
    if(Gamma_th < 0) {
      CCTK_ERROR(
            "Parameter Gamma_th must be set in the parameter file and be non-negative.");
    }

    if(Gamma_ppoly_in[0] < 0) {
      CCTK_ERROR(
            "Parameter Gamma_ppoly_in[0] must be set in the parameter file and be non-negative.");
    }

    if(k_ppoly0 < 0) {
      CCTK_ERROR(
            "Parameter k_ppoly0 must be set in the parameter file and be non-negative.");
    }

    if(neos > 1) {
      if(rho_ppoly_in[0] < 0) {
        CCTK_ERROR(
              "Parameter rho_ppoly_in[0] must be set in the parameter file and be non-negative.");
      }

      for(int i = 1; i < neos - 1; i++) {
        if(Gamma_ppoly_in[i] < 0) {
          CCTK_VERROR(
                "Parameter Gamma_ppoly_in[%d] must be set in the parameter file and be non-negative.",
                i);
        }

        if(rho_ppoly_in[i] < 0) {
          CCTK_VERROR(
                "Parameter rho_ppoly_in[%d] must be set in the parameter file and be non-negative.",
                i);
        }
      }
      if(Gamma_ppoly_in[neos - 1] < 0) {
        CCTK_VERROR(
              "Parameter Gamma_ppoly_in[%d] must be set in the parameter file and be non-negative.",
              neos - 1);
      }
    }

    if((CCTK_EQUALS(con2prim_routine, "Noble1D_entropy")
        || CCTK_EQUALS(con2prim_routine, "Noble1D_entropy2")
        || CCTK_EQUALS(con2prim_routine, "Palenzuela1D_entropy"))
       && (neos != 1 || Gamma_th != Gamma_ppoly_in[0])) {
      CCTK_VERROR(
            "%s requires neos=1 and Gamma_th=Gamma_ppoly_in[0].", con2prim_routine);
    }
    for(int i = 0; i < 3; i++) {
      if((CCTK_EQUALS(con2prim_backup_routines[i], "Noble1D_entropy")
          || CCTK_EQUALS(con2prim_backup_routines[i], "Noble1D_entropy2")
          || CCTK_EQUALS(con2prim_backup_routines[i], "Palenzuela1D_entropy"))
         && (neos != 1 || Gamma_th != Gamma_ppoly_in[0])) {
        CCTK_VERROR(
              "con2prim_backup_routines[%d] = %s requires "
              "neos=1 and Gamma_th=Gamma_ppoly_in[0].",
              i, con2prim_backup_routines[i]);
      }
    }

    if(CCTK_EQUALS(con2prim_routine, "Newman1D")
       || CCTK_EQUALS(con2prim_routine, "Newman1D_entropy")) {
      CCTK_VERROR(
            "Selected parameter option for con2prim_routine %s is incompatible with\n"
            "hybrid EOS. Please change the routine.",
            con2prim_routine);
    }
    for(int i = 0; i < 3; i++) {
      if(CCTK_EQUALS(con2prim_backup_routines[i], "Newman1D")
         || CCTK_EQUALS(con2prim_backup_routines[i], "Newman1D_entropy")) {
        CCTK_VERROR(
              "Selected parameter option for con2prim_backup_routines[%d] = %s is "
              "incompatible with\n"
              "hybrid EOS. Please change the routine.",
              i, con2prim_backup_routines[i]);
      }
    }
  }
  else if(CCTK_EQUALS(EOS_type, "Tabulated")) {
    if(Y_e_atm == -1) {
      CCTK_ERROR("Parameter Y_e_atm must be set in the parameter file");
    }
    else if(Y_e_atm < 0) {
      CCTK_ERROR("Parameter Y_e_atm must be non-negative.");
    }

    if(Y_e_min < 0 && Y_e_min != -1) {
      CCTK_ERROR("Parameter Y_e_min must be non-negative.");
    }

    if(Y_e_max < 0 && Y_e_max != -1) {
      CCTK_ERROR("Parameter Y_e_max must be non-negative.");
    }

    if(T_atm == -1) {
      CCTK_ERROR("Parameter T_atm must be set in the parameter file");
    }
    else if(T_atm < 0) {
      CCTK_ERROR("Parameter T_atm must be non-negative.");
    }

    if(T_min < 0 && T_min != -1) {
      CCTK_ERROR("Parameter T_min must be non-negative.");
    }

    if(T_max < 0 && T_max != -1) {
      CCTK_ERROR("Parameter T_max must be non-negative.");
    }

    if(CCTK_EQUALS(con2prim_routine, "Noble1D")
       || CCTK_EQUALS(con2prim_routine, "Noble1D_entropy")
       || CCTK_EQUALS(con2prim_routine, "Noble1D_entropy2")
       || CCTK_EQUALS(con2prim_routine, "Font1D")) {
      CCTK_VERROR(
            "Selected parameter option for con2prim_routine %s is incompatible with\n"
            "tabulated EOS. Please change the routine.",
            con2prim_routine);
    }
    for(int i = 0; i < 3; i++) {
      if(CCTK_EQUALS(con2prim_backup_routines[i], "Noble1D")
         || CCTK_EQUALS(con2prim_backup_routines[i], "Noble1D_entropy")
         || CCTK_EQUALS(con2prim_backup_routines[i], "Noble1D_entropy2")
         || CCTK_EQUALS(con2prim_backup_routines[i], "Font1D")) {
        CCTK_VERROR(
              "Selected parameter option for con2prim_backup_routines[%d] = %s is "
              "incompatible with\n"
              "tabulated EOS. Please change the routine.",
              i, con2prim_backup_routines[i]);
      }
    }
  }

  if(!evolve_entropy) {
    if(CCTK_EQUALS(con2prim_routine, "Noble1D_entropy")
       || CCTK_EQUALS(con2prim_routine, "Noble1D_entropy2")
       || CCTK_EQUALS(con2prim_routine, "Newman1D_entropy")
       || CCTK_EQUALS(con2prim_routine, "Palenzuela1D_entropy")) {
      CCTK_VERROR(
            "Selected parameter option for con2prim_routine %s requires entropy.\n"
            "Please set evolve_entropy=\"yes\" or change the routine.",
            con2prim_routine);
    }
    for(int i = 0; i < 3; i++) {
      if(CCTK_EQUALS(con2prim_backup_routines[i], "Noble1D_entropy")
         || CCTK_EQUALS(con2prim_backup_routines[i], "Noble1D_entropy2")
         || CCTK_EQUALS(con2prim_backup_routines[i], "Newman1D_entropy")
         || CCTK_EQUALS(con2prim_backup_routines[i], "Palenzuela1D_entropy")) {
        CCTK_VERROR(
              "Selected parameter option for con2prim_backup_routines[%d] = %s requires "
              "entropy.\n"
              "Please set evolve_entropy=\"yes\" or change the routine.",
              i, con2prim_backup_routines[i]);
      }
    }
  }
}

void GRHayLib_initialize(CCTK_ARGUMENTS) {

  DECLARE_CCTK_PARAMETERS;

  ghl_params = (ghl_parameters *)calloc(1, sizeof(*ghl_params));
  ghl_eos = (ghl_eos_parameters *)calloc(1, sizeof(*ghl_eos));
  if(ghl_params == NULL || ghl_eos == NULL) {
    free(ghl_eos);
    free(ghl_params);
    ghl_eos = NULL;
    ghl_params = NULL;
    CCTK_ERROR("GRHayLib could not allocate the parameter and EOS structs.");
    return;
  }

  const ghl_con2prim_id_t main = parse_C2P_routine_keyword(con2prim_routine);
  ghl_con2prim_id_t backups[3];
  for(int i = 0; i < 3; i++) {
    backups[i] = parse_C2P_routine_keyword(con2prim_backup_routines[i]);
  }

  GRHayLib_paramcheck();

  ghl_initialize_params(
        main, backups, evolve_entropy, evolve_temperature, calc_primitive_guess,
        Psi6threshold, max_Lorentz_factor, Lorenz_damping_factor, ghl_params);

  ghl_params->ppm_flattening_epsilon = ppm_flattening_epsilon;
  ghl_params->ppm_flattening_omega1 = ppm_flattening_omega1;
  ghl_params->ppm_flattening_omega2 = ppm_flattening_omega2;

  ghl_params->ppm_shock_epsilon = ppm_shock_epsilon;
  ghl_params->ppm_shock_eta1 = ppm_shock_eta1;
  ghl_params->ppm_shock_eta2 = ppm_shock_eta2;
  ghl_params->ppm_shock_k0 = ppm_shock_k0;

  if(CCTK_EQUALS(EOS_type, "Simple")) {
    ghl_con2prim_multi_method = ghl_con2prim_hybrid_multi_method;
    ghl_abort_if_error(ghl_initialize_simple_eos_functions_and_params(
          rho_b_atm, rho_b_min, rho_b_max, P_atm, P_min, P_max, Gamma, ghl_eos));
  }
  else if(CCTK_EQUALS(EOS_type, "Hybrid")) {
    ghl_con2prim_multi_method = ghl_con2prim_hybrid_multi_method;
    ghl_abort_if_error(ghl_initialize_hybrid_eos_functions_and_params(
          rho_b_atm, rho_b_min, rho_b_max, neos, rho_ppoly_in, Gamma_ppoly_in, k_ppoly0,
          Gamma_th, ghl_eos));
  }
  else if(CCTK_EQUALS(EOS_type, "Tabulated")) {
    if(CCTK_EQUALS(EOS_tablepath, "")) {
      CCTK_ERROR("Parameter EOS_tablepath uninitialized.");
    }

    ghl_con2prim_multi_method = ghl_con2prim_tabulated_multi_method;

    // FIXME: change this once the API to the wrapper function is updated
    ghl_initialize_eos_functions(ghl_eos_tabulated);
    ghl_abort_if_error(ghl_initialize_tabulated_eos(
          EOS_tablepath, parse_eos_table_type_keyword(eos_table_type),
          eos_table_clean_sound_speed, enable_backup_nn_primitive_guess, rho_b_atm,
          rho_b_min, rho_b_max, Y_e_atm, Y_e_min, Y_e_max, T_atm, T_min, T_max,
          ghl_eos));
  }
  else if(CCTK_EQUALS(EOS_type, "")) {
    CCTK_VERROR("GRHayLib parameter EOS_type is unset. Please set an EOS type.");
  }
  else {
    CCTK_VERROR(
          "GRHayLib parameter EOS_type has an unsupported type. Please check"
          " the list of parameter options in the param.ccl.");
  }
}

void GRHayLib_terminate(CCTK_ARGUMENTS) {
  /* Also release globals supplied by IllinoisGRMHD's compatibility initializer. */
  if(ghl_eos != NULL && ghl_eos->eos_type == ghl_eos_tabulated) {
    ghl_tabulated_free_memory(ghl_eos);
  }
  free(ghl_eos);
  free(ghl_params);

  ghl_eos = NULL;
  ghl_params = NULL;
}

static ghl_con2prim_id_t parse_C2P_routine_keyword(const char *restrict routine_name) {
  if(CCTK_EQUALS(routine_name, "None")) {
    return ghl_con2prim_id_None;
  }
  else if(CCTK_EQUALS(routine_name, "Noble2D")) {
    return ghl_con2prim_id_Noble2D;
  }
  else if(CCTK_EQUALS(routine_name, "Noble1D")) {
    return ghl_con2prim_id_Noble1D;
  }
  else if(CCTK_EQUALS(routine_name, "Noble1D_entropy")) {
    return ghl_con2prim_id_Noble1D_entropy;
  }
  else if(CCTK_EQUALS(routine_name, "Noble1D_entropy2")) {
    return ghl_con2prim_id_Noble1D_entropy2;
  }
  else if(CCTK_EQUALS(routine_name, "Font1D")) {
    return ghl_con2prim_id_Font1D;
  }
  else if(CCTK_EQUALS(routine_name, "Palenzuela1D")) {
    return ghl_con2prim_id_Palenzuela1D;
  }
  else if(CCTK_EQUALS(routine_name, "Palenzuela1D_entropy")) {
    return ghl_con2prim_id_Palenzuela1D_entropy;
  }
  else if(CCTK_EQUALS(routine_name, "Newman1D")) {
    return ghl_con2prim_id_Newman1D;
  }
  else if(CCTK_EQUALS(routine_name, "Newman1D_entropy")) {
    return ghl_con2prim_id_Newman1D_entropy;
  }
  return (ghl_con2prim_id_t)-100;
}

static int parse_eos_table_type_keyword(const char *restrict table_type) {
  if(CCTK_EQUALS(table_type, "stellarcollapse")) {
    return ghl_eos_table_stellarcollapse;
  }
  return ghl_eos_table_unknown;
}
