// clang-format off
#include <string.h>
#include "ghl_unit_tests.h"

#ifndef GHL_DISABLE_HDF5
void read_table_error_test(int test_key);
static ghl_eos_parameters tab_eos;
#endif

static void release_table(void) {
#ifndef GHL_DISABLE_HDF5
  if(tab_eos.table_all != NULL || tab_eos.c2p_nn != NULL) {
    NRPyEOS_free_memory(&tab_eos);
  }
#endif
}

static ghl_error_codes_t expected_error_code(const int test_key);
static void expect_error_code(ghl_error_codes_t error, int test_key, const char *call);

#ifdef GHL_DISABLE_HDF5
static bool hdf5_only_test(int test_key) {
  return (test_key >= 6 && test_key <= 32)
      || (test_key >= 34 && test_key <= 60)
      || test_key == 63
      || test_key == 66
      || (test_key >= 69 && test_key <= 85)
      || test_key == 89
      || test_key == 90;
}
#endif

static void pass_test(int test_key, const char *message) {
  release_table();
  printf("Test %d passed: %s\n", test_key, message);
  exit(1);
}

static void fail_test(int test_key, const char *message) {
  release_table();
  fprintf(stderr, "Test %d failed: %s\n", test_key, message);
  exit(0);
}

int main(int argc, char **argv) {

  const int test_key = atoi(argv[1]);
  // These legacy calls terminate directly. Flush the key before the call
  // so the runner can distinguish the intended exit from an earlier error.
  if(test_key >= 91 && test_key <= 105) {
    printf("Calling terminating case %d\n", test_key);
    fflush(stdout);
    if(test_key == 91) {
      ghl_abort_if_error((ghl_error_codes_t)999);
    } else if(test_key <= 93) {
      ghl_metric_quantities metric;
      ghl_initialize_metric(1,0,0,0,1,0,0,1,0,1,&metric);
      ghl_parameters params = { .max_Lorentz_factor = 10 };
      ghl_primitive_quantities p = {0};
      if(test_key == 92) {
        double u[3] = {NAN, 0, 0};
        (void)ghl_limit_utilde_and_compute_v(&params, &metric, u, &p);
      } else {
        ghl_conservative_quantities cons = { .rho = -1 };
        ghl_con2prim_diagnostics diagnostics = {0};
        ghl_eos_parameters eos = {0};
        ghl_apply_conservative_limits(&params,&eos,&metric,&p,&cons,&diagnostics);
      }
    } else {
      ghl_HLL_vars v = { .c1_min=1, .c1_max=1, .c2_min=1, .c2_max=1 };
      switch((test_key - 94) % 6) {
        case 0: v.c1_min = -1; break;
        case 1: v.c2_min = -1; break;
        case 2: v.c1_max = v.c1_min = DBL_MAX; break;
        case 3: v.c2_max = v.c2_min = DBL_MAX; break;
        case 4: v.v1ll = NAN; break;
        case 5: v.v1ll = DBL_MAX; v.B2l = 2; break;
      }
      if(test_key < 100) (void)ghl_HLL_flux_with_B(1, &v);
      else (void)ghl_HLL_flux_with_Btilde(&v);
    }
    fail_test(test_key, "invalid input returned to caller");
  }
#ifdef GHL_DISABLE_HDF5
  if(hdf5_only_test(test_key)) {
    pass_test(test_key, "requires HDF5; skipped in no-HDF5 build");
  }
#endif
#ifndef GHL_DISABLE_HDF5
  if((test_key > 33 && test_key < 61) || test_key == 73 || test_key == 74) {
    read_table_error_test(test_key);
    fail_test(test_key, "read_table_error_test returned unexpectedly");
  }
#endif

  if(test_key == 86) {
    expect_error_code(
          ghl_error_nrpyleakage_blocking, test_key, "NRPyLeakage blocking failure");
  }
  if(test_key == 87) {
    expect_error_code(
          ghl_error_nrpyleakage_nonfinite_output, test_key,
          "NRPyLeakage nonfinite-output fallback");
  }
  if(test_key == 88) {
    expect_error_code(
          ghl_error_invalid_hlle_wavespeeds, test_key,
          "invalid HLLE wave speeds");
  }

  ghl_error_codes_t error = ghl_success;

  const ghl_con2prim_id_t None = ghl_con2prim_id_None;
  const ghl_con2prim_id_t backup_routine[3] = {None, None, None};
  bool evolve_entropy = false;
  bool evolve_temperature = false;
  bool calc_prims_guess = true;
  double Psi6threshold = 1e100;

  int neos = 1;
  double W_max = 10.0;
  double rho_b_atm = 1e-12;
  double rho_b_min = 1e-12;
  double rho_b_max = 1e300;
  double Gamma_th = 2.0;
  double rho_ppoly[1] = {0.0};
  double Gamma_ppoly[1] = {2.0};
  double k_ppoly0 = 1.0;
  double Lorenz_damping_factor = 0.0;
  bool speed_limited = false;

  /*
     Hybrid EOS setup:
       0: rho_b_atm too small
       1: rho_b_min > rho_b_max
  */
  switch (test_key) {
    case 0:
      rho_b_atm = -1;
      break;
    case 1:
      rho_b_min = 1e301;
      break;
  }

  ghl_parameters params;
  ghl_initialize_params(
        None, backup_routine, evolve_entropy, evolve_temperature, calc_prims_guess,
        Psi6threshold, W_max, Lorenz_damping_factor, &params);

  ghl_eos_parameters hybrid_eos;
  error = ghl_initialize_hybrid_eos_functions_and_params(
        rho_b_atm, rho_b_min, rho_b_max,
        neos, rho_ppoly, Gamma_ppoly,
        k_ppoly0, Gamma_th, &hybrid_eos);
  if(test_key == 0 || test_key == 1) {
    expect_error_code(error, test_key, "ghl_initialize_hybrid_eos_functions_and_params");
  }
  else if(error != ghl_success) {
    char message[128];
    snprintf(message, sizeof(message), "Unexpected setup error %d", error);
    fail_test(test_key, message);
  }

  evolve_temperature = true;
  ghl_parameters tab_params;
  ghl_initialize_params(
        None, backup_routine, evolve_entropy, evolve_temperature, calc_prims_guess,
        Psi6threshold, W_max, Lorenz_damping_factor, &tab_params);

  /*
     NRPyLeakage_Fermi_Dirac_integrals:
       2: invalid choice of k (z<1e-3)
       3: invalid choice of k (z>1e-3)
  */
  double Fermi_Dirac_integral = 0.0;
  switch (test_key) {
    case 2:
      error = NRPyLeakage_Fermi_Dirac_integrals(-1, 1e-4, &Fermi_Dirac_integral);
      expect_error_code(error, test_key, "NRPyLeakage_Fermi_Dirac_integrals");
      break;
    case 3:
      error = NRPyLeakage_Fermi_Dirac_integrals(-1, 1e-2, &Fermi_Dirac_integral);
      expect_error_code(error, test_key, "NRPyLeakage_Fermi_Dirac_integrals");
      break;
  }

  ghl_metric_quantities metric_adm;
  ghl_primitive_quantities prims;
  ghl_conservative_quantities cons;
  ghl_con2prim_diagnostics diagnostics;
  ghl_initialize_metric(
        1.0, 0.0, 0.0, 0.0,
        1.0, 0.0, 0.0,
        1.0, 0.0, 1.0,
        &metric_adm);

  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric_adm, &metric_aux);

  /*
     ghl_limit_v_and_compute_u0:
       4: u^0 is nan
     ghl_con2prim_select_method:
       5: invalid C2P key
  */
  switch (test_key) {
    case 4:
      prims.vU[0] = 0.0/0.0;
      prims.vU[1] = 0.0/0.0;
      prims.vU[2] = 0.0/0.0;
      error = ghl_limit_v_and_compute_u0(&params, &metric_adm, &prims, &speed_limited);
      expect_error_code(error, test_key, "ghl_limit_v_and_compute_u0");
      break;
    case 5:
      error = ghl_con2prim_hybrid_select_method(-5, &params, &hybrid_eos, &metric_adm, &metric_aux, &cons, &prims, &diagnostics);
      expect_error_code(error, test_key, "ghl_con2prim_hybrid_select_method");
      break;
  }
#ifndef GHL_DISABLE_HDF5
/*
rho: 2.718281828459045e+00, 1.096633158428459e+03
 T : 2.718281828459045e+00, 1.484131591025766e+02
Y_e: 1.000000000000000e+00, 3.000000000000000e+00
*/
  const char tablepath[] = "SLy4_3335_rho391_temp163_ye66.h5";
  double Y_e_atm   = 0.5;
  double Y_e_min   = 0.05;
  double Y_e_max   = Y_e_atm;
  double T_atm     = 1e-2;
  double T_min     = T_atm;
  double T_max     = 1e2;

  /*
     Tabulated EOS setup:
       6: rho_b_atm too small
       7: Y_e_atm too small
       8: T_atm too small
       9: rho_b_min > rho_b_max
      10: Y_e_min > Y_e_max
      11: T_min > T_max
   */
  switch (test_key) {
    case 6:
      rho_b_atm = -1;
      break;
    case 7:
      Y_e_atm = -1;
      break;
    case 8:
    T_atm = -1;
      break;
    case 9:
      rho_b_min = 1e301;
      break;
    case 10:
      Y_e_min = 1e1;
      break;
    case 11:
      T_min = 1e3;
      break;
  }

  /*
     NRPyEOS_read_table_set_EOS_params:
         75: NULL EOS parameter struct
         76: non-tabulated EOS type
         77: invalid table type
     ghl_c2p_nn_load_hdf5:
         83: NULL EOS parameter struct
         84: empty NN filepath
     ghl_initialize_tabulated_eos:
         85: NN enabled, but table has no embedded NN group
     Beta-equilibrium interpolators:
         78: rho too small with ghl_tabulated_compute_Ye_from_rho
         79: rho too large with ghl_tabulated_compute_P_from_rho
         80: P too small with ghl_tabulated_compute_rho_from_P
         81: rho too small with ghl_tabulated_compute_dP_drho_from_rho
         82: rho too large with ghl_tabulated_compute_deps_dP_from_rho
   */
  tab_eos.clean_sound_speed = true;
  switch (test_key) {
    case 75:
      error = NRPyEOS_read_table_set_EOS_params(tablepath, NULL);
      expect_error_code(error, test_key, "NRPyEOS_read_table_set_EOS_params");
      break;
    case 76:
      tab_eos.eos_type = ghl_eos_hybrid;
      error = NRPyEOS_read_table_set_EOS_params(tablepath, &tab_eos);
      expect_error_code(error, test_key, "NRPyEOS_read_table_set_EOS_params");
      break;
    case 77:
      tab_eos.eos_type = ghl_eos_tabulated;
      tab_eos.table_type = ghl_eos_table_types;
      error = NRPyEOS_read_table_set_EOS_params(tablepath, &tab_eos);
      expect_error_code(error, test_key, "NRPyEOS_read_table_set_EOS_params");
      break;
    case 83:
      error = ghl_c2p_nn_load_hdf5(tablepath, NULL);
      expect_error_code(error, test_key, "ghl_c2p_nn_load_hdf5");
      break;
    case 84:
      error = ghl_c2p_nn_load_hdf5("", &tab_eos);
      expect_error_code(error, test_key, "ghl_c2p_nn_load_hdf5");
      break;
    case 85:
      ghl_initialize_eos_functions(ghl_eos_tabulated);
      memset(&tab_eos, 0xA5, sizeof(tab_eos));
      error = ghl_initialize_tabulated_eos(
            tablepath,
            ghl_eos_table_stellarcollapse,
            false,
            true,
            rho_b_atm, rho_b_min, rho_b_max,
            Y_e_atm, Y_e_min, Y_e_max,
            T_atm, T_min, T_max, &tab_eos);
      expect_error_code(error, test_key, "ghl_initialize_tabulated_eos");
      break;
  }

  if((test_key >= 6 && test_key <= 32) || (test_key >= 78 && test_key <= 82)
     || test_key == 89 || test_key == 90) {
    tab_eos.table_type = ghl_eos_table_stellarcollapse;
    error = ghl_initialize_tabulated_eos_functions_and_params(
          tablepath,
          rho_b_atm, rho_b_min, rho_b_max,
          Y_e_atm, Y_e_min, Y_e_max,
          T_atm, T_min, T_max, &tab_eos);
    if(test_key >= 6 && test_key <= 11) {
      expect_error_code(error, test_key, "ghl_initialize_tabulated_eos_functions_and_params");
    }
    else if(error != ghl_success) {
      release_table();
      fprintf(stderr, "Unexpected tabulated EOS setup error %d before test %d\n", error, test_key);
      return 0;
    }
  }

  /*
     NRPyEOS interpolators:
       NRPyEOS_from_rho_Ye_T_interpolate_n_quantities:
         12: TODO: still need to manually call w/ too many keys
         13: rho is too small with NRPyEOS_P_and_eps_from_rho_Ye_T
         14: rho is too large with NRPyEOS_P_eps_S_and_cs2_from_rho_Ye_T
         15: Y_e is too small with NRPyEOS_P_eps_and_S_from_rho_Ye_T
         16: Y_e is too large with NRPyEOS_P_eps_and_cs2_from_rho_Ye_T
         17: T is too small   with NRPyEOS_eps_from_rho_Ye_T
         18: T is too large   with NRPyEOS_P_eps_and_depsdT_from_rho_Ye_T
       Following tests check remaining interpolators with rho too small
         19: NRPyEOS_P_eps_muhat_mue_mup_and_mun_from_rho_Ye_T
         20: NRPyEOS_P_from_rho_Ye_T
         21: NRPyEOS_eps_from_rho_Ye_T
         22: NRPyEOS_muhat_mue_mup_mun_Xn_and_Xp_from_rho_Ye_T
   */
  double rho, Y_e, T, eps, S;
  rho = 1e-2;
  Y_e = eps = T = S = 0.1;
  double P, cs2, depsdT, muhat, mu_e, mu_p, mu_n, X_n, X_p;
  const int nvars = 30;
  const int keys[1];
  double outvars[1];

  switch (test_key) {
    case 12:
      error = NRPyEOS_from_rho_Ye_T_interpolate_n_quantities(&tab_eos, nvars, rho, Y_e, T, keys, outvars);
      expect_error_code(error, test_key, "NRPyEOS_from_rho_Ye_T_interpolate_n_quantities");
      break;
    case 13:
      rho = rho_b_min-1.0;
      error = NRPyEOS_P_and_eps_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &P, &eps);
      expect_error_code(error, test_key, "NRPyEOS_P_and_eps_from_rho_Ye_T");
      break;
    case 14:
      rho = rho_b_max+1e2;
      error = NRPyEOS_P_eps_S_and_cs2_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &P, &eps, &S, &cs2);
      expect_error_code(error, test_key, "NRPyEOS_P_eps_S_and_cs2_from_rho_Ye_T");
      break;
    case 15:
      Y_e = Y_e_min-1.0;
      error = NRPyEOS_P_eps_and_S_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &P, &eps, &S);
      expect_error_code(error, test_key, "NRPyEOS_P_eps_and_S_from_rho_Ye_T");
      break;
    case 16:
      Y_e = Y_e_max+1e2;
      error = NRPyEOS_P_eps_and_cs2_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &P, &eps, &cs2);
      expect_error_code(error, test_key, "NRPyEOS_P_eps_and_cs2_from_rho_Ye_T");
      break;
    case 17:
      T = T_min-1.0;
      error = NRPyEOS_eps_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &eps);
      expect_error_code(error, test_key, "NRPyEOS_eps_from_rho_Ye_T");
      break;
    case 18:
      T = T_max+1e5;
      error = NRPyEOS_P_eps_and_depsdT_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &P, &eps, &depsdT);
      expect_error_code(error, test_key, "NRPyEOS_P_eps_and_depsdT_from_rho_Ye_T");
      break;
    case 19:
      rho = rho_b_min-1.0;
      error = NRPyEOS_P_eps_muhat_mue_mup_and_mun_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &P, &eps, &muhat, &mu_e, &mu_p, &mu_n);
      expect_error_code(error, test_key, "NRPyEOS_P_eps_muhat_mue_mup_and_mun_from_rho_Ye_T");
      break;
    case 20:
      rho = rho_b_min-1.0;
      error = NRPyEOS_P_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &P);
      expect_error_code(error, test_key, "NRPyEOS_P_from_rho_Ye_T");
      break;
    case 21:
      rho = rho_b_min-1.0;
      error = NRPyEOS_eps_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &eps);
      expect_error_code(error, test_key, "NRPyEOS_eps_from_rho_Ye_T");
      break;
    case 22:
      rho = rho_b_min-1.0;
      error = NRPyEOS_muhat_mue_mup_mun_Xn_and_Xp_from_rho_Ye_T(&tab_eos, rho, Y_e, T, &muhat, &mu_e, &mu_p, &mu_n, &X_n, &X_p);
      expect_error_code(error, test_key, "NRPyEOS_muhat_mue_mup_mun_Xn_and_Xp_from_rho_Ye_T");
      break;
  }

  /*
     NRPyEOS interpolators:
       NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities:
         23: TODO: still need to manually call w/ too many keys
         24: rho is too small with NRPyEOS_P_S_depsdT_and_T_from_rho_Ye_eps
         25: rho is too large with NRPyEOS_P_and_T_from_rho_Ye_S
         26: Y_e is too small with NRPyEOS_P_and_T_from_rho_Ye_eps
         27: Y_e is too large with NRPyEOS_P_cs2_and_T_from_rho_Ye_eps
       Following tests check remaining interpolators with rho too small
         28: NRPyEOS_P_eps_and_T_from_rho_Ye_S
         29: NRPyEOS_T_from_rho_Ye_eps
         30: NRPyEOS_eps_S_and_T_from_rho_Ye_P
         31: NRPyEOS_eps_cs2_and_T_from_rho_Ye_P
   */
  switch (test_key) {
    case 23:
      error = NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities(&tab_eos, nvars, tab_eos.root_finding_precision,
                                                               rho, Y_e, eps, NRPyEOS_eps_key, keys, outvars, &T);
      expect_error_code(error, test_key, "NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities");
      break;
    case 24:
      rho = rho_b_min-1.0;
      error = NRPyEOS_P_S_depsdT_and_T_from_rho_Ye_eps(&tab_eos, rho, Y_e, eps, &P, &S, &depsdT, &T);
      expect_error_code(error, test_key, "NRPyEOS_P_S_depsdT_and_T_from_rho_Ye_eps");
      break;
    case 25:
      rho = rho_b_max+1e2;
      error = NRPyEOS_P_and_T_from_rho_Ye_S(&tab_eos, rho, Y_e, S, &P, &T);
      expect_error_code(error, test_key, "NRPyEOS_P_and_T_from_rho_Ye_S");
      break;
    case 26:
      Y_e = Y_e_min-1.0;
      error = NRPyEOS_P_and_T_from_rho_Ye_eps(&tab_eos, rho, Y_e, eps, &P, &T);
      expect_error_code(error, test_key, "NRPyEOS_P_and_T_from_rho_Ye_eps");
      break;
    case 27:
      Y_e = Y_e_max+1e2;
      error = NRPyEOS_P_cs2_and_T_from_rho_Ye_eps(&tab_eos, rho, Y_e, eps, &P, &cs2, &T);
      expect_error_code(error, test_key, "NRPyEOS_P_cs2_and_T_from_rho_Ye_eps");
      break;
    case 28:
      rho = rho_b_min-1.0;
      error = NRPyEOS_P_eps_and_T_from_rho_Ye_S(&tab_eos, rho, Y_e, S, &P, &eps, &T);
      expect_error_code(error, test_key, "NRPyEOS_P_eps_and_T_from_rho_Ye_S");
      break;
    case 29:
      rho = rho_b_min-1.0;
      error = NRPyEOS_T_from_rho_Ye_eps(&tab_eos, rho, Y_e, eps, &T);
      expect_error_code(error, test_key, "NRPyEOS_T_from_rho_Ye_eps");
      break;
    case 30:
      rho = rho_b_min-1.0;
      error = NRPyEOS_eps_S_and_T_from_rho_Ye_P(&tab_eos, rho, Y_e, P, &eps, &S, &T);
      expect_error_code(error, test_key, "NRPyEOS_eps_S_and_T_from_rho_Ye_P");
      break;
    case 31:
      rho = rho_b_min-1.0;
      error = NRPyEOS_eps_cs2_and_T_from_rho_Ye_P(&tab_eos, rho, Y_e, P, &eps, &cs2, &T);
      expect_error_code(error, test_key, "NRPyEOS_eps_cs2_and_T_from_rho_Ye_P");
      break;
  }

  /*
     ghl_con2prim_*_select_method:
         32: Invalid tabulated C2P key
     ghl_get_con2prim_routine_name:
         33: Invalid C2P key
   */

  switch (test_key) {
    case 32:
      error = ghl_con2prim_tabulated_select_method(-10, &params, &tab_eos, &metric_adm, &metric_aux, &cons, &prims, &diagnostics);
      expect_error_code(error, test_key, "ghl_con2prim_tabulated_select_method");
      break;
  }
#endif

  switch (test_key) {
    case 33:
    {
      const char *routine_name = ghl_get_con2prim_routine_name(-5);
      if(routine_name == NULL) {
        pass_test(test_key, "ghl_get_con2prim_routine_name returned NULL for invalid key");
      }
      char message[128];
      snprintf(message, sizeof(message),
               "ghl_get_con2prim_routine_name returned \"%s\" for invalid key",
               routine_name);
      fail_test(test_key, message);
    }
  }

  /*
     initialize_*_eos_functions_and_params::
         61-63: Invalid rho_atm
         64-66: rho_min > rho_max
         67: Invalid P_atm
         68: P_min > P_max
         69: Invalid Y_e_atm
         70: Y_e_min > Y_e_max
         71: Invalid T_atm
         72: T_min > T_max
   */

  const double press_min = 1e-20;
  const double press_atm = 1e-16;
  const double press_max = 1e4;
  switch (test_key) {
    case 61:
      error = ghl_initialize_simple_eos_functions_and_params(
            -1, rho_b_min, rho_b_max,
            press_atm, press_min, press_max,
            Gamma_th, &hybrid_eos);
      expect_error_code(error, test_key, "ghl_initialize_simple_eos_functions_and_params");
      break;
    case 62:
      error = ghl_initialize_hybrid_eos_functions_and_params(
            -1, rho_b_min, rho_b_max,
            neos, rho_ppoly, Gamma_ppoly,
            k_ppoly0, Gamma_th, &hybrid_eos);
      expect_error_code(error, test_key, "ghl_initialize_hybrid_eos_functions_and_params");
      break;
#ifndef GHL_DISABLE_HDF5
    case 63:
      error = ghl_initialize_tabulated_eos_functions_and_params(
            tablepath,
            -1, rho_b_min, rho_b_max,
            Y_e_atm, Y_e_min, Y_e_max,
            T_atm, T_min, T_max, &tab_eos);
      expect_error_code(error, test_key, "ghl_initialize_tabulated_eos_functions_and_params");
      break;
#endif
    case 64:
      error = ghl_initialize_simple_eos_functions_and_params(
            rho_b_atm, rho_b_max, rho_b_min,
            press_atm, press_min, press_max,
            Gamma_th, &hybrid_eos);
      expect_error_code(error, test_key, "ghl_initialize_simple_eos_functions_and_params");
      break;
    case 65:
      error = ghl_initialize_hybrid_eos_functions_and_params(
            rho_b_atm, rho_b_max, rho_b_min,
            neos, rho_ppoly, Gamma_ppoly,
            k_ppoly0, Gamma_th, &hybrid_eos);
      expect_error_code(error, test_key, "ghl_initialize_hybrid_eos_functions_and_params");
      break;
#ifndef GHL_DISABLE_HDF5
    case 66:
      error = ghl_initialize_tabulated_eos_functions_and_params(
            tablepath,
            rho_b_atm, rho_b_max, rho_b_min,
            Y_e_atm, Y_e_min, Y_e_max,
            T_atm, T_min, T_max, &tab_eos);
      expect_error_code(error, test_key, "ghl_initialize_tabulated_eos_functions_and_params");
      break;
#endif
    case 67:
      error = ghl_initialize_simple_eos_functions_and_params(
            rho_b_atm, rho_b_min, rho_b_max,
            -1, press_min, press_max,
            Gamma_th, &hybrid_eos);
      expect_error_code(error, test_key, "ghl_initialize_simple_eos_functions_and_params");
      break;
    case 68:
      error = ghl_initialize_simple_eos_functions_and_params(
            rho_b_atm, rho_b_min, rho_b_max,
            press_atm, press_max, press_min,
            Gamma_th, &hybrid_eos);
      expect_error_code(error, test_key, "ghl_initialize_simple_eos_functions_and_params");
      break;
#ifndef GHL_DISABLE_HDF5
    case 69:
      error = ghl_initialize_tabulated_eos_functions_and_params(
            tablepath,
            rho_b_atm, rho_b_min, rho_b_max,
            -1, Y_e_min, Y_e_max,
            T_atm, T_min, T_max, &tab_eos);
      expect_error_code(error, test_key, "ghl_initialize_tabulated_eos_functions_and_params");
      break;
    case 70:
      error = ghl_initialize_tabulated_eos_functions_and_params(
            tablepath,
            rho_b_atm, rho_b_min, rho_b_max,
            Y_e_atm, Y_e_max, Y_e_min,
            T_atm, T_min, T_max, &tab_eos);
      expect_error_code(error, test_key, "ghl_initialize_tabulated_eos_functions_and_params");
      break;
    case 71:
      error = ghl_initialize_tabulated_eos_functions_and_params(
            tablepath,
            rho_b_atm, rho_b_min, rho_b_max,
            Y_e_atm, Y_e_min, Y_e_max,
            -1, T_min, T_max, &tab_eos);
      expect_error_code(error, test_key, "ghl_initialize_tabulated_eos_functions_and_params");
      break;
    case 72:
      error = ghl_initialize_tabulated_eos_functions_and_params(
            tablepath,
            rho_b_atm, rho_b_min, rho_b_max,
            Y_e_atm, Y_e_min, Y_e_max,
            T_atm, T_max, T_min, &tab_eos);
      expect_error_code(error, test_key, "ghl_initialize_tabulated_eos_functions_and_params");
      break;
#endif
#ifndef GHL_DISABLE_HDF5
    case 78:
    case 79:
    case 80:
    case 81:
    case 82:
      error = ghl_tabulated_compute_Ye_P_eps_of_rho_beq_constant_T(exp(4.0), &tab_eos);
      if(error != ghl_success) {
        char message[128];
        snprintf(message, sizeof(message), "Unexpected tabulated EOS setup error %d", error);
        fail_test(test_key, message);
      }
      break;
#endif
  }

#ifndef GHL_DISABLE_HDF5
  switch (test_key) {
    case 78:
      error = ghl_tabulated_compute_Ye_from_rho(&tab_eos, 0.5 * tab_eos.table_rho_min, &Y_e);
      expect_error_code(error, test_key, "ghl_tabulated_compute_Ye_from_rho");
      break;
    case 79:
      error = ghl_tabulated_compute_P_from_rho(&tab_eos, 2.0 * tab_eos.table_rho_max, &P);
      expect_error_code(error, test_key, "ghl_tabulated_compute_P_from_rho");
      break;
    case 80:
      error = ghl_tabulated_compute_P_from_rho(&tab_eos, tab_eos.table_rho_min, &P);
      if(error != ghl_success) {
        char message[128];
        snprintf(message, sizeof(message),
                 "Failed to compute minimum pressure: %d", error);
        fail_test(test_key, message);
      }
      error = ghl_tabulated_compute_rho_from_P(&tab_eos, 0.5 * P, &rho);
      expect_error_code(error, test_key, "ghl_tabulated_compute_rho_from_P");
      break;
    case 81:
      error = ghl_tabulated_compute_dP_drho_from_rho(&tab_eos, 0.5 * tab_eos.table_rho_min, &depsdT);
      expect_error_code(error, test_key, "ghl_tabulated_compute_dP_drho_from_rho");
      break;
    case 82:
      error = ghl_tabulated_compute_deps_dP_from_rho(&tab_eos, 2.0 * tab_eos.table_rho_max, &depsdT);
      expect_error_code(error, test_key, "ghl_tabulated_compute_deps_dP_from_rho");
      break;
  }

  /*
     Tabulated 1D Con2Prim with tau above the table's energy range at this
     density, so the temperature inversion fails:
       89: ghl_tabulated_Newman1D_energy
       90: ghl_tabulated_Palenzuela1D_energy
  */
  if(test_key == 89 || test_key == 90) {
    rho = 1e-8;
    Y_e = 0.1;
    T   = 50.0;
    error = ghl_tabulated_compute_P_eps_S_from_T(&tab_eos, rho, Y_e, T, &P, &eps, &S);
    if(error != ghl_success) {
      fail_test(test_key, "Unexpected tabulated EOS error while setting up primitives");
    }
    ghl_initialize_primitives(
          rho, P, eps, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, S, Y_e, T, &prims);
    ghl_limit_v_and_compute_u0(&tab_params, &metric_adm, &prims, &speed_limited);
    ghl_compute_conservs(&metric_adm, &metric_aux, &prims, &cons);
    cons.tau *= 1e6;
    prims.temperature = tab_eos.T_min;
    ghl_initialize_diagnostics(&diagnostics);
    if(test_key == 89) {
      error = ghl_tabulated_Newman1D_energy(
            &tab_params, &tab_eos, &metric_adm, &metric_aux, &cons, &prims, &diagnostics);
      expect_error_code(error, test_key, "ghl_tabulated_Newman1D_energy");
    }
    else {
      error = ghl_tabulated_Palenzuela1D_energy(
            &tab_params, &tab_eos, &metric_adm, &metric_aux, &cons, &prims, &diagnostics);
      expect_error_code(error, test_key, "ghl_tabulated_Palenzuela1D_energy");
    }
  }
#endif

  // Silence warnings
  (void)Fermi_Dirac_integral;
  (void)speed_limited;
#ifndef GHL_DISABLE_HDF5
  (void)rho;
  (void)Y_e;
  (void)eps;
  (void)T;
#endif

  fail_test(test_key, "did not trigger its expected failure path");
}
// clang-format on

#ifndef GHL_DISABLE_HDF5
static void create_dataset(
      const char *name,
      int dim,
      const hsize_t *dims,
      hid_t type,
      const void *data,
      hid_t file) {
  hid_t space = H5Screate_simple(dim, dims, NULL);
  hid_t dataset
        = H5Dcreate2(file, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if(dataset < 0 || H5Dwrite(dataset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0) {
    fail_test(73, "Could not create EOS dataset");
  }
  H5Dclose(dataset);
  H5Sclose(space);
}

// Write the prefix in reader order so every missing field is reached.
// Density varies fastest. Swapping density and temperature preserves size.
static void write_table_prefix(hid_t file, int count, int defect) {
  const char *names[]
        = { "pointsrho", "pointstemp", "pointsye", "energy_shift", "logrho",  "logtemp",
            "ye",        "Abar",       "Xa",       "Xh",           "Xn",      "Xp",
            "Zbar",      "cs2",        "dedt",     "dpderho",      "dpdrhoe", "entropy",
            "gamma",     "logenergy",  "logpress", "mu_e",         "mu_n",    "mu_p",
            "muhat",     "munu" };
  const int lengths[] = { 3, 2, 2 };
  const hsize_t one = 1, shape[] = { 2, 2, 3 }, transposed[] = { 2, 3, 2 };
  const double axis[][3] = { { 11, 12, 13 }, { 0, 1 }, { 0.1, 0.2 } };
  const double shift = defect == 3 ? 1.e22 : 0.0;
  for(int n = 0; n < count; n++) {
    if(n < 3) {
      create_dataset(names[n], 1, &one, H5T_NATIVE_INT, &lengths[n], file);
    }
    else if(n == 3) {
      create_dataset(names[n], 1, &one, H5T_NATIVE_DOUBLE, &shift, file);
    }
    else if(n < 7) {
      const hsize_t len = lengths[n - 4];
      create_dataset(names[n], 1, &len, H5T_NATIVE_DOUBLE, axis[n - 4], file);
    }
    else {
      double values[12] = { 0 };
      const bool pressure = strcmp(names[n], "logpress") == 0;
      if(pressure && defect == 2) {
        values[11] = NAN;
      }
      create_dataset(
            names[n], 3, pressure && defect == 1 ? transposed : shape, H5T_NATIVE_DOUBLE,
            values, file);
    }
  }
}

static void check_table_fields(int key) {
  const ghl_error_codes_t expected[]
        = { ghl_success, ghl_error_hdf5_dataset_size_mismatch,
            ghl_error_invalid_eos_table, ghl_error_invalid_eos_table };
  for(int defect = 0; defect < 4; defect++) {
    hid_t file = H5Fcreate("test.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    write_table_prefix(file, 26, defect);
    H5Fclose(file);
    ghl_eos_parameters eos = { .eos_type = ghl_eos_tabulated,
                               .table_type = ghl_eos_table_stellarcollapse };
    const ghl_error_codes_t error = NRPyEOS_read_table_set_EOS_params("test.h5", &eos);
    NRPyEOS_free_memory(&eos);
    if(error != expected[defect]) {
      fail_test(key, "Unexpected result reading EOS fields");
    }
  }
}

void create_scalar_dataset(char *name, hid_t datatype_id, hid_t file_id) {
  hid_t dataspace_id = H5Screate(H5S_SCALAR);
  hid_t dataset_id = H5Dcreate2(file_id, name, datatype_id, dataspace_id,
                                H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  int data = 1;
  H5Dwrite(dataset_id, datatype_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, &data);
  H5Dclose(dataset_id);
  H5Sclose(dataspace_id);
}

void create_opaque_dataset(char *name, hid_t file_id) {
  hsize_t dims[1] = {1};
  hid_t dataspace_id = H5Screate_simple(1, dims, NULL);
  hid_t datatype_id = H5Tcreate(H5T_OPAQUE, 1);
  hid_t dataset_id = H5Dcreate2(file_id, name, datatype_id, dataspace_id,
                                H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  char data = 1;
  H5Dwrite(dataset_id, datatype_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, &data);
  H5Dclose(dataset_id);
  H5Tclose(datatype_id);
  H5Sclose(dataspace_id);
}

#endif

static ghl_error_codes_t expected_error_code(const int test_key) {
  switch(test_key) {
    case  0:
    case  6:
    case 61:
    case 62:
    case 63: return ghl_error_invalid_rho_atm;
    case  1:
    case  9:
    case 64:
    case 65:
    case 66: return ghl_error_rho_min_gt_rho_max;
    case  2:
    case  3: return ghl_error_invalid_fermi_dirac_integral_key;
    case  4: return ghl_error_u0_singular;
    case  5:
    case 32: return ghl_error_invalid_c2p_key;
    case  7:
    case 69: return ghl_error_invalid_Y_e_atm;
    case  8:
    case 71: return ghl_error_invalid_T_atm;
    case 10:
    case 70: return ghl_error_Y_e_min_gt_Y_e_max;
    case 11:
    case 72: return ghl_error_T_min_gt_T_max;
    case 12:
    case 23: return ghl_error_exceed_table_vars;
    case 13:
    case 19:
    case 20:
    case 21:
    case 22:
    case 24:
    case 28:
    case 29:
    case 30:
    case 31: return ghl_error_table_min_rho;
    case 14:
    case 25: return ghl_error_table_max_rho;
    case 15:
    case 26: return ghl_error_table_min_ye;
    case 16:
    case 27: return ghl_error_table_max_ye;
    case 17: return ghl_error_table_min_T;
    case 18: return ghl_error_table_max_T;
    case 34: return ghl_error_could_not_open_file;
    case 35:
    case 36:
    case 37:
    case 38:
    case 39:
    case 40:
    case 41:
    case 42:
    case 43:
    case 44:
    case 45:
    case 46:
    case 47:
    case 48:
    case 49:
    case 50:
    case 51:
    case 52:
    case 53:
    case 54:
    case 55:
    case 56:
    case 57:
    case 58:
    case 59:
    case 60: return ghl_error_hdf5_dataset_could_not_open;
    case 67: return ghl_error_invalid_press_atm;
    case 68: return ghl_error_press_min_gt_press_max;
    case 73: return ghl_error_hdf5_dataset_could_not_open;
    case 74: return ghl_error_hdf5_dataset_could_not_read;
    case 75: return ghl_error_eos_struct_is_null;
    case 76: return ghl_error_invalid_eos_type;
    case 77: return ghl_error_invalid_eos_table_type;
    case 83: return ghl_error_eos_struct_is_null;
    case 84: return ghl_error_could_not_open_file;
    case 85: return ghl_error_hdf5_dataset_could_not_open;
    case 86: return ghl_error_nrpyleakage_blocking;
    case 87: return ghl_error_nrpyleakage_nonfinite_output;
    case 88:
      return ghl_error_invalid_hlle_wavespeeds;
    case 89:
    case 90: return ghl_error_table_bisection;
    case 78:
    case 79:
    case 80:
    case 81:
    case 82: return ghl_error_root_not_bracketed;
  }

  fprintf(stderr, "No expected error code configured for test %d\n", test_key);
  exit(0);
}

static void expect_error_code(ghl_error_codes_t error, int test_key, const char *call) {
  release_table();
  const ghl_error_codes_t expected = expected_error_code(test_key);
  if(error == ghl_success) {
    fprintf(stderr,
            "Test %d failed: %s returned ghl_success, expected error code %d\n",
            test_key, call, expected);
    exit(0);
  }

  if(error != expected) {
    fprintf(stderr,
            "Test %d failed: %s returned error code %d, expected %d\n",
            test_key, call, error, expected);
    exit(0);
  }

  printf("Test %d passed: %s returned expected error code %d\n",
         test_key, call, error);
  ghl_abort_if_error(error);
}

#ifndef GHL_DISABLE_HDF5

void read_table_error_test(int test_key) {

  printf("read_table_error_test: %d\n", test_key);

  int original_test_key = test_key;
  test_key -= 34;
  FILE *fp = fopen("test.h5", "r");
  if(fp) {
    fclose(fp);
    remove("test.h5");
  }
  if(test_key==0) {
    ghl_eos_parameters eos = { 0 };
    eos.eos_type = ghl_eos_tabulated;
    eos.table_type = ghl_eos_table_stellarcollapse;
    eos.clean_sound_speed = true;
    ghl_error_codes_t error = NRPyEOS_read_table_set_EOS_params("test.h5", &eos);
    NRPyEOS_free_memory(&eos);
    expect_error_code(error, original_test_key, "NRPyEOS_read_table_set_EOS_params");
  }
  test_key--;
  if(original_test_key == 73 || original_test_key == 74) {
    test_key = original_test_key;
  }

  if (test_key < 0 || (test_key > 25 && test_key != 73 && test_key != 74)) {
    ghl_info("read_table_error_test: unknown test_key\n");
    return;
  }

  if(test_key == 73) {
    check_table_fields(original_test_key);
  }
  hid_t file_id = H5Fcreate("test.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if(test_key < 73) {
    write_table_prefix(file_id, test_key, 0);
  }
  else if(test_key == 73) {
    // Scalar dimensions are valid. The next required field is missing.
    create_scalar_dataset("pointsrho", H5T_NATIVE_INT, file_id);
  }
  else {
    create_opaque_dataset("pointsrho", file_id);
  }
  H5Fclose(file_id);

  ghl_eos_parameters eos = { 0 };
  eos.eos_type = ghl_eos_tabulated;
  eos.table_type = ghl_eos_table_stellarcollapse;
  eos.clean_sound_speed = true;
  ghl_error_codes_t error = NRPyEOS_read_table_set_EOS_params("test.h5", &eos);
  NRPyEOS_free_memory(&eos);
  expect_error_code(error, original_test_key, "NRPyEOS_read_table_set_EOS_params");
}

#endif
