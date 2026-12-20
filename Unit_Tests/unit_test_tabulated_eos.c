#include "ghl_nrpyeos_tabulated.h"
#include "ghl_unit_tests.h"

#define GHL_CASE(name_) case NRPyEOS_ ## name_ ##_key: return #name_
static const char *table_key_to_str(NRPyEOS_keys key) {
  switch(key) {
    GHL_CASE(press);
    GHL_CASE(eps);
    GHL_CASE(entropy);
    GHL_CASE(munu);
    GHL_CASE(cs2);
    GHL_CASE(depsdT);
    GHL_CASE(dPdrho);
    GHL_CASE(dPdeps);
    GHL_CASE(muhat);
    GHL_CASE(mu_e);
    GHL_CASE(mu_p);
    GHL_CASE(mu_n);
    GHL_CASE(X_a);
    GHL_CASE(X_h);
    GHL_CASE(X_n);
    GHL_CASE(X_p);
    GHL_CASE(Abar);
    GHL_CASE(Zbar);
    GHL_CASE(Gamma);
    GHL_CASE(enthalpy);
    default: return "Unknown key";
  }
}

/*
 * (c) 2023 Leo Werneck
 */
int main(int argc, char **argv) {

  double rtol = 1.5e-12;
  double atol = 1e-14;

  if( argc < 2 || argc > 4 ) {
    ghl_error("Correct usage is %s <table path> [rel. err. tolerance] [abs. err. tolerance]\n", argv[0]);
  }
  else if( argc > 2 ) {
    rtol = strtod(argv[1], NULL);
    if( argc > 3 )
      atol = strtod(argv[2], NULL);
  }

  ghl_info("Beginning tabulated EOS unit test...\n");

  // Step 1: Initialize the EOS struct
  ghl_eos_parameters eos = { 0 };
  eos.eos_type = ghl_eos_tabulated;
  eos.table_type = ghl_eos_table_stellarcollapse;
  eos.clean_sound_speed = false;
  ghl_error_codes_t err = ghl_initialize_tabulated_eos_functions_and_params(argv[1], exp(1), -1, -1, 1, -1, -1, exp(1), -1, -1, &eos);
  ghl_abort_if_error(err);

  if(eos.N_rho != 7 || eos.N_T != 5 || eos.N_Ye != 3) {
    ghl_error("Table dimension error: expected 7 x 5 x 3, but got %d x %d x %d\n",
                 eos.N_rho, eos.N_T, eos.N_Ye);
  }
  ghl_info("Table dimensions read in correctly\n");

  if(relative_error(eos.energy_shift, 123e-45) > rtol) {
    ghl_error("Error in energy shift exceeds tolerance: %.15e vs. %.15e\n",
                 eos.energy_shift, 123e-45);
  }
  ghl_info("Energy shift read in correctly\n");

  // Step 2: Begin test
  for(int i=0; i<eos.N_rho; i++) {
    const double logrho = eos.table_logrho[i];
    for(int j=0; j<eos.N_T; j++) {
      const double logT = eos.table_logT[j];
      for(int k=0; k<eos.N_Ye; k++) {
        const double Y_e = eos.table_Y_e[k];
        const int index = i + eos.N_rho*( j + eos.N_T*k );
        if(NRPYEOS_IDX1D(&eos, i, j == 0 ? 0 : j, k) != index
           || NRPYEOS_IDX3D(&eos, i, j << 1, k, NRPyEOS_entropy_key)
                    != NRPyEOS_entropy_key
                             + NRPyEOS_ntablekeys * (index + j * eos.N_rho)) {
          ghl_error("Invalid EOS table offset at (%d,%d,%d)\n", i, j, k);
        }
        for(int var_key=0; var_key<NRPyEOS_ntablekeys; var_key++) {
          if(var_key > NRPyEOS_Gamma_key) {
            continue;
          }
          const double var       = get_table_quantity(var_key, logrho, Y_e, logT);
          const double table_var = eos.table_all[var_key + NRPyEOS_ntablekeys*index];
          if( relative_error(var, table_var) > rtol && fabs(var-table_var) > atol )
            ghl_error("Errors in variable '%s' exceed tolerances: %.15e vs. %.15e\n",
                         table_key_to_str(var_key), var, table_var);
        }
      }
    }
  }
  ghl_info("All table quantities read in correctly!\n");

  ghl_info("Beginning interpolation tests...\n");

  // Set number of points
  const int N_rho = 17;
  const int N_T   = 13;
  const int N_Ye  = 11;

  // Set useful quantities
  const double log_rho_min = log(eos.table_rho_min);
  const double log_rho_max = log(eos.table_rho_max);
  const double log_T_min   = log(eos.table_T_min);
  const double log_T_max   = log(eos.table_T_max);

  // Set step sizes
  const double dlogrho = (log_rho_max       - log_rho_min      )/N_rho;
  const double dlogT   = (log_T_max         - log_T_min        )/N_T;
  const double dYe     = (eos.table_Y_e_max - eos.table_Y_e_min)/N_Ye;

  bool speed_limited;

  // Begin test
  for(int k=0;k<N_Ye;k++) {
    const double Y_e = eos.table_Y_e_min + k*dYe;
    for(int j=0;j<N_T;j++) {
      const double logT = log_T_min + j*dlogT;
      const double T    = exp(logT);
      for(int i=0;i<N_rho;i++) {
        const double logrho = log_rho_min + i*dlogrho;
        const double rho    = exp(logrho);

        // Compute all analytic quantities
        const double P      = exp(get_table_quantity(NRPyEOS_press_key  , logrho, Y_e, logT));
        const double eps    = exp(get_table_quantity(NRPyEOS_eps_key    , logrho, Y_e, logT));
        const double S      =     get_table_quantity(NRPyEOS_entropy_key, logrho, Y_e, logT);
        const double cs2    =     get_table_quantity(NRPyEOS_cs2_key    , logrho, Y_e, logT);
        const double depsdT =     get_table_quantity(NRPyEOS_depsdT_key , logrho, Y_e, logT);
        const double muhat  =     get_table_quantity(NRPyEOS_muhat_key  , logrho, Y_e, logT);
        const double mu_e   =     get_table_quantity(NRPyEOS_mu_e_key   , logrho, Y_e, logT);
        const double mu_p   =     get_table_quantity(NRPyEOS_mu_p_key   , logrho, Y_e, logT);
        const double mu_n   =     get_table_quantity(NRPyEOS_mu_n_key   , logrho, Y_e, logT);
        const double X_p    =     get_table_quantity(NRPyEOS_X_p_key    , logrho, Y_e, logT);
        const double X_n    =     get_table_quantity(NRPyEOS_X_n_key    , logrho, Y_e, logT);

        // Declare interpolated quantities
        double P_interp, eps_interp, T_interp, S_interp, cs2_interp;
        double muhat_interp, mu_e_interp, mu_p_interp, mu_n_interp;
        double depsdT_interp, X_p_interp, X_n_interp;

        // Now perform the interpolations, validating the results
        P_interp = 0.0/0.0;
        ghl_error_codes_t error = ghl_tabulated_compute_P_from_T(&eos, rho, Y_e, T, &P_interp);
        ghl_abort_if_error(error);

        if( relative_error(P, P_interp) > rtol && fabs(P - P_interp) > atol )
          ghl_error("tabulated_compute_P_from_T validation failed:\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       " Varname :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Pressure : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n",
                       P, P_interp, relative_error(P, P_interp), fabs(P - P_interp));

        eps_interp = 0.0/0.0;
        ghl_tabulated_compute_eps_from_T(&eos, rho, Y_e, T, &eps_interp);
        if( relative_error(eps, eps_interp) > rtol && fabs(eps - eps_interp) > atol )
          ghl_error("tabulated_compute_eps_from_T validation failed:\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       " Varname :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Energy   : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n",
                       eps, eps_interp, relative_error(eps, eps_interp), fabs(eps - eps_interp));

        cs2_interp = 0.0/0.0;
        ghl_tabulated_compute_cs2_from_T(&eos, rho, Y_e, T, &cs2_interp);
        if( relative_error(cs2, cs2_interp) > rtol && fabs(cs2 - cs2_interp) > atol )
          ghl_error("tabulated_compute_cs2_from_T validation failed:\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       " Varname :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       "cs2      : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n",
                       cs2, cs2_interp, relative_error(cs2, cs2_interp), fabs(cs2 - cs2_interp));

        P_interp = eps_interp = 0.0/0.0;
        ghl_tabulated_compute_P_eps_from_T(&eos, rho, Y_e, T, &P_interp, &eps_interp);
        if( ( relative_error(P  , P_interp  ) > rtol && fabs(P   - P_interp  ) > atol ) ||
            ( relative_error(eps, eps_interp) > rtol && fabs(eps - eps_interp) > atol ))
          ghl_error("tabulated_compute_P_eps_from_T validation failed:\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       " Varname :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Pressure : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy   : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n",
                       P  , P_interp  , relative_error(P  , P_interp  ), fabs(P   - P_interp  ),
                       eps, eps_interp, relative_error(eps, eps_interp), fabs(eps - eps_interp));

        P_interp = eps_interp = S_interp = 0.0/0.0;
        ghl_tabulated_compute_P_eps_S_from_T(&eos, rho, Y_e, T, &P_interp, &eps_interp, &S_interp);
        if( ( relative_error(P  , P_interp  ) > rtol && fabs(P   - P_interp  ) > atol ) ||
            ( relative_error(eps, eps_interp) > rtol && fabs(eps - eps_interp) > atol ) ||
            ( relative_error(S  , S_interp  ) > rtol && fabs(S   - S_interp  ) > atol ) )
          ghl_error("tabulated_compute_P_eps_S_from_T validation failed:\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       " Varname :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Pressure : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy   : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Entropy  : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n",
                       P  , P_interp  , relative_error(P  , P_interp  ), fabs(P   - P_interp  ),
                       eps, eps_interp, relative_error(eps, eps_interp), fabs(eps - eps_interp),
                       S  , S_interp  , relative_error(S  , S_interp  ), fabs(S   - S_interp  ));

        P_interp = eps_interp = S_interp = cs2_interp = 0.0/0.0;
        ghl_tabulated_compute_P_eps_S_cs2_from_T(&eos, rho, Y_e, T, &P_interp, &eps_interp, &S_interp, &cs2_interp);
        if( ( relative_error(P  , P_interp  ) > rtol && fabs(P   - P_interp  ) > atol ) ||
            ( relative_error(eps, eps_interp) > rtol && fabs(eps - eps_interp) > atol ) ||
            ( relative_error(S  , S_interp  ) > rtol && fabs(S   - S_interp  ) > atol ) ||
            ( relative_error(cs2, cs2_interp) > rtol && fabs(cs2 - cs2_interp) > atol ) )
          ghl_error("tabulated_compute_P_eps_S_cs2_from_T validation failed:\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       " Varname :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Pressure : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy   : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Entropy  : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "cs2      : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n",
                       P  , P_interp  , relative_error(P  , P_interp  ), fabs(P   - P_interp  ),
                       eps, eps_interp, relative_error(eps, eps_interp), fabs(eps - eps_interp),
                       S  , S_interp  , relative_error(S  , S_interp  ), fabs(S   - S_interp  ),
                       cs2, cs2_interp, relative_error(cs2, cs2_interp), fabs(cs2 - cs2_interp));

        P_interp = eps_interp = depsdT_interp = 0.0/0.0;
        ghl_tabulated_compute_P_eps_depsdT_from_T(&eos, rho, Y_e, T, &P_interp, &eps_interp, &depsdT_interp);
        if( ( relative_error(P     , P_interp     ) > rtol && fabs(P      - P_interp     ) > atol ) ||
            ( relative_error(eps   , eps_interp   ) > rtol && fabs(eps    - eps_interp   ) > atol ) ||
            ( relative_error(depsdT, depsdT_interp) > rtol && fabs(depsdT - depsdT_interp) > atol ) )
          ghl_error("tabulated_compute_P_eps_depsdT_from_T validation failed:\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       " Varname :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Pressure : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy   : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "deps/dT  : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n",
                       P     , P_interp     , relative_error(P     , P_interp     ), fabs(P      - P_interp      ),
                       eps   , eps_interp   , relative_error(eps   , eps_interp   ), fabs(eps    - eps_interp    ),
                       depsdT, depsdT_interp, relative_error(depsdT, depsdT_interp), fabs(depsdT - depsdT_interp ));

        P_interp = eps_interp = muhat_interp = mu_e_interp = mu_p_interp = mu_n_interp = 0.0/0.0;
        ghl_tabulated_compute_P_eps_muhat_mue_mup_mun_from_T(&eos, rho, Y_e, T,
                                                             &P_interp, &eps_interp,
                                                             &muhat_interp, &mu_e_interp,
                                                             &mu_p_interp, &mu_n_interp);
        if( ( relative_error(P    , P_interp    ) > rtol && fabs(P     - P_interp    ) > atol ) ||
            ( relative_error(eps  , eps_interp  ) > rtol && fabs(eps   - eps_interp  ) > atol ) ||
            ( relative_error(muhat, muhat_interp) > rtol && fabs(muhat - muhat_interp) > atol ) ||
            ( relative_error(mu_e , mu_e_interp ) > rtol && fabs(mu_e  - mu_e_interp ) > atol ) ||
            ( relative_error(mu_p , mu_p_interp ) > rtol && fabs(mu_p  - mu_p_interp ) > atol ) ||
            ( relative_error(mu_n , mu_n_interp ) > rtol && fabs(mu_n  - mu_n_interp ) > atol ) )
          ghl_error("tabulated_compute_P_eps_muhat_mue_mup_mun_from_T validation failed:\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       " Varname :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Pressure : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy   : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "muhat    : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "mu_e     : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "mu_p     : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "mu_n     : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n",
                       P    , P_interp    , relative_error(P    , P_interp    ), fabs(P     - P_interp    ),
                       eps  , eps_interp  , relative_error(eps  , eps_interp  ), fabs(eps   - eps_interp  ),
                       muhat, muhat_interp, relative_error(muhat, muhat_interp), fabs(muhat - muhat_interp),
                       mu_e , mu_e_interp , relative_error(mu_e , mu_e_interp ), fabs(mu_e  - mu_e_interp ),
                       mu_p , mu_p_interp , relative_error(mu_p , mu_p_interp ), fabs(mu_p  - mu_p_interp ),
                       mu_n , mu_n_interp , relative_error(mu_n , mu_n_interp ), fabs(mu_n  - mu_n_interp ));


        muhat_interp = mu_e_interp = mu_p_interp = mu_n_interp = X_n_interp = X_p_interp = 0.0/0.0;
        ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T(&eos, rho, Y_e, T,
                                                             &muhat_interp, &mu_e_interp, &mu_p_interp,
                                                             &mu_n_interp, &X_n_interp, &X_p_interp);
        if( ( relative_error(muhat, muhat_interp) > rtol && fabs(muhat - muhat_interp) > atol ) ||
            ( relative_error(mu_e , mu_e_interp ) > rtol && fabs(mu_e  - mu_e_interp ) > atol ) ||
            ( relative_error(mu_p , mu_p_interp ) > rtol && fabs(mu_p  - mu_p_interp ) > atol ) ||
            ( relative_error(mu_n , mu_n_interp ) > rtol && fabs(mu_n  - mu_n_interp ) > atol ) ||
            ( relative_error(X_n  , X_n_interp  ) > rtol && fabs(X_n   - X_n_interp  ) > atol ) ||
            ( relative_error(X_p  , X_p_interp  ) > rtol && fabs(X_p   - X_p_interp  ) > atol ) )
          ghl_error("tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T validation failed:\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       " Varname :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n"
                       "muhat : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "mu_e  : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "mu_p  : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "mu_n  : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "X_n   : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "X_p   : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "---------:------------------------:------------------------:------------------------:-----------------------\n",
                       muhat, muhat_interp, relative_error(muhat, muhat_interp), fabs(muhat - muhat_interp),
                       mu_e , mu_e_interp , relative_error(mu_e , mu_e_interp ), fabs(mu_e  - mu_e_interp ),
                       mu_p , mu_p_interp , relative_error(mu_p , mu_p_interp ), fabs(mu_p  - mu_p_interp ),
                       mu_n , mu_n_interp , relative_error(mu_n , mu_n_interp ), fabs(mu_n  - mu_n_interp ),
                       X_n  , X_n_interp  , relative_error(X_n  , X_n_interp  ), fabs(X_n   - X_n_interp  ),
                       X_p  , X_p_interp  , relative_error(X_p  , X_p_interp  ), fabs(X_p   - X_p_interp  ));

        T_interp = eos.table_T_min; P_interp = 0.0/0.0;
        ghl_tabulated_compute_P_T_from_eps(&eos, rho, Y_e, eps, &P_interp, &T_interp);
        if( ( relative_error(T, T_interp) > rtol && fabs(T - T_interp) > atol ) ||
            ( relative_error(P, P_interp) > rtol && fabs(P - P_interp) > atol ) )
          ghl_error("tabulated_compute_P_T_from_eps validation failed:\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "  Varname   :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Temperature : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Pressure    : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n",
                       T, T_interp, relative_error(T, T_interp), fabs(T - T_interp),
                       P, P_interp, relative_error(P, P_interp), fabs(P - P_interp));

        T_interp = eos.table_T_min; P_interp = S_interp = depsdT_interp = 0.0/0.0;
        ghl_tabulated_compute_P_S_depsdT_T_from_eps(&eos, rho, Y_e, eps, &P_interp, &S_interp, &depsdT_interp, &T_interp);
        if( ( relative_error(T     , T_interp     ) > rtol && fabs(T      - T_interp     ) > atol ) ||
            ( relative_error(P     , P_interp     ) > rtol && fabs(P      - P_interp     ) > atol ) ||
            ( relative_error(S     , S_interp     ) > rtol && fabs(S      - S_interp     ) > atol ) ||
            ( relative_error(depsdT, depsdT_interp) > rtol && fabs(depsdT - depsdT_interp) > atol ) )
          ghl_error("tabulated_compute_P_S_depsdT_T_from_eps validation failed:\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "  Varname   :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Temperature : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Pressure    : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Entropy     : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "deps/dT     : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n",
                       T     , T_interp     , relative_error(T     , T_interp     ), fabs(T      - T_interp     ),
                       P     , P_interp     , relative_error(P     , P_interp     ), fabs(P      - P_interp     ),
                       S     , S_interp     , relative_error(S     , S_interp     ), fabs(S      - S_interp     ),
                       depsdT, depsdT_interp, relative_error(depsdT, depsdT_interp), fabs(depsdT - depsdT_interp));

        T_interp = eos.table_T_min; eps_interp = S_interp = 0.0/0.0;
        ghl_tabulated_compute_eps_S_T_from_P(&eos, rho, Y_e, P, &eps_interp, &S_interp, &T_interp);
        if( ( relative_error(T  , T_interp  ) > rtol && fabs(T   - T_interp  ) > atol ) ||
            ( relative_error(eps, eps_interp) > rtol && fabs(eps - eps_interp) > atol ) ||
            ( relative_error(S  , S_interp  ) > rtol && fabs(S   - S_interp  ) > atol ) )
          ghl_error("tabulated_compute_eps_S_T_from_P validation failed:\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "  Varname   :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Temperature : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy      : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Entropy     : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n",
                       T  , T_interp  , relative_error(T  , T_interp  ), fabs(T   - T_interp  ),
                       eps, eps_interp, relative_error(eps, eps_interp), fabs(eps - eps_interp),
                       S  , S_interp  , relative_error(S  , S_interp  ), fabs(S   - S_interp  ));

        T_interp = eos.table_T_min; P_interp = eps_interp = 0.0/0.0;
        ghl_tabulated_compute_P_eps_T_from_S(&eos, rho, Y_e, S, &P_interp, &eps_interp, &T_interp);
        if( ( relative_error(T  , T_interp  ) > rtol && fabs(T   - T_interp  ) > atol ) ||
            ( relative_error(P  , P_interp  ) > rtol && fabs(P   - P_interp  ) > atol ) ||
            ( relative_error(eps, eps_interp) > rtol && fabs(eps - eps_interp) > atol ) )
          ghl_error("tabulated_compute_P_eps_T_from_S validation failed:\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "  Varname   :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Temperature : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Pressure    : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy      : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n",
                       T  , T_interp  , relative_error(T  , T_interp  ), fabs(T   - T_interp  ),
                       P  , P_interp  , relative_error(P  , P_interp  ), fabs(P   - P_interp  ),
                       eps, eps_interp, relative_error(eps, eps_interp), fabs(eps - eps_interp));

        T_interp = eos.table_T_min; P_interp = 0.0/0.0;
        ghl_tabulated_compute_P_T_from_S(&eos, rho, Y_e, S, &P_interp, &T_interp);
        if( ( relative_error(T  , T_interp  ) > rtol && fabs(T   - T_interp  ) > atol ) ||
            ( relative_error(P  , P_interp  ) > rtol && fabs(P   - P_interp  ) > atol ) )
          ghl_error("tabulated_compute_P_eps_T_from_S validation failed:\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "  Varname   :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Temperature : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Pressure    : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n",
                       T  , T_interp  , relative_error(T  , T_interp  ), fabs(T   - T_interp  ),
                       P  , P_interp  , relative_error(P  , P_interp  ), fabs(P   - P_interp  ));

        T_interp = eos.table_T_min; eps_interp = 0.0/0.0;
        ghl_tabulated_compute_eps_T_from_P(&eos, rho, Y_e, P, &eps_interp, &T_interp);
        if( ( relative_error(T  , T_interp  ) > rtol && fabs(T   - T_interp  ) > atol ) ||
            ( relative_error(eps, eps_interp) > rtol && fabs(eps - eps_interp) > atol ) )
          ghl_error("tabulated_compute_eps_T_from_P validation failed:\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "  Varname   :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Temperature : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy      : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n",
                       T  , T_interp  , relative_error(T  , T_interp  ), fabs(T   - T_interp  ),
                       eps, eps_interp, relative_error(eps, eps_interp), fabs(eps - eps_interp));

        T_interp = eos.table_T_min; cs2_interp = P_interp = 0.0/0.0;
        ghl_tabulated_compute_P_cs2_T_from_eps(&eos, rho, Y_e, eps, &P_interp, &cs2_interp, &T_interp);
        if( ( relative_error(T  , T_interp  ) > rtol && fabs(T   - T_interp  ) > atol ) ||
            ( relative_error(cs2, cs2_interp) > rtol && fabs(cs2 - cs2_interp) > atol ) ||
            ( relative_error(P  , P_interp  ) > rtol && fabs(P   - P_interp  ) > atol ) )
          ghl_error("tabulated_compute_P_eps_T_from_S validation failed:\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "  Varname   :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Temperature : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "cs2         : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Pressure    : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n",
                       T  , T_interp  , relative_error(T  , T_interp  ), fabs(T   - T_interp  ),
                       cs2, cs2_interp, relative_error(cs2, cs2_interp), fabs(cs2 - cs2_interp),
                       P  , P_interp  , relative_error(P  , P_interp  ), fabs(P   - P_interp  ));

        P_interp = cs2_interp = eps_interp = 0.0/0.0;
        ghl_tabulated_compute_P_eps_cs2_from_T(&eos, rho, Y_e, T, &P_interp, &eps_interp, &cs2_interp);
        if( ( relative_error(P  , P_interp  ) > rtol && fabs(P   - P_interp  ) > atol ) ||
            ( relative_error(cs2, cs2_interp) > rtol && fabs(cs2 - cs2_interp) > atol ) ||
            ( relative_error(eps, eps_interp) > rtol && fabs(eps - eps_interp) > atol ) )
          ghl_error("tabulated_compute_P_eps_T_from_S validation failed:\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "  Varname   :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Pressure    : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "cs2         : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy      : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n",
                       P  , P_interp  , relative_error(P  , P_interp  ), fabs(P   - P_interp  ),
                       cs2, cs2_interp, relative_error(cs2, cs2_interp), fabs(cs2 - cs2_interp),
                       eps, eps_interp, relative_error(eps, eps_interp), fabs(eps - eps_interp));

        // Now compute the enthalpy and perform the validation
        ghl_primitive_quantities prims;
        prims.rho = rho;
        prims.Y_e = Y_e;
        prims.temperature = T;
        const double h = 1.0 + eps + P/rho;
        double h_test, cs2_test;
        ghl_abort_if_error(ghl_compute_h_and_cs2(&eos, &prims, &h_test, &cs2_test));
        if((relative_error(h  , h_test  ) > rtol && fabs(h   - h_test  ) > atol) ||
           (relative_error(cs2, cs2_test) > rtol && fabs(cs2 - cs2_test) > atol)) {
          ghl_error("Function ghl_compute_h_and_cs2 failed: %e %e, %e %e\n", h, h_test, cs2, cs2_test);
        }

        T_interp = eos.table_T_min; cs2_interp = eps_interp = 0.0/0.0;
        ghl_tabulated_compute_eps_cs2_T_from_P(&eos, rho, Y_e, P, &eps_interp, &cs2_interp, &T_interp);
        if( ( relative_error(T  , T_interp  ) > rtol && fabs(T   - T_interp  ) > atol ) ||
            ( relative_error(cs2, cs2_interp) > rtol && fabs(cs2 - cs2_interp) > atol ) ||
            ( relative_error(eps, eps_interp) > rtol && fabs(eps - eps_interp) > atol ) )
          ghl_error("tabulated_compute_P_eps_T_from_S validation failed:\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "  Varname   :     Analytic value     :  Interpolation Value   :     Relative Error     :     Absolute Error    \n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n"
                       "Temperature : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "cs2         : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "Energy      : %22.15e : %22.15e : %22.15e : %22.15e\n"
                       "------------:------------------------:------------------------:------------------------:-----------------------\n",
                       T  , T_interp  , relative_error(T  , T_interp  ), fabs(T   - T_interp  ),
                       cs2, cs2_interp, relative_error(cs2, cs2_interp), fabs(cs2 - cs2_interp),
                       eps, eps_interp, relative_error(eps, eps_interp), fabs(eps - eps_interp));
      }
    }
  }

  // Enforce limit tests
  {
    const ghl_con2prim_id_t None = ghl_con2prim_id_None;
    const ghl_con2prim_id_t backup_routine[3] = {None, None, None};
    const bool calc_prims_guess = true;
    const double Psi6threshold = 1e100;
    const double W_max = 10.0;
    const double Lorenz_damping_factor = 0.0;

    for(int evolve_entropy=0;evolve_entropy<=1;evolve_entropy++) {
      ghl_parameters params;
      ghl_initialize_params(
            None, backup_routine, evolve_entropy, true, calc_prims_guess,
            Psi6threshold, W_max, Lorenz_damping_factor, &params);

      ghl_metric_quantities metric = { 0 };
      metric.lapse = metric.lapseinv = metric.lapseinv2 = 1;
      metric.betaU[0] = metric.betaU[1] = metric.betaU[2] = 0;
      metric.detgamma = metric.sqrt_detgamma = 1;
      metric.gammaDD[0][0] = metric.gammaDD[1][1] = metric.gammaDD[2][2] = 1;
      metric.gammaDD[0][1] = metric.gammaDD[0][2] = metric.gammaDD[1][2] = 1;
      metric.gammaUU[0][0] = metric.gammaUU[1][1] = metric.gammaUU[2][2] = 1;
      metric.gammaUU[0][1] = metric.gammaUU[0][2] = metric.gammaUU[1][2] = 1;

      ghl_primitive_quantities prims = { 0 };
      prims.vU[0] = prims.vU[1] = prims.vU[2] = 0;
      speed_limited = false;

      // Test 1
      prims.rho = 0.9 * eos.rho_min;
      prims.Y_e = 0.9 * eos.Y_e_min;
      prims.temperature = 0.9 * eos.T_min;
      ghl_error_codes_t error = ghl_enforce_primitive_limits_and_compute_u0(&params, &eos, &metric, &prims, &speed_limited);
      ghl_abort_if_error(error);
      if(prims.rho != eos.rho_min || prims.Y_e != eos.Y_e_min || prims.temperature != eos.T_min) {
        ghl_error("enforce bounds (rho, Y_e, T) failed for small values: %e != %e or %e != %e or %e != %e\n",
                  prims.rho, eos.rho_min, prims.Y_e, eos.Y_e_min, prims.temperature, eos.T_min);
      }

      // Test 2
      prims.rho = 1.1 * eos.rho_max;
      prims.Y_e = 1.1 * eos.Y_e_max;
      prims.temperature = 1.1 * eos.T_max;
      speed_limited = false;
      error = ghl_enforce_primitive_limits_and_compute_u0(&params, &eos, &metric, &prims, &speed_limited);
      ghl_abort_if_error(error);
      if(prims.rho != eos.rho_max || prims.Y_e != eos.Y_e_max || prims.temperature != eos.T_max) {
        ghl_error("enforce bounds (rho, Y_e, T) failed for large values: %e != %e or %e != %e or %e != %e\n",
                  prims.rho, eos.rho_max, prims.Y_e, eos.Y_e_max, prims.temperature, eos.T_max);
      }

      // Test 3
      prims.rho = 0.9 * eos.rho_max;
      prims.Y_e = 0.9 * eos.Y_e_max;
      prims.temperature = 0.9 * eos.T_max;
      speed_limited = false;
      error = ghl_enforce_primitive_limits_and_compute_u0(&params, &eos, &metric, &prims, &speed_limited);
      ghl_abort_if_error(error);
      if(prims.rho != 0.9 * eos.rho_max || prims.Y_e != 0.9 * eos.Y_e_max || prims.temperature != 0.9 * eos.T_max) {
        ghl_error("enforce bounds (rho, Y_e, T) changed values that it shouldn't have");
      }
    }
  }

  {
    double rho = 0.9 * eos.rho_min;
    double Y_e = 0.9 * eos.Y_e_min;
    double P   = 0.9 * eos.press_min;
    ghl_tabulated_enforce_bounds_rho_Ye_P(&eos, &rho, &Y_e, &P);
    if(rho != eos.rho_min || Y_e != eos.Y_e_min || P != eos.press_min) {
      ghl_error("enforce bounds (rho, Y_e, P) failed for small values: %e != %e or %e != %e or %e != %e\n",
                rho, eos.rho_min, Y_e, eos.Y_e_min, P, eos.press_min);
    }
  }

  {
    double rho = 1.1 * eos.rho_max;
    double Y_e = 1.1 * eos.Y_e_max;
    double P   = 1.1 * eos.press_max;
    ghl_tabulated_enforce_bounds_rho_Ye_P(&eos, &rho, &Y_e, &P);
    if(rho != eos.rho_max || Y_e != eos.Y_e_max || P != eos.press_max) {
      ghl_error("enforce bounds (rho, Y_e, P) failed for large values");
    }
  }

  {
    double rho = 0.9 * eos.rho_max;
    double Y_e = 0.9 * eos.Y_e_max;
    double P   = 0.9 * eos.press_max;
    ghl_tabulated_enforce_bounds_rho_Ye_P(&eos, &rho, &Y_e, &P);
    if(rho != 0.9 * eos.rho_max || Y_e != 0.9 * eos.Y_e_max || P != 0.9 * eos.press_max) {
      ghl_error("enforce bounds (rho, Y_e, P) changed values that it shouldn't have");
    }
  }

  // Now test beta equilibrium stuff
  {
    ghl_error_codes_t err = ghl_tabulated_compute_Ye_P_eps_of_rho_beq_constant_T(exp(4), &eos);
    ghl_abort_if_error(err);
    // munu = ln(rho) - Y_e - 4. The first four columns lack a root.
    const double Y_e_expected[7] = { 1, 1, 1, 1, 1, 2, 3 };
    const double eps_expected[7] = { -2, -1, 0, 1, 2, 4, 6 };
    const double P_expected[7] = { 6, 7, 8, 9, 10, 12, 14 };
    for(int i=0;i<eos.N_rho;i++) {
      if(!isfinite(eos.Ye_of_lr[i]) || !isfinite(eos.le_of_lr[i])
         || !isfinite(eos.lp_of_lr[i]) || !isfinite(eos.lh_of_lr[i])) {
        ghl_error("Nonfinite beta-equilibrium column %d\n", i);
      }
      if(fabs(eos.Ye_of_lr[i]) < 1e-14 || fabs(Y_e_expected[i]) < 1e-14) {
        if( fabs(eos.Ye_of_lr[i] - Y_e_expected[i]) > 1e-14 ) {
          ghl_error("Failed to impose beta equilibrium correctly: %d %.15e %.15e\n", i, eos.Ye_of_lr[i], Y_e_expected[i]);
        }
      }
      else {
        if(relative_error(eos.Ye_of_lr[i], Y_e_expected[i]) > 1e-14 ) {
          ghl_error("Failed to impose beta equilibrium correctly: %d %.15e %.15e\n", i, eos.Ye_of_lr[i], Y_e_expected[i]);
        }
      }
      if(fabs(eos.le_of_lr[i]) < 1e-14 || fabs(eps_expected[i]) < 1e-14) {
        if( fabs(eos.le_of_lr[i] - eps_expected[i]) > 1e-14 ) {
          ghl_error("Failed to impose beta equilibrium correctly: %d %.15e %.15e\n", i, eos.le_of_lr[i], eps_expected[i]);
        }
      }
      else {
        if(relative_error(eos.le_of_lr[i], eps_expected[i]) > 1e-14 ) {
          ghl_error("Failed to impose beta equilibrium correctly: %d %.15e %.15e\n", i, eos.le_of_lr[i], eps_expected[i]);
        }
      }
      if(fabs(eos.lp_of_lr[i]) < 1e-14 || fabs(P_expected[i]) < 1e-14) {
        if( fabs(eos.lp_of_lr[i] - P_expected[i]) > 1e-14 ) {
          ghl_error("Failed to impose beta equilibrium correctly: %d %.15e %.15e\n", i, eos.lp_of_lr[i], P_expected[i]);
        }
      }
      else {
        if(relative_error(eos.lp_of_lr[i], P_expected[i]) > 1e-14) {
          ghl_error("Failed to impose beta equilibrium correctly: %d %.15e %.15e\n", i, eos.lp_of_lr[i], P_expected[i]);
        }
      }
    }

    // Now test the interpolators
    const double rho_interp = exp(0.5*(eos.table_logrho[0] + eos.table_logrho[1]));

    double Ye_expect = 0.5*(Y_e_expected[0] + Y_e_expected[1]);
    double Ye_interp = NAN;
    err = ghl_tabulated_compute_Ye_from_rho(&eos, rho_interp, &Ye_interp);
    ghl_abort_if_error(err);
    if(relative_error(Ye_interp, Ye_expect) > 1e-14) {
      ghl_error("Failed to interpolate Y_e(rho): %.15e %.15e\n", Ye_interp, Ye_expect);
    }

    double P_expect = 0.5*(P_expected[0] + P_expected[1]);
    double P_interp = NAN;
    err = ghl_tabulated_compute_P_from_rho(&eos, rho_interp, &P_interp);
    ghl_abort_if_error(err);
    P_interp = log(P_interp);
    if(relative_error(P_interp, P_expect) > 1e-14) {
      ghl_error("Failed to interpolate P(rho): %.15e %.15e\n", P_interp, P_expect);
    }

    double eps_expect = 0.5*(eps_expected[0] + eps_expected[1]);
    double eps_interp = NAN;
    err = ghl_tabulated_compute_eps_from_rho(&eos, rho_interp, &eps_interp);
    ghl_abort_if_error(err);
    eps_interp = log(eps_interp);
    if(relative_error(eps_interp, eps_expect) > 1e-14) {
      ghl_error("Failed to interpolate eps(rho): %.15e %.15e\n", eps_interp, eps_expect);
    }

    Ye_interp = NAN;
    err = ghl_tabulated_compute_Ye_from_rho(&eos, eos.rho_max, &Ye_interp);
    ghl_abort_if_error(err);
    if(relative_error(Ye_interp, Y_e_expected[eos.N_rho - 1]) > 1e-14) {
      ghl_error("Failed to interpolate Y_e(rho_max): %.15e %.15e\n",
                Ye_interp, Y_e_expected[eos.N_rho - 1]);
    }

    P_interp = NAN;
    err = ghl_tabulated_compute_P_from_rho(&eos, eos.rho_max, &P_interp);
    ghl_abort_if_error(err);
    P_interp = log(P_interp);
    if(relative_error(P_interp, P_expected[eos.N_rho - 1]) > 1e-14) {
      ghl_error("Failed to interpolate P(rho_max): %.15e %.15e\n",
                P_interp, P_expected[eos.N_rho - 1]);
    }

    const int mid_idx = eos.N_rho / 2;
    const double P_lo = exp(eos.lp_of_lr[0]);
    const double P_mid = exp(eos.lp_of_lr[mid_idx]);
    const double P_hi = exp(eos.lp_of_lr[eos.N_rho - 1]);
    double rho_from_P = NAN;

    err = ghl_tabulated_compute_rho_from_P(&eos, P_lo, &rho_from_P);
    ghl_abort_if_error(err);
    if(relative_error(log(rho_from_P), eos.table_logrho[0]) > 1e-14) {
      ghl_error("Failed to invert rho(P_min): %.15e %.15e\n", log(rho_from_P), eos.table_logrho[0]);
    }

    err = ghl_tabulated_compute_rho_from_P(&eos, P_mid, &rho_from_P);
    ghl_abort_if_error(err);
    if(relative_error(log(rho_from_P), eos.table_logrho[mid_idx]) > 1e-14) {
      ghl_error("Failed to invert rho(P_mid): %.15e %.15e\n",
                log(rho_from_P), eos.table_logrho[mid_idx]);
    }

    err = ghl_tabulated_compute_rho_from_P(&eos, P_hi, &rho_from_P);
    ghl_abort_if_error(err);
    if(relative_error(log(rho_from_P), eos.table_logrho[eos.N_rho - 1]) > 1e-14) {
      ghl_error("Failed to invert rho(P_max): %.15e %.15e\n",
                log(rho_from_P), eos.table_logrho[eos.N_rho - 1]);
    }

    double dP_drho = NAN;
    err = ghl_tabulated_compute_dP_drho_from_rho(&eos, eos.rho_max, &dP_drho);
    ghl_abort_if_error(err);
    if(relative_error(
             dP_drho,
             2.0 * exp(P_expected[eos.N_rho - 1] - eos.table_logrho[eos.N_rho - 1]))
       > 1e-14) {
      ghl_error(
            "Failed to compute dP/drho(rho_max): %.15e %.15e\n", dP_drho,
            2.0 * exp(P_expected[eos.N_rho - 1] - eos.table_logrho[eos.N_rho - 1]));
    }

    double deps_dP = NAN;
    const double rho_mid = exp(eos.table_logrho[mid_idx]);
    const double eps_mid = exp(eps_expected[mid_idx]);
    const double expected_deps_dP = (rho_mid * (1.0 + eps_mid) + P_mid) / P_mid;
    err = ghl_tabulated_compute_deps_dP_from_rho(&eos, rho_mid, &deps_dP);
    ghl_abort_if_error(err);
    if(relative_error(deps_dP, expected_deps_dP) > 1e-14) {
      ghl_error("Failed to compute deps/dP(rho_mid): %.15e %.15e\n",
                deps_dP, expected_deps_dP);
    }
  }

  // Failed rebuilds retain the entire curve. A successful composition-only
  // rebuild must invalidate all pressure, energy and enthalpy data.
  double *saved_Ye = eos.Ye_of_lr;
  double *saved_P = eos.lp_of_lr;
  double value;
  if(ghl_tabulated_compute_Ye_of_rho_beq_constant_T(NAN, &eos) == ghl_success
     || ghl_tabulated_compute_Ye_P_eps_of_rho_beq_constant_T(0.0, &eos) == ghl_success
     || eos.Ye_of_lr != saved_Ye || eos.lp_of_lr != saved_P
     || ghl_tabulated_compute_rho_from_P(&eos, NAN, &value) == ghl_success
     || ghl_tabulated_compute_dP_drho_from_rho(&eos, 0.0, &value) == ghl_success) {
    ghl_error("Invalid beta-equilibrium inputs or failed rebuild mishandled\n");
  }
  const double temperatures[] = { eos.table_T_min, exp(2.5), eos.table_T_max };
  for(int j = 0; j < 3; j++) {
    const double T = temperatures[j];
    ghl_abort_if_error(ghl_tabulated_compute_Ye_of_rho_beq_constant_T(T, &eos));
    if(eos.lp_of_lr || eos.le_of_lr || eos.lh_of_lr
       || ghl_tabulated_compute_P_from_rho(&eos, eos.rho_min, &value) == ghl_success) {
      ghl_error("Composition-only rebuild retained stale pressure data\n");
    }
    for(int i = 0; i < eos.N_rho; i++) {
      const double expected = fmin(3.0, fmax(1.0, i + 1.0 - log(T)));
      if(!isfinite(eos.Ye_of_lr[i]) || fabs(eos.Ye_of_lr[i] - expected) > 1e-14) {
        ghl_error("Incorrect beta-equilibrium Y_e at T=%e, column %d\n", T, i);
      }
    }
  }

  ghl_tabulated_free_memory(&eos);

  // The atmosphere must survive a reset within the requested table subset.
  const double lo = exp(2), hi = exp(3);
  ghl_abort_if_error(ghl_initialize_tabulated_eos_functions_and_params(
        argv[1], lo, lo, hi, 2.5, 1.5, 2.5, hi, lo, hi, &eos));
  ghl_primitive_quantities atmosphere = { 0 };
  ghl_set_prims_to_constant_atm(&eos, &atmosphere);
  ghl_tabulated_enforce_bounds_rho_Ye_T(
        &eos, &atmosphere.rho, &atmosphere.Y_e, &atmosphere.temperature);
  if(atmosphere.rho != lo || atmosphere.Y_e != 2.5 || atmosphere.temperature != hi) {
    ghl_error("Tabulated atmosphere changed at inclusive runtime bounds\n");
  }
  ghl_tabulated_free_memory(&eos);
  for(int i = 0; i < 3; i++) {
    const ghl_error_codes_t expected[]
          = { ghl_error_invalid_rho_atm, ghl_error_invalid_Y_e_atm,
              ghl_error_invalid_T_atm };
    err = ghl_initialize_tabulated_eos_functions_and_params(
          argv[1], i == 0 ? nextafter(lo, 0) : lo, lo, hi,
          i == 1 ? nextafter(2.5, 3) : 2.5, 1.5, 2.5,
          i == 2 ? nextafter(hi, INFINITY) : hi, lo, hi, &eos);
    if(err != expected[i] || eos.table_all || eos.table_eps || eos.table_logh
       || eos.table_logrho || eos.table_logT || eos.table_Y_e || eos.c2p_nn) {
      ghl_error("Failed to reject or clean up out-of-range atmosphere %d\n", i);
    }
    ghl_tabulated_free_memory(&eos);
  }

  ghl_info("Test finished with no errors!\n");

  // All done!
  return 0;
}
