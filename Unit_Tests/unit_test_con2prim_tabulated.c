#include "../GRHayL/Con2Prim/Tabulated/Newman1D/newman_cubic.h"
#include "con2prim_newman_history.h"
#include "ghl_unit_tests.h"
#include <assert.h>
#include <float.h>

static int observed_nn_retries;
static int observed_nn_main_retry_successes;
static int observed_backup_successes;

static double final_Noble_enthalpy;
static ghl_error_codes_t (*Noble_enthalpy_lookup)(
      const ghl_eos_parameters *,
      double,
      double,
      double,
      double *,
      double *,
      double *,
      double *);

static ghl_error_codes_t record_Noble_enthalpy(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double h,
      double *restrict press,
      double *restrict eps,
      double *restrict entropy,
      double *restrict temperature) {
  final_Noble_enthalpy = h;
  return Noble_enthalpy_lookup(eos, rho, Y_e, h, press, eps, entropy, temperature);
}

static void
check_thermodynamic_value(const char *name, const double expected, const double actual) {
  // Use the replay's 2e-6 velocity relative allowance for these coupled
  // recovery/EOS checks; the scale floor gives an absolute bound near zero.
  if(!isfinite(actual) || fabs(expected - actual) > 2e-6 * fmax(fabs(expected), 1e-15)) {
    ghl_error("%s mismatch: expected %.17e, got %.17e\n", name, expected, actual);
  }
}

static void check_Noble_and_fixed_temperature_Palenzuela(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric, &metric_aux);

  // Interior table state with mild limiting: the retained Z has a physical
  // enthalpy target inside the table at both Lorentz factors.
  ghl_primitive_quantities source
        = { .rho = 1.6192159535484857e-7, .Y_e = 0.1, .temperature = 5.0, .u0 = 1.2 };
  source.vU[0] = sqrt(1.0 - 1.0 / SQR(source.u0));
  ghl_abort_if_error(ghl_tabulated_compute_P_eps_S_from_T(
        eos, source.rho, source.Y_e, source.temperature, &source.press, &source.eps,
        &source.entropy));
  const double D = source.rho * source.u0;
  const double Z = (source.rho * (1.0 + source.eps) + source.press) * SQR(source.u0);
  ghl_conservative_quantities cons;
  // Analytic unmagnetized Minkowski equations, independent of C2P.
  ghl_initialize_conservatives(
        D, Z - source.press - D, Z * source.vU[0], 0, 0, source.entropy * source.u0,
        D * source.Y_e, &cons);

  double unlimited_Z = NAN;
  for(int test = 0; test < 3; ++test) {
    ghl_parameters test_params = *params;
    test_params.calc_prim_guess = false;
    test_params.evolve_temp = test != 2;
    test_params.con2prim_solver_tolerance = 1e-12;
    if(test == 1) {
      test_params.max_Lorentz_factor = 1.1;
      test_params.inv_sq_max_Lorentz_factor = 1.0 / SQR(1.1);
    }
    ghl_primitive_quantities recovered = source;
    ghl_con2prim_diagnostics diagnostics;
    ghl_initialize_diagnostics(&diagnostics);
    const ghl_con2prim_id_t method
          = test == 2 ? ghl_con2prim_id_Palenzuela1D : ghl_con2prim_id_Noble2D;
    if(test < 2) {
      final_Noble_enthalpy = NAN;
      Noble_enthalpy_lookup = ghl_tabulated_compute_P_eps_S_T_from_h;
      ghl_tabulated_compute_P_eps_S_T_from_h = record_Noble_enthalpy;
    }
    const ghl_error_codes_t error = ghl_con2prim_tabulated_select_method(
          method, &test_params, eos, &metric, &metric_aux, &cons, &recovered,
          &diagnostics);
    if(test < 2) {
      ghl_tabulated_compute_P_eps_S_T_from_h = Noble_enthalpy_lookup;
    }
    ghl_abort_if_error(error);
    if(diagnostics.which_routine != method || diagnostics.speed_limited != (test == 1)) {
      ghl_error(
            "Independent tabulated recovery did not exercise intended branch %d\n",
            test);
    }
    const double W = recovered.u0;
    check_thermodynamic_value(
          "tabulated velocity/W", 1.0 / sqrt(1.0 - SQR(recovered.vU[0])), W);
    if(test == 1) {
      check_thermodynamic_value("tabulated limited W", 1.1, W);
    }
    check_thermodynamic_value("tabulated D/W", D / W, recovered.rho);
    check_thermodynamic_value("tabulated Ye", source.Y_e, recovered.Y_e);
    if(test == 0) {
      // S_x = Z v_x independently determines the unlimited solver's Z. The
      // limited call repeats that solve and changes only finalization.
      unlimited_Z = cons.SD[0] / recovered.vU[0];
      check_thermodynamic_value(
            "tabulated energy residual", cons.tau, unlimited_Z - recovered.press - D);
    }
    if(test < 2) {
      const double expected_h = unlimited_Z / (D * W);
      // The table interpolates h separately from log(P) and log(eps+shift),
      // so recombining returned P/eps need not reproduce the inversion input.
      // Capture the actual target without replacing the real EOS lookup.
      // Allow 100 times the 1e-12 Newton tolerance when deriving h via Z and W.
      if(!isfinite(final_Noble_enthalpy)
         || fabs(final_Noble_enthalpy - expected_h) > 1e-10 * fabs(expected_h)) {
        ghl_error(
              "Noble final enthalpy target mismatch: expected %.17e, got %.17e\n",
              expected_h, final_Noble_enthalpy);
      }
    }
    double press, eps, entropy;
    ghl_abort_if_error(ghl_tabulated_compute_P_eps_S_from_T(
          eos, recovered.rho, recovered.Y_e, recovered.temperature, &press, &eps,
          &entropy));
    check_thermodynamic_value("tabulated EOS pressure", press, recovered.press);
    check_thermodynamic_value("tabulated EOS energy", eps, recovered.eps);
    if(test == 2) {
      check_thermodynamic_value(
            "tabulated recovered pressure", source.press, recovered.press);
      check_thermodynamic_value("tabulated recovered energy", source.eps, recovered.eps);
      check_thermodynamic_value(
            "tabulated recovered velocity", source.vU[0], recovered.vU[0]);
      check_thermodynamic_value(
            "tabulated recovered temperature", source.temperature,
            recovered.temperature);
    }
    if(test == 2 && recovered.temperature != source.temperature) {
      ghl_error("Fixed-temperature Palenzuela changed the prescribed temperature\n");
    }
  }

  // At high W the upper Brent trial exceeds the local EOS ceiling even
  // though the source is in the table. A failed lookup leaves P unwritten.
  source.rho = 1e-4;
  source.temperature = 30;
  source.u0 = 10;
  source.vU[0] = sqrt(1.0 - 1.0 / SQR(source.u0));
  ghl_abort_if_error(ghl_tabulated_compute_P_eps_S_from_T(
        eos, source.rho, source.Y_e, source.temperature, &source.press, &source.eps,
        &source.entropy));
  ghl_compute_conservs(&metric, &metric_aux, &source, &cons);
  for(int use_entropy = 0; use_entropy <= 1; ++use_entropy) {
    ghl_primitive_quantities p
          = { .press = NAN, .eps = NAN, .Y_e = source.Y_e, .temperature = eos->T_min };
    ghl_con2prim_diagnostics d;
    ghl_initialize_diagnostics(&d);
    ghl_abort_if_error(
          (use_entropy ? ghl_tabulated_Palenzuela1D_entropy
                       : ghl_tabulated_Palenzuela1D_energy)(
                params, eos, &metric, &metric_aux, &cons, &p, &d));
    check_thermodynamic_value("Palenzuela density", source.rho, p.rho);
    check_thermodynamic_value(
          "Palenzuela temperature", source.temperature, p.temperature);
    check_thermodynamic_value("Palenzuela velocity", source.vU[0], p.vU[0]);
  }

  // Doubling the entropy collapses the bracket at the ceiling without solving x = hW.
  cons.entropy *= 2;
  ghl_con2prim_diagnostics d;
  ghl_initialize_diagnostics(&d);
  ghl_primitive_quantities trial = { .Y_e = source.Y_e, .temperature = eos->T_min };
  const ghl_error_codes_t error = ghl_tabulated_Palenzuela1D_entropy(
        params, eos, &metric, &metric_aux, &cons, &trial, &d);
  if(error != ghl_error_table_bisection || d.which_routine != ghl_con2prim_id_None) {
    ghl_error("Palenzuela accepted a false entropy root (error %d)\n", error);
  }

  // At rest B² = 2 rho (1 + eps) gives xlow = 0. For moving matter
  // with B parallel to v, raising xlow can select a capped entropy root.
  source.rho = 1e-10;
  source.Y_e = 0.2;
  const double W[] = { 1.0, 1.2, 6.0 };
  for(int i = 0; i < 3; ++i) {
    source.u0 = W[i];
    source.vU[0] = sqrt(1.0 - 1.0 / SQR(source.u0));
    source.temperature = i == 2 ? 100 : 20;
    ghl_abort_if_error(ghl_tabulated_compute_P_eps_S_from_T(
          eos, source.rho, source.Y_e, source.temperature, &source.press, &source.eps,
          &source.entropy));
    const double e = source.rho * (1.0 + source.eps);
    source.BU[0] = i == 0 ? sqrt(2 * e) : sqrt(100 * (e + source.press));
    ghl_compute_conservs(&metric, &metric_aux, &source, &cons);
    trial = source;
    ghl_guess_primitives(params, eos, &metric, &cons, &trial);
    ghl_initialize_diagnostics(&d);
    const ghl_error_codes_t status = ghl_tabulated_Palenzuela1D_entropy(
          params, eos, &metric, &metric_aux, &cons, &trial, &d);
    if(i == 2) {
      // On SLy4 the upper trial exceeds the entropy ceiling and the
      // apparent root has v² > 1 before limiting. Allow a backup solver.
      if(status != ghl_error_c2p_singular || d.which_routine != ghl_con2prim_id_None) {
        ghl_error("Unexpected status %d for a superluminal entropy root\n", status);
      }
    }
    else {
      ghl_abort_if_error(status);
      check_thermodynamic_value("Palenzuela W", source.u0, trial.u0);
      check_thermodynamic_value(
            "Palenzuela temperature", source.temperature, trial.temperature);
    }
  }
}

// A constant-pressure EOS isolates error propagation from table inversion. These
// callbacks supply thermodynamics only; the public solver runs its own Newton
// iteration, physical-state validation, and diagnostics handling.
static double Noble_guard_eps;
static double Noble_guard_press;
static double Noble_guard_dPdeps;
static ghl_error_codes_t Noble_guard_initial_error;
static ghl_error_codes_t Noble_guard_enthalpy_error;
static bool Noble_guard_initial_called;
static bool Noble_guard_enthalpy_called;

static ghl_error_codes_t Noble_guard_initial_EOS(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      double *restrict press,
      double *restrict eps) {
  (void)eos;
  (void)rho;
  (void)Y_e;
  (void)T;
  Noble_guard_initial_called = true;
  *press = Noble_guard_press;
  *eps = Noble_guard_eps;
  return Noble_guard_initial_error;
}

static ghl_error_codes_t Noble_guard_enthalpy_EOS(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double h,
      double *restrict press,
      double *restrict eps,
      double *restrict dPdrho,
      double *restrict dPdeps,
      double *restrict T) {
  (void)eos;
  (void)rho;
  (void)Y_e;
  (void)h;
  Noble_guard_enthalpy_called = true;
  *press = Noble_guard_press;
  *eps = Noble_guard_eps;
  *dPdrho = 0.0;
  *dPdeps = Noble_guard_dPdeps;
  *T = 1.0;
  return Noble_guard_enthalpy_error;
}

static void check_tabulated_Noble_failure_guards(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric, &metric_aux);

  ghl_error_codes_t (*saved_initial)(
        const ghl_eos_parameters *, double, double, double, double *, double *)
        = ghl_tabulated_compute_P_eps_from_T;
  ghl_error_codes_t (*saved_enthalpy)(
        const ghl_eos_parameters *, double, double, double, double *, double *, double *,
        double *, double *) = ghl_tabulated_compute_P_eps_dPdrho_dPdeps_T_from_h;

  enum {
    zero_enthalpy,
    zero_total_energy,
    density_underflow,
    nonfinite_derivative,
    nonfinite_velocity,
    nonfinite_temperature,
    nonfinite_composition,
    initial_EOS_failure,
    nonfinite_initial_EOS,
    enthalpy_EOS_failure,
    zero_density,
    negative_density,
    nonfinite_density
  };
  const struct {
    const char *name;
    ghl_error_codes_t error;
    bool initial_called, enthalpy_called;
  } cases[] = {
    { "zero EOS enthalpy", ghl_error_invalid_Z, true, false },
    { "zero total energy", ghl_error_c2p_singular, true, true },
    { "density underflow", ghl_error_c2p_singular, true, false },
    { "nonfinite EOS derivative", ghl_error_table_bisection, true, true },
    { "nonfinite velocity guess", ghl_error_invalid_utsq, false, false },
    { "nonfinite temperature guess", ghl_error_table_bisection, false, false },
    { "nonfinite composition", ghl_error_table_bisection, false, false },
    { "initial EOS failure", ghl_error_table_bisection, true, false },
    { "nonfinite initial EOS", ghl_error_table_bisection, true, false },
    { "enthalpy EOS failure", ghl_error_table_min_T, true, true },
    { "zero conserved density", ghl_error_neg_rho, false, false },
    { "negative conserved density", ghl_error_neg_rho, false, false },
    { "nonfinite conserved density", ghl_error_neg_rho, false, false },
  };

  for(size_t test = 0; test < sizeof(cases) / sizeof(cases[0]); ++test) {
    // An exactly representable density inside the replay table's runtime bounds.
    const double D = ldexp(1.0, -20);
    ghl_conservative_quantities cons = { .rho = D, .Y_e = 0.1 * D };
    ghl_primitive_quantities prims = { .rho = D, .u0 = 1.0, .temperature = 1.0 };
    Noble_guard_eps = 0.0;
    Noble_guard_press = 0.0;
    Noble_guard_dPdeps = 0.0;
    Noble_guard_initial_error = ghl_success;
    Noble_guard_enthalpy_error = ghl_success;
    switch(test) {
      case zero_enthalpy:
        Noble_guard_eps = -1.0;
        break;
      case zero_total_energy:
        // Positive rest mass with zero total energy has no physical dust root.
        cons.tau = -D;
        break;
      case density_underflow:
        // D is positive, but D/W underflows before the enthalpy EOS query.
        cons.rho = nextafter(0.0, 1.0);
        cons.Y_e = 0.0;
        prims.u0 = 4.0;
        prims.vU[0] = sqrt(15.0 / 16.0);
        break;
      case nonfinite_derivative:
        Noble_guard_dPdeps = NAN;
        break;
      case nonfinite_velocity:
        prims.vU[0] = NAN;
        break;
      case nonfinite_temperature:
        prims.temperature = NAN;
        break;
      case nonfinite_composition:
        cons.Y_e = NAN;
        break;
      case initial_EOS_failure:
        Noble_guard_initial_error = ghl_error_table_min_T;
        break;
      case nonfinite_initial_EOS:
        Noble_guard_eps = NAN;
        break;
      case enthalpy_EOS_failure:
        Noble_guard_enthalpy_error = ghl_error_table_min_T;
        break;
      case zero_density:
        cons.rho = 0.0;
        break;
      case negative_density:
        cons.rho = -D;
        break;
      case nonfinite_density:
        cons.rho = NAN;
        break;
    }
    Noble_guard_initial_called = false;
    Noble_guard_enthalpy_called = false;
    ghl_tabulated_compute_P_eps_from_T = Noble_guard_initial_EOS;
    ghl_tabulated_compute_P_eps_dPdrho_dPdeps_T_from_h = Noble_guard_enthalpy_EOS;
    ghl_con2prim_diagnostics diagnostics;
    ghl_initialize_diagnostics(&diagnostics);
    const ghl_error_codes_t error = ghl_tabulated_Noble2D(
          params, eos, &metric, &metric_aux, &cons, &prims, &diagnostics);
    ghl_tabulated_compute_P_eps_from_T = saved_initial;
    ghl_tabulated_compute_P_eps_dPdrho_dPdeps_T_from_h = saved_enthalpy;

    if(error != cases[test].error || diagnostics.which_routine != ghl_con2prim_id_None
       || Noble_guard_initial_called != cases[test].initial_called
       || Noble_guard_enthalpy_called != cases[test].enthalpy_called) {
      ghl_error(
            "Noble %s: expected error %d and EOS calls %d/%d; got %d and %d/%d\n",
            cases[test].name, cases[test].error, cases[test].initial_called,
            cases[test].enthalpy_called, error, Noble_guard_initial_called,
            Noble_guard_enthalpy_called);
    }
  }
}

static ghl_primitive_quantities Noble_guard_final;
static ghl_error_codes_t Noble_guard_final_error;
static ghl_error_codes_t Noble_guard_runtime_error;
static double Noble_guard_runtime_entropy;
static bool Noble_guard_final_called;
static bool Noble_guard_runtime_called;

static ghl_error_codes_t Noble_guard_final_EOS(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double h,
      double *restrict press,
      double *restrict eps,
      double *restrict entropy,
      double *restrict T) {
  (void)eos;
  (void)rho;
  (void)Y_e;
  (void)h;
  Noble_guard_final_called = true;
  *press = Noble_guard_final.press;
  *eps = Noble_guard_final.eps;
  *entropy = Noble_guard_final.entropy;
  *T = Noble_guard_final.temperature;
  return Noble_guard_final_error;
}

static ghl_error_codes_t Noble_guard_runtime_EOS(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double T,
      double *restrict press,
      double *restrict eps,
      double *restrict entropy) {
  (void)rho;
  (void)Y_e;
  Noble_guard_runtime_called = true;
  if(T != eos->T_min) {
    ghl_error("Noble final EOS query did not use the bounded temperature\n");
  }
  // Distinct outputs verify that all thermodynamics are recomputed at T_min.
  *press = 0.25;
  *eps = 0.5;
  *entropy = Noble_guard_runtime_entropy;
  return Noble_guard_runtime_error;
}

static void check_tabulated_Noble_finalization_guards(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos) {
  ghl_error_codes_t (*saved_initial)(
        const ghl_eos_parameters *, double, double, double, double *, double *)
        = ghl_tabulated_compute_P_eps_from_T;
  ghl_error_codes_t (*saved_enthalpy)(
        const ghl_eos_parameters *, double, double, double, double *, double *, double *,
        double *, double *) = ghl_tabulated_compute_P_eps_dPdrho_dPdeps_T_from_h;
  ghl_error_codes_t (*saved_final)(
        const ghl_eos_parameters *, double, double, double, double *, double *, double *,
        double *) = ghl_tabulated_compute_P_eps_S_T_from_h;
  ghl_error_codes_t (*saved_runtime)(
        const ghl_eos_parameters *, double, double, double, double *, double *, double *)
        = ghl_tabulated_compute_P_eps_S_from_T;

  enum {
    invalid_table_coordinate,
    nonfinite_table_enthalpy,
    overflowing_table_enthalpy,
    underflowing_table_enthalpy,
    zero_density_bound,
    invalid_inverse_lapse,
    excessive_Z,
    overflowing_limited_enthalpy,
    final_EOS_failure,
    negative_final_pressure,
    nonfinite_final_pressure,
    nonfinite_final_energy,
    nonfinite_final_entropy,
    nonfinite_final_temperature,
    runtime_temperature_floor,
    runtime_EOS_failure,
    nonfinite_runtime_EOS
  };
  const struct {
    const char *name;
    ghl_error_codes_t error;
    bool final_called, runtime_called;
  } cases[] = {
    { "table coordinate outside bounds", ghl_error_table_bisection, false, false },
    { "nonfinite table enthalpy", ghl_error_table_bisection, false, false },
    { "overflowing table enthalpy", ghl_error_table_bisection, false, false },
    { "underflowing table enthalpy", ghl_error_table_bisection, false, false },
    { "zero runtime density bound", ghl_error_table_bisection, false, false },
    { "invalid inverse lapse", ghl_error_invalid_utsq, false, false },
    { "excessive Z", ghl_error_invalid_Z, false, false },
    { "overflowing speed-limited enthalpy", ghl_error_table_bisection, false, false },
    { "final EOS failure", ghl_error_table_bisection, true, false },
    { "negative final pressure", ghl_error_neg_pressure, true, false },
    { "nonfinite final pressure", ghl_error_table_bisection, true, false },
    { "nonfinite final energy", ghl_error_table_bisection, true, false },
    { "nonfinite final entropy", ghl_error_table_bisection, true, false },
    { "nonfinite final temperature", ghl_error_table_bisection, true, false },
    { "runtime temperature floor", ghl_success, true, true },
    { "runtime EOS failure", ghl_error_table_bisection, true, true },
    { "nonfinite runtime EOS", ghl_error_table_bisection, true, true },
  };

  for(size_t test = 0; test < sizeof(cases) / sizeof(cases[0]); ++test) {
    const double D = test == excessive_Z ? ldexp(1.0, 80) : ldexp(1.0, -20);
    ghl_conservative_quantities cons = { .rho = D, .Y_e = 0.1 * D };
    ghl_primitive_quantities prims = { .rho = D, .u0 = 1.0, .temperature = 1.0 };
    ghl_metric_quantities metric;
    ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
    ghl_ADM_aux_quantities metric_aux;
    ghl_compute_ADM_auxiliaries(&metric, &metric_aux);

    // A small, local constant-enthalpy table is sufficient for the final bound
    // lookup. Inject errors here without modifying the loaded replay table.
    double logrho[2] = { log(D) - 1.0, log(D) + 1.0 };
    double Ye[2] = { 0.0, 1.0 };
    double logh[8] = { 0.0 };
    ghl_eos_parameters test_eos = *eos;
    ghl_parameters test_params = *params;
    test_eos.N_rho = test_eos.N_Ye = test_eos.N_T = 2;
    test_eos.table_logrho = logrho;
    test_eos.table_Y_e = Ye;
    test_eos.table_logh = logh;
    test_eos.rho_min = 0.5 * D;
    test_eos.rho_max = 2.0 * D;
    test_eos.Y_e_min = 0.0;
    test_eos.Y_e_max = 1.0;
    test_eos.T_min = 1.0;
    test_eos.T_max = 2.0;
    Noble_guard_press = Noble_guard_eps = Noble_guard_dPdeps = 0.0;
    Noble_guard_initial_error = Noble_guard_enthalpy_error = ghl_success;
    Noble_guard_final_error = Noble_guard_runtime_error = ghl_success;
    Noble_guard_runtime_entropy = 0.75;
    Noble_guard_final = (ghl_primitive_quantities){ .temperature = 1.0 };
    Noble_guard_final_called = Noble_guard_runtime_called = false;

    switch(test) {
      case invalid_table_coordinate:
        Ye[0] = 0.2;
        break;
      case nonfinite_table_enthalpy:
      case overflowing_table_enthalpy:
      case underflowing_table_enthalpy:
        for(int i = 0; i < 8; ++i) {
          logh[i] = test == nonfinite_table_enthalpy     ? NAN
                    : test == overflowing_table_enthalpy ? 1000.0
                                                         : -1000.0;
        }
        break;
      case zero_density_bound:
        // A finite pressure seed lets recovery reach the invalid runtime bound.
        test_eos.rho_min = test_eos.rho_max = 0.0;
        Noble_guard_press = 1.0;
        cons.tau = -D;
        break;
      case invalid_inverse_lapse:
        metric.lapseinv = 0.0;
        break;
      case overflowing_limited_enthalpy:
        // The Newton state has finite enthalpy, but reducing W can overflow
        // the final h. Build conservatives with the established forward map.
        // Keep rho*h modest so roundoff in the squared-momentum residual
        // stays below the absolute Newton tolerance on every compiler.
        Noble_guard_eps = 0.75 * DBL_MAX;
        prims.rho = ldexp(1.0, -1020);
        prims.eps = Noble_guard_eps;
        prims.Y_e = 0.1;
        prims.vU[0] = 0.75;
        prims.u0 = 1.0 / sqrt(1.0 - SQR(prims.vU[0]));
        ghl_compute_conservs(&metric, &metric_aux, &prims, &cons);
        test_params.max_Lorentz_factor = 1.1;
        test_params.inv_sq_max_Lorentz_factor = 1.0 / SQR(1.1);
        test_eos.rho_min = 1e-310;
        test_eos.rho_max = 1e-290;
        logrho[0] = log(test_eos.rho_min);
        logrho[1] = log(test_eos.rho_max);
        break;
      case final_EOS_failure:
        Noble_guard_final_error = ghl_error_table_min_T;
        break;
      case negative_final_pressure:
        Noble_guard_final.press = -0.25;
        break;
      case nonfinite_final_pressure:
        Noble_guard_final.press = NAN;
        break;
      case nonfinite_final_energy:
        Noble_guard_final.eps = NAN;
        break;
      case nonfinite_final_entropy:
        Noble_guard_final.entropy = NAN;
        break;
      case nonfinite_final_temperature:
        Noble_guard_final.temperature = NAN;
        break;
      case runtime_temperature_floor:
      case runtime_EOS_failure:
      case nonfinite_runtime_EOS:
        Noble_guard_final.temperature = 0.5;
        Noble_guard_final.entropy = 0.75;
        if(test == runtime_EOS_failure) {
          Noble_guard_runtime_error = ghl_error_table_min_T;
        }
        if(test == nonfinite_runtime_EOS) {
          Noble_guard_runtime_entropy = NAN;
        }
        break;
    }
    ghl_tabulated_compute_P_eps_from_T = Noble_guard_initial_EOS;
    ghl_tabulated_compute_P_eps_dPdrho_dPdeps_T_from_h = Noble_guard_enthalpy_EOS;
    ghl_tabulated_compute_P_eps_S_T_from_h = Noble_guard_final_EOS;
    ghl_tabulated_compute_P_eps_S_from_T = Noble_guard_runtime_EOS;
    ghl_con2prim_diagnostics diagnostics;
    ghl_initialize_diagnostics(&diagnostics);
    const ghl_error_codes_t error = ghl_tabulated_Noble2D(
          &test_params, &test_eos, &metric, &metric_aux, &cons, &prims, &diagnostics);
    ghl_tabulated_compute_P_eps_from_T = saved_initial;
    ghl_tabulated_compute_P_eps_dPdrho_dPdeps_T_from_h = saved_enthalpy;
    ghl_tabulated_compute_P_eps_S_T_from_h = saved_final;
    ghl_tabulated_compute_P_eps_S_from_T = saved_runtime;

    const ghl_con2prim_id_t expected_routine
          = error == ghl_success ? ghl_con2prim_id_Noble2D : ghl_con2prim_id_None;
    if(error != cases[test].error || diagnostics.which_routine != expected_routine
       || diagnostics.speed_limited != (test == overflowing_limited_enthalpy)
       || Noble_guard_final_called != cases[test].final_called
       || Noble_guard_runtime_called != cases[test].runtime_called) {
      ghl_error(
            "Noble %s: expected error %d and final EOS calls %d/%d; got %d and %d/%d\n",
            cases[test].name, cases[test].error, cases[test].final_called,
            cases[test].runtime_called, error, Noble_guard_final_called,
            Noble_guard_runtime_called);
    }
    if(error == ghl_success
       && (prims.temperature != test_eos.T_min || prims.press != 0.25 || prims.eps != 0.5
           || prims.entropy != 0.75)) {
      ghl_error("Noble runtime temperature floor did not recompute thermodynamics\n");
    }
  }

  // Reuse the constant-pressure EOS for fixed-temperature Palenzuela.
  // Check the converged velocity and final EOS call independently of Brent.
  enum { negative_Z, overflow_velocity, bad_lapse, bad_lookup, bad_entropy };
  Noble_guard_initial_error = ghl_success;
  ghl_tabulated_compute_P_eps_from_T = Noble_guard_initial_EOS;
  ghl_tabulated_compute_P_eps_S_from_T = Noble_guard_runtime_EOS;
  ghl_parameters fixed = *params;
  fixed.evolve_temp = false;
  ghl_eos_parameters table = *eos;
  table.tau_atm = 0;
  for(int fault = negative_Z; fault <= bad_entropy; ++fault) {
    ghl_metric_quantities metric;
    ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
    ghl_ADM_aux_quantities aux;
    ghl_compute_ADM_auxiliaries(&metric, &aux);
    ghl_conservative_quantities c = { .rho = 1 };
    ghl_primitive_quantities p = { .temperature = eos->T_min, .Y_e = 0.1 };
    // With B = 2 and tau = 2 the lower endpoint x = -1 solves x = hW for h = -1.
    if(fault == negative_Z) {
      c.tau = p.BU[0] = 2;
    }
    else if(fault == overflow_velocity) {
      c.SD[1] = 1;
      metric.gammaUU[0][1] = metric.gammaUU[1][0] = DBL_MAX;
    }
    else if(fault == bad_lapse) {
      metric.lapseinv = NAN;
    }
    Noble_guard_press = 0;
    table.eps_min = Noble_guard_eps = fault == negative_Z ? -2 : 0;
    Noble_guard_runtime_error
          = fault == bad_lookup ? ghl_error_table_min_T : ghl_success;
    Noble_guard_runtime_entropy = fault == bad_entropy ? NAN : 1;
    Noble_guard_runtime_called = false;
    ghl_con2prim_diagnostics d;
    ghl_initialize_diagnostics(&d);
    const ghl_error_codes_t error
          = ghl_tabulated_Palenzuela1D_energy(&fixed, &table, &metric, &aux, &c, &p, &d);
    if(error != (fault == bad_lookup ? ghl_error_table_min_T : ghl_error_c2p_singular)
       || Noble_guard_runtime_called != (fault >= bad_lookup)
       || d.which_routine != ghl_con2prim_id_None) {
      ghl_error("Fixed-temperature Palenzuela fault %d returned %d\n", fault, error);
    }
  }
  ghl_tabulated_compute_P_eps_from_T = saved_initial;
  ghl_tabulated_compute_P_eps_S_from_T = saved_runtime;
}

static ghl_error_codes_t Newman_entropy_EOS_failure(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double entropy,
      double *restrict press,
      double *restrict T) {
  (void)eos;
  (void)rho;
  (void)Y_e;
  (void)entropy;
  (void)press;
  (void)T;
  return ghl_error_table_bisection;
}

static const double *Newman_pressures;
static unsigned Newman_pressure_calls, Newman_attempt_length;

static ghl_error_codes_t Newman_pressure_sequence(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double eps_or_entropy,
      double *restrict press,
      double *restrict T) {
  (void)eos;
  (void)rho;
  (void)Y_e;
  (void)eps_or_entropy;
  (void)T;
  if(Newman_attempt_length == 0) {
    ghl_error("Unexpected Newman EOS call before pressure iteration\n");
  }
  // Repeat the same pressures on the minimum-temperature retry.
  *press = Newman_pressures[Newman_pressure_calls++ % Newman_attempt_length];
  return ghl_success;
}

static void check_Newman_failures(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric, &metric_aux);
  ghl_conservative_quantities cons = { .rho = 1.0, .Y_e = 0.1, .entropy = 1.0 };
  ghl_primitive_quantities prims = { .temperature = 1.0 };
  ghl_error_codes_t (*saved_entropy)(
        const ghl_eos_parameters *, double, double, double, double *, double *)
        = ghl_tabulated_compute_P_T_from_S;
  ghl_tabulated_compute_P_T_from_S = Newman_entropy_EOS_failure;
  ghl_con2prim_diagnostics diagnostics;
  ghl_initialize_diagnostics(&diagnostics);
  ghl_error_codes_t error = ghl_tabulated_Newman1D_entropy(
        params, eos, &metric, &metric_aux, &cons, &prims, &diagnostics);
  ghl_tabulated_compute_P_T_from_S = saved_entropy;
  if(error != ghl_error_table_bisection
     || diagnostics.which_routine != ghl_con2prim_id_None) {
    ghl_error("Newman entropy did not propagate its EOS failure (error=%d)\n", error);
  }

  // Reject nonpositive D + tau before flooring tau or retrying the pressure solve.
  cons.tau = -10.0;
  cons.SD[0] = 2.0;
  prims.BU[1] = 1.0;
  ghl_initialize_diagnostics(&diagnostics);
  error = ghl_tabulated_Newman1D_entropy(
        params, eos, &metric, &metric_aux, &cons, &prims, &diagnostics);
  if(error != ghl_error_newman_invalid_discriminant
     || diagnostics.which_routine != ghl_con2prim_id_None) {
    ghl_error("Newman entropy accepted an invalid discriminant (error=%d)\n", error);
  }
  ghl_initialize_diagnostics(&diagnostics);
  error = ghl_tabulated_Newman1D_energy(
        params, eos, &metric, &metric_aux, &cons, &prims, &diagnostics);
  if(error != ghl_error_newman_invalid_discriminant
     || diagnostics.which_routine != ghl_con2prim_id_None) {
    ghl_error("Newman energy accepted an invalid discriminant (error=%d)\n", error);
  }

  // The public solvers now limit |S| to D + tau. Exercise the two overflow
  // checks directly at a0 = B^2 = 2^-512 and B.S = 0.
  double R0;
  if(newman_scaled_gram(0x1p-512, 0x1p-512, 1, 0, &R0)
     != ghl_error_newman_invalid_discriminant) {
    ghl_error("Newman accepted an overflowing Gram product\n");
  }
  if(newman_scaled_gram(0x1p-512, 0x1p-512, 0.5625, 0, &R0)
     != ghl_error_newman_invalid_discriminant) {
    ghl_error("Newman accepted overflow in (27/8) G\n");
  }

  // Keep tau = 0 at the |S| = D + tau boundary for either EOS floor.
  ghl_eos_parameters test_eos = *eos;
  test_eos.tau_atm = 0.0;
  ghl_error_codes_t (*saved_energy)(
        const ghl_eos_parameters *, double, double, double, double *, double *)
        = ghl_tabulated_compute_P_T_from_eps;
  enum metric_fault { flat, overflow_utilde, invalid_u0, negative_u0, invalid_vx };
  static const struct {
    const char *name;
    double D, tau, Sy, Bx;
    ghl_error_codes_t error;
    unsigned calls_per_attempt;
    enum metric_fault fault;
    double pressures[4];
  } cases[] = {
    // Inputs rejected before the first pressure lookup.
    { "nonfinite momentum", 1, 1, NAN, 1, ghl_error_c2p_singular },
    { "nonfinite energy", 1, INFINITY, 0, 0, ghl_error_c2p_singular },
    // D + tau is finite but adding B^2/2 overflows.
    { "nonfinite a0", 1, DBL_MAX, 0, 0x1p511, ghl_error_newman_invalid_discriminant },
    // At |S| = D + tau, R0 rounds just above one. The double root
    // X = 2 a0/3 gives Z = X - B^2 < 0.
    { "negative Z", 1, 0, 1, 1 + 0x1p-27, ghl_error_invalid_Z },
    { "luminal velocity", 1, 0, 1, 0, ghl_error_invalid_utsq },
    // Large D keeps (Z/D)^2 finite in both extreme-pressure sequences.
    // The extrapolation would overflow e + P. Retain the second pressure
    // and reject the nonfinite EOS result on the third call.
    { "rejected Aitken trial",
      0x1p513,
      0x1.7ffffffffffffp1023,
      0,
      0,
      ghl_error_c2p_singular,
      3,
      flat,
      { 0x1p1021, 0x1.cp1021, NAN } },
    // Aitken gives P = 2^1022 and e + P = DBL_MAX. Increasing P by two
    // ulps meets the convergence tolerance but overflows the final a.
    { "final cubic overflow",
      0x1p513,
      0x1.7ffffffffffffp1023,
      0,
      0,
      ghl_error_newman_invalid_discriminant,
      3,
      flat,
      { 0x1p1021, 0x1.8p1021, 0x1.0000000000002p1022 } },
    // The decreasing pressures extrapolate to -1/16. Damping to 3/32
    // gives convergence on call four, before the velocity checks.
    { "overflowing spatial four-velocity",
      1.125,
      0,
      1,
      0,
      ghl_error_c2p_singular,
      4,
      overflow_utilde,
      { 0.5, 0.3125, 0.1875, 0.09375 } },
    { "nonfinite u0", 1, 1, 0, 0, ghl_error_c2p_singular, 1, invalid_u0 },
    { "negative u0", 1, 1, 0, 0, ghl_error_c2p_singular, 1, negative_u0 },
    { "nonfinite vx", 1, 1, 0, 0, ghl_error_c2p_singular, 1, invalid_vx },
  };

  ghl_tabulated_compute_P_T_from_eps = Newman_pressure_sequence;
  ghl_tabulated_compute_P_T_from_S = Newman_pressure_sequence;
  for(size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
    cons = (ghl_conservative_quantities){ .rho = cases[i].D,
                                          .tau = cases[i].tau,
                                          .SD = { 0, cases[i].Sy, 0 },
                                          .Y_e = 0.1 * cases[i].D,
                                          .entropy = cases[i].D };
    ghl_metric_quantities test_metric = metric;
    if(cases[i].fault == overflow_utilde) {
      // S_x = 0 keeps S^2 = 1. S^x = DBL_MAX overflows only after
      // multiplication by W / (Z + B^2) at the converged pressure.
      test_metric.gammaUU[0][1] = test_metric.gammaUU[1][0] = DBL_MAX;
    }
    else if(cases[i].fault == invalid_u0 || cases[i].fault == negative_u0) {
      test_metric.lapseinv = cases[i].fault == invalid_u0 ? NAN : -1.0;
    }
    else if(cases[i].fault == invalid_vx) {
      test_metric.betaU[0] = NAN;
    }
    Newman_pressures = cases[i].pressures;
    Newman_attempt_length = cases[i].calls_per_attempt;
    for(int use_entropy = 0; use_entropy <= 1; ++use_entropy) {
      prims = (ghl_primitive_quantities){ .temperature = 1.0,
                                          .BU = { cases[i].Bx, 0, 0 } };
      ghl_initialize_diagnostics(&diagnostics);
      Newman_pressure_calls = 0;
      error
            = (use_entropy ? ghl_tabulated_Newman1D_entropy
                           : ghl_tabulated_Newman1D_energy)(
                  params, &test_eos, &test_metric, &metric_aux, &cons, &prims,
                  &diagnostics);
      if(error != cases[i].error || Newman_pressure_calls != 2 * Newman_attempt_length
         || diagnostics.which_routine != ghl_con2prim_id_None) {
        ghl_error(
              "Newman %s %s expected error %d and %u EOS calls, got %d and %u calls\n",
              use_entropy ? "entropy" : "energy", cases[i].name, cases[i].error,
              2 * Newman_attempt_length, error, Newman_pressure_calls);
      }
    }
  }

  // Newman energy rejects overflow in (Z/D)^2 before the pressure lookup.
  Newman_attempt_length = 0;
  cons = (ghl_conservative_quantities){ .rho = 1, .tau = 1e160, .Y_e = 0.1 };
  prims = (ghl_primitive_quantities){ .temperature = 1 };
  error = ghl_tabulated_Newman1D_energy(
        params, &test_eos, &metric, &metric_aux, &cons, &prims, &diagnostics);
  if(error != ghl_error_c2p_singular) {
    ghl_error("Newman accepted overflow in (Z/D)^2\n");
  }

  // At rest with P = eps = 0, xlow = 1 is a root. Inject a bad pressure
  // on reevaluation or return T = 0 on the initial lookup. Also distinguish
  // an interior inversion failure from failure to query the table ceiling.
  enum { bad_pressure, zero_T, interior, ceiling };
  static const double root_pressures[] = { 0, NAN };
  Newman_attempt_length = 2;
  Newman_pressures = root_pressures;
  test_eos.eps_min = 0;
  cons = (ghl_conservative_quantities){ .rho = 1e-4, .Y_e = 1e-5 };
  for(int fault = bad_pressure; fault <= ceiling; ++fault) {
    prims = (ghl_primitive_quantities){ .Y_e = 0.1, .temperature = 1 };
    ghl_initialize_diagnostics(&diagnostics);
    Newman_pressure_calls = 0;
    ghl_error_codes_t expected = ghl_error_c2p_singular;
    if(fault == zero_T) {
      Noble_guard_initial_error = ghl_success;
      Noble_guard_press = Noble_guard_eps = 0; // Here the outputs are P and T.
      ghl_tabulated_compute_P_T_from_eps = Noble_guard_initial_EOS;
    }
    else if(fault == interior || fault == ceiling) {
      ghl_tabulated_compute_P_T_from_eps = Newman_entropy_EOS_failure;
      expected = ghl_error_table_bisection;
      if(fault == ceiling) {
        test_eos.table_T_max = 0;
        expected = ghl_error_table_min_T;
      }
    }
    error = ghl_tabulated_Palenzuela1D_energy(
          params, &test_eos, &metric, &metric_aux, &cons, &prims, &diagnostics);
    if(error != expected || (fault == bad_pressure && Newman_pressure_calls != 2)
       || diagnostics.which_routine != ghl_con2prim_id_None) {
      ghl_error("Palenzuela root fault %d returned %d\n", fault, error);
    }
  }
  ghl_tabulated_compute_P_T_from_eps = saved_energy;
  ghl_tabulated_compute_P_T_from_S = saved_entropy;
}

void generate_test_data(
    const ghl_parameters *restrict params,
    const ghl_eos_parameters *restrict eos ) {

  const char *routine = ghl_get_con2prim_routine_name(params->main_routine);
  ghl_info("Beginning data generation for %s\n", routine);

  const int npoints = 32; // must be > 1

  for(int perturb=0;perturb<=1;perturb++) {
    for(int vars_key=0;vars_key<=1;vars_key++) {

      const char *perturb_string = perturb ? "perturbed" : "unperturbed";
      const char *vars_string    = vars_key ? "Pmag_vs_Wm1" : "rho_vs_T";

      ghl_info("  Generating %s data for test %s\n", perturb_string, vars_string);
      char filename[256];
      sprintf(filename, "con2prim_tabulated_%s_%s_%s.bin", routine, vars_string, perturb_string);
      FILE *fp = fopen_with_check(filename, "wb");

      // Write number of points to file
      fwrite(&npoints, sizeof(int), 1, fp);

      double test_Y_e=0.0/0.0, test_rho_min=0.0/0.0, test_rho_max=0.0/0.0, test_T_min=0.0/0.0, test_T_max=0.0/0.0;
      double test_W=0.0/0.0, test_logPmoP=0.0/0.0, lrmin=0.0/0.0, lrmax=0.0/0.0, dlr=0.0/0.0, ltmin=0.0/0.0, ltmax=0.0/0.0;
      double dlt=0.0/0.0, test_rho=0.0/0.0, test_T=0.0/0.0, test_logWm1_min=0.0/0.0, test_logWm1_max=0.0/0.0;
      double dlogWm1=0.0/0.0, test_logPmoP_min=0.0/0.0, test_logPmoP_max=0.0/0.0, dlogPmoP=0.0/0.0;

      if( vars_key ) {
        // These variables are used in the Pmag vs W test
        test_Y_e         = 0.1;
        test_rho         = 1.6192159535484857e-07;
        test_T           = 5.0;
        test_logWm1_min  = -5.5;
        test_logWm1_max  = +1.5;
        dlogWm1          = (test_logWm1_max - test_logWm1_min)/(npoints-1);
        test_logPmoP_min = -5.0;
        test_logPmoP_max = +9.0;
        dlogPmoP         = (test_logPmoP_max - test_logPmoP_min)/(npoints-1);
        if( perturb ) {
          test_Y_e         *= (1+randf(-1,1)*1e-14);
          test_rho         *= (1+randf(-1,1)*1e-14);
          test_T           *= (1+randf(-1,1)*1e-14);
          test_logWm1_min  *= (1+randf( 0,1)*1e-14);
          test_logWm1_max  *= (1+randf(-1,0)*1e-14);
          dlogWm1          *= (1+randf(-1,1)*1e-14);
          test_logPmoP_min *= (1+randf( 0,1)*1e-14);
          test_logPmoP_max *= (1+randf(-1,0)*1e-14);
          dlogPmoP         *= (1+randf(-1,1)*1e-14);
        }
      }
      else {
        // These variables are used in the P vs T test
        test_Y_e     = 0.1;
        test_rho_min = 1e-12;
        test_rho_max = 1e-3;
        test_T_min   = 1e-2;
        test_T_max   = 1e+2;
        test_W       = 2.0;
        test_logPmoP = -5.0;
        lrmin        = log10(test_rho_min);
        lrmax        = log10(test_rho_max);
        dlr          = (lrmax - lrmin)/(npoints-1);
        ltmin        = log10(test_T_min);
        ltmax        = log10(test_T_max);
        dlt          = (ltmax - ltmin)/(npoints-1);
        if( perturb ) {
          test_Y_e     *= (1+randf(-1,1)*1e-14);
          test_rho_min *= (1+randf( 0,1)*1e-14);
          test_rho_max *= (1+randf(-1,0)*1e-14);
          test_T_min   *= (1+randf( 0,1)*1e-14);
          test_T_max   *= (1+randf(-1,0)*1e-14);
          test_W       *= (1+randf(-1,1)*1e-14);
          test_logPmoP *= (1+randf(-1,1)*1e-14);
          lrmin        *= (1+randf( 0,1)*1e-14);
          lrmax        *= (1+randf(-1,0)*1e-14);
          dlr          *= (1+randf(-1,1)*1e-14);
          ltmin        *= (1+randf( 0,1)*1e-14);
          ltmax        *= (1+randf(-1,0)*1e-14);
          dlt          *= (1+randf(-1,1)*1e-14);
        }
      }

      // Set metric quantities to Minkowski
      ghl_metric_quantities metric_adm;
      ghl_initialize_metric(1, 0, 0, 0,
                            1, 0, 0,
                            1, 0, 1,
                            &metric_adm);

      ghl_ADM_aux_quantities metric_aux;
      ghl_compute_ADM_auxiliaries(&metric_adm, &metric_aux);

      srand(0);
      for(int i=0;i<npoints;i++) {
        for(int j=0;j<npoints;j++) {

          ghl_con2prim_diagnostics diagnostics;
          ghl_initialize_diagnostics(&diagnostics);

          double xrho, xtemp, xlogWm1, xW, xlogPmoP;
          if( vars_key ) {
            // Pmag vs W test
            xrho     = test_rho;
            xtemp    = test_T;
            xlogWm1  = test_logWm1_min + i*dlogWm1;
            xW       = pow(10.0, xlogWm1)+1;
            xlogPmoP = test_logPmoP_min + j*dlogPmoP;
          }
          else {
            // rho vs T test
            xrho     = pow(10.0, lrmin + dlr*i);
            xtemp    = pow(10.0, ltmin + dlt*j);
            xW       = test_W;
            xlogWm1  = log10(xW-1);
            xlogPmoP = test_logPmoP;
          }
          double xye   = test_Y_e;
          double xprs  = 0.0;
          double xeps  = 0.0;
          double xent  = 0.0;
          ghl_tabulated_compute_P_eps_S_from_T(eos, xrho, xye, xtemp, &xprs, &xeps, &xent);

          const double v     = sqrt(1.0-1.0/(xW*xW));
          const double vx    = v*((double)rand())/((double)RAND_MAX);
          const double vy    = sqrt(v*v - vx*vx)*((double)rand())/((double)RAND_MAX);
          const double vz    = sqrt(v*v - vx*vx - vy*vy);
          const double Bhatx = vx/v;
          const double Bhaty = vy/v;
          const double Bhatz = vz/v;
          const double B     = sqrt(2.0*pow(10.0,xlogPmoP)*xprs);
          const double Bx    = -Bhatx * B;
          const double By    = -Bhaty * B;
          const double Bz    = -Bhatz * B;

          // Set primitive quantities
          ghl_primitive_quantities prims_orig;
          ghl_initialize_primitives(xrho, xprs, xeps,
                                    vx, vy, vz,
                                    Bx, By, Bz,
                                    xent, xye, xtemp,
                                    &prims_orig);
          ghl_error_codes_t error = ghl_limit_v_and_compute_u0(params, &metric_adm, &prims_orig, &diagnostics.speed_limited);
          ghl_abort_if_error(error);

          // Set prim guesses
          ghl_primitive_quantities prims = { 0 };
          prims.u0 = prims_orig.u0;
          prims.BU[0] = Bx;
          prims.BU[1] = By;
          prims.BU[2] = Bz;

          // Compute conserved variables and Tmunu
          ghl_conservative_quantities cons;
          __attribute__((unused)) ghl_stress_energy dummy;
          ghl_compute_conservs_and_Tmunu(&metric_adm, &metric_aux, &prims_orig, &cons, &dummy);

          // Undensitize the conserved variables
          ghl_conservative_quantities cons_undens;
          ghl_undensitize_conservatives(metric_adm.sqrt_detgamma, &cons, &cons_undens);

          // Now perform the con2prim
          if( ghl_con2prim_tabulated_multi_method(params, eos, &metric_adm, &metric_aux, &cons_undens, &prims, &diagnostics) )
            ghl_error("Con2Prim failed\n");

          // Write input and output primitives
          if( !perturb ) {
            fwrite(&prims_orig, sizeof(ghl_primitive_quantities), 1, fp);
          }
          fwrite(&prims, sizeof(ghl_primitive_quantities), 1, fp);
        }
      }
      fclose(fp);
    }
  }
}

void run_unit_test(
    const ghl_parameters *restrict params,
    const ghl_eos_parameters *restrict eos ) {

  const char *routine = ghl_get_con2prim_routine_name(params->main_routine);
  ghl_info("Beginning unit test for %s\n", routine);

  int total_main_routine_successes = 0;
  bool sticky_speed_limited_checked = false;
  bool Noble2D_speed_limit_checked = params->main_routine != ghl_con2prim_id_Noble2D;
  for(int vars_key=0;vars_key<=1;vars_key++) {

    const char *vars_string = vars_key ? "Pmag_vs_Wm1" : "rho_vs_T";
    ghl_info("  Running test %s\n", vars_string);
    char filename[256];
    sprintf(filename, "con2prim_tabulated_%s_%s_unperturbed.bin", routine, vars_string);
    FILE *fp_unpert = fopen_with_check(filename, "rb");
    sprintf(filename, "con2prim_tabulated_%s_%s_perturbed.bin", routine, vars_string);
    FILE *fp_pert = fopen_with_check(filename, "rb");

    int n1, n2;
    if(fread(&n1, sizeof(int), 1, fp_unpert) != 1) {
      ghl_error(
            "Failed to read con2prim_tabulated_%s_%s_unperturbed.bin\n", routine,
            vars_string);
    }
    if(fread(&n2, sizeof(int), 1, fp_pert) != 1) {
      ghl_error(
            "Failed to read con2prim_tabulated_%s_%s_perturbed.bin\n", routine,
            vars_string);
    }
    if(n1 != 32 || n2 != 32) {
      ghl_error(
            "Invalid con2prim_tabulated_%s_%s_{unperturbed,perturbed}.bin dimensions "
            "(%d, %d; expected 32)\n",
            routine, vars_string, n1, n2);
    }

    const int npoints = n1;
    ghl_metric_quantities metric_adm;
    ghl_initialize_metric(1, 0, 0, 0,
                          1, 0, 0,
                          1, 0, 1,
                          &metric_adm);

    ghl_ADM_aux_quantities metric_aux;
    ghl_compute_ADM_auxiliaries(&metric_adm, &metric_aux);

    int main_routine_successes = 0;
    int backup_successes       = 0;
    for(int i=0;i<npoints;i++) {
      for(int j=0;j<npoints;j++) {

        ghl_con2prim_diagnostics diagnostics;
        ghl_initialize_diagnostics(&diagnostics);

        // Read input primitives from unperturbed data file
        ghl_primitive_quantities prims;
        if( fread(&prims, sizeof(ghl_primitive_quantities), 1, fp_unpert) != 1 )
          ghl_error("Failed to read input primitives from file\n");
        const ghl_primitive_quantities initial_prims = prims;

        // Compute conserved variables and Tmunu
        ghl_conservative_quantities cons;
        __attribute__((unused)) ghl_stress_energy dummy;
        ghl_compute_conservs_and_Tmunu(&metric_adm, &metric_aux, &prims, &cons, &dummy);

        // Undensitize the conserved variables
        ghl_conservative_quantities cons_undens;
        ghl_undensitize_conservatives(metric_adm.sqrt_detgamma, &cons, &cons_undens);

        // Now perform the con2prim
        ghl_error_codes_t err = ghl_con2prim_tabulated_multi_method(params, eos,
                                                                    &metric_adm, &metric_aux,
                                                                    &cons_undens, &prims, &diagnostics);
        if(err != ghl_success) {
          ghl_warn("Con2Prim failed for routine %s\n", routine);
          ghl_abort_if_error(err);
        }
        if(diagnostics.which_routine == params->main_routine
           && !diagnostics.speed_limited && !sticky_speed_limited_checked) {
          ghl_primitive_quantities sticky_prims = initial_prims;
          ghl_con2prim_diagnostics sticky_diagnostics;
          ghl_initialize_diagnostics(&sticky_diagnostics);
          sticky_diagnostics.speed_limited = true;
          err = ghl_con2prim_tabulated_multi_method(
                params, eos, &metric_adm, &metric_aux, &cons_undens, &sticky_prims,
                &sticky_diagnostics);
          if(err != ghl_success
             || sticky_diagnostics.which_routine != params->main_routine
             || !sticky_diagnostics.speed_limited) {
            ghl_error(
                  "%s did not preserve an incoming speed-limit diagnostic\n", routine);
          }
          sticky_speed_limited_checked = true;
        }
        if(diagnostics.which_routine == params->main_routine) {
          main_routine_successes++;
          if(diagnostics.backup[0] || diagnostics.backup[1] || diagnostics.backup[2]) {
            ghl_error("main-routine success carried a backup diagnostic\n");
          }
          if(!Noble2D_speed_limit_checked) {
            ghl_parameters limiting_params = *params;
            limiting_params.max_Lorentz_factor = 1.01;
            limiting_params.inv_sq_max_Lorentz_factor
                  = 1.0 / SQR(limiting_params.max_Lorentz_factor);
            ghl_primitive_quantities limiting_prims = initial_prims;
            ghl_con2prim_diagnostics limiting_diagnostics;
            ghl_initialize_diagnostics(&limiting_diagnostics);
            const ghl_error_codes_t limiting_error
                  = ghl_con2prim_tabulated_select_method(
                        params->main_routine, &limiting_params, eos, &metric_adm,
                        &metric_aux, &cons_undens, &limiting_prims,
                        &limiting_diagnostics);
            Noble2D_speed_limit_checked
                  = limiting_error == ghl_success && limiting_diagnostics.speed_limited;
          }
        }
        else {
          backup_successes++;
          observed_backup_successes++;
          if(params->backup_routine[0] == ghl_con2prim_id_None
             || diagnostics.which_routine != params->backup_routine[0]
             || !diagnostics.backup[0]) {
            ghl_error("backup success did not identify its attempted backup\n");
          }
        }
        if(diagnostics.backup[1] || diagnostics.backup[2]) {
          ghl_error("unused tabulated backup slot was marked attempted\n");
        }
        if(diagnostics.nn_guess_used) {
          observed_nn_retries++;
          if(!eos->enable_neural_net_c2p) {
            ghl_error("NN retry reported while neural-network guesses were disabled\n");
          }

          ghl_primitive_quantities direct_initial = initial_prims;
          if(params->calc_prim_guess) {
            ghl_guess_primitives(
                  params, eos, &metric_adm, &cons_undens, &direct_initial);
          }
          ghl_primitive_quantities direct_without_nn = direct_initial;
          ghl_con2prim_diagnostics direct_diagnostics;
          ghl_initialize_diagnostics(&direct_diagnostics);
          const ghl_error_codes_t direct_initial_error
                = ghl_con2prim_tabulated_select_method(
                      params->main_routine, params, eos, &metric_adm, &metric_aux,
                      &cons_undens, &direct_without_nn, &direct_diagnostics);
          if(direct_initial_error == ghl_success) {
            ghl_error(
                  "NN retry was reported although the initial main solve succeeds\n");
          }

          ghl_primitive_quantities direct_with_nn = direct_initial;
          ghl_c2p_nn_guess_primitives(
                params, eos, &metric_adm, &cons_undens, &direct_with_nn);
          ghl_initialize_diagnostics(&direct_diagnostics);
          const ghl_error_codes_t direct_nn_error = ghl_con2prim_tabulated_select_method(
                params->main_routine, params, eos, &metric_adm, &metric_aux,
                &cons_undens, &direct_with_nn, &direct_diagnostics);
          if(direct_nn_error == ghl_success) {
            observed_nn_main_retry_successes++;
            if(diagnostics.which_routine != params->main_routine || diagnostics.backup[0]
               || diagnostics.backup[1] || diagnostics.backup[2]
               || direct_with_nn.rho != prims.rho || direct_with_nn.press != prims.press
               || direct_with_nn.eps != prims.eps || direct_with_nn.u0 != prims.u0
               || direct_with_nn.vU[0] != prims.vU[0]
               || direct_with_nn.vU[1] != prims.vU[1]
               || direct_with_nn.vU[2] != prims.vU[2]) {
              ghl_error("NN retry result disagrees with the direct NN-started solve\n");
            }
          }
        }

        // Read unperturbed and perturbed results from file
        ghl_primitive_quantities prims_trusted, prims_pert;
        if( fread(&prims_trusted, sizeof(ghl_primitive_quantities), 1, fp_unpert) != 1 ) {
          ghl_error("Failed to read trusted primitives from file\n");
        }
        if( fread(&prims_pert   , sizeof(ghl_primitive_quantities), 1, fp_pert) != 1 ) {
          ghl_error("Failed to read perturbed primitives from file\n");
        }

#define CHECK_WITH_TOLS(q_)                                              \
  if(ghl_pert_test_fail_with_tolerance(prims_trusted.q_,                 \
                                       prims.q_,                         \
                                       prims_pert.q_,                    \
                                       rtol, atol)) {                    \
    ghl_info("%s exceeds error tolerance: %.15e %.15e %.15e -> %e %e\n", \
             #q_, prims_trusted.q_, prims_pert.q_, prims.q_,             \
             fabs(prims_trusted.q_ - prims.q_),                          \
             fabs(1.0 - prims.q_ / prims_trusted.q_));                   \
    failed = true;                                                       \
  }
        // Validate results
        double atol = 2e-7;
        double rtol = 1e-7;
        bool failed = false;
        CHECK_WITH_TOLS(rho);
        CHECK_WITH_TOLS(Y_e);
        CHECK_WITH_TOLS(press);

        // Velocity tolerances need to be adjusted
        atol = 4e-6;
        rtol = 2e-6;
        CHECK_WITH_TOLS(vU[0]);
        CHECK_WITH_TOLS(vU[1]);
        CHECK_WITH_TOLS(vU[2]);

        // Temperature and specific internal energy are more sensitive to errors
        // due to table inversions, so we make the tolerances less strict.
        atol = 1e-4;
        rtol = 2e-4;
        CHECK_WITH_TOLS(temperature);
        CHECK_WITH_TOLS(eps);
        if(failed) {
          ghl_error("%s Con2Prim test failed: %e %e %e\n", routine,
                    prims_trusted.rho, prims_trusted.Y_e, prims_trusted.temperature);
        }
      }
    }
    total_main_routine_successes += main_routine_successes;
    if(params->backup_routine[0] == ghl_con2prim_id_None && backup_successes != 0) {
      ghl_error("%s unexpectedly reported a backup routine in test %s\n", routine, vars_string);
    }
    const double total_points = npoints * npoints;
    const double failure_rate = 100.0 * (1.0 - main_routine_successes / total_points);
    ghl_info("    %s failure rate: %.2f%%\n", routine, failure_rate);

    fclose(fp_unpert);
    fclose(fp_pert);
  }

  if(total_main_routine_successes == 0) {
    ghl_error("%s was always replaced by a backup\n", routine);
  }
  if(!sticky_speed_limited_checked) {
    ghl_error(
          "%s had no successful non-limiting case for sticky diagnostics\n", routine);
  }
  if(!Noble2D_speed_limit_checked) {
    ghl_error("Noble2D did not exercise finalizer speed limiting\n");
  }
}

static void check_failed_wrappers_leave_routine_unset(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos) {

  ghl_metric_quantities metric_adm;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric_adm);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric_adm, &metric_aux);

  const ghl_conservative_quantities invalid_cons = {
    .rho = NAN,
    .tau = NAN,
    .SD = { NAN, NAN, NAN },
    .entropy = NAN,
    .Y_e = NAN,
  };

#define CHECK_FAILED_WRAPPER(name_, call_)                           \
  do {                                                               \
    ghl_primitive_quantities prims = { 0 };                          \
    ghl_con2prim_diagnostics diagnostics;                            \
    ghl_initialize_diagnostics(&diagnostics);                        \
    const ghl_error_codes_t wrapper_error = (call_);                 \
    if(wrapper_error == ghl_success                                  \
       || diagnostics.which_routine != ghl_con2prim_id_None) {       \
      ghl_error(                                                     \
            "%s failure set which_routine=%d (error=%d)\n", (name_), \
            (int)diagnostics.which_routine, (int)wrapper_error);     \
    }                                                                \
  } while(0)

  CHECK_FAILED_WRAPPER(
        "Noble2D", ghl_tabulated_Noble2D(
                         params, eos, &metric_adm, &metric_aux, &invalid_cons, &prims,
                         &diagnostics));
  CHECK_FAILED_WRAPPER(
        "Palenzuela1D", ghl_tabulated_Palenzuela1D_energy(
                              params, eos, &metric_adm, &metric_aux, &invalid_cons,
                              &prims, &diagnostics));
  CHECK_FAILED_WRAPPER(
        "Palenzuela1D_entropy", ghl_tabulated_Palenzuela1D_entropy(
                                      params, eos, &metric_adm, &metric_aux,
                                      &invalid_cons, &prims, &diagnostics));
  CHECK_FAILED_WRAPPER(
        "Newman1D", ghl_tabulated_Newman1D_energy(
                          params, eos, &metric_adm, &metric_aux, &invalid_cons, &prims,
                          &diagnostics));
  CHECK_FAILED_WRAPPER(
        "Newman1D_entropy", ghl_tabulated_Newman1D_entropy(
                                  params, eos, &metric_adm, &metric_aux, &invalid_cons,
                                  &prims, &diagnostics));

  // Check the direct 1D entry points before automatic guessing or a
  // backup can replace a bad input. No failed preparation may record a fix.
  const struct {
    double D, tau, S, T, Ye, entropy, eps_min, B;
  } invalid[] = {
    { 1, 1, 0, 0, 0.1, 1, 0 },
    { 1, 1, 0, 1, NAN, 1, 0 },
    { 1, 1, 0, 1, 0.1, NAN, 0 },
    { 1, 1, 0, 1, 0.1, 1, NAN },
    { 1e-200, 1, 0, 1, 0.1, 1, -1e-200 }, // D eps_min underflows
    { 1e210, 1, 0, 1, 0.1, 1, 0 },        // D^(3/2) overflows
    { 1e-160, 1, 1, 1, 0.1, 1, 0 },       // S^2/D^2 overflows
    { 1, DBL_MAX, 0, 1, 0.1, 1, 0 },      // upper bracket overflows
    { 1, 1e100, 0, 1, 0.1, 1, 0 },        // x^4 overflows
    // xlow = 6.4e75 keeps the denominator finite but (2 x + s) t^2 overflows.
    { 1, 2e77, 2e77, 1, 0.1, 1, 0, 4.4e38 },
  };
  ghl_con2prim_diagnostics d;
  for(size_t i = 0; i < sizeof(invalid) / sizeof(invalid[0]); ++i) {
    ghl_eos_parameters table = *eos;
    table.eps_min = invalid[i].eps_min;
    table.tau_atm = 0;
    const ghl_conservative_quantities c = { .rho = invalid[i].D,
                                            .tau = invalid[i].tau,
                                            .SD = { invalid[i].S },
                                            .Y_e = invalid[i].Ye,
                                            .entropy = invalid[i].entropy };
    ghl_primitive_quantities trial = { .temperature = invalid[i].T,
                                       .Y_e = invalid[i].Ye,
                                       .BU = { invalid[i].B } };
    ghl_initialize_diagnostics(&d);
    const ghl_error_codes_t status
          = (invalid[i].B != 0 ? ghl_tabulated_Palenzuela1D_energy
                               : ghl_tabulated_Palenzuela1D_entropy)(
                params, &table, &metric_adm, &metric_aux, &c, &trial, &d);
    if(status != ghl_error_c2p_singular || d.which_routine != ghl_con2prim_id_None
       || d.tau_fix || d.Stilde_fix) {
      ghl_error(
            "Palenzuela invalid input %zu returned %d or recorded a fix\n", i, status);
    }
  }

  ghl_eos_parameters unknown = *eos;
  unknown.eos_type = (ghl_eos_t)-1;
  ghl_conservative_quantities valid = { .rho = 1, .tau = 1, .Y_e = 0.1, .entropy = 1 };
  ghl_primitive_quantities guess = { .Y_e = 0.1, .temperature = 1 };
  if(ghl_tabulated_Palenzuela1D_energy(
           params, &unknown, &metric_adm, &metric_aux, &valid, &guess, &d)
     != ghl_error_unknown_eos_type) {
    ghl_error("Palenzuela accepted an unknown EOS type\n");
  }

  // Force an out-of-table density. All four inversions must propagate the
  // lookup error, and reject a zero temperature on the cold retry.
  const ghl_con2prim_id_t methods[]
        = { ghl_con2prim_id_Newman1D, ghl_con2prim_id_Newman1D_entropy,
            ghl_con2prim_id_Palenzuela1D, ghl_con2prim_id_Palenzuela1D_entropy };
  for(size_t i = 0; i < sizeof(methods) / sizeof(methods[0]); ++i) {
    ghl_eos_parameters table = *eos;
    table.rho_min = table.rho_max = 2 * eos->table_rho_max;
    for(int cold = 0; cold <= 1; ++cold) {
      table.T_min = cold ? 0 : eos->T_min;
      ghl_primitive_quantities trial = guess;
      ghl_initialize_diagnostics(&d);
      const ghl_error_codes_t status = ghl_con2prim_tabulated_select_method(
            methods[i], params, &table, &metric_adm, &metric_aux, &valid, &trial, &d);
      if(status != (cold ? ghl_error_c2p_singular : ghl_error_table_max_rho)
         || trial.temperature != table.T_min
         || d.which_routine != ghl_con2prim_id_None) {
        ghl_error("Method %d cold retry %d returned %d\n", methods[i], cold, status);
      }
    }
  }

  // Reject invalid density or conserved composition before automatic guessing.
  ghl_conservative_quantities cons = { .rho = 1, .Y_e = NAN };
  ghl_primitive_quantities p = { .Y_e = 0.1, .temperature = 5 };
  ghl_initialize_diagnostics(&d);
  ghl_parameters manual = *params;
  manual.main_routine = ghl_con2prim_id_Palenzuela1D_entropy;
  if(ghl_tabulated_Newman1D_energy(params, eos, &metric_adm, &metric_aux, &cons, &p, &d)
           != ghl_error_c2p_singular
     || ghl_con2prim_tabulated_multi_method(
              &manual, eos, &metric_adm, &metric_aux, &invalid_cons, &p, &d)
              != ghl_error_neg_rho
     || ghl_con2prim_tabulated_multi_method(
              &manual, eos, &metric_adm, &metric_aux, &cons, &p, &d)
              != ghl_error_c2p_singular
     || d.nn_guess_used) {
    ghl_error("Invalid density or composition reached a tabulated retry\n");
  }

  // D + tau = 0 forces primary and backup retries. The NN atmosphere
  // guess uses conserved Y_e = 0.3, distinct from prescribed Y_e = 0.1.
  manual.calc_prim_guess = manual.evolve_temp = false;
  cons.Y_e = 0.3;
  cons.tau = -1;
  for(int backup = 0; backup <= 1; ++backup) {
    manual.backup_routine[0]
          = backup ? ghl_con2prim_id_Palenzuela1D : ghl_con2prim_id_None;
    ghl_initialize_diagnostics(&d);
    const ghl_error_codes_t error = ghl_con2prim_tabulated_multi_method(
          &manual, eos, &metric_adm, &metric_aux, &cons, &p, &d);
    if(error != ghl_error_c2p_singular || !d.nn_guess_used || d.backup[0] != backup
       || d.which_routine != ghl_con2prim_id_None || p.Y_e != 0.1
       || p.temperature != 5) {
      ghl_error(
            "Fixed-temperature NN retry changed manual inputs (backup %d)\n", backup);
    }
  }

#undef CHECK_FAILED_WRAPPER
}

int main(int argc, char **argv) {

  if(argc != 3) {
    ghl_info("Usage: %s <EOS table path> <test key>\n", argv[0]);
    ghl_info("Available test keys:\n");
    ghl_info("  0 : Generate data\n");
    ghl_info("  1 : Run unit test\n");
    exit(1);
  }

  const char *tablepath = argv[1];
  const int test_key    = atoi(argv[2]);

  // This section sets up the initial parameters that would normally
  // be provided by the simulation.
  const ghl_con2prim_id_t None               = ghl_con2prim_id_None;
  const ghl_con2prim_id_t main_routine       = None;
  const ghl_con2prim_id_t backup_routines[3] = {None,None,None};
  const ghl_eos_table_t table_type           = ghl_eos_table_stellarcollapse;
  const bool calc_prims_guess                = true;
  const bool evolve_entropy                  = false;
  const bool evolve_temperature              = true;
  const bool clean_sound_speed               = false;
  const bool enable_neural_net_c2p           = (test_key != 0);
  const double Psi6threshold                 = 1e100; // Taken from magnetizedTOV.par
  const double Lorenz_damping_factor         = 0.0;

  const double W_max     = 100.0; //IGM default: 10
  const double rho_b_atm = 1e-12;
  const double rho_b_min = rho_b_atm;
  const double rho_b_max = 1e300; //IGM default
  const double Y_e_atm   = 0.5;
  const double Y_e_min   = 0.05;
  const double Y_e_max   = Y_e_atm;
  const double T_atm     = 1e-2;
  const double T_min     = T_atm;
  const double T_max     = 1e2;

  // Here, we initialize the structs that are (usually) static during
  // a simulation.
  ghl_parameters params = { 0 };
  ghl_initialize_params(
        main_routine,
        backup_routines,
        evolve_entropy,
        evolve_temperature,
        calc_prims_guess,
        Psi6threshold,
        W_max,
        Lorenz_damping_factor,
        &params);

  ghl_eos_parameters eos = { 0 };
  ghl_initialize_eos_functions(ghl_eos_tabulated);
  ghl_error_codes_t error = ghl_initialize_tabulated_eos(
        tablepath,
        table_type,
        clean_sound_speed,
        enable_neural_net_c2p,
        rho_b_atm, rho_b_min, rho_b_max,
        Y_e_atm, Y_e_min, Y_e_max,
        T_atm, T_min, T_max, &eos);
  ghl_abort_if_error(error);
  eos.root_finding_precision=1e-10;

  if( test_key ) {
    test_Newman_history_bounds();
    check_tabulated_Noble_failure_guards(&params, &eos);
    check_tabulated_Noble_finalization_guards(&params, &eos);
    check_Newman_failures(&params, &eos);
    check_Noble_and_fixed_temperature_Palenzuela(&params, &eos);
    check_failed_wrappers_leave_routine_unset(&params, &eos);
    for(int nn_guess_enabled = 0; nn_guess_enabled <= 1; nn_guess_enabled++) {
      observed_nn_retries = 0;
      observed_nn_main_retry_successes = 0;
      observed_backup_successes = 0;
      eos.enable_neural_net_c2p = nn_guess_enabled;
      params.backup_routine[0] = ghl_con2prim_id_None;

      ghl_info("Running tabulated C2P tests with neural-network guesses %s\n",
               nn_guess_enabled ? "enabled" : "disabled");

      params.main_routine = ghl_con2prim_id_Palenzuela1D;         run_unit_test(&params, &eos);
      params.main_routine = ghl_con2prim_id_Newman1D_entropy;     run_unit_test(&params, &eos);
      // The routines below fail for high temperatures/magnetizations.
      // We use the standard Palenzuela routine as a backup.
      params.backup_routine[0] = ghl_con2prim_id_Palenzuela1D;
      params.main_routine = ghl_con2prim_id_Newman1D;             run_unit_test(&params, &eos);
      params.main_routine = ghl_con2prim_id_Palenzuela1D_entropy; run_unit_test(&params, &eos);
      params.main_routine = ghl_con2prim_id_Noble2D;              run_unit_test(&params, &eos);
      if(nn_guess_enabled && observed_nn_retries == 0) {
        ghl_error("NN-enabled tabulated suite never exercised an NN retry\n");
      }
      if(nn_guess_enabled && observed_nn_main_retry_successes == 0) {
        ghl_error(
              "NN-enabled tabulated suite never exercised a successful main retry\n");
      }
      if(observed_backup_successes == 0) {
        ghl_error("tabulated suite never exercised a successful backup\n");
      }
    }
    ghl_info("All tests succeeded\n");
  }
  else {
    eos.enable_neural_net_c2p = false;
    params.main_routine = ghl_con2prim_id_Palenzuela1D;         generate_test_data(&params, &eos);
    params.main_routine = ghl_con2prim_id_Newman1D_entropy;     generate_test_data(&params, &eos);
    // The routines below fail for high temperatures/magnetizations.
    // We use the standard Palenzuela routine as a backup.
    params.backup_routine[0] = ghl_con2prim_id_Palenzuela1D;
    params.main_routine = ghl_con2prim_id_Newman1D;             generate_test_data(&params, &eos);
    params.main_routine = ghl_con2prim_id_Palenzuela1D_entropy; generate_test_data(&params, &eos);
    params.main_routine = ghl_con2prim_id_Noble2D;              generate_test_data(&params, &eos);
  }

  ghl_tabulated_free_memory(&eos);

  return 0;
}
