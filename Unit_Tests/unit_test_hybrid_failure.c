#include "../GRHayL/Con2Prim/utils_Noble.h"
#include "../GRHayL/Con2Prim/roots.h"
#include "ghl_unit_tests.h"
#include <string.h>

static void
check_close(const char *restrict name, double expected, double actual, double tolerance);

static void test_Noble_pressure_validation(void) {
  volatile double press[] = { 1.0, 0.0, -1.0, INFINITY, -INFINITY, NAN };
  const bool expected[] = { true, false, false, false, false, false };

  for(size_t i = 0; i < sizeof(press) / sizeof(press[0]); i++) {
    if(ghl_Noble_pressure_is_valid(press[i]) != expected[i]) {
      ghl_error("Noble finalized-pressure validation failed case %zu\n", i);
    }
  }
}

static void test_Noble_finalizer_speed_limit(void) {
  const ghl_con2prim_id_t backups[3]
        = { ghl_con2prim_id_None, ghl_con2prim_id_None, ghl_con2prim_id_None };
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_Noble1D, backups, true, false, false, 1e100, 1.1, 0.0, &params);

  const double rho_ppoly[1] = { 0.0 };
  const double Gamma_ppoly[1] = { 2.0 };
  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        1e-8, 1e-8, 1e6, 1, rho_ppoly, Gamma_ppoly, 0.7, 2.0, &eos);

  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric, &metric_aux);

  ghl_conservative_quantities cons;
  ghl_initialize_conservatives(1.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, &cons);
  harm_aux_vars_struct harm_aux = { 0 };
  harm_aux.D = cons.rho;
  harm_aux.QtU[0] = 10.0;
  bool limited = false;

  ghl_primitive_quantities prims = { 0 };
  const double Z = 2.0;
  const double input_W = 2.0;
  const double input_vsq = 1.0 - 1.0 / (input_W * input_W);
  if(ghl_finalize_Noble(
           &params, &eos, &metric, &metric_aux, &cons, &harm_aux, Z, input_vsq, &prims,
           &limited)
           != ghl_success
     || !limited) {
    ghl_error("ordinary Noble finalizer did not trigger its speed limiter\n");
  }
  const double limited_W = metric.lapse * prims.u0;
  const double expected_rho = cons.rho / limited_W;
  const double expected_w = Z / (limited_W * limited_W);
  check_close("limited Noble rho", expected_rho, prims.rho, 1e-14);
  check_close(
        "limited Noble pressure", ghl_pressure_rho0_w(&eos, expected_rho, expected_w),
        prims.press, 1e-14);
  if(prims.press <= 0.0) {
    ghl_error("limited Noble closure test did not recover positive pressure\n");
  }
  const double recovered_Z
        = (prims.rho * (1.0 + prims.eps) + prims.press) * limited_W * limited_W;
  check_close("limited Noble Z closure", Z, recovered_Z, 1e-14);

  prims = (ghl_primitive_quantities){ 0 };
  prims.rho = cons.rho / input_W;
  if(ghl_finalize_Noble_entropy(
           &params, &eos, &metric, &metric_aux, &cons, &harm_aux, Z, input_W, &prims,
           &limited)
           != ghl_success
     || !limited) {
    ghl_error("entropy Noble finalizer did not trigger its speed limiter\n");
  }
  const double limited_entropy_W = metric.lapse * prims.u0;
  const double expected_entropy_rho = cons.rho / limited_entropy_W;
  const double expected_entropy_press = cons.entropy
                                        * pow(expected_entropy_rho, Gamma_ppoly[0] - 1.0)
                                        / limited_entropy_W;
  check_close("limited entropy Noble rho", expected_entropy_rho, prims.rho, 1e-14);
  check_close(
        "limited entropy Noble pressure", expected_entropy_press, prims.press, 1e-14);
}

static void check_close(
      const char *restrict name,
      const double expected,
      const double actual,
      const double tolerance) {

  const double scale = fmax(1.0, fabs(expected));
  if(!isfinite(actual) || fabs(actual - expected) > tolerance * scale) {
    ghl_error("%s mismatch: expected %.17e, got %.17e\n", name, expected, actual);
  }
}

static void test_utilde_speed_limit_monotonicity(void) {
  const ghl_con2prim_id_t backups[3]
        = { ghl_con2prim_id_None, ghl_con2prim_id_None, ghl_con2prim_id_None };
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_None, backups, false, false, false, 1e100, 2.0, 0.0, &params);
  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);

  const double W_cases[3] = { 1.9999998, 1.99999995, 2.0000001 };
  for(int i = 0; i < 3; ++i) {
    double utU[3] = { sqrt(W_cases[i] * W_cases[i] - 1.0), 0.0, 0.0 };
    const double input_ut = utU[0];
    ghl_primitive_quantities prims = { 0 };
    const bool limited = ghl_limit_utilde_and_compute_v(&params, &metric, utU, &prims);
    if((i < 2 && (limited || utU[0] != input_ut))
       || (i == 2 && (!limited || utU[0] >= input_ut)) || utU[0] > input_ut) {
      ghl_error("utilde limiter was not monotone in boundary case %d\n", i);
    }
    const double output_W = metric.lapse * prims.u0;
    if(i == 2 && fabs(output_W - params.max_Lorentz_factor) > 1e-14) {
      ghl_error("utilde limiter did not reach W_max\n");
    }
  }
}

// Evaluate the hybrid pressure directly from its thermodynamic definition,
// independently of the Noble residual and its analytic derivatives.
static double hybrid_pressure_at_Z_vsq(
      const ghl_eos_parameters *restrict eos,
      const double Z,
      const double vsq,
      const double D) {
  const double rho = D * sqrt(1.0 - vsq);
  int j = 0;
  while(j + 1 < eos->neos && rho >= eos->rho_ppoly[j]) {
    j++;
  }
  const double Pcold = eos->K_ppoly[j] * pow(rho, eos->Gamma_ppoly[j]);
  const double ecold
        = Pcold / (rho * (eos->Gamma_ppoly[j] - 1.0)) + eos->eps_integ_const[j];
  return (Pcold + (eos->Gamma_th - 1.0) * (Z * (1.0 - vsq) - rho * (1.0 + ecold)))
         / eos->Gamma_th;
}

static void test_Noble_hybrid_derivatives(void) {
  const double breaks[] = { 1.0 };
  const double gammas[] = { 2.0, 2.5 };
  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        0.1, 0.1, 3.0, 2, breaks, gammas, 0.7, 1.6, &eos);

  // Interior points in both pieces, both exterior regions, then one-sided
  // derivatives at the runtime density limits and the piece boundary.
  const double densities[] = { 0.4, 1.5, 0.05, 5.0, 0.1, 3.0, 1.0 };
  const double Z = 30.0, vsq = 0.36, delta = 1e-6;
  for(int i = 0; i < 7; ++i) {
    const double D = densities[i] / sqrt(1.0 - vsq);
    double pressure, dPdvsq, dPdZ;
    ghl_compute_func_auxiliaries(&eos, Z, vsq, D, &pressure, &dPdvsq, &dPdZ);
    // Allow double-precision roundoff between equivalent pressure formulas.
    check_close(
          "Noble pressure", hybrid_pressure_at_Z_vsq(&eos, Z, vsq, D), pressure, 1e-13);
    // The solver takes the interior derivative at clamps, and the upper
    // density piece at a transition; increasing vsq decreases density.
    const double lo = i == 5 ? vsq : vsq - delta;
    const double hi = (i == 4 || i == 6) ? vsq : vsq + delta;
    const double fd_v = (hybrid_pressure_at_Z_vsq(&eos, Z, hi, D)
                         - hybrid_pressure_at_Z_vsq(&eos, Z, lo, D))
                        / (hi - lo);
    const double fd_Z = (hybrid_pressure_at_Z_vsq(&eos, Z + delta, vsq, D)
                         - hybrid_pressure_at_Z_vsq(&eos, Z - delta, vsq, D))
                        / (2.0 * delta);
    // O(delta) one-sided truncation at boundaries sets the vsq tolerance;
    // pressure is linear in Z, leaving subtraction roundoff divided by delta.
    check_close("Noble dP/dvsq", fd_v, dPdvsq, 2e-6);
    check_close("Noble dP/dZ", fd_Z, dPdZ, 2e-8);
  }
}

static int newton_evaluations;

static void quadratic_residual(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict harm_aux,
      const double invalid,
      const double x[],
      double dx[],
      double *restrict f,
      double *restrict df) {
  (void)eos;
  (void)harm_aux;
  newton_evaluations++;
  const double residual = x[0] * x[0] - 2.0;
  dx[0] = invalid == 3.0 ? NAN : -residual / (2.0 * x[0]);
  *f = invalid == 1.0 ? NAN : 0.5 * residual * residual;
  *df = invalid == 2.0 ? NAN : -residual * residual;
}

static void test_Noble_newton_budgets(void) {
  ghl_eos_parameters eos = { 0 };
  harm_aux_vars_struct aux
        = { .n_iter = 100, .max_iterations = 12, .solver_tolerance = 1e-12 };
  int expected_iterations = 0;
  for(int attempt = 0; attempt < 2; ++attempt) {
    double x[] = { 8.0 };
    const int before = aux.n_iter;
    newton_evaluations = 0;
    ghl_abort_if_error(ghl_general_newton_raphson(
          &eos, &aux, 1, 0.0, x, ghl_validate_1D_entropy, quadratic_residual));
    // Match the Newton tolerance configured above for this analytic root.
    check_close("Newton analytic root", sqrt(2.0), x[0], 1e-12);
    // Pin the residual evaluations: one before the first step and one after each.
    const int iterations = aux.n_iter - before;
    if(iterations < 2 || iterations > aux.max_iterations
       || iterations + 1 != newton_evaluations
       || (attempt && iterations != expected_iterations)) {
      ghl_error("Newton invocations did not receive independent iteration budgets\n");
    }
    expected_iterations = iterations;
  }

  double x[] = { 8.0 };
  aux.max_iterations = 1;
  int before = aux.n_iter;
  if(ghl_general_newton_raphson(
           &eos, &aux, 1, 0.0, x, ghl_validate_1D_entropy, quadratic_residual)
           != ghl_error_c2p_max_iter
     || aux.n_iter != before + 1) {
    ghl_error("Newton exhaustion status/count mismatch\n");
  }
  aux.max_iterations = 12;
  x[0] = 8.0;
  before = aux.n_iter;
  ghl_abort_if_error(ghl_general_newton_raphson(
        &eos, &aux, 1, 0.0, x, ghl_validate_1D_entropy, quadratic_residual));
  if(aux.n_iter - before != expected_iterations) {
    ghl_error("Newton retry inherited the exhausted iteration counter\n");
  }

  for(int invalid = 1; invalid <= 4; ++invalid) {
    x[0] = invalid == 4 ? NAN : 8.0;
    newton_evaluations = 0;
    const ghl_error_codes_t error = ghl_general_newton_raphson(
          &eos, &aux, 1, invalid, x, ghl_validate_1D_entropy, quadratic_residual);
    if(error != ghl_error_c2p_singular || newton_evaluations > 2) {
      ghl_error("Newton did not promptly reject nonfinite case %d\n", invalid);
    }
  }

  // An outer residual must not consume the density left by exhausted inner
  // retries. With Gamma=2 this inner equation is linear and its root is 1/2.6.
  eos.neos = 1;
  eos.Gamma_ppoly[0] = eos.Gamma_th = 2.0;
  aux.D = 1.0;
  aux.W_times_S = 0.2;
  aux.Qtsq = 9.0 * (1.0 - SQR(1.0 / 2.6));
  aux.n_iter = 7;
  aux.max_iterations = 1;
  x[0] = 3.0;
  double dx[1] = { NAN }, f = NAN, df = NAN;
  ghl_func_Z(&eos, &aux, 0.8, x, dx, &f, &df);
  // func_Z allows 11 density attempts; each spends the one-iteration budget.
  if(aux.error != ghl_error_c2p_max_iter || aux.n_iter != 7 + 11) {
    ghl_error("Noble outer residual accepted exhausted density retries\n");
  }
  aux.max_iterations = 12;
  before = aux.n_iter;
  ghl_func_Z(&eos, &aux, 0.8, x, dx, &f, &df);
  if(aux.error != ghl_success || aux.n_iter != before + 2 || !isfinite(dx[0])
     || !isfinite(df)) {
    ghl_error("Nested density solve did not accumulate its iteration count\n");
  }
  // Allow roundoff in the linear density root and the outer squared residual.
  check_close("Noble nested analytic residual", 0.0, f, 1e-12);
}

static void test_Noble_density_status(void) {
  const ghl_con2prim_id_t backups[3]
        = { ghl_con2prim_id_None, ghl_con2prim_id_None, ghl_con2prim_id_None };
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_Noble2D, backups, false, false, false, 1e100, 10.0, 0.0,
        &params);
  const double breaks[] = { 0.0 }, gammas[] = { 2.0 };
  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        1e-12, 1e-12, 1e6, 1, breaks, gammas, 1.0, 2.0, &eos);
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric, &metric_aux);
  const ghl_primitive_quantities prims
        = { .rho = 1.0, .press = 1.0, .eps = 1.0, .u0 = 1.0 };
  ghl_conservative_quantities cons = { .rho = 1.0, .tau = 1.0 };
  harm_aux_vars_struct aux;
  double Z;
  ghl_abort_if_error(ghl_initialize_Noble(
        &params, &eos, &metric, &metric_aux, &cons, &prims, &aux, &Z));
  // Change only density: other conservatives, guesses, and metric stay valid.
  const double invalid_density[] = { 0.0, -1.0, NAN, INFINITY, -INFINITY };
  for(size_t i = 0; i < sizeof(invalid_density) / sizeof(invalid_density[0]); ++i) {
    cons.rho = invalid_density[i];
    if(ghl_initialize_Noble(&params, &eos, &metric, &metric_aux, &cons, &prims, &aux, &Z)
       != ghl_error_neg_rho) {
      ghl_error("Noble initialization did not report invalid density case %zu\n", i);
    }
    // The solver must return that status before starting the Newton iteration.
    ghl_primitive_quantities recovered = prims;
    ghl_con2prim_diagnostics diagnostics;
    ghl_initialize_diagnostics(&diagnostics);
    if(ghl_hybrid_Noble1D(
             &params, &eos, &metric, &metric_aux, &cons, &recovered, &diagnostics)
       != ghl_error_neg_rho) {
      ghl_error("Noble1D did not propagate invalid density case %zu\n", i);
    }
  }
}

static void test_Noble_singular_residuals(void) {
  const double breaks[] = { 0.0 }, gammas[] = { 2.0 };
  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        1e-12, 1e-12, 1e6, 1, breaks, gammas, 1.0, 2.0, &eos);
  const struct {
    const char *name;
    void (*func)(
          const ghl_eos_parameters *,
          harm_aux_vars_struct *,
          double,
          const double[],
          double[],
          double *,
          double *);
    double Qtsq, entropy;
  } cases[] = { { "nonfinite velocity", ghl_func_1D, NAN, 0.0 },
                { "1D light-speed Jacobian", ghl_func_1D, 1.0, 0.0 },
                { "2D light-speed Jacobian", ghl_func_2D, 1.0, 0.0 },
                { "density zero Jacobian", ghl_func_rho, 0.0, 0.5 },
                { "density nonfinite Jacobian", ghl_func_rho, 0.0, INFINITY },
                { "momentum zero Jacobian", ghl_func_rho2, 1.0, 0.0 },
                { "outer zero Jacobian", ghl_func_Z, 1.0, 0.0 },
                // The density solve succeeds, then the outer Jacobian is nonfinite.
                { "outer nonfinite Jacobian", ghl_func_Z, NAN, 0.0 } };
  for(size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
    harm_aux_vars_struct aux = { .D = 1.0,
                                 .Qtsq = cases[i].Qtsq,
                                 .W_times_S = cases[i].entropy,
                                 .max_iterations = 12,
                                 .solver_tolerance = 1e-12 };
    const double x[] = { 1.0, 1.0 };
    double dx[2], f, df;
    cases[i].func(&eos, &aux, 1.0, x, dx, &f, &df);
    if(aux.error != ghl_error_c2p_singular) {
      ghl_error("Noble did not reject %s\n", cases[i].name);
    }
  }
}

static void test_Noble_1D_validation(void) {
  const harm_aux_vars_struct aux = { .Qtsq = 4.0 };
  const double old[] = { 3.0 }, dx[] = { -2.0 };
  double x[] = { old[0] + dx[0] };
  ghl_validate_1D(&aux, dx, old, x);
  if(!isfinite(x[0]) || x[0] <= 2.0 || x[0] > old[0]
     || ghl_vsq_calc(&aux, x[0]) >= 1.0) {
    ghl_error("Noble backtracking did not retain a physical fractional step\n");
  }
  // Every point between 1 and 2 is invalid. Backtracking must fail instead
  // of extrapolating beyond the old iterate and reflecting a negative Z.
  const double invalid_old[] = { 1.0 }, invalid_dx[] = { 1.0 };
  x[0] = 2.0;
  ghl_validate_1D(&aux, invalid_dx, invalid_old, x);
  if(!isnan(x[0])) {
    ghl_error("Noble validator accepted a step with no physical trial\n");
  }
}

static void test_Noble_clamped_convergence(void) {
  const double breaks[] = { 1.0, 5.0 }, gammas[] = { 1.5, 2.0, 2.5 };
  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        1e-12, 1e-12, 1e6, 3, breaks, gammas, 0.7, 1.8, &eos);
  for(int test = 0; test < 3; ++test) {
    harm_aux_vars_struct aux
          = { .D = 1e-12, .max_iterations = 4, .solver_tolerance = 1e-8 };
    double x[] = { 1.0, 1.0 - 1e-15 };
    double step_Z = 0.0, step_v = test == 0 ? 1e-6 : 1e-2;
    if(test == 2) {
      x[0] = 1e-10;
      x[1] = 0.5;
      aux.D = 1e-10;
      step_Z = -2.0 * x[0];
      step_v = 0.0;
    }
    // With B=0, choose the momentum/energy residuals so the Newton step is
    // (step_Z, step_v). This exercises the actual hybrid Noble2D callback.
    double press, dPdvsq, dPdZ;
    ghl_compute_func_auxiliaries(&eos, x[0], x[1], aux.D, &press, &dPdvsq, &dPdZ);
    aux.Qtsq = x[1] * x[0] * x[0] + 2.0 * x[1] * x[0] * step_Z + x[0] * x[0] * step_v;
    aux.Qdotn = -x[0] + press + (-1.0 + dPdZ) * step_Z + dPdvsq * step_v;
    double dx[2], f, df;
    ghl_func_2D(&eos, &aux, 0.0, x, dx, &f, &df);
    if(aux.error != ghl_success || !isfinite(f)
       || (test == 1 ? f <= aux.solver_tolerance : f > aux.solver_tolerance)
       || (test == 0 && fabs(dx[1] / x[1]) <= aux.solver_tolerance)
       || (test == 2 && fabs(dx[0] / x[0]) <= 1.0)) {
      ghl_error(
            "Noble clamp case %d did not establish its intended residual/step\n", test);
    }
    // A stationary bounded velocity may converge with a small residual.
    // A large residual must still fail, as must a large Z step hidden by fabs.
    const ghl_error_codes_t expected = test == 0 ? ghl_success : ghl_error_c2p_max_iter;
    if(ghl_general_newton_raphson(&eos, &aux, 2, 0.0, x, ghl_validate_2D, ghl_func_2D)
       != expected) {
      ghl_error("Noble clamp acceptance/residual rejection failed case %d\n", test);
    }
  }
}

static void test_Noble_negative_velocity_roundoff(void) {
  const ghl_con2prim_id_t backups[]
        = { ghl_con2prim_id_None, ghl_con2prim_id_None, ghl_con2prim_id_None };
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_Noble1D, backups, false, false, false, 1e100, 10.0, 0.0,
        &params);
  const double breaks[] = { 0.0 }, gammas[] = { 2.0 };
  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        1e-12, 1e-12, 1e6, 1, breaks, gammas, 1.0, 2.0, &eos);
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric, &metric_aux);
  ghl_conservative_quantities cons = { .rho = 1.0, .tau = 1.0 };
  for(int test = 0; test < 3; ++test) {
    // The spatial norm is independent of rounding in g^00.
    metric_aux.g4UU[0][0] = test == 0 ? -nextafter(1.0, 0.0) : -1.0 + 1e-6;
    if(test == 2) {
      metric.gammaUU[0][0] = -1.;
      cons.SD[0] = 0.1;
    }
    ghl_primitive_quantities prims = { .rho = 1.0, .press = 1.0, .eps = 1.0, .u0 = 1.0 };
    ghl_con2prim_diagnostics diagnostics;
    ghl_initialize_diagnostics(&diagnostics);
    const ghl_error_codes_t expected = test == 2 ? ghl_error_neg_vsq : ghl_success;
    if(ghl_hybrid_Noble1D(
             &params, &eos, &metric, &metric_aux, &cons, &prims, &diagnostics)
       != expected) {
      ghl_error("Noble1D spatial projection failed case %d\n", test);
    }
    if(test != 2) {
      check_close("Noble1D roundoff rho", 1.0, prims.rho, 1e-14);
      check_close("Noble1D roundoff pressure", 1.0, prims.press, 1e-14);
    }
  }
}

enum newton_failure_case {
  newton_first_error,
  newton_second_error,
  newton_second_f,
  newton_second_df,
  newton_second_dx,
  newton_overflow,
  newton_invalid_trial
};

static void failing_newton_residual(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict aux,
      const double failure,
      const double x[],
      double dx[],
      double *restrict f,
      double *restrict df) {
  (void)eos;
  (void)x;
  ++newton_evaluations;
  if(failure == newton_first_error
     || (failure == newton_second_error && newton_evaluations == 2)) {
    aux->error = ghl_error_invalid_Z;
    return;
  }
  dx[0] = failure == newton_overflow ? DBL_MAX : 1.0;
  *f = *df = 0.0;
  if(newton_evaluations == 2) {
    if(failure == newton_second_f) {
      *f = NAN;
    }
    if(failure == newton_second_df) {
      *df = NAN;
    }
    if(failure == newton_second_dx) {
      dx[0] = NAN;
    }
  }
}

static void test_Noble_newton_failures(void) {
  const ghl_eos_parameters eos = { 0 };
  for(int failure = newton_first_error; failure <= newton_invalid_trial; ++failure) {
    harm_aux_vars_struct aux
          = { .Qtsq = 4.0, .max_iterations = 2, .solver_tolerance = 1e-12 };
    double x[] = { failure == newton_overflow ? DBL_MAX : 1.0 };
    newton_evaluations = 0;
    const ghl_error_codes_t expected = failure <= newton_second_error
                                             ? ghl_error_invalid_Z
                                             : ghl_error_c2p_singular;
    const ghl_error_codes_t error = ghl_general_newton_raphson(
          &eos, &aux, 1, failure, x,
          failure == newton_invalid_trial ? ghl_validate_1D : ghl_validate_1D_entropy,
          failing_newton_residual);
    if(error != expected) {
      ghl_error(
            "Newton failure case %d: expected %d, got %d\n", failure, expected, error);
    }
  }
  harm_aux_vars_struct aux = { .max_iterations = 2, .solver_tolerance = 1e-12 };
  double x[] = { 1.0 };
  newton_evaluations = 0;
  if(ghl_general_newton_raphson(
           &eos, &aux, 1, NAN, x, ghl_validate_1D_entropy, quadratic_residual)
           != ghl_error_c2p_singular
     || newton_evaluations != 0 || aux.n_iter != 0) {
    ghl_error("Newton evaluated a nonfinite independent variable\n");
  }
}

static int brent_evaluations, brent_nan_at;
static double brent_root;

static double linear_brent_residual(
      const double x,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_conservative_quantities *restrict cons,
      fparams_struct *restrict fparams,
      ghl_primitive_quantities *restrict prims) {
  (void)params;
  (void)eos;
  (void)cons;
  (void)fparams;
  (void)prims;
  ++brent_evaluations;
  return brent_evaluations == brent_nan_at ? NAN : x - brent_root;
}

static void test_Brent_failures(void) {
  const struct {
    const char *name;
    double a, b, root, tolerance;
    unsigned budget;
    int nan_at;
    ghl_error_codes_t error;
    bool early_return;
  } cases[] = {
    { "left endpoint", 1, 2, 1, 1e-12, 10, 0, ghl_success, true },
    { "right endpoint", 0, 1, 1, 1e-12, 10, 0, ghl_success, true },
    { "narrow bracket", 1 - 1e-13, 1 + 2e-13, 1, 1e-12, 10, 0, ghl_success, true },
    { "nonfinite bound", NAN, 1, 0, 1e-12, 10, 0, ghl_error_c2p_singular, true },
    { "nonfinite second bound", 0, NAN, 0, 1e-12, 10, 0, ghl_error_c2p_singular, true },
    { "zero tolerance", 0, 1, 0.5, 0, 10, 0, ghl_error_c2p_singular, true },
    { "nonfinite tolerance", 0, 1, 0.5, NAN, 10, 0, ghl_error_c2p_singular, true },
    { "unbracketed", 2, 3, 1, 1e-12, 10, 0, ghl_error_root_not_bracketed, true },
    { "no iterations", 0, 1, 0.5, 1e-12, 0, 0, ghl_error_c2p_max_iter, true },
    { "nonfinite first endpoint", 0, 1, 0.5, 1e-12, 10, 1, ghl_error_c2p_singular,
      true },
    { "nonfinite second endpoint", 0, 1, 0.5, 1e-12, 10, 2, ghl_error_c2p_singular,
      true },
    { "nonfinite interior", 0, 1, 0.5, 1e-12, 10, 3, ghl_error_c2p_singular, false },
    { "overflowed iterate", -DBL_MAX, DBL_MAX, 0, 1e-12, 10, 0, ghl_error_c2p_singular,
      false }
  };
  for(size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
    roots_params r;
    memset(&r, 0xa5, sizeof(r));
    r.tol = cases[i].tolerance;
    r.max_iters = cases[i].budget;
    brent_evaluations = 0;
    brent_nan_at = cases[i].nan_at;
    brent_root = cases[i].root;
    const ghl_error_codes_t error = ghl_brent(
          linear_brent_residual, NULL, NULL, NULL, NULL, NULL, cases[i].a, cases[i].b,
          &r);
    if(error != cases[i].error || r.n_iters > r.max_iters
       || (cases[i].early_return && r.n_iters != 0)) {
      ghl_error("Brent %s status/iteration diagnostic mismatch\n", cases[i].name);
    }
    if(error == ghl_success) {
      // Use the requested root tolerance and require the residual at that root.
      check_close(cases[i].name, cases[i].root, r.root, r.tol);
      check_close("Brent reported residual", r.root - cases[i].root, r.residual, 0.0);
    }
    else if(!isnan(r.root) || !isnan(r.residual)) {
      ghl_error("Brent %s left valid-looking failure outputs\n", cases[i].name);
    }
  }
}

static void test_Noble_EOS_domains(void) {
  const ghl_con2prim_id_t backups[]
        = { ghl_con2prim_id_Noble2D, ghl_con2prim_id_None, ghl_con2prim_id_None };
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_Noble1D_entropy, backups, true, false, false, 1e100, 10.0, 0.0,
        &params);
  params.con2prim_solver_tolerance = 1e-12;
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric, &metric_aux);

  const double breaks[] = { 1.0 };
  const double gammas[] = { 2.0, 2.5 };
  for(int regime = 0; regime < 3; ++regime) {
    ghl_eos_parameters eos = { 0 };
    ghl_initialize_hybrid_eos_functions_and_params(
          1e-8, 1e-8, 1e6, regime == 2 ? 2 : 1, breaks, gammas, 0.7,
          regime == 0 ? 2.0 : 1.6, &eos);
    for(int piece = 0; piece < (regime == 2 ? 2 : 1); ++piece) {
      const double rho = piece ? 1.5 : 0.5;
      double pcold, ecold;
      ghl_hybrid_compute_P_cold_and_eps_cold(&eos, rho, &pcold, &ecold);
      const double press = 1.3 * pcold;
      const double eps = ecold + (press - pcold) / ((eos.Gamma_th - 1.0) * rho);
      const double W = 1.0 / sqrt(1.0 - 0.2 * 0.2);
      const double Z = (rho * (1.0 + eps) + press) * W * W;
      ghl_primitive_quantities source;
      ghl_initialize_primitives(
            rho, press, eps, 0.2, 0, 0, 0, 0, 0,
            ghl_hybrid_compute_entropy_function(&eos, rho, press), 0.1, 0, &source);
      source.u0 = W;
      // Unmagnetized Minkowski conservative equations provide the oracle.
      ghl_conservative_quantities cons;
      ghl_initialize_conservatives(
            rho * W, Z - press - rho * W, 0.2 * Z, 0, 0, source.entropy * W, 0, &cons);
      const ghl_con2prim_id_t methods[]
            = { ghl_con2prim_id_Noble1D, ghl_con2prim_id_Noble2D,
                ghl_con2prim_id_Noble1D_entropy };
      for(int m = 0; m < 3; ++m) {
        ghl_primitive_quantities recovered = source;
        recovered.press *= 0.9;
        recovered.eps *= 0.9;
        ghl_con2prim_diagnostics diagnostics;
        ghl_initialize_diagnostics(&diagnostics);
        const ghl_error_codes_t error = ghl_con2prim_hybrid_select_method(
              methods[m], &params, &eos, &metric, &metric_aux, &cons, &recovered,
              &diagnostics);
        if(m == 2 && regime != 0) {
          if(error != ghl_error_invalid_eos_type
             || diagnostics.which_routine != ghl_con2prim_id_None) {
            ghl_error("Noble1D_entropy accepted unsupported EOS metadata\n");
          }
          recovered = source;
          ghl_initialize_diagnostics(&diagnostics);
          ghl_abort_if_error(ghl_con2prim_hybrid_multi_method(
                &params, &eos, &metric, &metric_aux, &cons, &recovered, &diagnostics));
          if(diagnostics.which_routine != backups[0] || !diagnostics.backup[0]) {
            ghl_error("Unsupported entropy EOS did not reach its energy backup\n");
          }
        }
        else {
          ghl_abort_if_error(error);
          if(diagnostics.which_routine != methods[m] || diagnostics.n_iter < 1) {
            ghl_error("Noble roundtrip diagnostics mismatch\n");
          }
        }
        // Allow propagation of the configured 1e-12 Newton step tolerance
        // through primitive recovery, including pressure/energy subtraction.
        check_close("Noble EOS rho", rho, recovered.rho, 2e-10);
        check_close("Noble EOS pressure", press, recovered.press, 2e-10);
        check_close("Noble EOS eps", eps, recovered.eps, 2e-10);
        check_close("Noble EOS velocity", 0.2, recovered.vU[0], 2e-10);
      }
    }
  }
}

static void test_Palenzuela_closures(void) {
  const ghl_con2prim_id_t backups[]
        = { ghl_con2prim_id_Palenzuela1D, ghl_con2prim_id_None, ghl_con2prim_id_None };
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_Font1D, backups, true, false, true, 1e100, 10.0, 0.0, &params);
  ghl_eos_parameters eos = { 0 };
  const double gamma = 5.0 / 3.0;
  ghl_abort_if_error(ghl_initialize_simple_eos_functions_and_params(
        1e-8, 0.0, 1e6, 0.0, 0.0, 1e6, gamma, &eos));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_ADM_aux_quantities aux;
  ghl_compute_ADM_auxiliaries(&metric, &aux);
  const double W = 1.0 / sqrt(1.0 - 0.9 * 0.9);
  const double Z = (1.0 + gamma * 0.1 / (gamma - 1.0)) * W * W;
  ghl_conservative_quantities cons = {
    .rho = W, .tau = Z - 0.1 - W, .SD = { 0.9 * Z, 0.0, 0.0 }, .entropy = 0.1 * W
  };
  ghl_primitive_quantities p = { 0 };
  ghl_con2prim_diagnostics d;
  ghl_initialize_diagnostics(&d);
  if(ghl_hybrid_Font1D(&params, &eos, &metric, &aux, &cons, &p, &d)
           != ghl_error_invalid_eos_type
     || d.which_routine != ghl_con2prim_id_None) {
    ghl_error("Font must reject Simple before attempting the cold inverse\n");
  }
  ghl_abort_if_error(
        ghl_con2prim_hybrid_multi_method(&params, &eos, &metric, &aux, &cons, &p, &d));
  if(!d.backup[0] || d.which_routine != ghl_con2prim_id_Palenzuela1D) {
    ghl_error("Simple fallback failed to select Palenzuela\n");
  }
  check_close("Simple pressure", 0.1, p.press, 1e-12);
  check_close("Simple velocity", 0.9, p.vU[0], 1e-12);
  cons.tau = NAN;
  ghl_initialize_diagnostics(&d);
  ghl_abort_if_error(
        ghl_hybrid_Palenzuela1D_entropy(&params, &eos, &metric, &aux, &cons, &p, &d));
  check_close("Simple entropy pressure", 0.1, p.press, 1e-12);
  check_close("Simple entropy velocity", 0.9, p.vU[0], 1e-12);

  const double breaks[] = { 0.0 }, gammas[] = { 2.0 };
  ghl_abort_if_error(ghl_initialize_hybrid_eos_functions_and_params(
        1e-8, 1e-8, 1e6, 1, breaks, gammas, 1.0, 2.0, &eos));
  // At rest, B^2 = 4 and tau = rho*eps + B^2/2 put the old lower bound at zero.
  cons = (ghl_conservative_quantities){ .rho = 1.0, .tau = 3.0 };
  p.BU[2] = 2.0;
  ghl_initialize_diagnostics(&d);
  ghl_abort_if_error(
        ghl_hybrid_Palenzuela1D_energy(&params, &eos, &metric, &aux, &cons, &p, &d));
  check_close("Magnetized rest pressure", 1.0, p.press, 1e-14);
  check_close("Magnetized rest W", 1.0, p.u0, 1e-14);
  eos.Gamma_th = 1.5;
  ghl_initialize_diagnostics(&d);
  if(ghl_hybrid_Palenzuela1D_entropy(&params, &eos, &metric, &aux, &cons, &p, &d)
           != ghl_error_invalid_eos_parameters
     || d.which_routine != ghl_con2prim_id_None) {
    ghl_error("Palenzuela accepted a mismatched entropy exponent\n");
  }
}

static void test_Font1D_roundtrips(void) {
  const ghl_con2prim_id_t None = ghl_con2prim_id_None;
  const ghl_con2prim_id_t backups[3] = { None, None, None };
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_Font1D, backups, true, false, false, 1e100, 20.0, 0.0, &params);

  const double rho_ppoly[1] = { 0.0 };
  const double Gamma_ppoly[1] = { 2.0 };
  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        1e-8, 1e-8, 1e6, 1, rho_ppoly, Gamma_ppoly, 0.7, 2.0, &eos);

  const double piecewise_rho_ppoly[2] = { 1.0, 0.0 };
  const double piecewise_Gamma_ppoly[2] = { 2.0, 2.5 };
  ghl_eos_parameters piecewise_eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        1e-8, 1e-8, 1e6, 2, piecewise_rho_ppoly, piecewise_Gamma_ppoly, 0.7, 2.0,
        &piecewise_eos);

  for(int test = 0; test < 5; ++test) {
    ghl_metric_quantities metric;
    if(test == 3) {
      ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
    }
    else {
      ghl_initialize_metric(
            0.91, 0.0, 0.0, 0.0, 1.25, 0.04, 0.02, 1.12, -0.03, 0.97, &metric);
    }
    ghl_ADM_aux_quantities metric_aux;
    ghl_compute_ADM_auxiliaries(&metric, &metric_aux);

    const ghl_eos_parameters *test_eos = test == 2 ? &piecewise_eos : &eos;
    const double rho = test == 0 ? 0.4 : (test == 4 ? 0.5 * eos.rho_min : 1.3);
    double press, eps;
    if(test == 4) {
      press = eos.K_ppoly[0] * pow(rho, eos.Gamma_ppoly[0]);
      eps = press / (rho * (eos.Gamma_ppoly[0] - 1.0));
    }
    else {
      ghl_hybrid_compute_P_cold_and_eps_cold(test_eos, rho, &press, &eps);
    }
    ghl_primitive_quantities source;
    ghl_initialize_primitives(
          rho, press, eps, test == 0 ? -metric.betaU[0] : 0.16,
          test == 0 ? -metric.betaU[1] : -0.09, test == 0 ? -metric.betaU[2] : 0.06,
          test == 0 ? 0.0 : 0.25, test == 0 ? 0.0 : -0.17, test == 0 ? 0.0 : 0.11, 0.0,
          0.1, 0.0, &source);
    bool limited = false;
    ghl_abort_if_error(ghl_limit_v_and_compute_u0(&params, &metric, &source, &limited));
    if(limited) {
      ghl_error("Font1D source state was unexpectedly speed limited\n");
    }

    ghl_conservative_quantities cons, cons_undens;
    ghl_compute_conservs(&metric, &metric_aux, &source, &cons);
    ghl_undensitize_conservatives(metric.sqrt_detgamma, &cons, &cons_undens);

    ghl_primitive_quantities recovered = source;
    recovered.rho *= 1.2;
    recovered.press *= 0.8;
    recovered.eps *= 0.8;
    recovered.vU[0] *= 0.5;
    recovered.vU[1] *= 0.5;
    recovered.vU[2] *= 0.5;
    limited = false;
    ghl_abort_if_error(
          ghl_limit_v_and_compute_u0(&params, &metric, &recovered, &limited));

    ghl_con2prim_diagnostics diagnostics;
    ghl_initialize_diagnostics(&diagnostics);
    const ghl_error_codes_t error = ghl_hybrid_Font1D(
          &params, test_eos, &metric, &metric_aux, &cons_undens, &recovered,
          &diagnostics);
    if(error != ghl_success || diagnostics.which_routine != ghl_con2prim_id_Font1D
       || diagnostics.speed_limited || (test == 0 && diagnostics.n_iter != 0)
       || (test != 0 && diagnostics.n_iter < 1)) {
      ghl_error("Font1D independent roundtrip failed for case %d\n", test);
    }

    const double tolerance = test == 4 ? params.con2prim_solver_tolerance : 1e-12;
    check_close("Font rho", source.rho, recovered.rho, tolerance);
    check_close("Font press", source.press, recovered.press, tolerance);
    check_close("Font eps", source.eps, recovered.eps, tolerance);
    for(int i = 0; i < 3; ++i) {
      check_close("Font velocity", source.vU[i], recovered.vU[i], tolerance);
      check_close("Font magnetic field", source.BU[i], recovered.BU[i], 0.0);
    }

    ghl_conservative_quantities recovered_cons, recovered_undens;
    ghl_compute_conservs(&metric, &metric_aux, &recovered, &recovered_cons);
    ghl_undensitize_conservatives(
          metric.sqrt_detgamma, &recovered_cons, &recovered_undens);
    check_close(
          "Font conservative rho", cons_undens.rho, recovered_undens.rho, tolerance);
    check_close(
          "Font conservative tau", cons_undens.tau, recovered_undens.tau, tolerance);
    for(int i = 0; i < 3; ++i) {
      check_close(
            "Font conservative momentum", cons_undens.SD[i], recovered_undens.SD[i],
            tolerance);
    }
  }

  // This finite, strongly magnetized state exhausts the first 300-iteration
  // attempt and converges after 319 iterations in the second attempt. The
  // diagnostic is the total over both attempts, not the final-attempt count.
  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric, &metric_aux);
  ghl_conservative_quantities cons = {
    .rho = 5.9555223760409987e-4,
    .SD = { 2.4062456840432316e5, 1.1216822303263594e1, -6.3928140990643856e-1 },
  };
  ghl_primitive_quantities prims = {
    .BU = { 2.0276492249373113e-5, 1.5166494025966969e-4, 4.5941056264157982e2 },
  };
  ghl_con2prim_diagnostics diagnostics;
  ghl_initialize_diagnostics(&diagnostics);
  const ghl_error_codes_t error = ghl_hybrid_Font1D(
        &params, &eos, &metric, &metric_aux, &cons, &prims, &diagnostics);
  if(error != ghl_success || diagnostics.which_routine != ghl_con2prim_id_Font1D
     || diagnostics.n_iter != 619) {
    ghl_error(
          "Font1D multi-attempt iteration total mismatch: error=%d, routine=%d, "
          "n_iter=%d\n",
          (int)error, (int)diagnostics.which_routine, diagnostics.n_iter);
  }
}

// The Font loop is internal and is otherwise declared only by its wrapper.
ghl_error_codes_t ghl_hybrid_Font1D_loop(
      const ghl_eos_parameters *,
      int,
      double,
      double,
      double,
      double,
      double,
      double,
      const ghl_conservative_quantities *,
      double,
      double *,
      int *);

static void Font_flat_conservatives(
      const ghl_primitive_quantities *prims,
      ghl_conservative_quantities *cons) {
  const double w = prims->rho * (1.0 + prims->eps) + prims->press;
  double Bsq = 0.0, Bdotv = 0.0, vsq = 0.0;
  for(int i = 0; i < 3; ++i) {
    Bsq += SQR(prims->BU[i]);
    Bdotv += prims->BU[i] * prims->vU[i];
    vsq += SQR(prims->vU[i]);
  }
  cons->rho = prims->rho * prims->u0;
  for(int i = 0; i < 3; ++i) {
    cons->SD[i] = (w * SQR(prims->u0) + Bsq) * prims->vU[i] - Bdotv * prims->BU[i];
  }
  cons->tau = w * SQR(prims->u0) - prims->press + 0.5 * (Bsq * (1.0 + vsq) - SQR(Bdotv))
              - cons->rho;
}

static void
Font_cycle_EOS(const ghl_eos_parameters *eos, double rho, double *press, double *eps) {
  (void)eos;
  // With D=4 and S^2=9, this enthalpy maps density 1 -> 2 -> 3 -> 1.
  const double target = rho < 1.5 ? 2.0 : (rho < 2.5 ? 3.0 : 1.0);
  *press = 0.0;
  *eps = 3.0 * target / (4.0 * sqrt(16.0 - target * target)) - 1.0;
}

static void Font_invalid_enthalpy_EOS(
      const ghl_eos_parameters *eos,
      double rho,
      double *press,
      double *eps) {
  (void)eos;
  (void)rho;
  *press = 0.0;
  *eps = -1.0;
}

static void Font_nonfinite_enthalpy_EOS(
      const ghl_eos_parameters *eos,
      double rho,
      double *press,
      double *eps) {
  (void)eos;
  (void)rho;
  // An overflowing cold pressure gives h = +inf, which would let the density
  // update ignore S^2 and move to D.
  *press = INFINITY;
  *eps = 0.0;
}

static void Font_invalid_final_enthalpy_EOS(
      const ghl_eos_parameters *eos,
      double rho,
      double *press,
      double *eps) {
  (void)eos;
  // D=2, S^2=3 gives a trial just below rho=1, within the inner tolerance.
  // Its EOS output must still be checked when the outer solve resumes.
  *press = 0.0;
  *eps = rho >= 1.0 ? -0.5 - DBL_EPSILON : NAN;
}

static void test_Font1D_convergence_and_failures(void) {
  const ghl_con2prim_id_t backups[]
        = { ghl_con2prim_id_None, ghl_con2prim_id_None, ghl_con2prim_id_None };
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_Font1D, backups, false, false, false, 1e100, 20.0, 0.0, &params);
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric, &metric_aux);
  const double breaks[] = { 1.0, 0.0 }, gammas[] = { 2.0, 2.5 };
  ghl_eos_parameters eos = { 0 };
  // Slow convergence, retry-root preservation, then both sides of the EOS density
  // interval.
  const ghl_primitive_quantities sources[]
        = { { .rho = 1.6471873100062842,
              .u0 = 6.2675255717245273,
              .vU = { 0.24576832236796384, -0.6298836196815748, 0.71929654888492256 },
              .BU
              = { -0.024417371126852359, -0.027718278148217226, 0.035661842008871583 } },
            { .rho = 1.7049974218507717,
              .u0 = 7.0113974561455041,
              .vU = { -0.017266040848673326, 0.26494954768124446, -0.9534997395194279 },
              .BU = { -1.4578674958074784, 0.54285016628447347, -4.2688293260974897 } },
            { .rho = 1e-30, .vU = { 0.99, 0.0, 0.0 } },
            { .rho = 1e8, .vU = { 0.9, 0.0, 0.0 } } };
  for(size_t test = 0; test < sizeof(sources) / sizeof(sources[0]); ++test) {
    ghl_initialize_hybrid_eos_functions_and_params(
          1e-8, 1e-8, 1e6, test == 3 ? 1 : 2, breaks, gammas, 0.7, 1.8, &eos);
    ghl_primitive_quantities source = sources[test];
    if(test >= 2) {
      source.u0 = 1.0 / sqrt(1.0 - SQR(source.vU[0]));
    }
    if(test >= 2) {
      source.press = 0.7 * SQR(source.rho);
      source.eps = 0.7 * source.rho;
    }
    else {
      ghl_hybrid_compute_P_cold_and_eps_cold(
            &eos, source.rho, &source.press, &source.eps);
    }
    ghl_conservative_quantities cons = { 0 }, recovered_cons = { 0 };
    Font_flat_conservatives(&source, &cons);
    ghl_primitive_quantities recovered = source;
    ghl_con2prim_diagnostics diagnostics;
    ghl_initialize_diagnostics(&diagnostics);
    ghl_abort_if_error(ghl_hybrid_Font1D(
          &params, &eos, &metric, &metric_aux, &cons, &recovered, &diagnostics));
    if(diagnostics.speed_limited
       || diagnostics.which_routine != ghl_con2prim_id_Font1D) {
      ghl_error("Font convergence case %zu returned inconsistent diagnostics\n", test);
    }
    Font_flat_conservatives(&recovered, &recovered_cons);
    // Slow contraction amplifies the inner 1e-15 step tolerance; require
    // 1e-10 relative density accuracy and tighter 1e-12 conservative closure.
    check_close("Font analytic cold rho ratio", 1.0, recovered.rho / source.rho, 1e-10);
    check_close("Font analytic cold D ratio", 1.0, recovered_cons.rho / cons.rho, 1e-12);
    double error_sq = 0.0, momentum_sq = 0.0;
    for(int i = 0; i < 3; ++i) {
      error_sq += SQR(recovered_cons.SD[i] - cons.SD[i]);
      momentum_sq += SQR(cons.SD[i]);
    }
    check_close(
          "Font analytic cold momentum error", 0.0, sqrt(error_sq / momentum_sq), 1e-12);
  }

  ghl_conservative_quantities cons = { .rho = 1.0, .SD = { 1.0, 0.0, 0.0 } };
  ghl_primitive_quantities prims = { 0 };
  ghl_con2prim_diagnostics diagnostics;
  const double invalid_density[] = { 0.0, -1.0, NAN, INFINITY };
  for(size_t i = 0; i < sizeof(invalid_density) / sizeof(invalid_density[0]); ++i) {
    cons.rho = invalid_density[i];
    ghl_initialize_diagnostics(&diagnostics);
    if(ghl_hybrid_Font1D(
             &params, &eos, &metric, &metric_aux, &cons, &prims, &diagnostics)
             != ghl_error_neg_rho
       || diagnostics.n_iter != 0 || diagnostics.which_routine != ghl_con2prim_id_None) {
      ghl_error("Font invalid-density diagnostics failed case %zu\n", i);
    }
    double rho_out;
    int n_iter = 0;
    if(ghl_hybrid_Font1D_loop(&eos, 3, 1e-15, 1, 1, 1, 0, 0, &cons, 1, &rho_out, &n_iter)
             != ghl_error_neg_rho
       || n_iter != 0 || rho_out != 1.0) {
      ghl_error("Font inner invalid-density guard failed case %zu\n", i);
    }
  }
  cons.rho = 1.0;
  cons.SD[0] = INFINITY;
  ghl_initialize_diagnostics(&diagnostics);
  if(ghl_hybrid_Font1D(&params, &eos, &metric, &metric_aux, &cons, &prims, &diagnostics)
     != ghl_error_c2p_singular) {
    ghl_error("Font accepted a nonfinite momentum norm\n");
  }
  // Finite inputs can overflow inside the iteration or its starting guess.
  const double extreme_density[] = { 1e-30, 1e-20 };
  for(size_t i = 0; i < sizeof(extreme_density) / sizeof(extreme_density[0]); ++i) {
    cons.rho = extreme_density[i];
    cons.SD[0] = 1e134;
    ghl_initialize_diagnostics(&diagnostics);
    if(ghl_hybrid_Font1D(
             &params, &eos, &metric, &metric_aux, &cons, &prims, &diagnostics)
             != ghl_error_c2p_singular
       || diagnostics.which_routine != ghl_con2prim_id_None) {
      ghl_error("Font accepted overflowing finite inputs in case %zu\n", i);
    }
  }

  cons = (ghl_conservative_quantities){ .rho = 1.0, .SD = { 1.0, 0.0, 0.0 } };
  const struct {
    double seed, W, Sf2, tolerance;
  } invalid_loop_inputs[] = { { 0.0, 1.0, 1.0, 1e-15 },  { NAN, 1.0, 1.0, 1e-15 },
                              { 1.0, NAN, 1.0, 1e-15 },  { 1.0, 1.0, NAN, 1e-15 },
                              { 1.0, 1.0, -1.0, 1e-15 }, { 1.0, 1.0, 1.0, 0.0 },
                              { 1.0, 1.0, 1.0, NAN } };
  double rho_out = NAN;
  int n_iter = 0;
  for(size_t i = 0; i < sizeof(invalid_loop_inputs) / sizeof(invalid_loop_inputs[0]);
      ++i) {
    if(ghl_hybrid_Font1D_loop(
             &eos, 3, invalid_loop_inputs[i].tolerance, invalid_loop_inputs[i].W,
             invalid_loop_inputs[i].Sf2, 1, 0, 0, &cons, invalid_loop_inputs[i].seed,
             &rho_out, &n_iter)
             != ghl_error_c2p_singular
       || n_iter != 0) {
      ghl_error("Font inner input guard failed case %zu\n", i);
    }
  }
  cons.rho = 1e-200;
  if(ghl_hybrid_Font1D_loop(&eos, 3, 1e-15, 1, 1, 1, 0, 0, &cons, 1, &rho_out, &n_iter)
     != ghl_error_c2p_singular) {
    ghl_error("Font accepted a density update that underflowed to zero\n");
  }

  void (*saved_EOS)(const ghl_eos_parameters *, double, double *, double *)
        = ghl_hybrid_compute_P_cold_and_eps_cold;
  cons = (ghl_conservative_quantities){ .rho = 4.0, .SD = { 3.0, 0.0, 0.0 } };
  eos.rho_min = 0.1;
  eos.rho_max = 16.0;
  rho_out = NAN;
  n_iter = 0;
  ghl_hybrid_compute_P_cold_and_eps_cold = Font_cycle_EOS;
  const ghl_error_codes_t cycle_error = ghl_hybrid_Font1D_loop(
        &eos, 300, 1e-15, 1, 9, 9, 0, 0, &cons, 1, &rho_out, &n_iter);
  ghl_hybrid_compute_P_cold_and_eps_cold = saved_EOS;
  if(cycle_error != ghl_error_c2p_max_iter || rho_out != 1.0) {
    ghl_error("Font cycle failure published an unfinished density retry seed\n");
  }
  ghl_hybrid_compute_P_cold_and_eps_cold = Font_invalid_enthalpy_EOS;
  const ghl_error_codes_t enthalpy_error = ghl_hybrid_Font1D_loop(
        &eos, 3, 1e-15, 1, 9, 9, 0, 0, &cons, 1, &rho_out, &n_iter);
  ghl_hybrid_compute_P_cold_and_eps_cold = saved_EOS;
  if(enthalpy_error != ghl_error_c2p_singular) {
    ghl_error("Font accepted zero enthalpy\n");
  }
  // The rejected update would otherwise publish rho = D = 4 as a retry seed.
  ghl_hybrid_compute_P_cold_and_eps_cold = Font_nonfinite_enthalpy_EOS;
  const ghl_error_codes_t nonfinite_enthalpy_error = ghl_hybrid_Font1D_loop(
        &eos, 3, 1e-15, 1, 9, 9, 0, 0, &cons, 1, &rho_out, &n_iter);
  ghl_hybrid_compute_P_cold_and_eps_cold = saved_EOS;
  if(nonfinite_enthalpy_error != ghl_error_c2p_singular || rho_out != 1.0) {
    ghl_error("Font accepted nonfinite enthalpy or published its density\n");
  }
  cons.rho = 2.0;
  ghl_hybrid_compute_P_cold_and_eps_cold = Font_invalid_final_enthalpy_EOS;
  const ghl_error_codes_t final_enthalpy_error = ghl_hybrid_Font1D_loop(
        &eos, 3, 1e-15, 1, 3, 3, 0, 0, &cons, 1, &rho_out, &n_iter);
  ghl_hybrid_compute_P_cold_and_eps_cold = saved_EOS;
  if(final_enthalpy_error != ghl_error_c2p_singular) {
    ghl_error("Font accepted nonfinite enthalpy after the inner solve\n");
  }
}

static void check_entropy2_roundtrip(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_primitive_quantities *restrict source,
      const ghl_conservative_quantities *restrict cons_undens) {

  ghl_primitive_quantities recovered = *source;
  recovered.rho *= 1.1;
  recovered.press *= 0.8;
  recovered.eps *= 0.9;
  for(int i = 0; i < 3; i++) {
    recovered.vU[i] *= 0.7;
  }
  bool speed_limited = false;
  ghl_error_codes_t error
        = ghl_limit_v_and_compute_u0(params, metric_adm, &recovered, &speed_limited);
  ghl_abort_if_error(error);
  const ghl_primitive_quantities initial_recovered = recovered;

  ghl_con2prim_diagnostics diagnostics;
  ghl_initialize_diagnostics(&diagnostics);
  error = ghl_con2prim_hybrid_select_method(
        ghl_con2prim_id_Noble1D_entropy2, params, eos, metric_adm, metric_aux,
        cons_undens, &recovered, &diagnostics);
  if(error != ghl_success) {
    ghl_error("Noble1D_entropy2 round trip failed with error %d\n", error);
  }
  if(diagnostics.which_routine != ghl_con2prim_id_Noble1D_entropy2
     || diagnostics.n_iter < 1 || diagnostics.speed_limited) {
    ghl_error("Noble1D_entropy2 returned inconsistent success diagnostics\n");
  }

  recovered = initial_recovered;
  ghl_initialize_diagnostics(&diagnostics);
  diagnostics.speed_limited = true;
  error = ghl_con2prim_hybrid_select_method(
        ghl_con2prim_id_Noble1D_entropy2, params, eos, metric_adm, metric_aux,
        cons_undens, &recovered, &diagnostics);
  if(error != ghl_success || diagnostics.speed_limited) {
    ghl_error("Noble1D_entropy2 did not replace an incoming speed-limit diagnostic\n");
  }

  check_close("rho", source->rho, recovered.rho, 1e-12);
  check_close("press", source->press, recovered.press, 1e-12);
  check_close("eps", source->eps, recovered.eps, 1e-12);
  check_close("entropy", source->entropy, recovered.entropy, 1e-12);
  for(int i = 0; i < 3; i++) {
    check_close("velocity", source->vU[i], recovered.vU[i], 1e-12);
    check_close("magnetic field", source->BU[i], recovered.BU[i], 0.0);
  }

  ghl_conservative_quantities recovered_cons;
  ghl_compute_conservs(metric_adm, metric_aux, &recovered, &recovered_cons);
  ghl_conservative_quantities recovered_cons_undens;
  ghl_undensitize_conservatives(
        metric_adm->sqrt_detgamma, &recovered_cons, &recovered_cons_undens);
  check_close("conservative rho", cons_undens->rho, recovered_cons_undens.rho, 1e-12);
  check_close("conservative tau", cons_undens->tau, recovered_cons_undens.tau, 1e-12);
  check_close(
        "conservative entropy", cons_undens->entropy, recovered_cons_undens.entropy,
        1e-12);
  for(int i = 0; i < 3; i++) {
    check_close(
          "conservative momentum", cons_undens->SD[i], recovered_cons_undens.SD[i],
          1e-12);
  }
}

static void test_Noble1D_entropy2(void) {
  const ghl_con2prim_id_t None = ghl_con2prim_id_None;
  const ghl_con2prim_id_t backups[3] = { None, None, None };
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_Noble1D_entropy2, backups, true, false, true, 1e100, 10.0, 0.0,
        &params);
  params.con2prim_solver_tolerance = 1e-12;

  // One-piece hybrid metadata equivalent to a constant-Gamma EOS is supported.
  const double rho_ppoly[1] = { 0.0 };
  const double Gamma_ppoly[1] = { 1.8 };
  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        1e-6, 1e-6, 1e6, 1, rho_ppoly, Gamma_ppoly, 0.4, 1.8, &eos);

  for(int test = 0; test < 3; test++) {
    ghl_metric_quantities metric_adm;
    if(test == 0) {
      ghl_initialize_metric(
            1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric_adm);
    }
    else {
      ghl_initialize_metric(
            0.93, 0.02, -0.01, 0.015, 1.2, 0.04, 0.02, 1.1, 0.03, 0.95, &metric_adm);
    }
    ghl_ADM_aux_quantities metric_aux;
    ghl_compute_ADM_auxiliaries(&metric_adm, &metric_aux);

    eos.rho_max = test == 2 ? 1.0 : 1e6;
    const double rho = test == 0 ? 0.8 : 3.0;
    double P_cold, eps_cold;
    // The recovery uses the actual density, including above the runtime cap.
    P_cold = eos.K_ppoly[0] * pow(rho, eos.Gamma_ppoly[0]);
    eps_cold = P_cold / rho / (eos.Gamma_ppoly[0] - 1.0);
    const double press = (test == 0 ? 1.0 : 1.8) * P_cold;
    const double eps = eps_cold + (press - P_cold) / ((eos.Gamma_th - 1.0) * rho);
    const double entropy = ghl_hybrid_compute_entropy_function(&eos, rho, press);
    const double vx = test == 0   ? sqrt(1.0 - 1.0 / SQR(2.2))
                      : test == 1 ? 0.18
                                  : -metric_adm.betaU[0];
    const double vy = test == 1 ? -0.11 : -metric_adm.betaU[1];
    const double vz = test == 1 ? 0.07 : -metric_adm.betaU[2];
    const double Bx = test == 0 ? 0.0 : 0.3;
    const double By = test == 0 ? 0.0 : -0.2;
    const double Bz = test == 0 ? 0.0 : 0.15;

    ghl_primitive_quantities source;
    ghl_initialize_primitives(
          rho, press, eps, vx, vy, vz, Bx, By, Bz, entropy, 0.1, 0.0, &source);
    bool speed_limited = false;
    ghl_error_codes_t error
          = ghl_limit_v_and_compute_u0(&params, &metric_adm, &source, &speed_limited);
    ghl_abort_if_error(error);
    if(speed_limited) {
      ghl_error("Noble1D_entropy2 source state was unexpectedly speed limited\n");
    }

    ghl_conservative_quantities cons;
    ghl_compute_conservs(&metric_adm, &metric_aux, &source, &cons);
    ghl_conservative_quantities cons_undens;
    ghl_undensitize_conservatives(metric_adm.sqrt_detgamma, &cons, &cons_undens);

    check_entropy2_roundtrip(
          &params, &eos, &metric_adm, &metric_aux, &source, &cons_undens);

    if(test == 0) {
      ghl_primitive_quantities recovered = source;
      ghl_parameters multi_params = params;
      multi_params.calc_prim_guess = false;
      ghl_con2prim_diagnostics diagnostics;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_con2prim_hybrid_multi_method(
            &multi_params, &eos, &metric_adm, &metric_aux, &cons_undens, &recovered,
            &diagnostics);
      if(error != ghl_success
         || diagnostics.which_routine != ghl_con2prim_id_Noble1D_entropy2
         || diagnostics.n_iter < 1) {
        ghl_error("Noble1D_entropy2 failed through the multi-method driver\n");
      }
      check_close("multi-method rho", source.rho, recovered.rho, 1e-12);
      check_close("multi-method pressure", source.press, recovered.press, 1e-12);

      ghl_eos_parameters bounded_eos = eos;
      bounded_eos.rho_max = 0.1;
      recovered = source;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_hybrid_Noble1D_entropy2(
            &params, &bounded_eos, &metric_adm, &metric_aux, &cons_undens, &recovered,
            &diagnostics);
      if(error != ghl_success || recovered.rho <= bounded_eos.rho_max) {
        ghl_error("Noble1D_entropy2 did not return its unclamped density root\n");
      }

      bounded_eos = eos;
      bounded_eos.rho_min = 0.9;
      recovered = source;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_hybrid_Noble1D_entropy2(
            &params, &bounded_eos, &metric_adm, &metric_aux, &cons_undens, &recovered,
            &diagnostics);
      if(error != ghl_success || recovered.rho >= bounded_eos.rho_min) {
        ghl_error("Noble1D_entropy2 did not return its below-bound density root\n");
      }

      bounded_eos.rho_min = eos.rho_min;
      bounded_eos.rho_max = 0.1;
      bool limited = false;
      error = ghl_enforce_primitive_limits_and_compute_u0(
            &params, &bounded_eos, &metric_adm, &recovered, &limited);
      if(error != ghl_success || recovered.rho != bounded_eos.rho_max) {
        ghl_error(
              "post-recovery limiter did not enforce the entropy2 density ceiling\n");
      }
    }

    if(test == 1) {
      ghl_parameters backup_params = params;
      backup_params.calc_prim_guess = false;
      backup_params.main_routine = ghl_con2prim_id_Noble1D_entropy2;
      backup_params.backup_routine[0] = ghl_con2prim_id_Noble1D;
      ghl_conservative_quantities negative_entropy = cons_undens;
      negative_entropy.entropy = -fabs(negative_entropy.entropy);

      ghl_primitive_quantities pristine_guess = source;
      pristine_guess.rho *= 1.05;
      pristine_guess.press *= 0.9;
      pristine_guess.eps *= 0.9;
      ghl_primitive_quantities failed_attempt = pristine_guess;
      ghl_con2prim_diagnostics diagnostics;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_hybrid_Noble1D_entropy2(
            &backup_params, &eos, &metric_adm, &metric_aux, &negative_entropy,
            &failed_attempt, &diagnostics);
      if(error != ghl_error_neg_pressure
         || (failed_attempt.rho == pristine_guess.rho
             && failed_attempt.press == pristine_guess.press
             && failed_attempt.vU[0] == pristine_guess.vU[0])) {
        ghl_error("entropy2 failure did not provide a mutating retry test\n");
      }

      ghl_primitive_quantities expected = pristine_guess;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_hybrid_Noble1D(
            &backup_params, &eos, &metric_adm, &metric_aux, &cons_undens, &expected,
            &diagnostics);
      if(error != ghl_success) {
        ghl_error("Noble1D reference backup failed with error %d\n", error);
      }
      const int expected_n_iter = diagnostics.n_iter;

      ghl_primitive_quantities recovered = pristine_guess;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_con2prim_hybrid_multi_method(
            &backup_params, &eos, &metric_adm, &metric_aux, &negative_entropy,
            &recovered, &diagnostics);
      if(error != ghl_success || !diagnostics.backup[0] || diagnostics.backup[1]
         || diagnostics.backup[2] || diagnostics.which_routine != ghl_con2prim_id_Noble1D
         || diagnostics.n_iter != expected_n_iter) {
        ghl_error("hybrid backup restoration routing failed\n");
      }
      check_close("backup rho", expected.rho, recovered.rho, 2e-12);
      check_close("backup press", expected.press, recovered.press, 2e-12);
      check_close("backup eps", expected.eps, recovered.eps, 2e-12);
      for(int i = 0; i < 3; ++i) {
        check_close("backup velocity", expected.vU[i], recovered.vU[i], 2e-12);
        check_close("backup magnetic field", expected.BU[i], recovered.BU[i], 0.0);
      }

      ghl_primitive_quantities bad_guess = source;
      bad_guess.u0 = NAN;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_con2prim_hybrid_select_method(
            ghl_con2prim_id_Noble1D_entropy2, &params, &eos, &metric_adm, &metric_aux,
            &cons_undens, &bad_guess, &diagnostics);
      if(error != ghl_error_invalid_utsq) {
        ghl_error("Noble1D_entropy2 did not propagate its initialization error\n");
      }

      ghl_conservative_quantities zero_density = cons_undens;
      zero_density.rho = 0.0;
      bad_guess = source;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_con2prim_hybrid_select_method(
            ghl_con2prim_id_Noble1D_entropy2, &params, &eos, &metric_adm, &metric_aux,
            &zero_density, &bad_guess, &diagnostics);
      if(error != ghl_error_neg_rho) {
        ghl_error("Noble1D_entropy2 did not reject nonpositive density\n");
      }

      ghl_parameters iteration_params = params;
      iteration_params.con2prim_max_iterations = 1;
      iteration_params.con2prim_solver_tolerance = 1e-30;
      bad_guess = source;
      bad_guess.vU[0] *= 0.5;
      speed_limited = false;
      error = ghl_limit_v_and_compute_u0(
            &iteration_params, &metric_adm, &bad_guess, &speed_limited);
      ghl_abort_if_error(error);
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_con2prim_hybrid_select_method(
            ghl_con2prim_id_Noble1D_entropy2, &iteration_params, &eos, &metric_adm,
            &metric_aux, &cons_undens, &bad_guess, &diagnostics);
      if(error != ghl_error_c2p_max_iter) {
        ghl_error("Noble1D_entropy2 did not propagate its iteration failure\n");
      }

      ghl_conservative_quantities singular_entropy = cons_undens;
      singular_entropy.entropy = NAN;
      bad_guess = source;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_con2prim_hybrid_select_method(
            ghl_con2prim_id_Noble1D_entropy2, &params, &eos, &metric_adm, &metric_aux,
            &singular_entropy, &bad_guess, &diagnostics);
      if(error != ghl_error_c2p_singular) {
        ghl_error("Noble1D_entropy2 did not propagate its singular solve failure\n");
      }

      bad_guess = source;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_con2prim_hybrid_select_method(
            ghl_con2prim_id_Noble1D_entropy2, &params, &eos, &metric_adm, &metric_aux,
            &negative_entropy, &bad_guess, &diagnostics);
      if(error != ghl_error_neg_pressure) {
        ghl_error("Noble1D_entropy2 did not reject negative recovered pressure\n");
      }

      bad_guess = source;
      ghl_initialize_diagnostics(&diagnostics);
      error = ghl_hybrid_Noble1D_entropy(
            &params, &eos, &metric_adm, &metric_aux, &negative_entropy, &bad_guess,
            &diagnostics);
      if(error != ghl_error_neg_pressure) {
        ghl_error("legacy Noble1D_entropy did not reject negative recovered pressure\n");
      }
    }
  }

  ghl_eos_parameters simple_eos = { 0 };
  ghl_initialize_simple_eos_functions_and_params(
        1e-6, 1e-6, 1e6, 1e-8, 1e-10, 1e6, 1.7, &simple_eos);
  ghl_metric_quantities simple_metric;
  ghl_initialize_metric(
        1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &simple_metric);
  ghl_ADM_aux_quantities simple_aux;
  ghl_compute_ADM_auxiliaries(&simple_metric, &simple_aux);
  ghl_primitive_quantities simple_source;
  const double simple_rho = 0.7;
  const double simple_press = 0.2;
  ghl_initialize_primitives(
        simple_rho, simple_press,
        simple_press / (simple_rho * (simple_eos.Gamma_th - 1.0)), 0.12, -0.04, 0.08,
        0.15, 0.07, -0.11,
        ghl_hybrid_compute_entropy_function(&simple_eos, simple_rho, simple_press), 0.1,
        0.0, &simple_source);
  bool simple_speed_limited = false;
  ghl_error_codes_t simple_error = ghl_limit_v_and_compute_u0(
        &params, &simple_metric, &simple_source, &simple_speed_limited);
  ghl_abort_if_error(simple_error);
  if(simple_speed_limited) {
    ghl_error("Noble1D_entropy2 simple-EOS source was speed limited\n");
  }
  ghl_conservative_quantities simple_cons, simple_cons_undens;
  ghl_compute_conservs(&simple_metric, &simple_aux, &simple_source, &simple_cons);
  ghl_undensitize_conservatives(
        simple_metric.sqrt_detgamma, &simple_cons, &simple_cons_undens);

  check_entropy2_roundtrip(
        &params, &simple_eos, &simple_metric, &simple_aux, &simple_source,
        &simple_cons_undens);

  ghl_parameters simple_failure_params = params;
  simple_failure_params.con2prim_max_iterations = 0;
  ghl_primitive_quantities simple_failed = simple_source;
  simple_failed.u0 = 1.0;
  ghl_con2prim_diagnostics simple_diagnostics;
  ghl_initialize_diagnostics(&simple_diagnostics);
  simple_error = ghl_hybrid_Noble1D_entropy2(
        &simple_failure_params, &simple_eos, &simple_metric, &simple_aux,
        &simple_cons_undens, &simple_failed, &simple_diagnostics);
  if(simple_error != ghl_error_c2p_max_iter) {
    ghl_error("Noble1D_entropy2 did not preserve a single-piece iteration failure\n");
  }

  const double high_W = 4.0;
  ghl_primitive_quantities high_W_source;
  ghl_initialize_primitives(
        simple_rho, simple_press,
        simple_press / (simple_rho * (simple_eos.Gamma_th - 1.0)),
        sqrt(1.0 - 1.0 / SQR(high_W)), 0.0, 0.0, 0.0, 0.0, 0.0,
        ghl_hybrid_compute_entropy_function(&simple_eos, simple_rho, simple_press), 0.1,
        0.0, &high_W_source);
  simple_speed_limited = false;
  simple_error = ghl_limit_v_and_compute_u0(
        &params, &simple_metric, &high_W_source, &simple_speed_limited);
  ghl_abort_if_error(simple_error);
  ghl_conservative_quantities high_W_cons, high_W_cons_undens;
  ghl_compute_conservs(&simple_metric, &simple_aux, &high_W_source, &high_W_cons);
  ghl_undensitize_conservatives(
        simple_metric.sqrt_detgamma, &high_W_cons, &high_W_cons_undens);
  ghl_con2prim_diagnostics high_W_diagnostics;
  ghl_initialize_diagnostics(&high_W_diagnostics);
  simple_error = ghl_hybrid_Noble1D_entropy2(
        &params, &simple_eos, &simple_metric, &simple_aux, &high_W_cons_undens,
        &high_W_source, &high_W_diagnostics);
  if(simple_error != ghl_success) {
    ghl_error("Noble1D_entropy2 rejected an exact W=4 guess\n");
  }
  check_close("exact W=4 rho", simple_rho, high_W_source.rho, 1e-12);
  check_close("exact W=4 press", simple_press, high_W_source.press, 1e-12);
  check_close("exact W=4 Lorentz factor", high_W, high_W_source.u0, 1e-12);

  ghl_initialize_diagnostics(&high_W_diagnostics);
  simple_error = ghl_hybrid_Noble1D_entropy(
        &params, &simple_eos, &simple_metric, &simple_aux, &high_W_cons_undens,
        &high_W_source, &high_W_diagnostics);
  if(simple_error != ghl_error_invalid_utsq) {
    ghl_error("legacy Noble1D_entropy accepted a guess above its Lorentz limit\n");
  }

  // This malformed state has a positive-entropy momentum-equation root at
  // rho=2D, but its unequal cold and thermal Gammas are outside this solver's domain.
  const double invalid_rho_ppoly[1] = { 0.0 };
  const double invalid_Gamma_ppoly[1] = { 2.0 };
  ghl_eos_parameters invalid_eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        1e-6, 1e-6, 1e6, 1, invalid_rho_ppoly, invalid_Gamma_ppoly, 1.0, 1.5,
        &invalid_eos);
  ghl_primitive_quantities invalid_guess;
  ghl_initialize_primitives(
        1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 1.0 / 12.0, 0.1, 0.0,
        &invalid_guess);
  bool invalid_speed_limited = false;
  ghl_error_codes_t invalid_error = ghl_limit_v_and_compute_u0(
        &params, &simple_metric, &invalid_guess, &invalid_speed_limited);
  ghl_abort_if_error(invalid_error);
  ghl_conservative_quantities invalid_cons;
  ghl_initialize_conservatives(1.0, 0.0, 1.0, 0.0, 0.0, 1.0 / 12.0, 0.0, &invalid_cons);
  ghl_parameters invalid_params = params;
  invalid_params.con2prim_max_iterations = 100;
  ghl_con2prim_diagnostics invalid_diagnostics;
  ghl_initialize_diagnostics(&invalid_diagnostics);
  invalid_error = ghl_con2prim_hybrid_select_method(
        ghl_con2prim_id_Noble1D_entropy2, &invalid_params, &invalid_eos, &simple_metric,
        &simple_aux, &invalid_cons, &invalid_guess, &invalid_diagnostics);
  if(invalid_error != ghl_error_invalid_eos_type) {
    ghl_error("Noble1D_entropy2 did not reject incompatible EOS metadata\n");
  }
}

int main(int argc, char **argv) {

  const int arraylength = 2;

  ghl_error_codes_t *expected_errors = (ghl_error_codes_t*) malloc(sizeof(ghl_error_codes_t)*arraylength);
  expected_errors[0] = ghl_error_c2p_max_iter;
  expected_errors[1] = ghl_error_neg_rho;

  const double poison = 0.0/0.0;

  // This section sets up the initial parameters that would normally
  // be provided by the simulation.
  const ghl_con2prim_id_t Noble2D = ghl_con2prim_id_Noble2D;
  const ghl_con2prim_id_t backup_routine[3] = {Noble2D, Noble2D, Noble2D};
  const bool evolve_entropy = false;
  const bool evolve_temperature = false;
  const bool calc_prims_guess = true;
  const double Psi6threshold = 1e100;

  const int neos = 1;
  const double W_max = 10.0;
  const double rho_b_min = 1e-12;
  const double rho_b_max = 1e300;
  const double Gamma_th = 2.0;
  const double rho_ppoly[1] = {0.0};
  const double Gamma_ppoly[1] = {2.0};
  const double k_ppoly0 = 1.0;

  // Here, we initialize the structs that are (usually) static during
  // a simulation.
  ghl_parameters params;
  ghl_initialize_params(
        ghl_con2prim_id_Palenzuela1D, backup_routine, evolve_entropy, evolve_temperature,
        calc_prims_guess, Psi6threshold, W_max, 0.0, &params);

  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        rho_b_min, rho_b_min, rho_b_max,
        neos, rho_ppoly, Gamma_ppoly,
        k_ppoly0, Gamma_th, &eos);

  double *lapse = (double*) malloc(sizeof(double)*arraylength);
  double *betax = (double*) malloc(sizeof(double)*arraylength);
  double *betay = (double*) malloc(sizeof(double)*arraylength);
  double *betaz = (double*) malloc(sizeof(double)*arraylength);

  double *gxx = (double*) malloc(sizeof(double)*arraylength);
  double *gxy = (double*) malloc(sizeof(double)*arraylength);
  double *gxz = (double*) malloc(sizeof(double)*arraylength);
  double *gyy = (double*) malloc(sizeof(double)*arraylength);
  double *gyz = (double*) malloc(sizeof(double)*arraylength);
  double *gzz = (double*) malloc(sizeof(double)*arraylength);

  double *Bx = (double*) malloc(sizeof(double)*arraylength);
  double *By = (double*) malloc(sizeof(double)*arraylength);
  double *Bz = (double*) malloc(sizeof(double)*arraylength);

  double *rho_star = (double*) malloc(sizeof(double)*arraylength);
  double *tau = (double*) malloc(sizeof(double)*arraylength);
  double *S_x = (double*) malloc(sizeof(double)*arraylength);
  double *S_y = (double*) malloc(sizeof(double)*arraylength);
  double *S_z = (double*) malloc(sizeof(double)*arraylength);

  /*
     Hybrid_Noble2D failures
     1) rho=1e15: triggers failure to converge
     2) rho=0: invalid conserved density rejected before Newton-Raphson
  */

  for(int i=0; i<arraylength; i++) {
    lapse[i] = 1.0;
    betax[i] = 0.0;
    betay[i] = 0.0;
    betaz[i] = 0.0;
    gxx[i] = 1.0;
    gxy[i] = 0.0;
    gxz[i] = 0.0;
    gyy[i] = 1.0;
    gyz[i] = 0.0;
    gzz[i] = 1.0;
    Bx[i] = By[i] = Bz[i] = 0.0;
    rho_star[i] = 1e-2;
    tau[i]   = 1e-2;
    S_x[i] = S_y[i] = S_z[i] = 1000.0*tau[i]*(tau[i] + 2.0e-2);
  }
  rho_star[0] = 1e15;
  rho_star[1] = 0.0;

  for(int i=0; i<arraylength; i++) {
    ghl_con2prim_diagnostics diagnostics;
    ghl_initialize_diagnostics(&diagnostics);
    ghl_metric_quantities metric_adm;
    ghl_primitive_quantities prims;
    ghl_conservative_quantities cons, cons_undens;

    ghl_initialize_metric(lapse[i],
                      betax[i], betay[i], betaz[i],
                      gxx[i], gxy[i], gxz[i],
                      gyy[i], gyz[i], gzz[i],
                      &metric_adm);

    ghl_ADM_aux_quantities metric_aux;
    ghl_compute_ADM_auxiliaries(&metric_adm, &metric_aux);

    ghl_initialize_primitives(
                        poison, poison, poison,
                        poison, poison, poison,
                        Bx[i], By[i], Bz[i],
                        poison, poison, poison, &prims);

    ghl_initialize_conservatives(rho_star[i], tau[i],
             S_x[i], S_y[i], S_z[i],
             poison, poison, &cons);

    if(i == 1) {
      // Isolate the zero-density failure from the poisoned initial-guess case.
      prims = (ghl_primitive_quantities){
        .rho = 1.0, .press = 1.0, .eps = 1.0, .u0 = 1.0
      };
      cons.entropy = cons.Y_e = 0.0;
    }

    ghl_undensitize_conservatives(metric_adm.sqrt_detgamma, &cons, &cons_undens);
    int check = ghl_con2prim_hybrid_multi_method(&params, &eos, &metric_adm, &metric_aux, &cons_undens, &prims, &diagnostics);
    if(check != expected_errors[i]
       || diagnostics.which_routine != ghl_con2prim_id_None) {
      ghl_error(
            "hybrid all-method failure contract failed: expected error %d/routine %d, "
            "got error %d/routine %d",
            expected_errors[i], ghl_con2prim_id_None, check, diagnostics.which_routine);
    }

    if(i == 1) {
      ghl_initialize_diagnostics(&diagnostics);
      check = ghl_hybrid_Palenzuela1D_entropy(
            &params, &eos, &metric_adm, &metric_aux, &cons_undens, &prims, &diagnostics);
      if(check == ghl_success || diagnostics.which_routine != ghl_con2prim_id_None) {
        ghl_error(
              "hybrid Palenzuela1D entropy failure set routine %d (error=%d)",
              diagnostics.which_routine, check);
      }
    }
  }
  test_Palenzuela_closures();
  test_Font1D_roundtrips();
  test_Font1D_convergence_and_failures();
  test_Noble_pressure_validation();
  test_Noble_finalizer_speed_limit();
  test_utilde_speed_limit_monotonicity();
  test_Noble1D_entropy2();
  test_Noble_hybrid_derivatives();
  test_Noble_newton_budgets();
  test_Noble_density_status();
  test_Noble_singular_residuals();
  test_Noble_1D_validation();
  test_Noble_clamped_convergence();
  test_Noble_negative_velocity_roundoff();
  test_Noble_newton_failures();
  test_Brent_failures();
  test_Noble_EOS_domains();

  free(expected_errors);
  free(lapse);
  free(betax);
  free(betay);
  free(betaz);
  free(gxx);
  free(gxy);
  free(gxz);
  free(gyy);
  free(gyz);
  free(gzz);
  free(Bx);
  free(By);
  free(Bz);
  free(rho_star);
  free(tau);
  free(S_x);
  free(S_y);
  free(S_z);
  return 0;
}
