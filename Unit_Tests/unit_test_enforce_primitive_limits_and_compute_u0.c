#include "ghl_unit_tests.h"

static double compute_speed_squared(
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims) {

  const double shifted_vU[3]
        = { prims->vU[0] + metric->betaU[0], prims->vU[1] + metric->betaU[1],
            prims->vU[2] + metric->betaU[2] };
  return ghl_compute_vec2_from_vec3D(metric->gammaDD, shifted_vU) * metric->lapseinv2;
}

static void check_limiter_success(
      const char *restrict context,
      const ghl_parameters *restrict params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const bool speed_limited,
      const bool expected_limited) {

  const double achieved_speed = compute_speed_squared(metric, prims);
  const double achieved_W = 1.0 / sqrt(1.0 - achieved_speed);
  const double alpha_u0 = prims->u0 / metric->lapseinv;
  const double normalization = alpha_u0 * alpha_u0 * (1.0 - achieved_speed);
  if(!isfinite(achieved_speed) || achieved_speed >= 1.0
     || 1.0 - achieved_speed < params->inv_sq_max_Lorentz_factor || !isfinite(achieved_W)
     || achieved_W > params->max_Lorentz_factor || !isfinite(prims->u0)
     || !isfinite(normalization) || relative_error(normalization, 1.0) > 1e-14
     || speed_limited != expected_limited) {
    ghl_error(
          "%s returned an invalid successful limiter result: "
          "speed %.17e, 1-speed %.17e, W %.17e, u0 %.17e, norm %.17e.\n",
          context, achieved_speed, 1.0 - achieved_speed, achieved_W, prims->u0,
          normalization);
  }
}

int main(int argc, char **argv) {

  FILE* infile = fopen_with_check("metric_Bfield_initial_data.bin","rb");

  int arraylength;
  int key = fread(&arraylength, sizeof(int), 1, infile);
  if(key != 1 || arraylength != 90003) {
    ghl_error(
          "An error has occured with reading the grid size. "
          "Please check that metric_Bfield_initial_data.bin"
          "is up-to-date with current test version.\n");
  }

  // This section sets up the initial parameters that would normally
  // be provided by the simulation.
  const ghl_con2prim_id_t None = ghl_con2prim_id_None;
  const ghl_con2prim_id_t backup_routine[3] = {None, None, None};
  const bool evolve_entropy = true;
  const bool evolve_temperature = false;
  const bool calc_prims_guess = true;
  const double Psi6threshold = 1e100;
  const double W_max = 10.0;
  const double Lorenz_damping_factor = 0.0;

  const int neos = 1;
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
        None, backup_routine, evolve_entropy, evolve_temperature, calc_prims_guess,
        Psi6threshold, W_max, Lorenz_damping_factor, &params);

  ghl_eos_parameters eos = { 0 };
  ghl_initialize_hybrid_eos_functions_and_params(
        rho_b_min, rho_b_min, rho_b_max,
        neos, rho_ppoly, Gamma_ppoly,
        k_ppoly0, Gamma_th, &eos);

  // Allocate memory for the metric data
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

  key  = fread(lapse, sizeof(double), arraylength, infile);
  key += fread(betax, sizeof(double), arraylength, infile);
  key += fread(betay, sizeof(double), arraylength, infile);
  key += fread(betaz, sizeof(double), arraylength, infile);

  key += fread(gxx, sizeof(double), arraylength, infile);
  key += fread(gxy, sizeof(double), arraylength, infile);
  key += fread(gxz, sizeof(double), arraylength, infile);
  key += fread(gyy, sizeof(double), arraylength, infile);
  key += fread(gyz, sizeof(double), arraylength, infile);
  key += fread(gzz, sizeof(double), arraylength, infile);

  key += fread(Bx, sizeof(double), arraylength, infile);
  key += fread(By, sizeof(double), arraylength, infile);
  key += fread(Bz, sizeof(double), arraylength, infile);

  fclose(infile);
  if(key != arraylength*13)
    ghl_error("An error has occured with reading in metric data. Please check that data\n"
                 "is up-to-date with current test version.\n");

  // Allocate memory for the initial primitive data
  double *rho_b = (double*) malloc(sizeof(double)*arraylength);
  double *press = (double*) malloc(sizeof(double)*arraylength);
  double *eps = (double*) malloc(sizeof(double)*arraylength);
  double *vx = (double*) malloc(sizeof(double)*arraylength);
  double *vy = (double*) malloc(sizeof(double)*arraylength);
  double *vz = (double*) malloc(sizeof(double)*arraylength);
  double *entropy = (double*) malloc(sizeof(double)*arraylength);

  infile = fopen_with_check("enforce_primitive_limits_and_compute_u0_input.bin","rb");
  key  = fread(rho_b, sizeof(double), arraylength, infile);
  key += fread(press, sizeof(double), arraylength, infile);
  key += fread(eps, sizeof(double), arraylength, infile);
  key += fread(vx, sizeof(double), arraylength, infile);
  key += fread(vy, sizeof(double), arraylength, infile);
  key += fread(vz, sizeof(double), arraylength, infile);
  key += fread(entropy, sizeof(double), arraylength, infile);

  fclose(infile);
  if(key != arraylength * 7) {
    ghl_error(
          "An error has occured with reading in initial data. Please check that data\n"
          "is up-to-date with current test version.\n");
  }

  // Allocate memory for the trusted primitive data
  double *rho_b_trusted = (double*) malloc(sizeof(double)*arraylength);
  double *press_trusted = (double*) malloc(sizeof(double)*arraylength);
  double *eps_trusted = (double*) malloc(sizeof(double)*arraylength);
  double *vx_trusted = (double*) malloc(sizeof(double)*arraylength);
  double *vy_trusted = (double*) malloc(sizeof(double)*arraylength);
  double *vz_trusted = (double*) malloc(sizeof(double)*arraylength);
  double *ent_trusted = (double*) malloc(sizeof(double)*arraylength);
  double *u0_trusted = (double*) malloc(sizeof(double)*arraylength);

  infile = fopen_with_check("enforce_primitive_limits_and_compute_u0_output.bin","rb");
  key  = fread(rho_b_trusted, sizeof(double), arraylength, infile);
  key += fread(press_trusted, sizeof(double), arraylength, infile);
  key += fread(eps_trusted, sizeof(double), arraylength, infile);
  key += fread(vx_trusted, sizeof(double), arraylength, infile);
  key += fread(vy_trusted, sizeof(double), arraylength, infile);
  key += fread(vz_trusted, sizeof(double), arraylength, infile);
  key += fread(ent_trusted, sizeof(double), arraylength, infile);
  key += fread(u0_trusted, sizeof(double), arraylength, infile);

  fclose(infile);
  if(key != arraylength*8)
    ghl_error("An error has occured with reading in trusted data. Please check that data\n"
                 "is up-to-date with current test version.\n");

  double *rho_b_pert = (double*) malloc(sizeof(double)*arraylength);
  double *press_pert = (double*) malloc(sizeof(double)*arraylength);
  double *eps_pert = (double*) malloc(sizeof(double)*arraylength);
  double *vx_pert = (double*) malloc(sizeof(double)*arraylength);
  double *vy_pert = (double*) malloc(sizeof(double)*arraylength);
  double *vz_pert = (double*) malloc(sizeof(double)*arraylength);
  double *ent_pert = (double*) malloc(sizeof(double)*arraylength);
  double *u0_pert = (double*) malloc(sizeof(double)*arraylength);

  infile = fopen_with_check("enforce_primitive_limits_and_compute_u0_output_pert.bin","rb");
  key  = fread(rho_b_pert, sizeof(double), arraylength, infile);
  key += fread(press_pert, sizeof(double), arraylength, infile);
  key += fread(eps_pert, sizeof(double), arraylength, infile);
  key += fread(vx_pert, sizeof(double), arraylength, infile);
  key += fread(vy_pert, sizeof(double), arraylength, infile);
  key += fread(vz_pert, sizeof(double), arraylength, infile);
  key += fread(ent_pert, sizeof(double), arraylength, infile);
  key += fread(u0_pert, sizeof(double), arraylength, infile);

  fclose(infile);
  if(key != arraylength*8)
    ghl_error("An error has occured with reading in perturbed data. Please check that data\n"
                 "is up-to-date with current test version.\n");

  const double poison = 0.0/0.0;

  for(int i=0;i<arraylength;i++) {

    // Define the various GRHayL structs for the unit tests
    ghl_metric_quantities metric_adm;
    ghl_primitive_quantities prims;

    // Read initial data accompanying trusted output
    ghl_initialize_metric(lapse[i],
                      betax[i], betay[i], betaz[i],
                      gxx[i], gxy[i], gxz[i],
                      gyy[i], gyz[i], gzz[i],
                      &metric_adm);

    ghl_ADM_aux_quantities metric_aux;
    ghl_compute_ADM_auxiliaries(&metric_adm, &metric_aux);

    ghl_initialize_primitives(
                      rho_b[i], press[i], eps[i],
                      vx[i], vy[i], vz[i],
                      Bx[i], By[i], Bz[i],
                      entropy[i], poison, poison,
                      &prims);

    //This applies limits on the primitives
    bool speed_limited = false;
    ghl_error_codes_t error = ghl_enforce_primitive_limits_and_compute_u0(&params, &eos, &metric_adm, &prims, &speed_limited);
    ghl_abort_if_error(error);

    ghl_primitive_quantities prims_trusted, prims_pert;
    ghl_initialize_primitives(
          rho_b_trusted[i], press_trusted[i], eps_trusted[i], vx_trusted[i],
          vy_trusted[i], vz_trusted[i], poison, poison, poison, ent_trusted[i], poison,
          poison, &prims_trusted);

    ghl_initialize_primitives(
          rho_b_pert[i], press_pert[i], eps_pert[i],
          vx_pert[i], vy_pert[i], vz_pert[i],
          poison, poison, poison,
          ent_pert[i], poison, poison,
          &prims_pert);

    ghl_pert_test_fail_primitives(params.evolve_entropy, &eos, &prims_trusted, &prims, &prims_pert);
    if( ghl_pert_test_fail(u0_trusted[i], prims.u0, u0_pert[i]) )
      ghl_error("Test has failed! The computed u0 does not fall within tolerance.\n"
                   "   u0_trusted  %.15e\n"
                   "   u0_computed %.15e\n"
                   "   u0_perturb  %.15e\n"
                   "   rel_diff %.15e %.15e\n", u0_trusted[i], prims.u0, u0_pert[i], relative_error(u0_trusted[i], prims.u0), relative_error(u0_trusted[i], u0_pert[i]));
  }


  // Here we hit a few cases that weren't covered by the previous data (which is
  // the output from the Noble2D test)

  // While we're at it, lets hit some of the warnings in the initialize!
  ghl_initialize_hybrid_eos_functions_and_params(
        rho_b_min, -1, -1,
        neos, rho_ppoly, Gamma_ppoly,
        k_ppoly0, Gamma_th, &eos);

  double rho_test = 1e-2;
  double P_cold = 0.0;
  ghl_hybrid_compute_P_cold(&eos, rho_test, &P_cold);

  ghl_metric_quantities metric_adm;
  ghl_initialize_metric(
        1.0, 0.0, 0.0, 0.0,
        1.0, 0.0, 0.0,
        1.0, 0.0, 1.0,
        &metric_adm);

  ghl_ADM_aux_quantities metric_aux;
  ghl_compute_ADM_auxiliaries(&metric_adm, &metric_aux);

  ghl_primitive_quantities prims;
  ghl_initialize_primitives(
        1e-2, 1e6*P_cold, 0.0,
        0.0, 0.0, 0.0,
        0.0, 0.0, 0.0,
        0.0, 0.0, 0.0,
        &prims);

  for(int invalid = 0; invalid < 3; ++invalid) {
    ghl_primitive_quantities bad = prims;
    if(invalid == 0) {
      bad.rho = 0.0;
    }
    if(invalid == 1) {
      bad.rho = NAN;
    }
    if(invalid == 2) {
      bad.press = NAN;
    }
    bool limited = false;
    if(!ghl_enforce_primitive_limits_and_compute_u0(
             &params, &eos, &metric_adm, &bad, &limited)) {
      ghl_error("Hybrid primitive limiter accepted invalid input %d\\n", invalid);
    }
  }
  params.psi6threshold = 0;
  bool speed_limited = false;
  ghl_error_codes_t error = ghl_enforce_primitive_limits_and_compute_u0(&params, &eos, &metric_adm, &prims, &speed_limited);
  ghl_abort_if_error(error);
  if( relative_error(1e5*P_cold, prims.press) > 1e-20 )
    ghl_error("Pressure reset failure: returned value %e vs expected %e\n",
                 prims.press, 1e5*P_cold);

  params.psi6threshold = Psi6threshold;

  prims.rho   = 12.0*eos.rho_atm;
  ghl_hybrid_compute_P_cold(&eos, prims.rho, &P_cold);
  prims.press = 1e3*P_cold;
  error = ghl_enforce_primitive_limits_and_compute_u0(&params, &eos, &metric_adm, &prims, &speed_limited);
  ghl_abort_if_error(error);
  if( relative_error(1e2*P_cold, prims.press) > 1e-20 )
    ghl_error("Pressure reset failure: returned value %e vs expected %e\n",
                 prims.press, 1e2*P_cold);

  const double press_min = 1e-20;
  const double press_max = 100;
  const double rho_max   = 100;
  ghl_eos_parameters simple_eos;
  ghl_initialize_simple_eos_functions_and_params(
      rho_b_min, rho_b_min, rho_max,
      press_min, press_min, press_max,
      Gamma_th, &simple_eos);
  prims.rho = 0;
  prims.press = 0;
  error = ghl_enforce_primitive_limits_and_compute_u0(&params, &simple_eos, &metric_adm, &prims, &speed_limited);
  ghl_abort_if_error(error);
  if(fabs(prims.rho - rho_b_min) > 1e-50 || fabs(prims.press - press_min) > 1e-50)
    ghl_error("Minimum test failed for simple eos: %e %e\n", prims.rho, prims.press);
  prims.rho = 1e10;
  prims.press = 1e10;
  error = ghl_enforce_primitive_limits_and_compute_u0(&params, &simple_eos, &metric_adm, &prims, &speed_limited);
  ghl_abort_if_error(error);
  if(fabs(prims.rho - rho_max) > 1e-50 || fabs(prims.press - press_max) > 1e-50)
    ghl_error("Maximum test failed for simple eos: %e %e\n", prims.rho, prims.press);

  ghl_parameters limiting_params = params;
  limiting_params.max_Lorentz_factor = 2.0;
  limiting_params.inv_sq_max_Lorentz_factor = 0.25;
  ghl_initialize_primitives(
        1.0, 1.0, 1.0, 10.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &prims);
  speed_limited = false;
  error = ghl_limit_v_and_compute_u0(
        &limiting_params, &metric_adm, &prims, &speed_limited);
  ghl_abort_if_error(error);
  check_limiter_success(
        "ordinary cap", &limiting_params, &metric_adm, &prims, speed_limited, true);

  ghl_initialize_primitives(
        1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &prims);
  speed_limited = false;
  error = ghl_limit_v_and_compute_u0(
        &limiting_params, &metric_adm, &prims, &speed_limited);
  ghl_abort_if_error(error);
  check_limiter_success(
        "ordinary no-limit", &limiting_params, &metric_adm, &prims, speed_limited,
        false);

  speed_limited = true;
  error = ghl_limit_v_and_compute_u0(
        &limiting_params, &metric_adm, &prims, &speed_limited);
  ghl_abort_if_error(error);
  if(!speed_limited) {
    ghl_error("speed-limit diagnostic did not preserve incoming true\n");
  }

  ghl_metric_quantities shifted_metric;
  ghl_initialize_metric(
        1.0, 0.60110565395107551, -0.2905985149354946, 0.39986207445943411, 1.0, 0.0,
        0.0, 1.0, 0.0, 1.0, &shifted_metric);
  ghl_initialize_primitives(
        1.0, 1.0, 1.0, -1.7648921792623411, -0.078576608759423738, -0.45413137379056634,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &prims);
  speed_limited = false;
  error = ghl_limit_v_and_compute_u0(&params, &shifted_metric, &prims, &speed_limited);
  ghl_abort_if_error(error);
  check_limiter_success(
        "default cap with shift", &params, &shifted_metric, &prims, speed_limited, true);

  ghl_parameters extreme_params = params;
  extreme_params.max_Lorentz_factor = 1e9;
  extreme_params.inv_sq_max_Lorentz_factor = 1.0 / (1e9 * 1e9);
  ghl_initialize_primitives(
        1.0, 1.0, 1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &prims);
  speed_limited = false;
  error = ghl_limit_v_and_compute_u0(
        &extreme_params, &metric_adm, &prims, &speed_limited);
  if(error != ghl_error_u0_singular || prims.vU[0] != 2.0 || prims.vU[1] != 0.0
     || prims.vU[2] != 0.0) {
    ghl_error("Unrepresentable W_max did not fail before velocity mutation.\n");
  }

  extreme_params.max_Lorentz_factor = 6.5e7;
  extreme_params.inv_sq_max_Lorentz_factor = 1.0 / (6.5e7 * 6.5e7);
  ghl_initialize_primitives(
        1.0, 1.0, 1.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &prims);
  speed_limited = false;
  error = ghl_limit_v_and_compute_u0(
        &extreme_params, &metric_adm, &prims, &speed_limited);
  if(error == ghl_success) {
    check_limiter_success(
          "below-threshold rounding", &extreme_params, &metric_adm, &prims,
          speed_limited, true);
  }
  else if(error != ghl_error_u0_singular) {
    ghl_error("Below-threshold rounding returned unexpected error %d.\n", error);
  }

  extreme_params.max_Lorentz_factor = 5e7;
  extreme_params.inv_sq_max_Lorentz_factor = 1.0 / (5e7 * 5e7);
  ghl_initialize_primitives(
        1.0, 1.0, 1.0, 1.000045000045, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &prims);
  speed_limited = false;
  error = ghl_limit_v_and_compute_u0(
        &extreme_params, &metric_adm, &prims, &speed_limited);
  if(error == ghl_success) {
    check_limiter_success(
          "finite over-cap rounding", &extreme_params, &metric_adm, &prims,
          speed_limited, true);
  }
  else if(error != ghl_error_u0_singular) {
    ghl_error("Finite over-cap rounding returned unexpected error %d.\n", error);
  }

  extreme_params.max_Lorentz_factor = 6.5e7;
  extreme_params.inv_sq_max_Lorentz_factor = 1.0 / (6.5e7 * 6.5e7);
  ghl_initialize_primitives(
        1.0, 1.0, 1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &prims);
  speed_limited = false;
  error = ghl_limit_v_and_compute_u0(
        &extreme_params, &metric_adm, &prims, &speed_limited);
  if(error == ghl_success) {
    check_limiter_success(
          "rounded-bound equality", &extreme_params, &metric_adm, &prims, speed_limited,
          true);
  }
  else if(error != ghl_error_u0_singular) {
    ghl_error("Rounded-bound equality returned unexpected error %d.\n", error);
  }

  extreme_params.max_Lorentz_factor = 1e9;
  extreme_params.inv_sq_max_Lorentz_factor = 1.0 / (1e9 * 1e9);
  ghl_initialize_primitives(
        1.0, 1.0, 1.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &prims);
  speed_limited = false;
  error = ghl_limit_v_and_compute_u0(
        &extreme_params, &metric_adm, &prims, &speed_limited);
  ghl_abort_if_error(error);
  check_limiter_success(
        "extreme cap without limiting", &extreme_params, &metric_adm, &prims,
        speed_limited, false);

  ghl_info("ghl_enforce_primitive_limits_and_compute_u0 function test has passed!\n");
  free(lapse);
  free(betax); free(betay); free(betaz);
  free(gxx); free(gxy); free(gxz);
  free(gyy); free(gyz); free(gzz);
  free(rho_b); free(press); free(eps);
  free(vx); free(vy); free(vz);
  free(Bx); free(By); free(Bz);
  free(u0_trusted); free(u0_pert);
  free(rho_b_trusted); free(press_trusted); free(eps_trusted);
  free(vx_trusted); free(vy_trusted); free(vz_trusted);
  free(rho_b_pert); free(press_pert); free(eps_pert);
  free(vx_pert); free(vy_pert); free(vz_pert);

  free(entropy); free(ent_trusted); free(ent_pert);
}
