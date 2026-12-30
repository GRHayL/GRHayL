#include "m1_error_checks.h"
#include "m1_neutrino_helpers.h"
#include <float.h>
#include <string.h>

void check_shared_null_and_state_contracts(void) {
  ghl_m1_parameters params;
  if(ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params)
     != ghl_success) {
    fail_test("shared-contract parameter initialization failed");
  }

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims = { 0 };
  prims.u0 = 1.0;
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.1, 0.0, 0.0 } };
  ghl_m1_closure closure = { 0 };
  if(ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure)
     != ghl_success) {
    fail_test("shared-contract reference closure failed");
  }

  ghl_m1_comoving comoving = { 0 };
  ghl_m1_sources sources = { 0 };
  ghl_m1_sources interaction = { .S_E = 1.0, .S = { 2.0, 3.0, 4.0 } };
  ghl_stress_energy stress = { 0 };
  ghl_m1_diagnostics diagnostics = { 0 };
  ghl_m1_closure_decomposition_diagnostic decomposition = { 0 };
  ghl_metric_quantities derivatives[3] = { { 0 } };
  ghl_extrinsic_curvature curv = { 0 };
  double E_out = -1.0;
  bool floor_applied = false;

  double norm = -1.0;
  for(int missing = 0; missing < 3; ++missing) {
    require_error_code(
          ghl_m1_compute_covariant_flux_norm(
                missing == 0 ? NULL : &metric, missing == 1 ? NULL : rad.F,
                missing == 2 ? NULL : &norm),
          ghl_error_m1_null_pointer, "flux norm accepted a missing argument");
    if(norm != -1.0) {
      fail_test("invalid flux norm call changed its output");
    }
  }

  require_error_code(
        ghl_m1_apply_energy_floor(NULL, 1.0, &E_out, &floor_applied),
        ghl_error_m1_null_pointer, "energy-floor NULL parameter was accepted");
  require_error_code(
        ghl_m1_apply_energy_floor(&params, 1.0, NULL, &floor_applied),
        ghl_error_m1_null_pointer, "energy-floor NULL output was accepted");
  if(ghl_m1_apply_energy_floor(&params, 1.0, &E_out, NULL) != ghl_success
     || E_out != 1.0) {
    fail_test("energy-floor optional diagnostics NULL path failed");
  }
  require_error_code(
        ghl_m1_apply_energy_floor(&params, NAN, &E_out, &floor_applied),
        ghl_error_m1_invalid_state, "nonfinite energy-floor input was accepted");

  ghl_m1_rad_state repair_state = rad;
  require_error_code(
        ghl_m1_realizability_repair(NULL, &metric, &repair_state),
        ghl_error_m1_null_pointer, "repair NULL parameters were accepted");
  require_error_code(
        ghl_m1_realizability_repair(&params, NULL, &repair_state),
        ghl_error_m1_null_pointer, "repair NULL metric was accepted");
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, NULL), ghl_error_m1_null_pointer,
        "repair NULL state was accepted");
  repair_state.E = NAN;
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, &repair_state),
        ghl_error_m1_invalid_state, "repair nonfinite energy was accepted");

  require_error_code(
        ghl_m1_compute_closure_with_primitives(NULL, &metric, &prims, &rad, &closure),
        ghl_error_m1_null_pointer, "closure NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, NULL, &prims, &rad, &closure),
        ghl_error_m1_null_pointer, "closure NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, NULL, &rad, &closure),
        ghl_error_m1_null_pointer, "closure NULL primitives were accepted");
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, NULL, &closure),
        ghl_error_m1_null_pointer, "closure NULL state was accepted");
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, NULL),
        ghl_error_m1_null_pointer, "closure NULL output was accepted");

  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              NULL, &metric, &prims, &rad, &decomposition),
        ghl_error_m1_null_pointer, "decomposition NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, NULL, &prims, &rad, &decomposition),
        ghl_error_m1_null_pointer, "decomposition NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, NULL, &rad, &decomposition),
        ghl_error_m1_null_pointer, "decomposition NULL primitives were accepted");
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &prims, NULL, &decomposition),
        ghl_error_m1_null_pointer, "decomposition NULL state was accepted");
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &prims, &rad, NULL),
        ghl_error_m1_null_pointer, "decomposition NULL output was accepted");

  require_error_code(
        ghl_m1_compute_comoving_moments(
              NULL, &metric, &prims, &rad, &closure, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(
              &params, NULL, &prims, &rad, &closure, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(
              &params, &metric, NULL, &rad, &closure, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL primitives were accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(
              &params, &metric, &prims, NULL, &closure, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL state was accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(&params, &metric, &prims, &rad, NULL, &comoving),
        ghl_error_m1_null_pointer, "comoving NULL closure was accepted");
  require_error_code(
        ghl_m1_compute_comoving_moments(&params, &metric, &prims, &rad, &closure, NULL),
        ghl_error_m1_null_pointer, "comoving NULL output was accepted");

  require_error_code(
        ghl_m1_compute_geometry_sources(
              NULL, &metric, derivatives, derivatives + 1, derivatives + 2, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, NULL, derivatives, derivatives + 1, derivatives + 2, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, NULL, derivatives + 1, derivatives + 2, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL x derivatives were accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, NULL, derivatives + 2, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL y derivatives were accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, NULL, &curv, &rad,
              &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL z derivatives were accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, NULL,
              &rad, &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL curvature was accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, &curv,
              NULL, &closure, &sources),
        ghl_error_m1_null_pointer, "geometry NULL state was accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, &curv,
              &rad, NULL, &sources),
        ghl_error_m1_null_pointer, "geometry NULL closure was accepted");
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, &curv,
              &rad, &closure, NULL),
        ghl_error_m1_null_pointer, "geometry NULL output was accepted");

  double source_tilde_tau = -1.0;
  double source_tilde_S[3] = { -2.0, -3.0, -4.0 };
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              NULL, &interaction, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_null_pointer, "matter-coupling NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, NULL, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_null_pointer, "matter-coupling NULL input was accepted");
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &interaction, NULL, source_tilde_S),
        ghl_error_m1_null_pointer, "matter-coupling NULL energy output was accepted");
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &interaction, &source_tilde_tau, NULL),
        ghl_error_m1_null_pointer, "matter-coupling NULL momentum output was accepted");
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &interaction, &source_tilde_tau, source_tilde_S),
        ghl_success, "valid matter coupling failed");
  if(source_tilde_tau != -1.0 || source_tilde_S[0] != -2.0 || source_tilde_S[1] != -3.0
     || source_tilde_S[2] != -4.0) {
    fail_test("valid matter coupling changed its numerical result");
  }

  ghl_metric_quantities bad_matter_metric = metric;
  bad_matter_metric.lapse = NAN;
  source_tilde_tau = 15.0;
  source_tilde_S[0] = 16.0;
  source_tilde_S[1] = 17.0;
  source_tilde_S[2] = 18.0;
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &bad_matter_metric, &interaction, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_invalid_metric, "matter coupling accepted an invalid metric");
  if(source_tilde_tau != 15.0 || source_tilde_S[0] != 16.0 || source_tilde_S[1] != 17.0
     || source_tilde_S[2] != 18.0) {
    fail_test("invalid metric changed matter-coupling outputs");
  }
  // Each remaining invalid lapse or volume is checked separately.
  const double invalid_matter_metric_values[] = { 0.0, -1.0, INFINITY };
  for(size_t variant = 0; variant < sizeof(invalid_matter_metric_values)
                                          / sizeof(invalid_matter_metric_values[0]);
      ++variant) {
    bad_matter_metric = metric;
    bad_matter_metric.lapse = invalid_matter_metric_values[variant];
    source_tilde_tau = 15.0;
    source_tilde_S[0] = 16.0;
    source_tilde_S[1] = 17.0;
    source_tilde_S[2] = 18.0;
    require_error_code(
          ghl_m1_compute_matter_coupling_sources(
                &bad_matter_metric, &interaction, &source_tilde_tau, source_tilde_S),
          ghl_error_m1_invalid_metric, "matter coupling accepted an invalid lapse");
    bad_matter_metric = metric;
    bad_matter_metric.sqrt_detgamma = invalid_matter_metric_values[variant];
    require_error_code(
          ghl_m1_compute_matter_coupling_sources(
                &bad_matter_metric, &interaction, &source_tilde_tau, source_tilde_S),
          ghl_error_m1_invalid_metric, "matter coupling accepted an invalid volume");
  }
  ghl_m1_sources bad_interaction = interaction;
  bad_interaction.S_E = NAN;
  source_tilde_tau = 19.0;
  source_tilde_S[0] = 20.0;
  source_tilde_S[1] = 21.0;
  source_tilde_S[2] = 22.0;
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &bad_interaction, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_invalid_state,
        "matter coupling accepted a nonfinite energy source");
  if(source_tilde_tau != 19.0 || source_tilde_S[0] != 20.0 || source_tilde_S[1] != 21.0
     || source_tilde_S[2] != 22.0) {
    fail_test("nonfinite energy source changed matter-coupling outputs");
  }
  for(int component = 0; component < 3; ++component) {
    bad_interaction = interaction;
    bad_interaction.S[component] = NAN;
    source_tilde_tau = 11.0;
    source_tilde_S[0] = 12.0;
    source_tilde_S[1] = 13.0;
    source_tilde_S[2] = 14.0;
    require_error_code(
          ghl_m1_compute_matter_coupling_sources(
                &metric, &bad_interaction, &source_tilde_tau, source_tilde_S),
          ghl_error_m1_invalid_state,
          "matter coupling accepted a nonfinite momentum source");
    if(source_tilde_tau != 11.0 || source_tilde_S[0] != 12.0 || source_tilde_S[1] != 13.0
       || source_tilde_S[2] != 14.0) {
      fail_test("nonfinite momentum source changed matter-coupling outputs");
    }
  }

  require_error_code(
        ghl_m1_compute_stress_energy(NULL, &metric, &rad, &closure, &stress),
        ghl_error_m1_null_pointer, "stress NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_stress_energy(&params, NULL, &rad, &closure, &stress),
        ghl_error_m1_null_pointer, "stress NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, NULL, &closure, &stress),
        ghl_error_m1_null_pointer, "stress NULL state was accepted");
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, NULL, &stress),
        ghl_error_m1_null_pointer, "stress NULL closure was accepted");
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &closure, NULL),
        ghl_error_m1_null_pointer, "stress NULL output was accepted");
  // The stress-energy helper validates the lapse products itself; each
  // invalid lapse is tested separately. Use a valid state and
  // closure so that only the lapse check can fail.
  {
    const ghl_m1_rad_state admissible_rad = { .E = 1.0, .F = { 0.0, 0.0, 0.0 } };
    ghl_m1_closure isotropic_closure = { 0 };
    isotropic_closure.P[0][0] = isotropic_closure.P[1][1] = isotropic_closure.P[2][2]
          = 1.0 / 3.0;
    isotropic_closure.chi = 1.0 / 3.0;
    const double invalid_stress_lapses[] = { 0.0, -1.0, NAN };
    for(size_t variant = 0;
        variant < sizeof(invalid_stress_lapses) / sizeof(invalid_stress_lapses[0]);
        ++variant) {
      ghl_metric_quantities bad_stress_metric;
      m1_setup_flat_metric(&bad_stress_metric);
      bad_stress_metric.lapse = invalid_stress_lapses[variant];
      ghl_stress_energy bad_stress = { 0 };
      bad_stress.T4[0][0] = 7.0;
      require_error_code(
            ghl_m1_compute_stress_energy(
                  &params, &bad_stress_metric, &admissible_rad, &isotropic_closure,
                  &bad_stress),
            ghl_error_m1_invalid_metric, "stress accepted an invalid lapse");
      if(bad_stress.T4[0][0] != 7.0) {
        fail_test("invalid stress lapse changed outputs");
      }
    }
  }

  require_error_code(
        ghl_m1_compute_diagnostics(NULL, &metric, &rad, &closure, &diagnostics),
        ghl_error_m1_null_pointer, "diagnostics NULL parameters were accepted");
  require_error_code(
        ghl_m1_compute_diagnostics(&params, NULL, &rad, &closure, &diagnostics),
        ghl_error_m1_null_pointer, "diagnostics NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, NULL, &closure, &diagnostics),
        ghl_error_m1_null_pointer, "diagnostics NULL state was accepted");
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, NULL, &diagnostics),
        ghl_error_m1_null_pointer, "diagnostics NULL closure was accepted");
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &closure, NULL),
        ghl_error_m1_null_pointer, "diagnostics NULL output was accepted");

  double delta_l = -1.0;
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(NULL, ghl_m1_dirn0, 1.0, &delta_l),
        ghl_error_m1_null_pointer, "face-normal NULL metric was accepted");
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, 1.0, NULL),
        ghl_error_m1_null_pointer, "face-normal NULL output was accepted");
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(
              &metric, (ghl_m1_direction_t)99, 1.0, &delta_l),
        ghl_error_m1_invalid_state, "face-normal invalid direction was accepted");
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, 0.0, &delta_l),
        ghl_error_m1_invalid_state, "face-normal nonpositive spacing was accepted");

  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(1.0, 1.0, NULL),
        ghl_error_m1_null_pointer, "harmonic NULL output was accepted");
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(NAN, 1.0, &delta_l),
        ghl_error_m1_invalid_state, "harmonic nonfinite left opacity was accepted");
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(1.0, 0.0, &delta_l),
        ghl_error_m1_invalid_state, "harmonic nonpositive right opacity was accepted");

  // The neutrino wrappers validate the state before dereferencing any local
  // projection or forwarding the call.  One state-NULL call covers every
  // wrapper without calling private functions.
  require_error_code(
        ghl_m1_compute_neutrino_Jthick(
              &params, &metric, &prims, NULL, &E_out, &floor_applied),
        ghl_error_m1_null_pointer, "neutrino Jthick NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_closure(&params, &metric, &prims, NULL, &closure),
        ghl_error_m1_null_pointer, "neutrino closure NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_comoving_moments(
              &params, &metric, &prims, NULL, &closure, &comoving),
        ghl_error_m1_null_pointer, "neutrino moments NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_stress_energy(&params, &metric, NULL, &closure, &stress),
        ghl_error_m1_null_pointer, "neutrino stress NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_geometry_sources(
              &params, &metric, derivatives, derivatives + 1, derivatives + 2, &curv,
              NULL, &closure, &sources),
        ghl_error_m1_null_pointer, "neutrino geometry NULL state was accepted");
  require_error_code(
        ghl_m1_compute_neutrino_diagnostics(
              &params, &metric, NULL, &closure, &diagnostics),
        ghl_error_m1_null_pointer, "neutrino diagnostics NULL state was accepted");
}

void check_shared_numeric_contracts(void) {
  ghl_m1_parameters params;
  if(ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params)
     != ghl_success) {
    fail_test("numeric-contract parameter initialization failed");
  }

  // The legacy initializer clamps a product that underflows to zero to the
  // documented DBL_MIN absolute tolerance.  All supplied inputs remain
  // finite and strictly positive, so this exercises the public boundary.
  const double true_min = nextafter(0.0, 1.0);
  ghl_m1_parameters tiny_params;
  if(ghl_m1_initialize(
           true_min, true_min, true_min, true_min, true_min, 1, true_min, &tiny_params)
           != ghl_success
     || tiny_params.newton_absolute_tolerance != DBL_MIN) {
    fail_test("initializer did not clamp an underflowed tolerance product");
  }

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims = { 0 };
  prims.u0 = 1.0;
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.1, 0.0, 0.0 } };
  ghl_m1_closure closure = { 0 };
  if(ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure)
     != ghl_success) {
    fail_test("numeric-contract reference closure failed");
  }

  ghl_m1_rad_state repair_state;
  ghl_m1_parameters bad_params = params;
  bad_params.E_floor = NAN;
  repair_state = rad;
  require_error_code(
        ghl_m1_realizability_repair(&bad_params, &metric, &repair_state),
        ghl_error_m1_invalid_E_floor, "repair accepted a nonfinite E_floor");

  ghl_m1_rad_state bad_rad = rad;
  bad_rad.E = NAN;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &prims, &bad_rad, &closure),
        ghl_error_m1_invalid_state, "closure accepted nonfinite energy");
  bad_rad = rad;
  bad_rad.F[0] = NAN;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &prims, &bad_rad, &closure),
        ghl_error_m1_invalid_state, "closure accepted nonfinite flux");
  bad_rad = rad;
  bad_rad.F[0] = 0.9;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &prims, &bad_rad, &closure),
        ghl_error_m1_invalid_state, "closure accepted a flux outside its cone");

  ghl_primitive_quantities bad_prims = prims;
  bad_prims.vU[0] = NAN;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &bad_prims, &rad, &closure),
        ghl_error_m1_invalid_state, "closure accepted nonfinite velocity");
  bad_prims = prims;
  bad_prims.vU[0] = 2.0;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &bad_prims, &rad, &closure),
        ghl_error_u0_singular, "closure accepted a superluminal velocity");

  // Supplied-closure validation is shared by stress and diagnostics.
  ghl_stress_energy stress = { 0 };
  ghl_m1_diagnostics diagnostics = { 0 };
  ghl_m1_closure bad_closure = closure;
  bad_closure.P[0][0] = NAN;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &bad_closure, &stress),
        ghl_error_m1_invalid_state, "stress accepted a nonfinite pressure tensor");
  bad_closure = closure;
  bad_closure.P[0][0] += 0.1;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &bad_closure, &stress),
        ghl_error_m1_invalid_state, "stress accepted a trace-inconsistent tensor");
  bad_closure = closure;
  bad_closure.P[0][1] += 0.1;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &bad_closure, &stress),
        ghl_error_m1_invalid_state, "stress accepted an asymmetric tensor");
  bad_closure = closure;
  bad_closure.xi = NAN;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &bad_closure, &diagnostics),
        ghl_error_m1_invalid_state, "diagnostics accepted nonfinite closure xi");
  bad_closure = closure;
  bad_closure.solve_status = ghl_m1_closure_solve_invalid;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &bad_closure, &diagnostics),
        ghl_error_m1_invalid_state, "diagnostics accepted an invalid solve status");

  // Densitizing a finite source can still overflow.
  ghl_metric_quantities large_volume = metric;
  for(int i = 0; i < 3; ++i) {
    large_volume.gammaDD[i][i] = 4.0;
    large_volume.gammaUU[i][i] = 0.25;
  }
  large_volume.detgamma = 64.0;
  large_volume.sqrt_detgamma = 8.0;
  ghl_m1_sources interaction = { .S_E = DBL_MAX, .S = { 0.0, 0.0, 0.0 } };
  double source_tilde_tau = 21.0;
  double source_tilde_S[3] = { 22.0, 23.0, 24.0 };
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &large_volume, &interaction, &source_tilde_tau, source_tilde_S),
        ghl_error_m1_invalid_state,
        "matter coupling published an infinite energy source");
  if(source_tilde_tau != 21.0 || source_tilde_S[0] != 22.0 || source_tilde_S[1] != 23.0
     || source_tilde_S[2] != 24.0) {
    fail_test("energy overflow changed matter-coupling outputs");
  }

  ghl_metric_quantities derivatives[3] = { { 0 } };
  ghl_extrinsic_curvature curv = { 0 };
  ghl_m1_sources geometry_sources = { 0 };
  ghl_m1_closure large_volume_closure = { 0 };
  if(ghl_m1_compute_closure_with_primitives(
           &params, &large_volume, &prims, &rad, &large_volume_closure)
     != ghl_success) {
    fail_test("large-volume reference closure failed");
  }
  derivatives[1].lapse = DBL_MAX;
  geometry_sources.S_E = 71.0;
  geometry_sources.S[0] = 72.0;
  geometry_sources.S[1] = 73.0;
  geometry_sources.S[2] = 74.0;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_state, "geometry published an infinite momentum source");
  if(geometry_sources.S_E != 71.0 || geometry_sources.S[0] != 72.0
     || geometry_sources.S[1] != 73.0 || geometry_sources.S[2] != 74.0) {
    fail_test("geometry published output after an overflow rejection");
  }

  derivatives[0].lapse = NAN;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_metric, "geometry accepted a nonfinite lapse derivative");
  derivatives[0].lapse = 0.0;
  derivatives[0].betaU[0] = NAN;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_metric, "geometry accepted a nonfinite shift derivative");
  derivatives[0].betaU[0] = 0.0;
  derivatives[0].gammaDD[0][0] = NAN;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_metric, "geometry accepted a nonfinite metric derivative");
  derivatives[0].gammaDD[0][0] = 0.0;
  curv.K[0][0] = NAN;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &large_volume, derivatives, derivatives + 1, derivatives + 2,
              &curv, &rad, &large_volume_closure, &geometry_sources),
        ghl_error_m1_invalid_metric, "geometry accepted nonfinite curvature");

  ghl_metric_quantities large_shift = metric;
  large_shift.betaU[0] = DBL_MAX;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &large_shift, &rad, &closure, &stress),
        ghl_error_m1_invalid_state, "stress published an infinite tensor entry");

  ghl_metric_quantities tiny_lapse = metric;
  tiny_lapse.lapse = true_min;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &tiny_lapse, &rad, &closure, &stress),
        ghl_error_m1_invalid_metric, "stress accepted an overflowing lapse inverse");

  // A finite state may have a flux norm above one before repair.
  // The narrow but coherent metric makes original_flux_factor * E overflow,
  // exercising the diagnostic saturation while preserving the state.
  ghl_metric_quantities narrow_metric = metric;
  for(int i = 0; i < 3; ++i) {
    narrow_metric.gammaDD[i][i] = 0.25;
    narrow_metric.gammaUU[i][i] = 4.0;
  }
  narrow_metric.detgamma = 0.015625;
  narrow_metric.sqrt_detgamma = 0.125;
  ghl_m1_rad_state extreme_repair = { .E = DBL_MAX, .F = { DBL_MAX, 0.0, 0.0 } };
  require_error_code(
        ghl_m1_realizability_repair(&params, &narrow_metric, &extreme_repair),
        ghl_success, "extreme finite state was not repaired");
  if(extreme_repair.E != DBL_MAX || !isfinite(extreme_repair.F[0])) {
    fail_test("extreme repair did not publish a finite repaired state");
  }

  // An overflowing individual reciprocal can still give a finite harmonic
  // face coefficient when the other opacity is ordinary.
  double diffusion = 23.0;
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(true_min, 1.0, &diffusion),
        ghl_success, "harmonic coefficient rejected a finite endpoint");
  if(!m1_nearly_equal(diffusion, 2.0 / 3.0, 2.0e-15, 0.0)) {
    fail_test("harmonic coefficient finite endpoint mismatch");
  }
  diffusion = 23.0;
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(true_min, true_min, &diffusion),
        ghl_error_m1_invalid_state,
        "harmonic coefficient accepted a nonrepresentable endpoint");
  if(diffusion != 23.0) {
    fail_test("harmonic coefficient changed output after nonrepresentable endpoint");
  }
}

static void check_state_contract_at_callers(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_m1_rad_state *rad,
      const ghl_m1_closure *closure,
      const bool test_closure_generation,
      const ghl_error_codes_t expected) {
  const ghl_primitive_quantities prims = { .u0 = 1.0 };
  ghl_m1_closure closure_out = { 0 };
  ghl_m1_comoving comoving;
  ghl_m1_closure_decomposition_diagnostic decomposition;
  ghl_m1_diagnostics diagnostics;
  ghl_stress_energy stress;
  ghl_m1_sources sources;
  const ghl_metric_quantities derivative = { 0 };
  const ghl_extrinsic_curvature curvature = { 0 };
  double J;
  bool J_valid;
#define CHECK_STATE(call) require_error_code((call), expected, #call)
  if(test_closure_generation) {
    CHECK_STATE(ghl_m1_compute_closure_with_primitives(
          params, metric, &prims, rad, &closure_out));
    CHECK_STATE(ghl_m1_compute_closure_decomposition_diagnostic(
          params, metric, &prims, rad, &decomposition));
    CHECK_STATE(ghl_m1_compute_Jthick(params, metric, &prims, rad, &J, &J_valid));
  }
  CHECK_STATE(ghl_m1_compute_comoving_moments(
        params, metric, &prims, rad, closure, &comoving));
  CHECK_STATE(ghl_m1_compute_diagnostics(params, metric, rad, closure, &diagnostics));
  CHECK_STATE(ghl_m1_compute_stress_energy(params, metric, rad, closure, &stress));
  CHECK_STATE(ghl_m1_compute_geometry_sources(
        params, metric, &derivative, &derivative, &derivative, &curvature, rad, closure,
        &sources));
#undef CHECK_STATE
}

void check_caller_state_matrix(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "state matrix initialize");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_m1_rad_state rad = { .E = 1.0 };
  const ghl_m1_closure closure = {
    .P = { { 1.0 / 3.0, 0.0, 0.0 }, { 0.0, 1.0 / 3.0, 0.0 }, { 0.0, 0.0, 1.0 / 3.0 } },
    .chi = 1.0 / 3.0
  };
  check_state_contract_at_callers(&params, &metric, &rad, &closure, true, ghl_success);
  ghl_m1_rad_state bad = rad;
  bad.E = NAN;
  check_state_contract_at_callers(
        &params, &metric, &bad, &closure, true, ghl_error_m1_invalid_state);
  bad.E = 0.0;
  check_state_contract_at_callers(
        &params, &metric, &bad, &closure, true, ghl_error_m1_invalid_state);
  for(int axis = 0; axis < 3; ++axis) {
    bad = rad;
    bad.F[axis] = NAN;
    check_state_contract_at_callers(
          &params, &metric, &bad, &closure, true, ghl_error_m1_invalid_state);
    bad.F[axis] = 2.0;
    check_state_contract_at_callers(
          &params, &metric, &bad, &closure, true, ghl_error_m1_invalid_state);
    ghl_m1_closure pressure = closure;
    pressure.P[axis][axis] = NAN;
    check_state_contract_at_callers(
          &params, &metric, &rad, &pressure, false, ghl_error_m1_invalid_state);
  }
  ghl_m1_closure pressure = closure;
  pressure.P[0][1] = 0.1;
  check_state_contract_at_callers(
        &params, &metric, &rad, &pressure, false, ghl_error_m1_invalid_state);
}

void check_remaining_range_and_axis_failures(void) {
  const double tiny = nextafter(0.0, 1.0);
  // These finite endpoints formerly failed because an intermediate
  // reciprocal, opacity sum, or product exceeded range.
  const double opacity_pairs[][2] = { { 1.0, tiny },
                                      { 0.5 / DBL_MAX, 0.5 / DBL_MAX },
                                      { DBL_MAX, DBL_MAX },
                                      { 1.0e-200, 1.0e-200 },
                                      { 1.0e200, 1.0e200 } };
  double value;
  for(size_t i = 0; i < sizeof(opacity_pairs) / sizeof(opacity_pairs[0]); ++i) {
    require_error_code(
          ghl_m1_compute_harmonic_diffusion_coefficient(
                opacity_pairs[i][0], opacity_pairs[i][1], &value),
          ghl_success, "harmonic finite endpoint rejected");
    if(!isfinite(value) || value <= 0.0) {
      fail_test("harmonic finite endpoint is invalid");
    }
  }
  value = 29.0;
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(tiny, tiny, &value),
        ghl_error_m1_invalid_state, "harmonic nonrepresentable endpoint accepted");
  if(value != 29.0) {
    fail_test("harmonic nonrepresentable endpoint changed output");
  }
  require_error_code(
        ghl_m1_compute_harmonic_diffusion_coefficient(1.0, NAN, &value),
        ghl_error_m1_invalid_state, "nonfinite right opacity");

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, NAN, &value),
        ghl_error_m1_invalid_state, "nonfinite coordinate extent");
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, 0.0, &value),
        ghl_error_m1_invalid_state, "zero coordinate extent");
  // Unit determinant, mutually inverse diagonal tensors. Coordinate extent
  // overflow/underflow is independent of metric admissibility.
  for(int case_index = 0; case_index < 2; ++case_index) {
    const double factor = case_index == 0 ? 1.0e200 : 1.0e-200;
    metric.gammaDD[0][0] = factor;
    metric.gammaUU[0][0] = 1.0 / factor;
    metric.gammaDD[1][1] = metric.gammaDD[2][2] = 1.0 / sqrt(factor);
    metric.gammaUU[1][1] = metric.gammaUU[2][2] = sqrt(factor);
    require_error_code(
          ghl_m1_compute_face_normal_delta_l(
                &metric, ghl_m1_dirn0, case_index == 0 ? DBL_MAX : tiny, &value),
          ghl_error_m1_invalid_state, "unrepresentable proper extent accepted");
  }

  m1_setup_flat_metric(&metric);
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "axis checks initialize");
  // Check each momentum component separately when deciding whether to repair the state.
  for(int axis = 0; axis < 3; ++axis) {
    ghl_m1_rad_state repaired = { .E = 1.0 };
    repaired.F[axis] = 2.0;
    require_error_code(
          ghl_m1_realizability_repair(&params, &metric, &repaired), ghl_success,
          "single-axis super-cone repair failed");
    if(repaired.E != 1.0 || repaired.F[axis] != 0.25) {
      ghl_error("Single-axis repair violated the squared-ratio rule\n");
    }
    for(int other = 0; other < 3; ++other) {
      if(other != axis && repaired.F[other] != 0.0) {
        ghl_error("Single-axis repair changed a zero component\n");
      }
    }
  }
  const ghl_m1_rad_state rad = { .E = 1.0 };
  const ghl_m1_closure closure = {
    .P = { { 1.0 / 3.0, 0.0, 0.0 }, { 0.0, 1.0 / 3.0, 0.0 }, { 0.0, 0.0, 1.0 / 3.0 } },
    .chi = 1.0 / 3.0
  };
  const ghl_extrinsic_curvature curvature = { 0 };
  const ghl_m1_sources original = { .S_E = -3.0, .S = { -2.0, -1.0, 1.0 } };
  for(int axis = 0; axis < 3; ++axis) {
    ghl_metric_quantities derivatives[3] = { { 0 } };
    derivatives[axis].lapse = NAN;
    ghl_m1_sources sources = original;
    require_error_code(
          ghl_m1_compute_geometry_sources(
                &params, &metric, &derivatives[0], &derivatives[1], &derivatives[2],
                &curvature, &rad, &closure, &sources),
          ghl_error_m1_invalid_metric, "nonfinite derivative axis accepted");
    if(memcmp(&sources, &original, sizeof(sources)) != 0) {
      fail_test("derivative rejection changed sources");
    }
  }
  metric.lapse = 2.0;
  metric.lapseinv = 0.5;
  metric.lapseinv2 = 0.25;
  ghl_m1_sources interaction = { .S_E = 1.0, .S = { DBL_MAX, 0.0, 0.0 } };
  double matter_energy = 31.0;
  double momentum[3] = { 32.0, 33.0, 34.0 };
  require_error_code(
        ghl_m1_compute_matter_coupling_sources(
              &metric, &interaction, &matter_energy, momentum),
        ghl_error_m1_invalid_state, "unrepresentable matter momentum accepted");
  if(matter_energy != 31.0 || momentum[0] != 32.0 || momentum[1] != 33.0
     || momentum[2] != 34.0) {
    fail_test("momentum overflow changed matter-coupling outputs");
  }
}

void check_remaining_shared_rejections(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "shared rejection initializer failed");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims = { .u0 = 1.0 };
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.25, 0.0, 0.0 } };
  ghl_m1_closure closure = { 0 };
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "shared rejection reference closure failed");

  // Change just the scalar metadata: the pressure remains admissible, so
  // these calls reach the documented diagnostics metadata checks. Each
  // rejected call must leave the caller's diagnostic packet untouched.
  const ghl_m1_diagnostics sentinel = { .closure_xi = -17.0, .r = -19.0 };
  ghl_m1_diagnostics diagnostics;
#define REJECT_CLOSURE_METADATA(field, value)                                     \
  do {                                                                            \
    ghl_m1_closure bad = closure;                                                 \
    bad.field = (value);                                                          \
    diagnostics = sentinel;                                                       \
    require_error_code(                                                           \
          ghl_m1_compute_diagnostics(&params, &metric, &rad, &bad, &diagnostics), \
          ghl_error_m1_invalid_state, "invalid closure " #field " accepted");     \
    if(memcmp(&diagnostics, &sentinel, sizeof(diagnostics)) != 0)                 \
      fail_test("invalid closure metadata changed diagnostics");                  \
  } while(0)
  REJECT_CLOSURE_METADATA(xi, nextafter(0.0, -INFINITY));
  REJECT_CLOSURE_METADATA(xi, nextafter(1.0, INFINITY));
  REJECT_CLOSURE_METADATA(chi, NAN);
  REJECT_CLOSURE_METADATA(chi, nextafter(1.0 / 3.0, -INFINITY));
  REJECT_CLOSURE_METADATA(chi, nextafter(1.0, INFINITY));
  REJECT_CLOSURE_METADATA(root_residual, NAN);
  REJECT_CLOSURE_METADATA(root_residual, nextafter(0.0, -INFINITY));
  REJECT_CLOSURE_METADATA(root_iterations, -1);
#undef REJECT_CLOSURE_METADATA

  ghl_m1_rad_state bad_state = rad;
  bad_state.E = 0.0;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &bad_state, &closure, &diagnostics),
        ghl_error_m1_invalid_state, "diagnostics accepted subfloor state");
  ghl_m1_closure bad_pressure = closure;
  bad_pressure.P[0][0] += 1.0;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &bad_pressure, &diagnostics),
        ghl_error_m1_invalid_state, "diagnostics accepted incorrect pressure trace");

  for(int component = 0; component < 3; ++component) {
    bad_state = rad;
    bad_state.F[component] = NAN;
    const ghl_m1_rad_state original = bad_state;
    require_error_code(
          ghl_m1_realizability_repair(&params, &metric, &bad_state),
          ghl_error_m1_invalid_state, "repair accepted nonfinite flux component");
    if(memcmp(&bad_state, &original, sizeof(bad_state)) != 0) {
      fail_test("failed repair changed state");
    }
  }

  // Finite curvature with alpha=2 produces an unrepresentable energy source:
  // P:K=E*DBL_MAX by the pressure trace identity, before lapse multiplication.
  metric.lapse = 2.0;
  metric.lapseinv = 0.5;
  metric.lapseinv2 = 0.25;
  prims.u0 = 0.5;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "energy overflow reference closure failed");
  ghl_extrinsic_curvature curvature = { 0 };
  for(int i = 0; i < 3; ++i) {
    curvature.K[i][i] = DBL_MAX;
  }
  ghl_metric_quantities derivative = { 0 };
  const ghl_m1_sources sources_before = { .S_E = -17.0, .S = { -1.0, -2.0, -3.0 } };
  ghl_m1_sources sources = sources_before;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, &derivative, &derivative, &derivative, &curvature, &rad,
              &closure, &sources),
        ghl_error_m1_invalid_state, "geometry accepted overflowing energy source");
  if(memcmp(&sources, &sources_before, sizeof(sources)) != 0) {
    fail_test("energy source rejection changed outputs");
  }
}

void check_comoving_arithmetic_rejections(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "comoving range initializer failed");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_m1_comoving sentinel = {
    .J = -17.0, .HU = { -1.0, -2.0, -3.0 }, .HD = { -4.0, -5.0, -6.0 }, .Hn = -19.0
  };

  /*
   * At v=4/5, W=5/3. For isotropic P and F=0, J=91E/27
   * and H^x=-400E/81. E=DBL_MAX/2 overflows J; E=DBL_MAX/4
   * keeps J finite but overflows H^x. The third case has finite negative
   * J: transverse pressure and F^x=0.9 give J=(25/9)(1-1.44).
   * All input tensors pass the public pressure/realizability validation.
   */
  const double energies[] = { DBL_MAX / 2.0, DBL_MAX / 4.0, 1.0 };
  for(size_t k = 0; k < sizeof(energies) / sizeof(energies[0]); ++k) {
    ghl_m1_rad_state rad = { .E = energies[k] };
    ghl_m1_closure closure = { .chi = 1.0 / 3.0 };
    if(k == 2) {
      rad.F[0] = 0.9;
      closure.P[1][1] = rad.E;
    }
    else {
      for(int i = 0; i < 3; ++i) {
        closure.P[i][i] = rad.E / 3.0;
      }
    }
    ghl_m1_diagnostics diagnostics;
    require_error_code(
          ghl_m1_compute_diagnostics(&params, &metric, &rad, &closure, &diagnostics),
          ghl_success, "comoving range case did not pass public tensor validation");
    ghl_primitive_quantities prims = { .u0 = 1.0 };
    ghl_m1_comoving result = sentinel;
    require_error_code(
          ghl_m1_compute_comoving_moments(
                &params, &metric, &prims, &rad, &closure, &result),
          ghl_success, "stationary comoving range control failed");
    if(result.J != rad.E || result.Hn != 0.0) {
      fail_test("stationary comoving range control changed energy");
    }
    for(int i = 0; i < 3; ++i) {
      if(result.HU[i] != rad.F[i] || result.HD[i] != rad.F[i]) {
        fail_test("stationary comoving range control changed flux");
      }
    }
    prims.vU[0] = 0.8;
    result = sentinel;
    require_error_code(
          ghl_m1_compute_comoving_moments(
                &params, &metric, &prims, &rad, &closure, &result),
          ghl_error_m1_invalid_state, "invalid comoving arithmetic accepted");
    if(memcmp(&result, &sentinel, sizeof(result)) != 0) {
      fail_test("comoving arithmetic failure published partial moments");
    }

    if(k == 2) {
      prims.vU[0] = 1.0;
      require_error_code(
            ghl_m1_compute_comoving_moments(
                  &params, &metric, &prims, &rad, &closure, &result),
            ghl_error_u0_singular, "luminal comoving velocity accepted");
      if(memcmp(&result, &sentinel, sizeof(result)) != 0) {
        fail_test("comoving velocity failure published moments");
      }
    }
  }
}

void check_comoving_lowering_overflow(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "comoving lowering parameters rejected");
  const ghl_m1_comoving sentinel = {
    .J = -17.0, .HU = { -1.0, -2.0, -3.0 }, .HD = { -4.0, -5.0, -6.0 }, .Hn = -19.0
  };
  for(int scenario = 0; scenario < 2; ++scenario) {
    /*
     * The anisotropic case keeps J and H^i finite, but lowering H^x
     * multiplies it by 1e8 and overflows. In the flat case, v=0.8 along
     * (1,1,1)/sqrt(3) keeps each component finite while their contraction
     * overflows: J=91E/27 and |H_n|=320E/81 > DBL_MAX.
     */
    const double gxx = scenario == 0 ? 1.0e8 : 1.0;
    ghl_metric_quantities metric;
    ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, gxx, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
    const ghl_m1_rad_state rad = { .E = scenario == 0 ? 1.0e282 : 0.26 * DBL_MAX };
    ghl_m1_closure closure = { .chi = 1.0 / 3.0 };
    closure.P[0][0] = rad.E / (3.0 * gxx);
    closure.P[1][1] = closure.P[2][2] = rad.E / 3.0;
    ghl_primitive_quantities prims = { .u0 = 1.0 };
    ghl_m1_comoving result = sentinel;
    require_error_code(
          ghl_m1_compute_comoving_moments(
                &params, &metric, &prims, &rad, &closure, &result),
          ghl_success, "stationary lowering-overflow control rejected");
    if(result.J != rad.E || result.Hn != 0.0) {
      fail_test("stationary lowering-overflow control changed the moments");
    }
    if(scenario == 0) {
      prims.vU[0] = nextafter(1.0e-4, 0.0);
    }
    else {
      for(int i = 0; i < 3; ++i) {
        prims.vU[i] = 0.8 / sqrt(3.0);
      }
    }
    result = sentinel;
    require_error_code(
          ghl_m1_compute_comoving_moments(
                &params, &metric, &prims, &rad, &closure, &result),
          ghl_error_m1_invalid_state, "overflow in lowered comoving moments accepted");
    if(memcmp(&result, &sentinel, sizeof(result)) != 0) {
      fail_test("lowered comoving overflow published partial moments");
    }
  }
}

void check_scalar_boundary_rejections(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "scalar boundary initializer failed");
  const double invalid_floors[] = { NAN, 0.0 };
  for(size_t k = 0; k < sizeof(invalid_floors) / sizeof(invalid_floors[0]); ++k) {
    params.E_floor = invalid_floors[k];
    double energy = -17.0;
    bool applied = true;
    require_error_code(
          ghl_m1_apply_energy_floor(&params, 1.0, &energy, &applied),
          ghl_error_m1_invalid_E_floor, "invalid direct energy floor accepted");
    if(energy != -17.0 || !applied) {
      fail_test("invalid direct energy floor published outputs");
    }
  }
  double flux = -17.0;
  require_error_code(
        ghl_m1_compute_number_rusanov_flux(1.0, NAN, 0.0, 0.0, 1.0, &flux),
        ghl_error_m1_invalid_state, "nonfinite right number state accepted");
  if(flux != -17.0) {
    fail_test("invalid number Rusanov state published flux");
  }

  ghl_metric_quantities metric;
  ghl_initialize_metric(
        nextafter(0.0, 1.0), 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  // The raw-speed API validates lapse and spatial geometry; its expression
  // reads no cached inverse lapse. Half the smallest positive double rounds
  // to zero, although the input lapse and spatial metric are admissible.
  double delta;
  require_error_code(
        ghl_m1_compute_face_normal_delta_l(&metric, ghl_m1_dirn0, 1.0, &delta),
        ghl_success, "speed underflow metric rejected before arithmetic");
  if(delta != 2.0) {
    fail_test("speed underflow metric control mismatch");
  }
  double minus = -17.0, plus = -19.0;
  require_error_code(
        ghl_m1_compute_raw_lightcone_speeds(&metric, ghl_m1_dirn0, &minus, &plus),
        ghl_error_m1_invalid_metric, "underflowed lightcone scale accepted");
  if(minus != -17.0 || plus != -19.0) {
    fail_test("underflowed lightcone scale published speeds");
  }
  metric.betaU[0] = 0.25;
  require_error_code(
        ghl_m1_compute_raw_lightcone_speeds(&metric, ghl_m1_dirn0, &minus, &plus),
        ghl_success, "finite shift-dominated speeds rejected");
  if(minus != -0.25 || plus != -0.25) {
    fail_test("shift lost when the lightcone scale rounded to zero");
  }
}

void check_closure_shift_overflow(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "closure shift initializer failed");
  params.comoving_minerbo = false;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.betaU[0] = 4.0;
  // Coordinate velocity -beta leaves Eulerian velocity exactly zero.
  ghl_primitive_quantities prims = { .u0 = 1.0, .vU = { -4.0, 0.0, 0.0 } };
  ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.5, 0.0, 0.0 } };
  ghl_m1_closure closure = { 0 };
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "finite closure shift control failed");
  const ghl_m1_closure sentinel = closure;
  rad.E = DBL_MAX;
  rad.F[0] = DBL_MAX / 2.0;
  // F_mu n^mu=0 requires F_0=beta^i F_i=2*DBL_MAX. The
  // admissible spatial state therefore fails in workspace construction.
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_error_m1_invalid_state, "overflowing temporal flux accepted");
  if(!m1_closure_identical(&closure, &sentinel)) {
    fail_test("workspace failure published closure");
  }
}

void check_comoving_energy_failure(void) {
  ghl_m1_parameters params;
  // DBL_MIN is a valid epsilon_c, but
  // 1 - epsilon_c rounds to one.  Thus the unit-flux state remains accepted
  // by the realizability check and can reach the comoving-energy guard.
  require_error_code(
        ghl_m1_initialize(
              DBL_MIN, DBL_MIN, 1.0e-8, 1.0e-6, 1.0e-12, 20, 1.0e-10, &params),
        ghl_success, "comoving-energy boundary initializer failed");
  params.comoving_minerbo = false;

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims
        = { .u0 = 1.0, .vU = { nextafter(1.0, 0.0), 0.0, 0.0 } };
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 1.0, 0.0, 0.0 } };
  ghl_m1_closure closure = { .xi = -17.0, .chi = -19.0 };

  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_error_m1_invalid_state, "comoving-energy boundary was accepted");
}
