#include "m1_source_checks.h"

#include <float.h>
#include <math.h>
#include <string.h>

static void test_public_source_api_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  make_metric(rng, 1.0, &metric);
  metric.betaU[1] = 0.07;
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 0.08, 0.10, 0.10, 1.0, 2.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_state state;
  make_state(rng, &metric, &state);
  const ghl_m1_rad_state rad_state
        = { .E = state.E, .F = { state.F[0], state.F[1], state.F[2] } };

  bool closure_fallback_observed = false;
  ghl_m1_sources diagnostic_sources = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, &metric, &prims, &rad_state, &rates, &closure_fallback_observed,
              &diagnostic_sources),
        ghl_success, "diagnostic E/F interaction sources", 1200);

  // A moving fluid with zero Eulerian flux selects the documented closure
  // endpoint fallback. The diagnostic entry point must expose that status to
  // its caller while still returning finite interaction sources.
  ghl_primitive_quantities moving_prims = prims;
  moving_prims.vU[0] = 0.4;
  moving_prims.u0 = 1.0 / sqrt(1.0 - moving_prims.vU[0] * moving_prims.vU[0]);
  const ghl_m1_rad_state zero_flux_rad_state = { .E = 1.0, .F = { 0.0, 0.0, 0.0 } };
  closure_fallback_observed = false;
  ghl_m1_sources fallback_sources = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, &metric, &moving_prims, &zero_flux_rad_state, &rates,
              &closure_fallback_observed, &fallback_sources),
        ghl_success, "diagnostic closure fallback sources", 1205);
  M1_TEST_REQUIRE(
        closure_fallback_observed, "diagnostic closure fallback was not reported", 1205);
  M1_TEST_REQUIRE(
        isfinite(fallback_sources.S_E),
        "diagnostic closure fallback source was nonfinite", 1205);

  ghl_m1_sources public_sources = { 0 };
  double number_source = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, &state, &rates, &public_sources,
              &number_source),
        ghl_success, "public interaction sources", 1201);
  M1_TEST_REQUIRE_CLOSE(
        diagnostic_sources.S_E, public_sources.S_E, 2.0e-11, 2.0e-13,
        "diagnostic energy source", 1202);
  for(int direction = 0; direction < 3; ++direction) {
    M1_TEST_REQUIRE_CLOSE(
          diagnostic_sources.S[direction], public_sources.S[direction], 2.0e-11, 2.0e-13,
          "diagnostic momentum source", 1203 + direction);
  }

  /*
   * Exercise every public interaction-source output/input guard through the
   * installed API.  Each call is made with otherwise valid operands so the
   * selected short-circuit disjunct is the one under test; the initialized
   * source outputs must remain untouched on failure.
   */
  ghl_m1_sources source_sentinel = { .S_E = -71.0, .S = { -72.0, -73.0, -74.0 } };
  double number_sentinel = -75.0;
  // A densitization overflow inside the current walk rejects the whole
  // interaction-source call.
  {
    ghl_metric_quantities huge_volume_metric;
    ghl_initialize_metric(
          1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &huge_volume_metric);
    huge_volume_metric.sqrt_detgamma = 1.0e154;
    huge_volume_metric.detgamma = 1.0e308;
    for(int i = 0; i < 3; ++i) {
      huge_volume_metric.gammaDD[i][i] = 1.0e308;
      huge_volume_metric.gammaUU[i][i] = 1.0e-308;
    }
    ghl_m1_sources overflow_sources = { .S_E = -81.0, .S = { -82.0, -83.0, -84.0 } };
    double overflow_number = -85.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &nu_params, &huge_volume_metric, &prims, &state, &rates,
                &overflow_sources, &overflow_number),
          ghl_error_m1_invalid_state, "interaction current densitization overflow",
          1204);
    ghl_m1_neutrino_state huge_number_state = state;
    huge_number_state.N = DBL_MAX;
    ghl_m1_sources huge_number_sources = { .S_E = -86.0, .S = { -87.0, -88.0, -89.0 } };
    double huge_number_source = -90.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &nu_params, &huge_volume_metric, &prims, &huge_number_state,
                &rates, &huge_number_sources, &huge_number_source),
          ghl_error_m1_invalid_state, "interaction number densitization overflow", 1204);
    M1_TEST_REQUIRE(
          huge_number_sources.S_E == -86.0 && huge_number_source == -90.0,
          "interaction number overflow changed outputs", 1204);
    // A number floor above the comoving number rejects the current walk.
    ghl_m1_neutrino_parameters huge_floor_nu = nu_params;
    huge_floor_nu.J_floor = DBL_MAX;
    ghl_m1_sources huge_floor_sources = { .S_E = -91.0, .S = { -92.0, -93.0, -94.0 } };
    double huge_floor_number = -95.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &huge_floor_nu, &metric, &prims, &state, &rates,
                &huge_floor_sources, &huge_floor_number),
          ghl_error_m1_invalid_state, "interaction number-floor rejection", 1204);
    M1_TEST_REQUIRE(
          huge_floor_sources.S_E == -91.0 && huge_floor_number == -95.0,
          "interaction floor rejection changed outputs", 1204);
    M1_TEST_REQUIRE(
          overflow_sources.S_E == -81.0 && overflow_sources.S[0] == -82.0
                && overflow_number == -85.0,
          "interaction overflow changed outputs", 1204);
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              NULL, &nu_params, &metric, &prims, &state, &rates, &source_sentinel,
              &number_sentinel),
        ghl_error_m1_null_pointer, "null interaction M1 parameters", 1204);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, NULL, &metric, &prims, &state, &rates, &source_sentinel,
              &number_sentinel),
        ghl_error_m1_null_pointer, "null interaction number parameters", 1205);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, NULL, &prims, &state, &rates, &source_sentinel,
              &number_sentinel),
        ghl_error_m1_null_pointer, "null interaction metric", 1206);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, NULL, &state, &rates, &source_sentinel,
              &number_sentinel),
        ghl_error_m1_null_pointer, "null interaction primitives", 1207);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, NULL, &rates, &source_sentinel,
              &number_sentinel),
        ghl_error_m1_null_pointer, "null interaction state", 1208);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, &state, NULL, &source_sentinel,
              &number_sentinel),
        ghl_error_m1_null_pointer, "null interaction rates", 1209);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, &state, &rates, NULL,
              &number_sentinel),
        ghl_error_m1_null_pointer, "null interaction EF output", 1210);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, &state, &rates, &source_sentinel,
              NULL),
        ghl_error_m1_null_pointer, "null interaction number output", 1211);
  if(source_sentinel.S_E != -71.0 || source_sentinel.S[0] != -72.0
     || number_sentinel != -75.0) {
    ghl_error("M1 source-update case 1212: null interaction guard published outputs\n");
  }

  ghl_m1_closure supplied_closure;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_closure(
              m1_params, &metric, &prims, &state, &supplied_closure),
        ghl_success, "interaction closure construction", 1213);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              NULL, &nu_params, &metric, &prims, &state, &supplied_closure, &rates,
              &source_sentinel, &number_sentinel),
        ghl_error_m1_null_pointer, "null closure-source M1 parameters", 1214);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, NULL, &metric, &prims, &state, &supplied_closure, &rates,
              &source_sentinel, &number_sentinel),
        ghl_error_m1_null_pointer, "null closure-source number parameters", 1215);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, NULL, &prims, &state, &supplied_closure, &rates,
              &source_sentinel, &number_sentinel),
        ghl_error_m1_null_pointer, "null closure-source metric", 1216);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, NULL, &state, &supplied_closure, &rates,
              &source_sentinel, &number_sentinel),
        ghl_error_m1_null_pointer, "null closure-source primitives", 1217);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, &prims, NULL, &supplied_closure, &rates,
              &source_sentinel, &number_sentinel),
        ghl_error_m1_null_pointer, "null closure-source state", 1218);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, &prims, &state, NULL, &rates,
              &source_sentinel, &number_sentinel),
        ghl_error_m1_null_pointer, "null closure-source closure", 1219);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, &prims, &state, &supplied_closure, NULL,
              &source_sentinel, &number_sentinel),
        ghl_error_m1_null_pointer, "null closure-source rates", 1220);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, &prims, &state, &supplied_closure, &rates,
              NULL, &number_sentinel),
        ghl_error_m1_null_pointer, "null closure-source EF output", 1221);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, &prims, &state, &supplied_closure, &rates,
              &source_sentinel, NULL),
        ghl_error_m1_null_pointer, "null closure-source number output", 1222);
  ghl_m1_neutrino_parameters bad_source_nu = nu_params;
  bad_source_nu.N_floor = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &bad_source_nu, &metric, &prims, &state, &supplied_closure,
              &rates, &source_sentinel, &number_sentinel),
        ghl_error_m1_invalid_state, "invalid closure-source number floor", 1223);
  ghl_m1_neutrino_state bad_source_state = state;
  bad_source_state.N = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, &prims, &bad_source_state,
              &supplied_closure, &rates, &source_sentinel, &number_sentinel),
        ghl_error_m1_invalid_state, "invalid closure-source state", 1224);

  double number_flux[3], number_transport_velocity[3];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_number_flux(
              m1_params, &nu_params, &metric, &prims, &state, number_flux,
              number_transport_velocity),
        ghl_success, "public number-current flux", 1210);
  for(int direction = 0; direction < 3; ++direction) {
    M1_TEST_REQUIRE(
          isfinite(number_flux[direction])
                && isfinite(number_transport_velocity[direction]),
          "public number-current flux is nonfinite", 1210 + direction);
    double physical_number_flux = NAN;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_physical_number_flux(
                m1_params, &nu_params, &metric, &prims, &state,
                (ghl_m1_direction_t)direction, &physical_number_flux),
          ghl_success, "public physical number flux", 1220 + direction);
    M1_TEST_REQUIRE_CLOSE(
          physical_number_flux,
          metric.lapse * number_flux[direction] - metric.betaU[direction] * state.N,
          2.0e-11, 2.0e-13, "physical number flux", 1220 + direction);
  }

  ghl_m1_neutrino_state thin_with_diagnostics;
  ghl_m1_neutrino_state thin_compatibility;
  ghl_m1_neutrino_exchange exchange_with_diagnostics;
  ghl_m1_neutrino_exchange compatibility_exchange;
  ghl_m1_neutrino_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&diagnostics);
  int thin_with_diagnostics_selected = 0;
  int compatibility_selected = 0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &rates, 0.1, 3.0, &state,
              &thin_with_diagnostics_selected, &thin_with_diagnostics,
              &exchange_with_diagnostics, &diagnostics),
        ghl_success, "diagnostic explicit thin update", 1230);
  M1_TEST_REQUIRE(
        thin_with_diagnostics_selected == 1,
        "diagnostic explicit thin update was not selected", 1230);
  require_state_finite_and_admissible(
        m1_params, &nu_params, &metric, &thin_with_diagnostics, 1230);
  require_exchange_contract(
        &state, &thin_with_diagnostics, &exchange_with_diagnostics, &metric, 3.0, 1230);

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update(
              m1_params, &nu_params, &metric, &prims, &rates, 0.1, 3.0, &state,
              &compatibility_selected, &thin_compatibility, &compatibility_exchange),
        ghl_success, "compatibility explicit thin update", 1231);
  M1_TEST_REQUIRE(
        compatibility_selected == 1,
        "compatibility explicit thin update was not selected", 1231);
  require_state_finite_and_admissible(
        m1_params, &nu_params, &metric, &thin_compatibility, 1231);
  require_exchange_contract(
        &state, &thin_compatibility, &compatibility_exchange, &metric, 3.0, 1231);
  M1_TEST_REQUIRE_CLOSE(
        thin_compatibility.N, thin_with_diagnostics.N, 2.0e-11, 2.0e-13,
        "compatibility thin number", 1232);
  M1_TEST_REQUIRE_CLOSE(
        thin_compatibility.E, thin_with_diagnostics.E, 2.0e-11, 2.0e-13,
        "compatibility thin energy", 1232);

  // Heavy-lepton number exchange may be nonzero, but it must not change
  // electron lepton number or the matter electron fraction.
  ghl_m1_neutrino_rates heavy_rates;
  make_rates(ghl_m1_neutrino_nux, 0.08, 0.10, 0.10, 2.0, 2.0, 0.0, 0.0, &heavy_rates);
  ghl_m1_neutrino_state heavy_state = state;
  heavy_state.N = 0.5;
  ghl_m1_neutrino_state heavy_output = heavy_state;
  ghl_m1_neutrino_exchange heavy_exchange = { 0 };
  int heavy_selected = 0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &heavy_rates, 0.1, 3.0,
              &heavy_state, &heavy_selected, &heavy_output, &heavy_exchange, NULL),
        ghl_success, "heavy-lepton explicit thin update", 1233);
  M1_TEST_REQUIRE(
        heavy_selected == 1, "heavy-lepton thin update was not selected", 1233);
  require_state_finite_and_admissible(
        m1_params, &nu_params, &metric, &heavy_output, 1233);
  require_exchange_contract(
        &heavy_state, &heavy_output, &heavy_exchange, &metric, 3.0, 1233);
  M1_TEST_REQUIRE(
        heavy_exchange.dN_rad_total > 0.0 && heavy_exchange.dL_rad_cc == 0.0
              && heavy_exchange.dYe_matter == 0.0,
        "heavy-lepton number exchange changed electron lepton number", 1233);
}

static void test_source_dispatcher_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  make_metric(rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 0.08, 0.10, 0.10, 1.0, 2.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_state state;
  make_state(rng, &metric, &state);
  ghl_m1_neutrino_state state_out = state;
  ghl_m1_neutrino_exchange exchange = { 0 };
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics neutrino_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);

  // Exercise each required output/state pointer independently. The outer
  // dispatcher guard must reject these before it reads any input object.
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, NULL, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source state output", 1250);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, NULL, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source exchange output", 1251);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, NULL, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source diagnostics output", 1252);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, NULL),
        ghl_error_m1_null_pointer, "NULL source neutrino diagnostics", 1253);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, &state, NULL, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source transport state", 1254);

  // These pointers are checked after the output transaction has been
  // initialized. Vary one input at a time so each short-circuit operand is
  // independently selected.
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, NULL, &nu_params, &metric, &prims, &rates, &state, &state, 0.1, 3.0,
              &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source M1 parameters", 1255);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, NULL, &metric, &prims, &rates, &state, &state, 0.1, 3.0,
              &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source neutrino parameters", 1256);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, NULL, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source metric", 1257);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, NULL, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source primitives", 1258);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, NULL, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source rates", 1259);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, NULL, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_null_pointer, "NULL source input state", 1260);

  // State and floor fields are validated in sequence. Each mutation selects
  // one finite/nonfinite predicate while preserving the preceding terms.
  ghl_m1_neutrino_state bad_state = state;
  bad_state.N = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, &bad_state, &state,
              0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite source number state", 1261);
  bad_state = state;
  bad_state.E = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, &bad_state, &state,
              0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite source energy state", 1262);
  for(int direction = 0; direction < 3; ++direction) {
    bad_state = state;
    bad_state.F[direction] = NAN;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_source_update(
                NULL, m1_params, &nu_params, &metric, &prims, &rates, &bad_state, &state,
                0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
          ghl_error_m1_invalid_state, "nonfinite source flux state", 1263 + direction);
  }
  bad_state = state;
  bad_state.N = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, &bad_state, &state,
              0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "source number below floor", 1266);

  ghl_m1_neutrino_parameters bad_nu = nu_params;
  bad_nu.N_floor = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &bad_nu, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite source N floor", 1267);
  bad_nu = nu_params;
  bad_nu.N_floor = -DBL_MIN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &bad_nu, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "negative source N floor", 1268);
  bad_nu = nu_params;
  bad_nu.J_floor = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &bad_nu, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite source J floor", 1269);
  bad_nu = nu_params;
  bad_nu.J_floor = -DBL_MIN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &bad_nu, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "negative source J floor", 1270);
  bad_nu = nu_params;
  bad_nu.Gamma_N_floor = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &bad_nu, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite source Gamma floor", 1271);
  bad_nu = nu_params;
  bad_nu.Gamma_N_floor = -DBL_MIN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &bad_nu, &metric, &prims, &rates, &state, &state, 0.1,
              3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "negative source Gamma floor", 1272);

  // Validate every dispatcher option error before branch selection.
  ghl_m1_neutrino_source_options options = branched_options();
  options.policy = (ghl_m1_neutrino_source_policy_t)99;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "invalid source policy", 1273);
  options = branched_options();
  options.ye_policy = (ghl_m1_neutrino_ye_policy_t)99;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "invalid source Ye policy", 1274);
  options = branched_options();
  options.thick_equilibrium_threshold = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite thick threshold", 1275);
  options = branched_options();
  options.scattering_threshold = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite scattering threshold", 1276);
  options = branched_options();
  options.thermalized_number_threshold = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite thermalized threshold", 1277);
  options = branched_options();
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              NAN, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite source timestep", 1278);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              -0.1, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "negative source timestep", 1278);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              0.1, 0.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "zero source baryon normalization", 1279);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              0.1, NAN, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite source baryon normalization", 1279);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state,
              0.1, -1.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "negative source baryon normalization", 1279);

  // The dispatcher validates dt*alpha after the metric/configuration boundary,
  // and validates the post-transport state separately from state_input.
  ghl_metric_quantities overflow_dt_metric = metric;
  overflow_dt_metric.lapse = DBL_MAX;
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &overflow_dt_metric, &prims, &rates, &state,
              &state, DBL_MAX, 3.0, &state_out, &exchange, &diagnostics,
              &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "overflowed dispatcher dt alpha", 1282);
  M1_TEST_REQUIRE(
        diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && neutrino_diagnostics.source_failures == 1,
        "dispatcher dt-alpha failure was not published", 1282);
  require_zero_exchange(&exchange, "dispatcher dt-alpha exchange", 1282);

  ghl_m1_neutrino_state bad_transport = state;
  bad_transport.F[1] = NAN;
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &metric, &prims, &rates, &state,
              &bad_transport, 0.1, 3.0, &state_out, &exchange, &diagnostics,
              &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "invalid dispatcher transport state", 1283);
  M1_TEST_REQUIRE(
        diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && neutrino_diagnostics.source_failures == 1,
        "dispatcher transport-state failure was not published", 1283);
  require_zero_exchange(&exchange, "dispatcher transport-state exchange", 1283);

  // A frozen-primitives failure propagates from the closure/moments walk into
  // every dispatch route: the thin branch reaches it through
  // evaluate_closure_and_sources, which passes on any closure error.
  {
    ghl_primitive_quantities bad_thin_prims = prims;
    bad_thin_prims.vU[0] = NAN;
    ghl_m1_neutrino_rates thin_rates;
    make_rates(ghl_m1_neutrino_nue, 0.08, 0.10, 0.10, 1.0, 2.0, 0.0, 0.0, &thin_rates);
    ghl_m1_neutrino_source_options thin_options = branched_options();
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_source_update(
                &thin_options, m1_params, &nu_params, &metric, &bad_thin_prims,
                &thin_rates, &state, &state, 0.1, 3.0, &state_out, &exchange,
                &diagnostics, &neutrino_diagnostics),
          ghl_error_m1_invalid_state, "dispatcher thin closure failure", 1283);
    M1_TEST_REQUIRE(
          diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
                && neutrino_diagnostics.source_failures == 1,
          "dispatcher thin closure failure was not published", 1283);
    require_zero_exchange(&exchange, "dispatcher thin closure exchange", 1283);
  }

  // Mean-energy bounds on the neutrino parameters reject the thin endpoint
  // through the shared bounds check.
  {
    ghl_m1_neutrino_parameters bounded_nu = nu_params;
    bounded_nu.enforce_mean_energy_bounds = 1;
    bounded_nu.mean_energy_min = 1.0e6;
    ghl_m1_neutrino_rates thin_rates;
    make_rates(ghl_m1_neutrino_nue, 0.08, 0.10, 0.10, 1.0, 2.0, 0.0, 0.0, &thin_rates);
    ghl_m1_neutrino_source_options thin_options = branched_options();
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_source_update(
                &thin_options, m1_params, &bounded_nu, &metric, &prims, &thin_rates,
                &state, &state, 0.1, 3.0, &state_out, &exchange, &diagnostics,
                &neutrino_diagnostics),
          ghl_error_m1_invalid_state, "dispatcher thin endpoint bounds", 1283);
    M1_TEST_REQUIRE(
          diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
                && neutrino_diagnostics.source_failures == 1,
          "dispatcher thin bounds failure was not published", 1283);
    require_zero_exchange(&exchange, "dispatcher thin bounds exchange", 1283);
  }

  // A superluminal frozen coordinate velocity fails the Eulerian-velocity
  // calculation in the thick/scattering case.
  {
    ghl_primitive_quantities superluminal_prims = prims;
    superluminal_prims.vU[0] = 1.5;
    ghl_m1_neutrino_rates thick_rates;
    make_rates(ghl_m1_neutrino_nue, 0.08, 40.0, 0.10, 1.0, 2.0, 0.0, 0.0, &thick_rates);
    ghl_m1_neutrino_source_options thick_options = branched_options();
    thick_options.thick_equilibrium_threshold = 0.0;
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_source_update(
                &thick_options, m1_params, &nu_params, &metric, &superluminal_prims,
                &thick_rates, &state, &state, 1.0, 3.0, &state_out, &exchange,
                &diagnostics, &neutrino_diagnostics),
          ghl_error_u0_singular, "dispatcher thick eulerian velocity", 1283);
    M1_TEST_REQUIRE(
          diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
                && neutrino_diagnostics.source_failures == 1,
          "dispatcher thick velocity failure was not published", 1283);
    require_zero_exchange(&exchange, "dispatcher thick velocity exchange", 1283);
  }

  // After checking the pointers, the dispatcher validates the metric.
  // A zero volume must therefore fail before state validation
  // and leave the outputs at their initial values.
  ghl_metric_quantities bad_dispatcher_metric = metric;
  bad_dispatcher_metric.sqrt_detgamma = 0.0;
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu_params, &bad_dispatcher_metric, &prims, &rates,
              &state, &state, 0.1, 3.0, &state_out, &exchange, &diagnostics,
              &neutrino_diagnostics),
        ghl_error_m1_invalid_metric, "invalid dispatcher metric", 1284);
  M1_TEST_REQUIRE(
        diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && neutrino_diagnostics.source_failures == 1,
        "dispatcher metric failure was not published", 1284);
  require_zero_exchange(&exchange, "dispatcher metric exchange", 1284);
  const double invalid_lapse_volume[] = { NAN, 0.0, -1.0, INFINITY };
  for(int variant = 0; variant < 4; ++variant) {
    bad_dispatcher_metric = metric;
    bad_dispatcher_metric.lapse = invalid_lapse_volume[variant];
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_source_update(
                NULL, m1_params, &nu_params, &bad_dispatcher_metric, &prims, &rates,
                &state, &state, 0.1, 3.0, &state_out, &exchange, &diagnostics,
                &neutrino_diagnostics),
          ghl_error_m1_invalid_metric, "invalid dispatcher lapse", 1284);
    M1_TEST_REQUIRE(
          diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
                && neutrino_diagnostics.source_failures == 1,
          "dispatcher lapse failure was not published", 1284);
    require_zero_exchange(&exchange, "dispatcher lapse exchange", 1284);
    bad_dispatcher_metric = metric;
    bad_dispatcher_metric.sqrt_detgamma = invalid_lapse_volume[variant];
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_source_update(
                NULL, m1_params, &nu_params, &bad_dispatcher_metric, &prims, &rates,
                &state, &state, 0.1, 3.0, &state_out, &exchange, &diagnostics,
                &neutrino_diagnostics),
          ghl_error_m1_invalid_metric, "invalid dispatcher volume", 1284);
    M1_TEST_REQUIRE(
          diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
                && neutrino_diagnostics.source_failures == 1,
          "dispatcher volume failure was not published", 1284);
    require_zero_exchange(&exchange, "dispatcher volume exchange", 1284);
  }
}

static void test_source_compatibility_and_selector_failures(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  make_metric(rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 0.08, 0.10, 0.10, 1.0, 2.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_state state;
  make_state(rng, &metric, &state);
  ghl_m1_neutrino_state state_out;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics neutrino_diagnostics;

  /*
   * Compatibility mode may reject closure fallback, so exercise the
   * successful pre-closure check with fallback explicitly disabled. The
   * chosen opacity is thin and the ordinary converged closure is the source
   * of the endpoint.
   */
  ghl_m1_neutrino_source_options strict_options = branched_options();
  strict_options.allow_closure_fallback = false;
  ghl_m1_neutrino_state strict_out;
  ghl_m1_neutrino_exchange strict_exchange;
  ghl_m1_neutrino_source_diagnostics strict_diagnostics;
  ghl_m1_neutrino_diagnostics strict_nd;
  ghl_m1_neutrino_diagnostics_initialize(&strict_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &strict_options, m1_params, &nu_params, &metric, &prims, &rates, &state,
              &state, 0.1, 3.0, &strict_out, &strict_exchange, &strict_diagnostics,
              &strict_nd),
        ghl_success, "strict compatibility source update", 1280);
  M1_TEST_REQUIRE(
        strict_diagnostics.path == ghl_m1_neutrino_source_path_thin_explicit
              && !strict_diagnostics.closure_fallback_used
              && !strict_diagnostics.terminal_no_update,
        "strict compatibility path was not accepted", 1280);
  require_state_finite_and_admissible(m1_params, &nu_params, &metric, &strict_out, 1280);
  require_exchange_contract(&state, &strict_out, &strict_exchange, &metric, 3.0, 1280);

  // Compatibility mode performs a strict pre-closure check when fallback is
  // disabled. Exercise both the closure error and the documented fallback
  // denial before branch selection.
  ghl_m1_neutrino_source_options strict_failure_options = branched_options();
  strict_failure_options.allow_closure_fallback = false;
  ghl_primitive_quantities bad_preclosure_prims = prims;
  bad_preclosure_prims.vU[0] = NAN;
  ghl_m1_neutrino_diagnostics preclosure_nd;
  ghl_m1_neutrino_diagnostics_initialize(&preclosure_nd);
  ghl_m1_neutrino_state preclosure_out = state;
  ghl_m1_neutrino_exchange preclosure_exchange;
  ghl_m1_neutrino_source_diagnostics preclosure_diagnostics;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &strict_failure_options, m1_params, &nu_params, &metric,
              &bad_preclosure_prims, &rates, &state, &state, 0.1, 3.0, &preclosure_out,
              &preclosure_exchange, &preclosure_diagnostics, &preclosure_nd),
        ghl_error_m1_invalid_state, "compatibility pre-closure error", 1283);
  M1_TEST_REQUIRE(
        preclosure_diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && preclosure_nd.source_failures == 1,
        "compatibility pre-closure error was not published", 1283);
  require_zero_exchange(
        &preclosure_exchange, "compatibility pre-closure error exchange", 1283);

  ghl_primitive_quantities moving_prims = prims;
  moving_prims.vU[0] = 0.4;
  const ghl_m1_neutrino_state zero_flux_state
        = { .N = 1.0, .E = 1.0, .F = { 0.0, 0.0, 0.0 } };
  ghl_m1_neutrino_diagnostics_initialize(&preclosure_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &strict_failure_options, m1_params, &nu_params, &metric, &moving_prims,
              &rates, &zero_flux_state, &zero_flux_state, 0.1, 3.0, &preclosure_out,
              &preclosure_exchange, &preclosure_diagnostics, &preclosure_nd),
        ghl_error_m1_implicit_solve_failure, "compatibility pre-closure fallback denial",
        1284);
  M1_TEST_REQUIRE(
        preclosure_diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && preclosure_diagnostics.closure_fallback_used
              && preclosure_nd.source_failures == 1,
        "compatibility fallback denial was not published", 1284);
  M1_TEST_REQUIRE(
        memcmp(&preclosure_out, &zero_flux_state, sizeof(preclosure_out)) == 0,
        "compatibility fallback denial changed state", 1284);
  require_zero_exchange(
        &preclosure_exchange, "compatibility fallback denial exchange", 1284);

  // Choose a finite opacity that is neither thin nor selected by either
  // shortcut threshold, so the compatibility policy reaches general implicit.
  ghl_m1_neutrino_rates general_rates;
  make_rates(ghl_m1_neutrino_nue, 0.10, 2.0, 0.0, 1.0, 2.0, 0.0, 0.0, &general_rates);
  ghl_m1_neutrino_source_options general_options = branched_options();
  general_options.thick_equilibrium_threshold = DBL_MAX;
  general_options.scattering_threshold = DBL_MAX;
  ghl_m1_parameters terminal_params = *m1_params;
  terminal_params.newton_max_iterations = 1;
  terminal_params.newton_tolerance = DBL_MIN;
  terminal_params.newton_absolute_tolerance = DBL_MIN;
  /*
   * The implicit solver substeps dt automatically and each substep converges
   * bitwise-exactly when the closure decouples (fluid at rest), which would
   * satisfy even the impossible tolerance via substepping. Drive the general
   * route with moving fluid instead so every substep residual stays nonlinear
   * and can never reach an exact-zero merit within one iteration.
   */
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &general_options, &terminal_params, &nu_params, &metric, &moving_prims,
              &general_rates, &state, &state, 1.0, 3.0, &state_out, &exchange,
              &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_implicit_terminal_fallback, "compatibility general terminal route",
        1285);
  M1_TEST_REQUIRE(
        diagnostics.path == ghl_m1_neutrino_source_path_terminal_no_update
              && diagnostics.terminal_no_update,
        "compatibility general terminal status", 1285);
  M1_TEST_REQUIRE(
        memcmp(&state_out, &state, sizeof(state_out)) == 0,
        "compatibility general terminal changed state", 1285);
  require_zero_exchange(&exchange, "compatibility general terminal exchange", 1285);

  // The same general route must convert a non-retryable implicit hard failure
  // into an error with the original state and zero exchange.
  ghl_primitive_quantities bad_general_prims = prims;
  bad_general_prims.vU[0] = NAN;
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &general_options, m1_params, &nu_params, &metric, &bad_general_prims,
              &general_rates, &state, &state, 1.0, 3.0, &state_out, &exchange,
              &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "compatibility general hard failure", 1286);
  M1_TEST_REQUIRE(
        diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && !diagnostics.terminal_no_update,
        "compatibility general hard-failure status", 1286);
  M1_TEST_REQUIRE(
        memcmp(&state_out, &state, sizeof(state_out)) == 0,
        "compatibility general hard failure changed state", 1286);
  require_zero_exchange(&exchange, "compatibility general hard-failure exchange", 1286);
}

void check_source_api(const ghl_m1_parameters *m1_params, m1_test_rng rng) {
  // Use a separate random stream for public API checks to preserve the sequence
  // used by the randomized tests below.
  m1_test_rng public_source_rng = rng;
  test_public_source_api_boundaries(m1_params, &public_source_rng);
  m1_test_rng dispatcher_boundary_rng = rng;
  test_source_dispatcher_boundaries(m1_params, &dispatcher_boundary_rng);
  m1_test_rng selector_boundary_rng = rng;
  test_source_compatibility_and_selector_failures(m1_params, &selector_boundary_rng);
}
