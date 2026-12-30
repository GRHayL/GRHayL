#include "m1_source_checks.h"

#include <float.h>
#include <math.h>

/*
 * Arithmetic helpers are shared across several source policies. Test their
 * error handling directly, including preservation of caller output.
 */
static void test_arithmetic_failure_contracts(void) {
  volatile double values[] = { NAN, INFINITY, -1.0, 0.0, DBL_MIN, DBL_MAX };
  for(int i = 0; i < 8; ++i) {
    double kappa = 1.0, number = 1.0, gamma = 1.0, absorption = 7.0;
    if(i == 1) {
      kappa = values[0];
    }
    if(i == 2) {
      kappa = values[2];
    }
    if(i == 3) {
      number = values[0];
    }
    if(i == 4) {
      number = values[2];
    }
    if(i == 5) {
      gamma = values[0];
    }
    if(i == 6) {
      gamma = values[2];
    }
    if(i == 7) {
      gamma = values[3];
    }
    M1_TEST_REQUIRE(
          !ghl_m1_neutrino_absorption_number(
                kappa, number, gamma, i == 0 ? NULL : &absorption)
                && absorption == 7.0,
          "absorption accepted invalid input or changed output", 4650 + i);
  }
  double absorption;
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_absorption_number(values[3], 1.0, 1.0, &absorption)
              && absorption == 0.0,
        "zero opacity must give zero absorption", 4660);
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_absorption_number(1.0, values[3], 1.0, &absorption)
              && absorption == 0.0,
        "zero occupancy must give zero absorption", 4661);
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_absorption_number(values[4], values[4], 1.0, &absorption)
              && absorption == 0.0,
        "absorption underflow must preserve IEEE zero", 4662);
  M1_TEST_REQUIRE(
        !ghl_m1_neutrino_absorption_number(values[5], values[5], values[4], &absorption),
        "nonrepresentable absorption must fail", 4663);
}

/*
 * The scaled-positive functions reject NULL pointers and invalid operands
 * without changing the outputs. Copy volatile values to local variables and keep the
 * pointer operands volatile so reject paths cannot be constant-folded without discarding
 * any pointee qualifiers.
 */
static void test_scaled_helper_boundary_arms(void) {
  ghl_scaled_positive a = { .mantissa = 0.5, .exponent = 1 };
  ghl_scaled_positive b = { .mantissa = 0.25, .exponent = 3 };
  ghl_scaled_positive zero = { .mantissa = 0.0, .exponent = 0 };
  ghl_scaled_positive out = { .mantissa = -1.0, .exponent = -7 };
  ghl_scaled_positive *volatile null_operand = NULL;
  ghl_scaled_positive *volatile a_operand = &a;
  ghl_scaled_positive *volatile b_operand = &b;
  ghl_scaled_positive *volatile out_operand = &out;
  double quotient_sentinel = -3.0;
  double *volatile quotient_out = &quotient_sentinel;
  double *volatile null_quotient = NULL;
  const volatile double good_value = 2.0;
  const volatile double negative_value = -2.0;
  const volatile double nan_value = NAN;
  const volatile double tiny_pair[2] = { DBL_MIN, DBL_MIN };
  const volatile double unit_value = 1.0;
  const volatile double huge_pair[2] = { DBL_MAX, DBL_MAX };
  const volatile double min_value = DBL_MIN;
  const volatile double denominator_value = 4.0;
  // The helpers receive ordinary const double storage after volatile reads.
  const double good_operand = good_value;
  const double negative_operand = negative_value;
  const double nan_operand = nan_value;
  const double tiny_operands[2] = { tiny_pair[0], tiny_pair[1] };
  const double unit_operand = unit_value;
  const double huge_operands[2] = { huge_pair[0], huge_pair[1] };
  const double min_operand = min_value;
  const double denominator_operand = denominator_value;
  const double *volatile good_values = &good_operand;
  const double *volatile negative_values = &negative_operand;
  const double *volatile nan_values = &nan_operand;
  const double *volatile tiny_values = tiny_operands;
  const double *volatile unit_values = &unit_operand;
  const double *volatile huge_values = huge_operands;
  const double *volatile min_values = &min_operand;
  const double *volatile denominator_values = &denominator_operand;
  const double *volatile null_values = NULL;

  // Shared scaled arithmetic on validated operands.
  out = ghl_scaled_positive_multiply(a, b);
  M1_TEST_REQUIRE(
        out.mantissa > 0.0, "scaled multiply rejected a productive pair", 4703);
  out = ghl_scaled_positive_add(a, zero);
  M1_TEST_REQUIRE(
        out.mantissa == 0.5 && out.exponent == 1,
        "scaled add lost the zero-right shortcut", 4714);

  // divide: NULL operands, a NULL output, a zero denominator, and a zero
  // numerator.
  quotient_sentinel = -3.0;
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_divide(null_operand, b_operand, quotient_out)
              && quotient_sentinel == -3.0,
        "scaled divide accepted a NULL numerator", 4720);
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_divide(a_operand, null_operand, quotient_out)
              && quotient_sentinel == -3.0,
        "scaled divide accepted a NULL denominator", 4721);
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_divide(a_operand, b_operand, null_quotient),
        "scaled divide accepted a NULL quotient output", 4722);
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_divide(a_operand, &zero, quotient_out)
              && quotient_sentinel == -3.0,
        "scaled divide accepted a zero denominator", 4723);
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_divide(&zero, a_operand, quotient_out)
              && quotient_sentinel == 0.0,
        "scaled divide lost its zero-numerator shortcut", 4724);
  quotient_sentinel = -3.0;
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_divide(a_operand, b_operand, quotient_out)
              && quotient_sentinel > 0.0 && isfinite(quotient_sentinel),
        "scaled divide rejected a productive quotient", 4725);

  // Compare exponents, then test smaller, larger and equal mantissas.
  const ghl_scaled_positive same_mantissa_left = { .mantissa = 0.5, .exponent = 2 };
  const ghl_scaled_positive same_mantissa_right = { .mantissa = 0.5, .exponent = 3 };
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_compare(&same_mantissa_left, &same_mantissa_right) < 0,
        "scaled compare missed the exponent order", 4730);
  const ghl_scaled_positive mantissa_left = { .mantissa = 0.25, .exponent = 3 };
  const ghl_scaled_positive mantissa_right = { .mantissa = 0.5, .exponent = 3 };
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_compare(&mantissa_left, &mantissa_right) < 0,
        "scaled compare missed the smaller mantissa", 4731);
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_compare(&mantissa_right, &mantissa_left) > 0,
        "scaled compare missed the larger mantissa", 4732);
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_compare(&mantissa_right, &mantissa_right) == 0,
        "scaled compare missed the equal pair", 4733);
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_compare(&zero, &zero) == 0,
        "scaled compare missed the equal zeros", 4734);
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_compare(&zero, &mantissa_right) < 0,
        "scaled compare missed the zero-left order", 4735);
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_compare(&mantissa_right, &zero) > 0,
        "scaled compare missed the zero-right order", 4736);

  // product: NULL values, a nonpositive count, a NULL output, and invalid
  // factors.
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_product(null_values, 1, out_operand),
        "scaled product accepted NULL values", 4740);
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_product(good_values, 0, out_operand),
        "scaled product accepted an empty factor list", 4741);
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_product(good_values, 2, null_operand),
        "scaled product accepted a NULL output", 4742);
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_product(negative_values, 1, out_operand),
        "scaled product accepted a negative factor", 4743);
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_product(nan_values, 1, out_operand),
        "scaled product accepted a nonfinite factor", 4744);
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_product(good_values, 1, out_operand)
              && out.mantissa > 0.0,
        "scaled product rejected a productive factor", 4745);

  // sqrt: NULL operands and the exact-zero shortcut.
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_sqrt(null_operand, out_operand),
        "scaled sqrt accepted a NULL value", 4750);
  M1_TEST_REQUIRE(
        !ghl_m1_scaled_positive_sqrt(a_operand, null_operand),
        "scaled sqrt accepted a NULL root output", 4751);
  M1_TEST_REQUIRE(
        ghl_m1_scaled_positive_sqrt(&zero, out_operand) && out.mantissa == 0.0
              && out.exponent == 0,
        "scaled sqrt lost its exact-zero shortcut", 4752);

  // ratio_of_products: NULL quotient, a failing numerator product, a failing
  // denominator product, an underflowed zero quotient, and an unrepresentable
  // quotient.
  double ratio_sentinel = -3.0;
  double *volatile ratio_out = &ratio_sentinel;
  double *volatile null_ratio = NULL;
  M1_TEST_REQUIRE(
        !ghl_m1_neutrino_scaled_ratio_of_products(
              good_values, 1, denominator_values, 1, null_ratio),
        "scaled ratio accepted a NULL quotient", 4760);
  M1_TEST_REQUIRE(
        !ghl_m1_neutrino_scaled_ratio_of_products(
              negative_values, 1, denominator_values, 1, ratio_out)
              && ratio_sentinel == -3.0,
        "scaled ratio accepted a failing numerator product", 4761);
  M1_TEST_REQUIRE(
        !ghl_m1_neutrino_scaled_ratio_of_products(
              good_values, 1, nan_values, 1, ratio_out)
              && ratio_sentinel == -3.0,
        "scaled ratio accepted a failing denominator product", 4762);
  // A true quotient below binary64's representable range must fail rather
  // than return zero: (DBL_MIN * DBL_MIN) / 1 = 2^-2043.
  M1_TEST_REQUIRE(
        !ghl_m1_neutrino_scaled_ratio_of_products(
              tiny_values, 2, unit_values, 1, ratio_out)
              && ratio_sentinel == -3.0,
        "scaled ratio published an underflowed zero quotient", 4763);
  // (DBL_MAX * DBL_MAX) / DBL_MIN = 2^3070 is beyond binary64's range.
  M1_TEST_REQUIRE(
        !ghl_m1_neutrino_scaled_ratio_of_products(
              huge_values, 2, min_values, 1, ratio_out)
              && ratio_sentinel == -3.0,
        "scaled ratio published an unrepresentable quotient", 4764);
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_scaled_ratio_of_products(
              good_values, 1, denominator_values, 1, ratio_out)
              && ratio_sentinel == 0.5,
        "scaled ratio rejected a productive quotient", 4765);
  // The policy-selection helper rejects invalid product factors directly;
  // copy the volatile inputs to local variables so the error cases
  // stay executable without discarding the volatile qualifier.
  {
    const volatile double threshold_value = 1.0;
    const volatile double negative_value = -1.0;
    const volatile double nan_value = NAN;
    const double threshold_operands[1] = { threshold_value };
    const double negative_operands[1] = { negative_value };
    const double nan_operands[1] = { nan_value };
    const double *volatile threshold_values = threshold_operands;
    const double *volatile negative_values = negative_operands;
    const double *volatile nan_values = nan_operands;
    const double *volatile null_values = NULL;
    M1_TEST_REQUIRE(
          !ghl_m1_neutrino_scaled_product_meets_threshold(
                null_values, 1, threshold_values, 1, true),
          "scaled threshold accepted NULL factors", 4770);
    M1_TEST_REQUIRE(
          !ghl_m1_neutrino_scaled_product_meets_threshold(
                negative_values, 1, threshold_values, 1, true),
          "scaled threshold accepted a negative factor", 4771);
    M1_TEST_REQUIRE(
          !ghl_m1_neutrino_scaled_product_meets_threshold(
                nan_values, 1, threshold_values, 1, true),
          "scaled threshold accepted a nonfinite factor", 4772);
    M1_TEST_REQUIRE(
          !ghl_m1_neutrino_scaled_product_meets_threshold(
                threshold_values, 1, null_values, 1, true),
          "scaled threshold accepted NULL threshold factors", 4773);
    M1_TEST_REQUIRE(
          !ghl_m1_neutrino_scaled_product_meets_threshold(
                threshold_values, 1, negative_values, 1, true),
          "scaled threshold accepted a negative threshold factor", 4774);
    M1_TEST_REQUIRE(
          ghl_m1_neutrino_scaled_product_meets_threshold(
                threshold_values, 1, threshold_values, 1, true),
          "scaled threshold rejected an equal inclusive pair", 4775);
    M1_TEST_REQUIRE(
          !ghl_m1_neutrino_scaled_product_meets_threshold(
                threshold_values, 1, threshold_values, 1, false),
          "scaled threshold accepted an equal exclusive pair", 4776);
    M1_TEST_REQUIRE(
          !ghl_m1_neutrino_scaled_product_meets_threshold(
                threshold_values, 0, threshold_values, 1, true),
          "scaled threshold accepted an empty product", 4777);

    // Check that the conversion rejects each invalid operand.
    ghl_scaled_positive scaled;
    ghl_scaled_positive *volatile scaled_out = &scaled;
    ghl_scaled_positive *volatile null_scaled = NULL;
    M1_TEST_REQUIRE(
          !ghl_m1_scaled_positive_from_double(1.0, null_scaled),
          "scaled conversion accepted a NULL output", 4780);
    M1_TEST_REQUIRE(
          !ghl_m1_scaled_positive_from_double(NAN, scaled_out),
          "scaled conversion accepted a nonfinite value", 4781);
    M1_TEST_REQUIRE(
          !ghl_m1_scaled_positive_from_double(-1.0, scaled_out),
          "scaled conversion accepted a negative value", 4782);
    M1_TEST_REQUIRE(
          ghl_m1_scaled_positive_from_double(2.0, scaled_out) && scaled.mantissa > 0.0,
          "scaled conversion rejected a productive value", 4783);
  }

  // A zero numerator is a valid exact zero quotient, not an underflow.
  const volatile double zero_value = 0.0;
  const double zero_operands[1] = { zero_value };
  const double *volatile zero_values = zero_operands;
  ratio_sentinel = -3.0;
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_scaled_ratio_of_products(
              zero_values, 1, unit_values, 1, ratio_out)
              && ratio_sentinel == 0.0,
        "scaled ratio rejected an exact zero quotient", 4766);
}

static void test_number_endpoint_validation_contracts(void) {
  ghl_m1_neutrino_parameters params;
  make_neutrino_parameters(&params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_state state = { .E = 1.0, .N = 1.0 };
  ghl_m1_neutrino_current current = { .J = 1.0, .Gamma_N = 1.0 };
  for(int i = 0; i < 5; ++i) {
    double result = 7.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_update_endpoint_number_with_policy(
                i == 0 ? NULL : &params, i == 1 ? NULL : &rates, 1.0, 1.0, -1.0,
                i == 2 ? NULL : &state, i == 3 ? NULL : &current,
                i == 4 ? NULL : &result, NULL),
          ghl_error_m1_null_pointer, "number policy null input", 4670 + i);
    M1_TEST_REQUIRE(
          result == 7.0, "number policy changed output on null input", 4670 + i);
  }
  for(int i = 0; i < 5; ++i) {
    double result = 7.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_update_endpoint_number_with_policy(
                &params, &rates,
                i == 0   ? NAN
                : i == 1 ? -1.0
                         : 1.0,
                i == 2   ? NAN
                : i == 3 ? -1.0
                         : 1.0,
                i == 4 ? NAN : -1.0, &state, &current, &result, NULL),
          ghl_error_m1_invalid_state, "number policy invalid time", 4680 + i);
    M1_TEST_REQUIRE(
          result == 7.0, "number policy changed output on invalid time", 4680 + i);
  }
  double result;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_update_endpoint_number_with_policy(
              &params, &rates, 1.0, 1.0, -1.0, &state, &current, &result, NULL),
        ghl_success, "number policy optional diagnostic", 4690);
  M1_TEST_REQUIRE_CLOSE(result, 1.0, 0.0, 0.0, "equilibrium BE endpoint", 4690);
  rates.mean_energy = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_update_endpoint_number_with_policy(
              &params, &rates, 1.0, 1.0, 0.0, &state, &current, &result, NULL),
        ghl_success, "zero mean energy endpoint", 4691);
  M1_TEST_REQUIRE_CLOSE(result, 0.0, 0.0, 0.0, "zero mean energy endpoint", 4691);
  const double invalid_floors[] = { NAN, -1.0 };
  for(int i = 0; i < 2; ++i) {
    params.Gamma_N_floor = invalid_floors[i];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_update_neutrino_number_backward_euler(
                &params, &rates, 1.0, 1.0, 1.0, &result),
          ghl_error_m1_invalid_state, "invalid Gamma floor", 4692 + i);
  }
  params.Gamma_N_floor = 0.0;
  rates.kappa_a_N = 1.0;
  rates.n_eq = rates.J_eq = rates.eta_N = DBL_MAX;
  rates.mean_energy = 1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &params, &rates, 2.0, 4.0, 0.0, &result),
        ghl_error_m1_invalid_state, "unrepresentable emission endpoint", 4694);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &params, &rates, 2.0, 4.0, -1.0, &result),
        ghl_error_m1_invalid_state, "negative scaled number endpoint", 4695);
}

/*
 * Distinguish a quotient underflow from an underflowed product, and an
 * underflowed emission from an underflowed absorption in the BE endpoint.
 */
static void test_number_underflow_operands(void) {
  const double true_min = nextafter(0.0, 1.0);
  double absorption = -1.0;
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_absorption_number(1.0, true_min, 2.0, &absorption)
              && absorption == 0.0,
        "finite absorption product lost its rounded-zero quotient", 4920);

  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 1.0, 0.0, 0.0, 0.25, 1.0, 0.0, 0.0, &rates);
  double endpoint = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &rates, true_min, 1.0, 1.0, &endpoint),
        ghl_success, "emission-only product underflow", 4921);
  M1_TEST_REQUIRE_CLOSE(
        endpoint, 1.0, 0.0, 0.0, "rounded emission-underflow endpoint", 4921);
}

void check_source_arithmetic(void) {
  test_number_underflow_operands();
  test_arithmetic_failure_contracts();
  test_scaled_helper_boundary_arms();
  test_number_endpoint_validation_contracts();
}
