#include "ghl_radiation.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_rate_helpers.h"
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nucleon_blocking.h"

#include <float.h>
#include <string.h>

/* The decay integrator requests only supported Fermi orders. Fail one order
 * in this translation unit to verify the caller's error and output contract. */
static int rejected_order = -1;
static bool return_corrupt_moment;
static double corrupt_moment;

static ghl_error_codes_t test_fermi_integral(int order, double eta, double *moment) {
  if(order == rejected_order) {
    if(return_corrupt_moment) {
      *moment = corrupt_moment;
      return ghl_success;
    }
    return ghl_error_invalid_fermi_dirac_integral_key;
  }
  return NRPyLeakage_Fermi_Dirac_integrals(order, eta, moment);
}

/* Exercise the configurable panel width, including unsupported values. */
static double test_panel_step = 2.0;
#ifdef NRPyLeakage_cc_quadrature_step
#undef NRPyLeakage_cc_quadrature_step
#endif
#define NRPyLeakage_cc_quadrature_step    test_panel_step
#define NRPyLeakage_Fermi_Dirac_integrals test_fermi_integral
#include "../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_interactions.h"
#undef NRPyLeakage_Fermi_Dirac_integrals

static void check_decay_window(void) {
  const struct {
    double T, mu_e, eta, q, step;
    int sign;
  } invalid[] = {
    { 0., 0., 0., -4., 2., 1 },           { INFINITY, 0., 0., -4., 2., 1 },
    { 1., NAN, 0., -4., 2., 1 },          { 1., 0., INFINITY, -4., 2., 1 },
    { 1., 0., 0., NAN, 2., 1 },           { 1., 0., 0., -4., 2., 0 },
    { 1., 0., 0., -4., 0., 1 },           { 1., 0., 0., -4., INFINITY, 1 },
    { DBL_MIN, 0., 0., -DBL_MAX, 2., 1 }, /* unrepresentable endpoint */
    { 1., 0., 0., -2.e6, 2., 1 },         /* window exceeds domain */
    { 1., 0., 0., -8., DBL_MIN, 1 },      /* infinite panel count */
    { 1., 0., 0., -8., 1.e-11, 1 },       /* finite count exceeds INT_MAX */
    { DBL_MAX, 0., 0., -4., DBL_MAX, 1 }  /* panel ratio rounds to zero */
  };
  for(size_t i = 0; i < sizeof invalid / sizeof invalid[0]; ++i) {
    double hi;
    int panels;
    test_panel_step = invalid[i].step;
    if(nrpyl_cc_decay_window(
             invalid[i].T, invalid[i].mu_e, invalid[i].eta, invalid[i].sign,
             invalid[i].q, &hi, &panels)
       != ghl_error_nrpyleakage_medium_invalid) {
      ghl_error("Accepted invalid decay window %zu\n", i);
    }
  }
  test_panel_step = 2.0;
}

/* Inputs just outside the accelerated quadrature's calibrated domain must
 * take the scalar path even on hosts with AVX2. Compare the full packet. */
static void check_decay_dispatch_limits(void) {
  const struct {
    double T, mu_e, eta, q, step;
  } cases[] = { { 0.09, 0., 0., -1., 2. }, { 51., 0., 0., -4., 2. },
                { 1., 0., 0., -82., 2. },  { 1., 0., 0., -4., 2.25 },
                { 1., 0., -41., -4., 2. }, { 1., 0., 257., -4., 2. },
                { 1., 257., 0., -4., 2. }, { 1., 254., 0., -4., 2. } };
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    double emission[2], inverse[2], scalar_emission[2], scalar_inverse[2];
    test_panel_step = cases[i].step;
    ghl_abort_if_error(nrpyl_cc_decay_joint_moments(
          cases[i].T, cases[i].mu_e, cases[i].eta, 1, cases[i].q, emission, inverse,
          NULL));
    ghl_abort_if_error(nrpyl_cc_decay_joint_scalar(
          cases[i].T, cases[i].mu_e, cases[i].eta, 1, cases[i].q, scalar_emission,
          scalar_inverse, NULL));
    for(int k = 0; k < 2; ++k) {
      if(!(emission[k] > 0. && inverse[k] > 0.) || emission[k] != scalar_emission[k]
         || inverse[k] != scalar_inverse[k]) {
        ghl_error(
              "Decay dispatch differs from scalar at boundary %zu, moment %d\n", i, k);
      }
    }
  }
  test_panel_step = 2.;
  if(nrpyl_cc_decay_phase_scaled(0., 1.) != 0.
     || nrpyl_cc_decay_phase_scaled(-1., 1.) != 0.) {
    ghl_error("Decay phase space must vanish at or below threshold\n");
  }
}

static void check_decay_failure(void) {
  const double sentinel[2] = { -7.0, -9.0 };
  /* Exercise explicit evaluator failure and invalid normalizations in the
   * inverse-only, joint, and dilute scalar integrations. */
  const struct {
    int order;
    bool corrupt;
    double value;
  } faults[] = { { 2, false, 0. },
                 { 3, false, 0. },
                 { 2, true, NAN },
                 { 2, true, 0. },
                 { 3, true, -1. } };
  for(size_t i = 0; i < sizeof faults / sizeof faults[0]; ++i) {
    rejected_order = faults[i].order;
    return_corrupt_moment = faults[i].corrupt;
    corrupt_moment = faults[i].value;
    double inverse[2], emission[2], material[2];
    memcpy(inverse, sentinel, sizeof inverse);
    memcpy(emission, sentinel, sizeof emission);
    memcpy(material, sentinel, sizeof material);
    if(nrpyl_cc_decay_moments(
             1., 0., 0., 1, -4., nrpyl_cc_decay_inverse_absorption, &inverse[0],
             &inverse[1])
             != ghl_error_nrpyleakage_medium_invalid
       || nrpyl_cc_decay_joint_moments(1., 0., 0., 1, -4., emission, inverse, NULL)
                != ghl_error_nrpyleakage_medium_invalid
       || nrpyl_cc_decay_joint_scalar(1., 0., 0., 1, -4., emission, inverse, material)
                != ghl_error_nrpyleakage_medium_invalid
       || nrpyl_cc_decay_joint_moments(
                1., 1000., 0., 1, -4., emission, inverse, material)
                != ghl_error_nrpyleakage_medium_invalid) {
      ghl_error("Decay accepted an invalid F%d evaluation\n", rejected_order);
    }
    if(memcmp(inverse, sentinel, sizeof inverse)
       || memcmp(emission, sentinel, sizeof emission)
       || memcmp(material, sentinel, sizeof material)) {
      ghl_error(
            "Decay published a partial result after an invalid F%d\n", rejected_order);
    }
  }
  rejected_order = -1;
  return_corrupt_moment = false;
}

static void check_decay_accumulators(void) {
  for(int j = 0; j < 6; ++j) {
    nrpyl_beta_moments sums[3] = { { 1., 2. }, { 3., 4. }, { 5., 6. } };
    double *components[] = { &sums[0].number, &sums[0].energy, &sums[1].number,
                             &sums[1].energy, &sums[2].number, &sums[2].energy };
    *components[j] = INFINITY;
    nrpyl_beta_moments before[3];
    memcpy(before, sums, sizeof sums);
    if(nrpyl_add_decay_pair(1., 0., 0., 1, -4., &sums[0], &sums[1], &sums[2])
             != ghl_error_nrpyleakage_medium_invalid
       || memcmp(before, sums, sizeof sums)) {
      ghl_error("Nonfinite decay accumulator %d was published\n", j);
    }
  }
}

static void check_decay_selection(void) {
  const ghl_nrpyleakage_medium medium = { .use_decay = true };
  for(int sign = -1; sign <= 1; sign += 2) {
    const double q = -4.0 * sign;
    const int species = sign > 0 ? 0 : 1;
    ghl_nrpyleakage_config config = { 0 };
    nrpyl_beta_moments decay[2], capture[2], both[2], absorption[2];
    ghl_abort_if_error(nrpyl_selected_beta_source_moments(
          &config, &medium, 1.0, 0.0, 0.0, 0.0, q, NULL, NULL, &decay[0], &decay[1],
          &absorption[0], &absorption[1]));
    config.beta_nue = config.beta_anue = true;
    ghl_abort_if_error(nrpyl_selected_beta_source_moments(
          &config, NULL, 1.0, 0.0, 0.0, 0.0, q, NULL, NULL, &capture[0], &capture[1],
          &absorption[0], &absorption[1]));
    ghl_abort_if_error(nrpyl_selected_beta_source_moments(
          &config, &medium, 1.0, 0.0, 0.0, 0.0, q, NULL, NULL, &both[0], &both[1],
          &absorption[0], &absorption[1]));
    if(!(decay[species].number > 0.0 && decay[species].energy > 0.0)
       || both[species].number != capture[species].number + decay[species].number
       || both[species].energy != capture[species].energy + decay[species].energy) {
      ghl_error("Scalar decay and capture emission did not add for sign %d\n", sign);
    }
    if(nrpyl_selected_beta_source_moments(
             &config, &medium, NAN, 0.0, 0.0, 0.0, q, NULL, NULL, &both[0], &both[1],
             &absorption[0], &absorption[1])
       == ghl_success) {
      ghl_error("Invalid capture temperature accepted\n");
    }
    config.beta_nue = config.beta_anue = false;
    if(nrpyl_selected_beta_source_moments(
             &config, &medium, NAN, 0.0, 0.0, 0.0, q, NULL, NULL, &both[0], &both[1],
             &absorption[0], &absorption[1])
       != ghl_error_nrpyleakage_medium_invalid) {
      ghl_error("Scalar decay did not propagate invalid temperature\n");
    }
  }
}

int main(void) {
  check_decay_window();
  check_decay_failure();
  check_decay_dispatch_limits();
  check_decay_accumulators();
  check_decay_selection();
  return 0;
}
