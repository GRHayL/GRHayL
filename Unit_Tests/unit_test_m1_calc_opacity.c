#include "ghl_unit_tests.h"
#include "ghl_radiation.h"
#include "ghl_m1.h"
#include <assert.h>
void test_calc_opacity();

//copied from unit_test_nrpyleakage_optically_thin_gas.c
int main (int argc, char **argv) {
  ghl_error_codes_t initialize_check = ghl_initialize_m1_closure(Minerbo);
  ghl_read_error_codes(initialize_check);

  printf("Run calc opacity test\n");
  test_calc_opacity();
  printf("'unit_test_m1_calc_opacity' assert passed\n");

  return 0;
}

void test_calc_opacity() {
  ghl_eos_parameters eos;
  const int neos = 1;
  const double rho_b_min = 1e-12;
  const double rho_b_max = 1e300;
  const double Gamma_th = 2.0;
  const double rho_ppoly[1] = {0.0};
  const double Gamma_ppoly[1] = {2.0};
  const double k_ppoly0 = 1.0;
  ghl_initialize_hybrid_eos_functions_and_params(
        rho_b_min, rho_b_min, rho_b_max,
        neos, rho_ppoly, Gamma_ppoly,
        k_ppoly0, Gamma_th, &eos);

  const double rho = 1.0;
  const double Y_e = 0.5;
  const double T = 1.0;

  double abs_0[3];
  double abs_1[3];
  double eta_0[3];
  double eta_1[3];
  double scat_0[3];
  double scat_1[3];
  int use_fake_rates = 1;
  ghl_M1_calc_opacity(
      &eos, rho, Y_e, T,
      use_fake_rates,
      1e-3, 2e-3, 3e-3,
      1e3, 2e3, 3e3,
      4e3, 5e3, 6e3,
      abs_0, abs_1, eta_0, eta_1, scat_0, scat_1);

  printf("abs_0 = %g %g %g\n", abs_0[0], abs_0[1], abs_0[2]);
  printf("abs_1 = %g %g %g\n", abs_1[0], abs_1[1], abs_1[2]);
  printf("eta_0 = %g %g %g\n", eta_0[0], eta_0[1], eta_0[2]);
  printf("eta_1 = %g %g %g\n", eta_1[0], eta_1[1], eta_1[2]);
  printf("scat_0 = %g %g %g\n", scat_0[0], scat_0[1], scat_0[2]);
  printf("scat_1 = %g %g %g\n", scat_1[0], scat_1[1], scat_1[2]);

  const double abs_expected[3] = {4e3, 5e3, 3e-3};
  const double eta_expected[3] = {1e-3, 2e-3, 1.5e-9};
  const double scat_expected[3] = {1e3, 2e3, 3e3};

  for (int species = 0; species < 3; ++species) {
    assert(fabs(abs_0[species] - abs_expected[species]) < 1e-12);
    assert(fabs(abs_1[species] - abs_expected[species]) < 1e-12);
    assert(fabs(eta_0[species] - eta_expected[species]) < 1e-12);
    assert(fabs(eta_1[species] - eta_expected[species]) < 1e-12);
    assert(fabs(scat_0[species] - scat_expected[species]) < 1e-12);
    assert(fabs(scat_1[species] - scat_expected[species]) < 1e-12);
  }

} // void test_calc_opacity