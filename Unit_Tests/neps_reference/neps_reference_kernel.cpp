/*
 * Use the external nuX headers to calculate reference values.
 * Provides Fermi-Dirac integrals, the physical constants, and the raw
 * in/out NEPS kernel values per species index (0 nue, 1 anue, 2 nux, 3 anux)
 * for the independent triangular integration in generate_reference.py.
 * This code is compiled only for the test.
 */
#define CCTK_HOST
#define CCTK_DEVICE
#include <cmath>
#include <kernel_nes.hpp>

extern "C" {
double neps_ref_fdi(int order, double eta) {
  if(order == 1) {
    return FDI_p1(eta);
  }
  if(order == 2) {
    return FDI_p2(eta);
  }
  if(order == 3) {
    return FDI_p3(eta);
  }
  return NAN;
}
double neps_ref_A(void) { return kBS_FourPi_hc3; }
double neps_ref_K(void) { return kBS_NEPS_Const; }
void neps_ref_kernels(
      int n,
      const double *lo,
      const double *hi,
      double eta_e,
      double *down,
      double *up) {
  MyEOSParams eos = {};
  eos.temp = 1.0;
  eos.mu_e = eta_e;
  for(int i = 0; i < n; ++i) {
    InelasticScattKernelParams p = {};
    p.omega = lo[i];
    p.omega_prime = hi[i];
    auto k = InelasticScattKernels(&p, &eos);
    for(int s = 0; s < 4; ++s) {
      down[4 * i + s] = k.em[s] / kBS_NEPS_Const;
      up[4 * i + s] = k.abs[s] / kBS_NEPS_Const;
    }
  }
}
}
