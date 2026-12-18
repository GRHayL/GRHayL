// Independent direct NuRates integration over both incident energies.
#define CCTK_DEVICE
#define CCTK_HOST
#include "kernel_brem_BRT06.hpp"
#include "kernel_pair.hpp"

extern "C" void two_energy(
      double T,
      double eta,
      int order,
      const double *x,
      const double *w,
      double *out) {
  MyEOSParams eos = {};
  eos.temp = T;
  eos.mu_e = T * eta;
  eos.nb = 1.e-9 / kBS_Mb; // 10^12 g/cm^3 to baryons/nm^3
  eos.yn = .9;
  eos.yp = .1;
  double norm[2] = {};
  for(int i = 0; i < order; ++i) {
    const double a = T * x[i];
    const double f = 1. / (exp(x[i]) + 1.);
    const double measure = T * w[i] * a * a;
    norm[0] += measure * f;
    norm[1] += measure * f * a;
    for(int j = 0; j < order; ++j) {
      const double b = T * x[j];
      const double g = 1. / (exp(x[j]) + 1.);
      const double weight = measure * T * w[j] * b * b;
      PairKernelParams pair = {};
      pair.omega = a;
      pair.omega_prime = b;
      pair.cos_theta = pair.mu = pair.mu_prime = 1.;
      const double gain
            = PairKernels(&eos, &pair).em[id_nue] * weight * kBS_FourPi_hc3_sqr * 1.e21;
      BremKernelParams brem = {};
      brem.omega = a;
      brem.omega_prime = b;
      const double inverse = BremKernelsBRT06(&brem, &eos).abs[id_nue] * weight
                             * kBS_FourPi_hc3 * f * g / 2.99792458e10;
      for(int k = 0; k < 2; ++k) {
        const double blocked = gain * (1. - .5 * k * f) * (1. - .5 * k * g);
        out[3 * k] += blocked;
        out[3 * k + 1] += blocked * a;
        out[3 * k + 2] += blocked * b;
        // Dividing the quadratic loss by one incident moment leaves one
        // power of the partner amplitude (half or full equilibrium).
        out[6 + 2 * k] += inverse * (.5 + .5 * k);
        out[7 + 2 * k] += inverse * (.5 + .5 * k) * a;
      }
    }
  }
  for(int k = 0; k < 4; ++k) {
    out[6 + k] /= norm[k % 2];
  }
}
