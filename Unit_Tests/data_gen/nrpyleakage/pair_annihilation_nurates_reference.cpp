// Offline quadrature of the nuX_NuRates isotropic electron-pair kernel.
#define CCTK_HOST
#define CCTK_DEVICE
#include "kernel_pair.hpp"

#include <iomanip>
#include <iostream>
#include <vector>

int main() {
  MyEOSParams eos = {};
  if (!(std::cin >> eos.temp >> eos.mu_e))
    return 1;
  struct Bin { double energy, phase_weight, occupation; };
  std::vector<Bin> bins;
  double energy, weight, occupation;
  while (std::cin >> energy >> weight >> occupation) {
    bins.push_back({energy, weight * energy * energy, occupation});
  }
  if (bins.empty() || !std::cin.eof())
    return 1;

  long double number = 0.0L, total_energy = 0.0L;
  // Each phase space uses nm. Convert the integrated nm^-3 s^-1 to cm^-3 s^-1.
  const double phase = kBS_FourPi_hc3 * kBS_FourPi_hc3 * 1.e21;
  for (const auto &a : bins) {
    for (const auto &b : bins) {
      PairKernelParams params = {};
      params.omega = a.energy;
      params.omega_prime = b.energy;
      params.cos_theta = params.mu = params.mu_prime = 1.0;
      const auto kernel = PairKernels(&eos, &params);
      const double gain = (1.0 - a.occupation) * (1.0 - b.occupation) * kernel.em[id_nue];
      const double loss = a.occupation * b.occupation * kernel.abs[id_nue];
      const long double net = (gain - loss) * phase * a.phase_weight * b.phase_weight;
      number += net;
      total_energy += net * (a.energy + b.energy);
    }
  }
  std::cout << std::setprecision(17) << number << ' ' << total_energy << '\n';
  return 0;
}
