// Offline NuRates spectral coefficients with unit target populations.
#define CCTK_HOST
#define CCTK_DEVICE
#include "formulas_beta_iso.hpp"

extern "C" void beta_reference(
      const double energy,
      const double temperature,
      const double mu_e,
      const double gap,
      const double mass,
      const int species,
      double *absorption,
      double *emission) {
  MyEOSParams eos = {};
  eos.nb = 1.;
  eos.yn = eos.yp = .5;
  eos.temp = temperature;
  eos.mu_e = mu_e;
  eos.dm_eff = gap;
  auto options = opacity_params_default_none;
  options.use_dm_eff = true;
  options.use_decay = mass > 0.;
  options.use_beta_low_density_fallback = true;
  options.beta_low_density_nb_threshold = 2.;
  double rates[4];
  AbsOpacitySingleLep(energy, &options, &eos, mass, mu_e, rates);
  *absorption = rates[2 * species] / (.5 * kBS_Beta_Const);
  *emission = rates[2 * species + 1] / (.5 * kBS_Beta_Const);
}
