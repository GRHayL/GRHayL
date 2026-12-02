#include <math.h>

#include <ghl_radiation.h>
#include <ghl_eos_functions.h>
#include <ghl_nrpyleakage_nc_recoil.h>

#ifndef EXPECT_FEATURE_NC
#define EXPECT_FEATURE_NC 0
#endif
#ifndef SMOKE_ALPHA
#define SMOKE_ALPHA 0
#endif

#if NRPyLeakage_enable_nc_recoil_form_factors != EXPECT_FEATURE_NC
#error "installed NC recoil configuration is wrong"
#endif

static ghl_error_codes_t smoke_eos(
      const ghl_eos_parameters *restrict eos,
      double rho,
      double Ye,
      double T,
      double *restrict muhat,
      double *restrict mue,
      double *restrict mup,
      double *restrict mun,
      double *restrict Xn,
      double *restrict Xp) {
  (void)eos;
  (void)rho;
  (void)Ye;
  (void)T;
  *muhat = 0.0;
  *mue = 0.0;
  *mup = 0.0;
  *mun = 0.0;
  *Xn = 0.6;
  *Xp = 0.1;
  return ghl_success;
}

int main(void) {
  double nc[3][2][2];
#if NRPyLeakage_enable_nc_recoil_form_factors
  if(NRPyLeakage_compute_nc_recoil_factors(10.0, 0.0, 0.0, nc) != ghl_success
     || !(nc[0][0][0] > nc[1][0][0])) {
    return 9;
  }
#else
  if(NRPyLeakage_compute_nc_recoil_factors(10.0, 0.0, 0.0, nc)
     != ghl_error_nrpyleakage_blocking) {
    return 9;
  }
#endif
  double fermi = 0.0;
  if(NRPyLeakage_Fermi_Dirac_integrals(2, 0.0, &fermi) != ghl_success) {
    return 1;
  }
  if(!(fermi > 0.0)) {
    return 2;
  }
  ghl_nrpyleakage_config config = NRPyLeakage_default_config();
  if(config.alpha_scattering || config.nc_recoil) {
    return 5;
  }
  ghl_nrpyleakage_medium medium = { 0 };
  medium.use_alpha_scattering = true;
  medium.has_X_a = true;
  medium.X_a = 0.2;
  ghl_eos_parameters eos = { 0 };
  ghl_neutrino_optical_depths tau = { 0 };
  ghl_neutrino_opacities off, selected;
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = smoke_eos;
  const double rho = 1.e12 / NRPyLeakage_units_geom_to_cgs_D;
  if(NRPyLeakage_compute_neutrino_opacities_with_config(
           &config, &medium, &eos, rho, 0.1, 10.0, &tau, &off)) {
    return 6;
  }
  config.alpha_scattering = SMOKE_ALPHA;
  if(NRPyLeakage_compute_neutrino_opacities_with_config(
           &config, &medium, &eos, rho, 0.1, 10.0, &tau, &selected)) {
    return 7;
  }
  if(SMOKE_ALPHA ? !(selected.nux[1] > off.nux[1]) : selected.nux[1] != off.nux[1]) {
    return 8;
  }
  config.nc_recoil = true;
  ghl_neutrino_opacities corrected = selected;
  const ghl_error_codes_t recoil = NRPyLeakage_compute_neutrino_opacities_with_config(
        &config, &medium, &eos, rho, 0.1, 10.0, &tau, &corrected);
  if(EXPECT_FEATURE_NC ? recoil != ghl_success || corrected.nux[1] == selected.nux[1]
                       : recoil != ghl_error_nrpyleakage_blocking
                               || corrected.nux[1] != selected.nux[1]) {
    return 10;
  }
  return 0;
}
