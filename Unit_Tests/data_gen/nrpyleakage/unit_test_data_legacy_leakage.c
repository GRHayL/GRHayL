// Link this program against the leakage library from before the interaction switches.
#include <stdio.h>
#include "ghl_eos_functions.h"
#include "ghl_radiation.h"

static ghl_error_codes_t fixed_chemistry(
      const ghl_eos_parameters *eos,
      double rho,
      double ye,
      double temperature,
      double *muhat,
      double *mue,
      double *mup,
      double *mun,
      double *xn,
      double *xp) {
  (void)eos;
  (void)rho;
  (void)ye;
  (void)temperature;
  *muhat = 5.;
  *mue = 2.;
  *mup = 1.;
  *mun = 6.;
  *xn = .7;
  *xp = .2;
  return ghl_success;
}

static int legacy_reference(const double temperature, double values[17]) {
  const ghl_eos_parameters eos = { 0 };
  const ghl_neutrino_optical_depths tau = { 0 };
  ghl_neutrino_opacities single, combined;
  ghl_neutrino_luminosities lum;
  ghl_tabulated_compute_muhat_mue_mup_mun_Xn_Xp_from_T = fixed_chemistry;
  if(NRPyLeakage_compute_neutrino_opacities(&eos, 1.e-5, .1, temperature, &tau, &single)
     || NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms(
           &eos, 1.e-5, .1, temperature, &tau, &combined, &values[15], &values[16])
     || NRPyLeakage_compute_neutrino_luminosities(
           &eos, 1., 1., 0., 0., 1., 0., 1., 1.e-5, .1, temperature, 1., &tau, &lum)) {
    return 1;
  }
  for(int i = 0; i < 2; ++i) {
    values[i] = single.nue[i];
    values[2 + i] = single.anue[i];
    values[4 + i] = single.nux[i];
    values[6 + i] = combined.nue[i];
    values[8 + i] = combined.anue[i];
    values[10 + i] = combined.nux[i];
  }
  values[12] = lum.nue;
  values[13] = lum.anue;
  values[14] = lum.nux;
  return 0;
}


int main(void) {
  const char *names[] = { "nrpyleakage_default_interactions_unperturbed.bin",
                          "nrpyleakage_default_interactions_perturbed.bin" };
  const int count = 1;
  for(int j = 0; j < 2; ++j) {
    double row[18] = { j == 0 ? 3. : 3. * 65. / 64. };
    if(legacy_reference(row[0], row + 1)) {
      return 1;
    }
    FILE *out = fopen(names[j], "wbx");
    if(!out) {
      perror(names[j]);
      return 1;
    }
    const int ok = fwrite(&count, sizeof count, 1, out) == 1
                   && fwrite(row, sizeof row, 1, out) == 1;
    if(fclose(out) || !ok) {
      return 1;
    }
  }
  return 0;
}
