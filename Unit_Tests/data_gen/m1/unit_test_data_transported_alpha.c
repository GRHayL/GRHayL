// Reconstruct the transported alpha panel from the material provider and
// the quadratic energy dependence of matched point-alpha scattering.
#include "ghl_m1.h"
#include "ghl_m1_neutrino_rate_backend.h"
#include "ghl_neutrino_rate_provider.h"
#include "ghl_radiation.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>

int main(void) {
  const double temperatures[] = { 2., 5., 10. };
  const double ratios[] = { .5, .8, 1., 1.5, 2. };
  const ghl_nrpyleakage_medium medium = {
    .use_alpha_scattering = true, .has_X_a = true, .X_a = .1, .disable_nc_recoil = true
  };
  const double rho = 1.e12 / NRPyLeakage_units_geom_to_cgs_D;
  double rows[15][4];
  for(int i = 0; i < 3; ++i) {
    ghl_m1_neutrino_rates rates[3];
    double mismatch[3];
    bool valid[3];
    if(ghl_m1_neutrino_rate_backend_assemble_with_medium(
             &medium, false, ghl_neutrino_rate_channel_coherent_targets, 4., rho,
             temperatures[i], .2, 0., 0., 0., 0., .6, .2, rates, mismatch, valid)
       || !isfinite(rates[0].kappa_s) || rates[0].kappa_s <= 0.) {
      return 1;
    }
    for(int j = 0; j < 5; ++j) {
      double *row = rows[5 * i + j];
      row[0] = temperatures[i];
      row[1] = ratios[j];
      row[2] = rates[0].kappa_s;
      // Material and transported values have the same cross-section
      // normalization. Dilation by r multiplies their second moment by r^2.
      row[3] = ratios[j] * ratios[j];
    }
  }
  const unsigned short one = 1;
  if(*(const unsigned char *)&one != 1 || sizeof(double) != 8) {
    fprintf(stderr, "This export requires little-endian binary64.\n");
    return 1;
  }
  FILE *out = fopen("transported_alpha_nulib_comparison.bin", "wbx");
  if(!out) {
    perror("transported_alpha_nulib_comparison.bin");
    return 1;
  }
  const uint64_t count = 15;
  const int ok = fwrite("GHLTNL01", 1, 8, out) == 8
                 && fwrite(&count, sizeof count, 1, out) == 1
                 && fwrite(rows, sizeof rows, 1, out) == 1;
  return fclose(out) != 0 || !ok;
}
