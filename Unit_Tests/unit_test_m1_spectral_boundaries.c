/* Public spectral range/domain boundaries. These are rejection and atomicity
 * obligations, not substitute numerical references for successful spectra. */
#include "ghl_m1.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_kernel.h"
#include <float.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(x) do { if(!(x)) { fprintf(stderr,"line %d: %s\n",__LINE__,#x); ++failures; } } while(0)

static void check_opacity_ranges(void) {
  const ghl_m1_neutrino_parameters nu = {.transported_spectrum=true};
  ghl_m1_neutrino_rates r = {.species=ghl_m1_neutrino_nux,
    .n_eq=1,.J_eq=3,.mean_energy=3,.kappa_s=.4,.kappa_tr=.4,
    .spectral={.available=true,.temperature_MeV=1,.scattering_heavy=1}};
  ghl_m1_neutrino_opacities out = {.kappa_a_N=-7};
  const ghl_m1_neutrino_opacities sentinel=out;
  /* Finite inputs whose temperature ratio is outside binary64 range. */
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu,&r,DBL_MAX,DBL_MIN,&out)
        ==ghl_error_m1_invalid_state);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu,&r,DBL_MIN,DBL_MAX,&out)
        ==ghl_error_m1_invalid_state);
  /* Active scattering requires actual kernel weights. */
  r.spectral.scattering_heavy=0;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu,&r,6,1,&out)
        ==ghl_error_m1_microphysics_failure);
  r.spectral.scattering_heavy=1;
  /* The exact E^2 law would overflow the physical opacity, not just a
   * dimensionless diagnostic ratio: (DBL_MAX/4)*4^2 > DBL_MAX. */
  r.kappa_s=r.kappa_tr=DBL_MAX/4;
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(&nu,&r,12,1,&out)
        ==ghl_error_m1_invalid_state);
  CHECK(memcmp(&out,&sentinel,sizeof(out))==0);
}

static void check_kernel_domains(void) {
  ghl_m1_neutrino_spectral_data d={.available=true,.temperature_MeV=1,
    .sign=1,.reaction_shift_MeV=1.29333251,.target_absorption=1};
  long double out[3]={7,8,9};
  CHECK(ghl_m1_neutrino_spectral_log_moments(&d,0,out)
        ==ghl_error_m1_microphysics_failure);
  /* The bounded integration domain cannot resolve this Fermi edge. */
  d.eta=DBL_MAX;
  CHECK(ghl_m1_neutrino_spectral_log_moments(&d,1,out)
        ==ghl_error_m1_microphysics_failure);
  CHECK(out[0]==7 && out[1]==8 && out[2]==9);
  d.eta=0; d.use_quasiparticle_response=true;
  /* Opting into a medium model does not authorize inferred EOS inputs. */
  CHECK(ghl_m1_neutrino_spectral_qp_log_averages(&d,1,out)
        ==ghl_error_nrpyleakage_medium_unavailable);
  CHECK(ghl_m1_neutrino_spectral_log_moments(&d,1,out)
        ==ghl_error_nrpyleakage_medium_unavailable);
  CHECK(out[0]==7 && out[1]==8 && out[2]==9);
}

int main(void) {
  check_opacity_ranges();
  check_kernel_domains();
  return failures ? 1 : 0;
}
