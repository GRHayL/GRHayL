#include <math.h>

#include <ghl_radiation.h>
#include <ghl_nrpyleakage_charged_lepton_mass.h>
#include <ghl_nrpyleakage_weak_magnetism.h>

#if NRPyLeakage_enable_weak_magnetism_ab != 1
#error "installed charged-current weak-magnetism configuration is wrong"
#endif
#if NRPyLeakage_enable_weak_magnetism_sc != 1
#error "installed weak-magnetism scattering configuration is wrong"
#endif
#if NRPyLeakage_enable_charged_lepton_mass != 1
#error "installed charged-lepton-mass configuration is wrong"
#endif

int main(void) {
  double fermi = 0.0;
  double number = 0.0;
  double energy = 0.0;
  if(NRPyLeakage_Fermi_Dirac_integrals(2, 0.0, &fermi) != ghl_success)
    return 1;
  if(!(fermi > 0.0)
     || !(nrpyl_wm_absorption(20.0, 1) > 0.0)
     || !(nrpyl_wm_scattering(20.0, 1, 1) > 0.0))
    return 2;
  if(nrpyl_cc_massive_moments(5.0, 0.0, 0.0, 1, 0.0, 0,
                              &number, &energy) != ghl_success)
    return 3;
  if(!isfinite(number) || !isfinite(energy) || !(number > 0.0) || !(energy > 0.0))
    return 4;
  return 0;
}
