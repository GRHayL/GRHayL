#ifndef GHL_M1_NEUTRINO_FERMI_DIRAC_H_
#define GHL_M1_NEUTRINO_FERMI_DIRAC_H_

#include <stdbool.h>

typedef enum {
  ghl_m1_neutrino_fermi_dirac_success = 0,
  ghl_m1_neutrino_fermi_dirac_invalid_moments = 1,
  ghl_m1_neutrino_fermi_dirac_below_pauli_bound = 2
} ghl_m1_neutrino_fermi_dirac_status_t;

/*
 * Internal bracketed inversion. For equilibrium, target = ln = log(n)
 * and moment returns J. For reconstruction, target is the positive log
 * excess above the Pauli bound and moment returns the temperature ratio.
 * Supply finite inputs, a bracket containing the root, a seed in [lo,hi]
 * and distinct writable outputs. Failure leaves both outputs unchanged.
 */
ghl_m1_neutrino_fermi_dirac_status_t ghl_m1_neutrino_fermi_dirac_invert(
      bool reconstruct,
      double ln,
      double target,
      double lo,
      double mid,
      double hi,
      double *eta,
      double *moment);

/*
 * Private helpers for a massless, isotropic Fermi-Dirac spectral ansatz, not
 * an exact reconstruction of an arbitrary grey radiation distribution.
 * Fk(eta) = integral_0^infinity x^k/(1+exp(x-eta)) dx (unnormalized).
 * Inputs n and J are n_phys/(g A T^3), J_phys/(g A T^4), respectively,
 * with A = 1/[2 pi^2 (hbar c)^3] per helicity and T in energy units.
 * No units, multiplicity, EOS calls or angular closure are hidden here.
 * The status distinguishes invalid or unrepresentable inputs and results
 * from moments below the Pauli lower energy bound at fixed number.
 * Outputs remain unchanged on error. Output pointers must be distinct.
 */
ghl_m1_neutrino_fermi_dirac_status_t
ghl_m1_neutrino_fermi_dirac_integrals(double eta, double *F2, double *F3);
/*
 * Fixed-number equilibrium at the matter temperature (Tnu/T = 1).
 * Vacuum n=0 returns eta=-INFINITY and J=0.
 */
ghl_m1_neutrino_fermi_dirac_status_t
ghl_m1_neutrino_fermi_dirac_equilibrium(double n, double *eta, double *J);
/*
 * Recover Tnu/T and eta from two moments. Vacuum requires both n=J=0,
 * returns Tnu/T=0 and eta=-INFINITY. On the zero-temperature Pauli bound,
 * including roundoff-sized deviations, returns Tnu/T=0, eta=+INFINITY.
 * Thus infinity in eta is an intentional boundary marker, not an error.
 */
ghl_m1_neutrino_fermi_dirac_status_t ghl_m1_neutrino_fermi_dirac_reconstruct(
      double n,
      double J,
      double *temperature_ratio,
      double *eta);
#endif // GHL_M1_NEUTRINO_FERMI_DIRAC_H_
