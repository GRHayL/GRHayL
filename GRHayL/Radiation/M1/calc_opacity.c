#include "ghl.h"
#include "ghl_radiation.h"

#include <assert.h>
#include <float.h>
#include <math.h>

enum { GHL_M1_NSPECIES = 3 };

/*
 * Set use_fake_rates to zero to use NRPyLeakage. Set it to one for tests
 * using the explicit values below, one entry per species and energy group.
 */
void ghl_M1_calc_opacity(
    const ghl_eos_parameters *restrict eos,
    const double rho,
    const double Y_e,
    const double T,
    const int use_fake_rates,
    const double eta_nue,
    const double eta_anue,
    const double eta_nux,
    const double kappa_scat_nue,
    const double kappa_scat_anue,
    const double kappa_scat_nux,
    const double kappa_abs_nue,
    const double kappa_abs_anue,
    const double kappa_abs_nux,
    double abs_0[GHL_M1_NSPECIES],
    double abs_1[GHL_M1_NSPECIES],
    double eta_0[GHL_M1_NSPECIES],
    double eta_1[GHL_M1_NSPECIES],
    double scat_0[GHL_M1_NSPECIES],
    double scat_1[GHL_M1_NSPECIES]) {
    assert(eos != NULL);
    assert(abs_0 != NULL);
    assert(abs_1 != NULL);
    assert(eta_0 != NULL);
    assert(eta_1 != NULL);
    assert(scat_0 != NULL);
    assert(scat_1 != NULL);

    if (use_fake_rates) {
        const double eta[GHL_M1_NSPECIES] = {eta_nue, eta_anue, eta_nux};
        const double kappa_scat[GHL_M1_NSPECIES] = {
            kappa_scat_nue, kappa_scat_anue, kappa_scat_nux
        };
        const double kappa_abs[GHL_M1_NSPECIES] = {
            kappa_abs_nue, kappa_abs_anue, kappa_abs_nux
        };

        for (int species = 0; species < GHL_M1_NSPECIES; ++species) {
            const double absorption = rho * kappa_abs[species];
            const double scattering = rho * kappa_scat[species];
            const double total = absorption + scattering;

            /*
             * This is the THC FakeRates Kirchhoff construction.  Electron
             * species retain their supplied absorption opacity; their
             * equilibrium density is eta/(rho*kappa_abs), with THC's unit
             * fallback when absorption is zero.  Heavy-lepton absorption is
             * reconstructed from its emission and unit equilibrium density.
             */
            const double density = (kappa_abs[species] > 0.0 &&
                                    rho * kappa_abs[species] >
                                        DBL_EPSILON * fmax(1.0, fabs(eta[species])))
                                       ? eta[species] / kappa_abs[species]
                                       : 1.0;
            const double emission = rho * eta[species];

            abs_0[species] = (species == 2) ? emission : absorption;
            abs_1[species] = (species == 2) ? emission : absorption;
            eta_0[species] = abs_0[species] * density;
            eta_1[species] = abs_1[species] * density;
            scat_0[species] = total - absorption;
            scat_1[species] = total - absorption;
        }
        return;
    }

    ghl_neutrino_optical_depths tau = {0};
    for (int group = 0; group < 2; ++group) {
        tau.nue[group] = 1.0e10;
        tau.anue[group] = 1.0e10;
        tau.nux[group] = 1.0e10;
    }

    ghl_neutrino_opacities kappa = {0};
    ghl_neutrino_opacities kappa_abs = {0};
    NRPyLeakage_compute_neutrino_opacities(eos, rho, Y_e, T, &tau, &kappa);
    NRPyLeakage_compute_neutrino_absorption_and_scattering_opacities(
        eos, rho, Y_e, T, &tau, &kappa_abs, &(ghl_neutrino_opacities){0});

    double nudens_0[GHL_M1_NSPECIES] = {0.0};
    double nudens_1[GHL_M1_NSPECIES] = {0.0};
    ghl_calc_neutrino_densities(eos, rho, Y_e, T, nudens_0, nudens_1);

    const double *total[2][GHL_M1_NSPECIES] = {
        {kappa.nue, kappa.anue, kappa.nux},
        {kappa.nue + 1, kappa.anue + 1, kappa.nux + 1}
    };
    const double *absorption[2][GHL_M1_NSPECIES] = {
        {kappa_abs.nue, kappa_abs.anue, kappa_abs.nux},
        {kappa_abs.nue + 1, kappa_abs.anue + 1, kappa_abs.nux + 1}
    };
    for (int species = 0; species < GHL_M1_NSPECIES; ++species) {
        abs_0[species] = *absorption[0][species];
        abs_1[species] = *absorption[1][species];
        scat_0[species] = *total[0][species] - abs_0[species];
        scat_1[species] = *total[1][species] - abs_1[species];
        eta_0[species] = abs_0[species] * nudens_0[species];
        eta_1[species] = abs_1[species] * nudens_1[species];
    }
}
