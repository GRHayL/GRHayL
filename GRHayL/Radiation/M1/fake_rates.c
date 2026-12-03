#include "ghl_unit_tests.h"
#include "ghl_m1.h"
#include "ghl_radiation.h"

#include <float.h>
#include <math.h>

typedef struct ghl_fake_rates {
    double eta_nue_;
    double eta_nua_;
    double eta_nux_;
    double kappa_abs_nue_;
    double kappa_abs_nua_;
    double kappa_scat_nue_;
    double kappa_scat_nua_;
    double kappa_scat_nux_;
    double avg_atomic_mass_;
    double avg_baryon_mass_;
} ghl_fake_rates;

static double equilibrium_density(const double rho,
                                  const double eta,
                                  const double kappa_abs) {
    const double denom = rho * kappa_abs;
    const double scale = fmax(1.0, fabs(rho * eta));

    if (denom > DBL_EPSILON * scale && kappa_abs > 0.0) {
        return eta / kappa_abs;
    }
    return 1.0;
}

int NeutrinoEmissionFake(const ghl_fake_rates *rates,
                         const double rho,
                         const double temp,
                         const double Y_e,
                         double *R_nue, double *R_nua, double *R_nux,
                         double *Q_nue, double *Q_nua, double *Q_nux) {
    (void)temp;
    (void)Y_e;
    if (!R_nue || !R_nua || !R_nux || !Q_nue || !Q_nua || !Q_nux) {
        return 1;
    }

    *R_nue = rho * rates->eta_nue_;
    *R_nua = rho * rates->eta_nua_;
    *R_nux = rho * rates->eta_nux_;
    *Q_nue = *R_nue;
    *Q_nua = *R_nua;
    *Q_nux = *R_nux;
    return 0;
}

int NeutrinoOpacityFake(const ghl_fake_rates *rates,
                        const double rho,
                        const double temp,
                        const double Y_e,
                        ghl_neutrino_opacities *opacity) {
    (void)temp;
    (void)Y_e;
    if (!opacity) {
        return 1;
    }

    for (int i = 0; i < 2; ++i) {
        opacity->nue[i] = rho * (rates->kappa_scat_nue_ + rates->kappa_abs_nue_);
        opacity->anue[i] = rho * (rates->kappa_scat_nua_ + rates->kappa_abs_nua_);
        opacity->nux[i] = rho * rates->kappa_scat_nux_;
    }
    return 0;
}

int NeutrinoAbsorptionRateFake(const ghl_fake_rates *rates,
                               const double rho,
                               const double temp,
                               const double Y_e,
                               ghl_neutrino_opacities *absorption) {
    (void)temp;
    (void)Y_e;
    if (!absorption) {
        return 1;
    }

    for (int i = 0; i < 2; ++i) {
        absorption->nue[i] = rho * rates->kappa_abs_nue_;
        absorption->anue[i] = rho * rates->kappa_abs_nua_;
        absorption->nux[i] = 0.0;
    }
    return 0;
}

int NeutrinoDensityFake(const ghl_fake_rates *rates,
                        const double rho,
                        const double temp,
                        const double Y_e,
                        double *num_nue, double *num_nua, double *num_nux,
                        double *ene_nue, double *ene_nua, double *ene_nux) {
    (void)temp;
    (void)Y_e;
    if (!num_nue || !num_nua || !num_nux || !ene_nue || !ene_nua || !ene_nux) {
        return 1;
    }

    *num_nue = equilibrium_density(rho, rates->eta_nue_, rates->kappa_abs_nue_);
    *ene_nue = *num_nue;
    *num_nua = equilibrium_density(rho, rates->eta_nua_, rates->kappa_abs_nua_);
    *ene_nua = *num_nua;
    *num_nux = 1.0;
    *ene_nux = 1.0;
    return 0;
}

int WeakEquilibriumFake(const ghl_fake_rates *rates,
                        const double rho,
                        const double temp,
                        const double Y_e,
                        const double num_nue, const double num_nua,
                        const double num_nux, const double ene_nue,
                        const double ene_nua, const double ene_nux,
                        double *temp_eq, double *ye_eq,
                        double *num_nue_eq, double *num_nua_eq, double *num_nux_eq,
                        double *ene_nue_eq, double *ene_nua_eq, double *ene_nux_eq) {
    (void)num_nue;
    (void)num_nua;
    (void)num_nux;
    (void)ene_nue;
    (void)ene_nua;
    (void)ene_nux;
    if (!temp_eq || !ye_eq) {
        return 1;
    }

    *temp_eq = temp;
    *ye_eq = Y_e;
    return NeutrinoDensityFake(rates, rho, *temp_eq, *ye_eq,
                               num_nue_eq, num_nua_eq, num_nux_eq,
                               ene_nue_eq, ene_nua_eq, ene_nux_eq);
}

int AverageAtomicMassFake(const ghl_fake_rates *rates,
                          const double rho,
                          const double temp,
                          const double Y_e,
                          double *Abar) {
    (void)rho;
    (void)temp;
    (void)Y_e;
    if (!Abar) {
        return 1;
    }

    *Abar = rates->avg_atomic_mass_;
    return 0;
}

double AverageBaryonMassFake(const ghl_fake_rates *rates) {
    return rates->avg_baryon_mass_;
}