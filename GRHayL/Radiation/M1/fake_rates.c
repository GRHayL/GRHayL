#include "ghl_unit_tests.h"
#include "ghl_m1.h"
#include <assert.h>

#include "ghl_radiation.h"

// C++ test helper for supplying constant fake neutrino rates to GRHayL tests.
// GRHayL's ghl_neutrino_opacities stores two opacity entries per species;
// these methods map kappa_0 to [0] and kappa_1 to [1].
struct ghl_fake_rates {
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

    ghl_fake_rates(const double eta_nue,
                   const double eta_nua,
                   const double eta_nux,
                   const double kappa_abs_nue,
                   const double kappa_abs_nua,
                   const double kappa_scat_nue,
                   const double kappa_scat_nua,
                   const double kappa_scat_nux,
                   const double avg_atomic_mass,
                   const double avg_baryon_mass = 1.0)
        : eta_nue_(eta_nue),
          eta_nua_(eta_nua),
          eta_nux_(eta_nux),
          kappa_abs_nue_(kappa_abs_nue),
          kappa_abs_nua_(kappa_abs_nua),
          kappa_scat_nue_(kappa_scat_nue),
          kappa_scat_nua_(kappa_scat_nua),
          kappa_scat_nux_(kappa_scat_nux),
          avg_atomic_mass_(avg_atomic_mass),
          avg_baryon_mass_(avg_baryon_mass) {}

    int NeutrinoEmissionFake(const double rho,
                             const double temp,
                             const double Y_e,
                             double *R_nue,
                             double *R_nua,
                             double *R_nux,
                             double *Q_nue,
                             double *Q_nua,
                             double *Q_nux) const {
        (void)temp;
        (void)Y_e;
        if (!R_nue || !R_nua || !R_nux || !Q_nue || !Q_nua || !Q_nux) {
            return 1;
        }
        *R_nue = rho * eta_nue_;
        *R_nua = rho * eta_nua_;
        *R_nux = rho * eta_nux_;
        *Q_nue = rho * eta_nue_;
        *Q_nua = rho * eta_nua_;
        *Q_nux = rho * eta_nux_;
        return 0;
    }

    int NeutrinoOpacityFake(const double rho,
                            const double temp,
                            const double Y_e,
                            ghl_neutrino_opacities *opacity) const {
        (void)temp;
        (void)Y_e;
        if (!opacity) {
            return 1;
        }
        opacity->nue[0] = rho * (kappa_scat_nue_ + kappa_abs_nue_);
        opacity->nue[1] = rho * (kappa_scat_nue_ + kappa_abs_nue_);
        opacity->anue[0] = rho * (kappa_scat_nua_ + kappa_abs_nua_);
        opacity->anue[1] = rho * (kappa_scat_nua_ + kappa_abs_nua_);
        opacity->nux[0] = rho * kappa_scat_nux_;
        opacity->nux[1] = rho * kappa_scat_nux_;
        return 0;
    }

    int NeutrinoAbsorptionRateFake(const double rho,
                                   const double temp,
                                   const double Y_e,
                                   ghl_neutrino_opacities *absorption) const {
        (void)temp;
        (void)Y_e;
        if (!absorption) {
            return 1;
        }
        absorption->nue[0] = rho * kappa_abs_nue_;
        absorption->nue[1] = rho * kappa_abs_nue_;
        absorption->anue[0] = rho * kappa_abs_nua_;
        absorption->anue[1] = rho * kappa_abs_nua_;
        absorption->nux[0] = 0.0;
        absorption->nux[1] = 0.0;
        return 0;
    }

    int NeutrinoDensityFake(const double rho,
                            const double temp,
                            const double Y_e,
                            double *num_nue,
                            double *num_nua,
                            double *num_nux,
                            double *ene_nue,
                            double *ene_nua,
                            double *ene_nux) const {
        (void)temp;
        (void)Y_e;
        if (!num_nue || !num_nua || !num_nux ||
            !ene_nue || !ene_nua || !ene_nux) {
            return 1;
        }

        *num_nue = equilibrium_density(rho, eta_nue_, kappa_abs_nue_);
        *ene_nue = *num_nue;
        *num_nua = equilibrium_density(rho, eta_nua_, kappa_abs_nua_);
        *ene_nua = *num_nua;
        *num_nux = 1.0;
        *ene_nux = 1.0;
        return 0;
    }

    int WeakEquilibriumFake(const double rho,
                            const double temp,
                            const double Y_e,
                            const double num_nue,
                            const double num_nua,
                            const double num_nux,
                            const double ene_nue,
                            const double ene_nua,
                            const double ene_nux,
                            double *temp_eq,
                            double *ye_eq,
                            double *num_nue_eq,
                            double *num_nua_eq,
                            double *num_nux_eq,
                            double *ene_nue_eq,
                            double *ene_nua_eq,
                            double *ene_nux_eq) const {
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
        return NeutrinoDensityFake(rho, *temp_eq, *ye_eq,
                                   num_nue_eq, num_nua_eq, num_nux_eq,
                                   ene_nue_eq, ene_nua_eq, ene_nux_eq);
    }

    int AverageAtomicMassFake(const double rho,
                              const double temp,
                              const double Y_e,
                              double *Abar) const {
        (void)rho;
        (void)temp;
        (void)Y_e;
        if (!Abar) {
            return 1;
        }
        *Abar = avg_atomic_mass_;
        return 0;
    }

    double AverageBaryonMassFake() const {
        return avg_baryon_mass_;
    }

private:
    static double equilibrium_density(const double rho,
                                      const double eta,
                                      const double kappa_abs) {
        // The fake emission and absorption rates both carry a factor of rho,
        // so it cancels in their equilibrium ratio. Use a finite fallback when
        // the absorption rate is effectively zero.
        const double denom = rho * kappa_abs;
        const double scale = std::max(1.0, std::abs(rho * eta));
        if (denom > std::numeric_limits<double>::epsilon() * scale &&
            kappa_abs > 0.0) {
            return eta / kappa_abs;
        }
        return 1.0;
    }
};

#endif // GHL_FAKE_RATES_HPP
