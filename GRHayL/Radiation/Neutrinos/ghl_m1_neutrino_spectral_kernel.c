#include "ghl_m1_neutrino_spectral_kernel.h"
#include "ghl_radiation.h"
#include "ghl_nrpyleakage_charged_lepton_mass.h"
#include "ghl_nrpyleakage_quasiparticle.h"
#include <float.h>

/* Integrate in x=E/Tnu. Composite GL16 resolves both Fermi edges. The first
 * CC panel uses x=threshold+t^2 to remove the massive square-root onset.
 * Log accumulation retains cold threshold tails and dilute occupations.
 * A fixed work bound rejects unresolved domains instead of silently falling
 * back to an energy-squared correction. */
enum { spectral_max_panels = 16384 };

static long double softplus(const long double z) {
  return fmaxl(z, 0.0L) + log1pl(expl(-fabsl(z)));
}

static long double log_add(const long double a, const long double b) {
  if(a == -INFINITY) return b;
  if(b == -INFINITY) return a;
  return fmaxl(a, b) + log1pl(expl(-fabsl(a-b)));
}

/* Cancel the common exp(eta) analytically before evaluating dilute spectra. */
static long double log_occupation(const long double x, const double eta) {
  return eta < 0.0 ? -x-log1pl(expl((long double)eta-x))
                   : -softplus(x-eta);
}

static long double log_weight(const double weight) {
  return weight > 0.0 ? logl(weight) : -INFINITY;
}

static long double log_kernel(const ghl_m1_neutrino_spectral_data *d,
                              const double E, const bool charged,
                              const double mass, const int free_target) {
  if(charged) {
    const double phase = nrpyl_cc_phase(E, d->sign, d->reaction_shift_MeV,
                                      mass, free_target);
    if(!isfinite(phase) || phase < 0.0) return NAN;
    if(phase == 0.0) return -INFINITY;
    const long double z = ((long double)E + d->sign * (long double)d->reaction_shift_MeV
                          - d->sign * (long double)d->mu_e_MeV) / d->temperature_MeV;
    const long double population = log_add(
          log_weight(d->target_absorption)-softplus(-z),
          log_weight(d->target_emission)-softplus(z));
    long double value = logl(phase) + population;
#if NRPyLeakage_enable_weak_magnetism_ab
    const double wm = nrpyl_wm_absorption(E, d->sign);
    if(!isfinite(wm) || wm <= 0.0) return NAN;
    value += logl(wm);
#endif
    return value;
  }
  double neutron = 1.0, proton = 1.0;
#if NRPyLeakage_enable_weak_magnetism_sc
  neutron = nrpyl_wm_scattering(E, d->sign, 2);
  proton = nrpyl_wm_scattering(E, d->sign, 1);
#endif
  if(!isfinite(neutron) || neutron <= 0.0 || !isfinite(proton) || proton <= 0.0)
    return NAN;
  const long double nucleons=log_add(log_weight(d->scattering_neutron)+logl(neutron),
                                     log_weight(d->scattering_proton)+logl(proton));
  return 2.0L*logl(E) + log_add(nucleons,log_weight(d->scattering_heavy));
}

/* kind=0: normalization; 1: CC number/energy; 2: scattering energy.
 * All powers of Tnu in the moment measures cancel in the normalized average. */
static ghl_error_codes_t integrate(const ghl_m1_neutrino_spectral_data *d,
                                   const double Tnu, const int kind,
                                   long double out[2]) {
  const double mass = (NRPyLeakage_enable_charged_lepton_mass || d->massive_phase)
                    ? NRPyLeakage_m_e_c2 : 0.0;
  const int free_target = NRPyLeakage_enable_charged_lepton_mass
                       && NRPyLeakage_cc_free_nucleon_kinematics;
  const double threshold = kind == 1 ? nrpyl_cc_threshold(
        d->sign, d->reaction_shift_MeV, mass, free_target) : 0.0;
  const long double lo = (long double)threshold / Tnu;
  const long double edge = kind == 1
        ? d->sign*((long double)d->mu_e_MeV-d->reaction_shift_MeV)/Tnu : -INFINITY;
  const long double width = (long double)d->temperature_MeV / Tnu;
  const long double end = fmaxl(fmaxl(lo, d->eta), fmaxl(edge, 0.0L))+64.0L;
  /* The bound also avoids unresolved double-precision threshold offsets.
   * Material and radiation temperatures remain independent inside kernels. */
  if(!isfinite(lo) || !isfinite(end) || lo < 0.0L || end-lo > 32700.0L
     || end > 1.0e14L || !isfinite(width) || width <= 0.0L)
    return ghl_error_m1_microphysics_failure;
  long double sums[2] = { -INFINITY, -INFINITY };
  long double a = lo;
  int panels = 0;
  while(a < end) {
    if(++panels > spectral_max_panels) return ghl_error_m1_microphysics_failure;
    const bool matter_edge = kind == 1 && a >= edge-32.0L*width
                                              && a < edge+32.0L*width;
    long double b = fminl(end, a + (matter_edge ? fminl(2.0L, width) : 2.0L));
    const long double cuts[3] = { edge-32.0L*width, edge, edge+32.0L*width };
    if(kind == 1)
      for(int i = 0; i < 3; ++i)
        if(cuts[i] > a && cuts[i] < b) b = cuts[i];
    if(!(b > a)) return ghl_error_m1_microphysics_failure;
    const bool square = kind == 1 && a == lo;
    const long double span = b-a;
    const long double half = square ? sqrtl(span)/2.0L : span/2.0L;
    for(int k = 0; k < 8; ++k) {
      for(int side = -1; side <= 1; side += 2) {
        const long double t = half*(1.0L+side*nrpyl_wm_x[k]);
        const long double x = a + (square ? t*t : t);
        const long double jacobian = half*(square ? 2.0L*t : 1.0L);
        const long double energy = (long double)Tnu*x;
        if(!isfinite(energy) || energy > DBL_MAX || energy <= 0.0L)
          return ghl_error_m1_microphysics_failure;
        long double value = logl(jacobian*nrpyl_wm_w[k])
                          + log_occupation(x, d->eta) + 2.0L*logl(x);
        if(kind != 0) {
          const long double kernel = log_kernel(d, (double)energy, kind == 1,
                                                mass, free_target);
          if(isnan(kernel) || kernel == INFINITY) return ghl_error_m1_microphysics_failure;
          value += kernel;
        }
        sums[0] = log_add(sums[0], value);
        sums[1] = log_add(sums[1], value+logl(x));
      }
    }
    a = b;
  }
  if(!isfinite(sums[0]) || !isfinite(sums[1])) return ghl_error_m1_microphysics_failure;
  out[0] = sums[0]; out[1] = sums[1];
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_spectral_log_normalization(
      const ghl_m1_neutrino_spectral_data *d, long double normalization[2]) {
  if(d == NULL || normalization == NULL) return ghl_error_m1_null_pointer;
  if(!isfinite(d->temperature_MeV) || d->temperature_MeV <= 0.0
     || !isfinite(d->eta)) return ghl_error_m1_microphysics_failure;
  return integrate(d, d->temperature_MeV, 0, normalization);
}

ghl_error_codes_t ghl_m1_neutrino_spectral_qp_log_averages(
      const ghl_m1_neutrino_spectral_data *const d, const double Tnu,
      long double averages[2]) {
  if(d == NULL || averages == NULL) return ghl_error_m1_null_pointer;
  if(!d->use_quasiparticle_response || !isfinite(Tnu) || Tnu <= 0.0
     || !isfinite(d->mu_e_MeV) || !isfinite(d->reaction_shift_MeV)
     || !isfinite(d->eta) || (d->sign != 1 && d->sign != -1))
    return ghl_error_m1_microphysics_failure;
  /* Build and validate the finite-density response against the EOS free
   * nucleon fractions; the medium holds explicit m*, mu_kin, and nb_fm3. */
  nrpyl_qp_state qp;
  const ghl_error_codes_t build = nrpyl_qp_build(
        &d->quasiparticles, d->temperature_MeV,
        d->reaction_shift_MeV+d->quasiparticles.mu_n_kin_MeV
                             -d->quasiparticles.mu_p_kin_MeV,
        d->quasiparticle_Xn, d->quasiparticle_Xp, &qp);
  if(build != ghl_success) return build;
  double logs[2];
  const ghl_error_codes_t error = nrpyl_qp_log_averages(
        &qp, d->mu_e_MeV, Tnu, d->eta, d->sign, d->quasiparticles.use_decay,
        logs);
  if(error != ghl_success || !isfinite(logs[0]) || !isfinite(logs[1]))
    return ghl_error_m1_microphysics_failure;
  averages[0] = (long double)logs[0];
  averages[1] = (long double)logs[1];
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_spectral_log_moments(
      const ghl_m1_neutrino_spectral_data *d, const double Tnu,
      long double moments[3]) {
  if(d == NULL || moments == NULL) return ghl_error_m1_null_pointer;
  if(!d->available || !isfinite(Tnu) || Tnu <= 0.0
     || !isfinite(d->temperature_MeV) || d->temperature_MeV <= 0.0
     || !isfinite(d->eta) || !isfinite(d->mu_e_MeV)
     || !isfinite(d->reaction_shift_MeV) || d->sign < -1 || d->sign > 1)
    return ghl_error_m1_microphysics_failure;
  const double weights[5] = { d->target_absorption, d->target_emission,
                              d->scattering_neutron, d->scattering_proton,
                              d->scattering_heavy };
  for(int i = 0; i < 5; ++i)
    if(!isfinite(weights[i]) || weights[i] < 0.0) return ghl_error_m1_microphysics_failure;
  const bool charged = weights[0] > 0.0 || weights[1] > 0.0;
  const bool scattering = weights[2] > 0.0 || weights[3] > 0.0 || weights[4] > 0.0;
  if(charged && d->sign == 0) return ghl_error_m1_microphysics_failure;
  if(charged && NRPyLeakage_enable_charged_lepton_mass
     && NRPyLeakage_cc_free_nucleon_kinematics
     && !((d->sign > 0 ? NRPYL_CC_NEUTRON_MASS : NRPYL_CC_PROTON_MASS)
          - d->sign*d->reaction_shift_MeV > 0.0))
    return ghl_error_m1_microphysics_failure;
  long double result[3] = { -INFINITY, -INFINITY, -INFINITY };
  if(charged || scattering) {
    long double normalization[2], value[2];
    ghl_error_codes_t error = integrate(d, Tnu, 0, normalization);
    if(error != ghl_success) return error;
    if(charged && d->use_quasiparticle_response) {
      /* Unequal-dispersion response already normalizes each momentum node
       * with its own threshold and applies target blocking once. */
      error = ghl_m1_neutrino_spectral_qp_log_averages(d, Tnu, value);
      if(error != ghl_success) return error;
      result[0] = value[0];
      result[1] = value[1];
    } else if(charged) {
      error = integrate(d, Tnu, 1, value);
      if(error != ghl_success) return error;
      result[0] = value[0]-normalization[0];
      result[1] = value[1]-normalization[1];
    }
    if(scattering) {
      error = integrate(d, Tnu, 2, value);
      if(error != ghl_success) return error;
      result[2] = value[1]-normalization[1];
    }
  }
  for(int i = 0; i < 3; ++i) moments[i] = result[i];
  return ghl_success;
}
