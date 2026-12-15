#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_fermi_dirac.h"
#include "ghl_m1.h"
#include <fenv.h>
#include <float.h>
#include <math.h>

/* Independent FD integrals: adaptive Simpson on x=t/(1-t), without
 * production opacity scaling or fitted FD functions. Test-only integration
 * verifies the E^2 model; no integration remains in the production API.
 * Cancel exp(eta) for dilute spectra; it cancels in every expected ratio. */
static long double weight(long double t, int power, long double eta) {
  if(t <= 0.0L || t >= 1.0L) {
    return 0.0L;
  }
  const long double x = t / (1.0L - t);
  const long double log_occ
        = eta < 0.0L ? -x - log1pl(expl(eta - x))
                     : -fmaxl(x - eta, 0.0L) - log1pl(expl(-fabsl(x - eta)));
  return expl(power * logl(x) + log_occ - 2.0L * log1pl(-t));
}

static long double integrate(
      long double a,
      long double b,
      long double fa,
      long double fm,
      long double fb,
      long double whole,
      long double tolerance,
      int power,
      long double eta) {
  const long double m = (a + b) / 2.0L, l = (a + m) / 2.0L, r = (m + b) / 2.0L;
  if(l == a || r == b) {
    return NAN;
  }
  const long double fl = weight(l, power, eta), fr = weight(r, power, eta);
  const long double left = (m - a) * (fa + 4.0L * fl + fm) / 6.0L;
  const long double right = (b - m) * (fm + 4.0L * fr + fb) / 6.0L;
  const long double difference = left + right - whole;
  if(fabsl(difference) <= 15.0L * tolerance) {
    return left + right + difference / 15.0L;
  }
  return integrate(a, m, fa, fl, fm, left, tolerance / 2.0L, power, eta)
         + integrate(m, b, fm, fr, fb, right, tolerance / 2.0L, power, eta);
}

static long double fd(int power, long double eta) {
  /* Split at x=eta when present so the narrow occupied region of eta=500
   * cannot be missed by an initially coarse transformed quadrature. */
  const long double edge = eta > 0.0L ? eta / (1.0L + eta) : 0.5L;
  const long double cuts[] = { 0.0L, edge, 1.0L };
  long double result = 0.0L;
  for(int i = 0; i < 2; ++i) {
    const long double a = cuts[i], b = cuts[i + 1], m = (a + b) / 2.0L;
    const long double fa = weight(a, power, eta), fm = weight(m, power, eta),
                      fb = weight(b, power, eta);
    const long double whole = (b - a) * (fa + 4.0L * fm + fb) / 6.0L;
    /* 2e-12 is the pre-existing spectral-test accuracy target; resolve the
     * independent integral more tightly before testing the production path. */
    result += integrate(
          a, b, fa, fm, fb, whole, 2.e-14L * fmaxl(1.0L, fabsl(whole)), power, eta);
  }
  return result;
}

/* A failed spectral inversion must preserve both output slots, including
 * when a caller accidentally supplies the same slot for both results. */
static int check_fd_invalid_inputs(void) {
  double first = 17.0, second = 19.0;
  const ghl_m1_neutrino_fermi_dirac_status_t invalid
        = ghl_m1_neutrino_fermi_dirac_invalid_moments;
  double *const slots[][2] = { { NULL, &second }, { &first, NULL }, { &first, &first } };
  for(size_t slot = 0; slot < sizeof slots / sizeof slots[0]; ++slot) {
    double *const left = slots[slot][0], *const right = slots[slot][1];
    if(ghl_m1_neutrino_fermi_dirac_integrals(0.0, left, right) != invalid
       || ghl_m1_neutrino_fermi_dirac_equilibrium(1.0, left, right) != invalid
       || ghl_m1_neutrino_fermi_dirac_reconstruct(1.0, 3.0, left, right) != invalid) {
      ghl_warn("FD routines accepted invalid output slots %zu\n", slot);
      return 1;
    }
  }

  const double bad[] = { NAN, -INFINITY, -1.0 };
  for(size_t i = 0; i < sizeof bad / sizeof bad[0]; ++i) {
    if(ghl_m1_neutrino_fermi_dirac_equilibrium(bad[i], &first, &second) != invalid
       || ghl_m1_neutrino_fermi_dirac_reconstruct(bad[i], 3.0, &first, &second)
                != invalid
       || ghl_m1_neutrino_fermi_dirac_reconstruct(1.0, bad[i], &first, &second)
                != invalid) {
      ghl_warn("FD routines accepted invalid moment %g\n", bad[i]);
      return 1;
    }
  }

  /* eta^3 still fits at 1e80, while eta^4 overflows. At DBL_MAX both
   * moments overflow. A very dilute, energetic spectrum can also have
   * a temperature ratio too large to represent. */
  if(ghl_m1_neutrino_fermi_dirac_integrals(1.e80, &first, &second) != invalid
     || ghl_m1_neutrino_fermi_dirac_integrals(DBL_MAX, &first, &second) != invalid
     || ghl_m1_neutrino_fermi_dirac_equilibrium(DBL_MAX, &first, &second) != invalid
     || ghl_m1_neutrino_fermi_dirac_reconstruct(DBL_MIN, DBL_MAX, &first, &second)
              != invalid
     || ghl_m1_neutrino_fermi_dirac_reconstruct(1.0, 0.0, &first, &second)
              != ghl_m1_neutrino_fermi_dirac_below_pauli_bound
     || first != 17.0 || second != 19.0) {
    ghl_warn("FD routines failed the range or output-preservation checks\n");
    return 1;
  }
  return 0;
}

static int check_fd_energy_range(void) {
#if FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024
  /* Here F2 ~ eta^3/3 and F3 ~ eta^4/4. The two inputs
   * straddle overflow in F3 while F2 is representable in both. */
  const double below = 1.4 * 0x1p256, above = 1.43 * 0x1p256;
  const double above_number = (above / 3.0) * above * above;
  double number = 0.0, energy = 0.0;
  if(ghl_m1_neutrino_fermi_dirac_integrals(below, &number, &energy)
           != ghl_m1_neutrino_fermi_dirac_success
     || !(energy > 0.95 * DBL_MAX && isfinite(energy))) {
    ghl_warn("FD integral rejected representable F3 near overflow\n");
    return 1;
  }
  double recovered_eta, recovered_energy;
  if(ghl_m1_neutrino_fermi_dirac_equilibrium(number, &recovered_eta, &recovered_energy)
           != ghl_m1_neutrino_fermi_dirac_success
     || fabs(recovered_energy / energy - 1.0) > 1.e-12) {
    ghl_warn("FD equilibrium did not recover a representable F3 near overflow\n");
    return 1;
  }
  const int saved_rounding = fegetround();
  if(saved_rounding >= 0 && fesetround(FE_DOWNWARD) == 0) {
    const ghl_m1_neutrino_fermi_dirac_status_t integral_status
          = ghl_m1_neutrino_fermi_dirac_integrals(above, &number, &energy);
    const double saved_energy = recovered_energy, saved_eta = recovered_eta;
    const ghl_m1_neutrino_fermi_dirac_status_t equilibrium_status
          = ghl_m1_neutrino_fermi_dirac_equilibrium(
                above_number, &recovered_eta, &recovered_energy);
    if(fesetround(saved_rounding) != 0
       || integral_status != ghl_m1_neutrino_fermi_dirac_invalid_moments
       || equilibrium_status != ghl_m1_neutrino_fermi_dirac_invalid_moments
       || recovered_eta != saved_eta || recovered_energy != saved_energy) {
      ghl_warn("FD routines accepted overflow with downward rounding\n");
      return 1;
    }
  }
#endif
  return 0;
}

static int check_fd_brackets(void) {
  /* Even 80 halvings of this loose bracket leave the upper endpoint
   * far from the order-one solution. */
  double eta = 7., energy = 11.;
  if(ghl_m1_neutrino_fermi_dirac_invert(false, 0., 0., -1., 1.e40, 1.e40, &eta, &energy)
           != ghl_m1_neutrino_fermi_dirac_invalid_moments
     || eta != 7. || energy != 11.) {
    ghl_warn("Unconverged FD inversion published a result\n");
    return 1;
  }
  /* F2(1) > 1, so the root for log(F2) = 0 lies below both adjacent
   * bounds. Bisection rounds back to 1 and cannot reduce the residual. */
  if(ghl_m1_neutrino_fermi_dirac_invert(
           false, 0., 0., nextafter(1., 0.), 1., 1., &eta, &energy)
           != ghl_m1_neutrino_fermi_dirac_invalid_moments
     || eta != 7. || energy != 11.) {
    ghl_warn("Stalled FD inversion accepted an unresolved residual or changed output\n");
    return 1;
  }
  /* Start at the classical lower bound for a highly degenerate gas.
   * Periodic bisection should recover the Sommerfeld limit. */
  const double ln = log(1.e60);
  const double edge = cbrt(3.e60);
  if(ghl_m1_neutrino_fermi_dirac_invert(
           false, ln, ln, ln - log(2.), ln - log(2.), 2. * edge, &eta, &energy)
           != ghl_m1_neutrino_fermi_dirac_success
     || fabs(eta / edge - 1.) > 512. * DBL_EPSILON
     || fabs(energy / pow(edge, 4.) - .25) > 512. * DBL_EPSILON) {
    ghl_warn("FD inversion failed from the classical lower bound\n");
    return 1;
  }
  return 0;
}

static int check_fd_limits(void) {
  double eta = 7.0, J = 11.0, theta = 13.0;
  if(ghl_m1_neutrino_fermi_dirac_equilibrium(0.0, &eta, &J)
           != ghl_m1_neutrino_fermi_dirac_success
     || eta != -INFINITY || J != 0.0) {
    ghl_warn(
          "Fermi–Dirac vacuum equilibrium must have zero energy and negative "
          "infinite degeneracy\n");
    return 1;
  }
  if(ghl_m1_neutrino_fermi_dirac_reconstruct(0.0, 0.0, &theta, &eta)
           != ghl_m1_neutrino_fermi_dirac_success
     || theta != 0.0 || eta != -INFINITY) {
    ghl_warn("Fermi–Dirac vacuum reconstruction returned a nonvacuum spectrum\n");
    return 1;
  }

  /* Include Newton steps that leave either end of the bracket and steps
   * that round back to the current iterate. Check the recovered moments
   * across both large and small physical scales. */
  const double moments[][2] = {
    { 1., 1.09299 },
    { 1., 0x1.c77ecc8555e1ep+0 },
    { 1., 1.082 },
#if FLT_RADIX == 2 && DBL_MAX_EXP >= 1024 && DBL_MIN_EXP <= -1021
    { 0x1.9ef3c84f3028bp+169, 0x1.73cd60b0bf498p+226 },
    { 0x1.8bd175175113fp-709, 0x1.5afde4fff04fbp-944 },
    { 0x1.1993def4a6c8ep-559, 0x1.08af6fb3ef9e8p-745 },
#endif
  };
  for(size_t i = 0; i < sizeof moments / sizeof moments[0]; ++i) {
    const double number = moments[i][0], energy = moments[i][1];
    /* Exponentiating the inverted logarithms converts absolute log
     * roundoff into relative error in the moments. */
    const double tolerance
          = DBL_EPSILON * fmax(128., 16. * fmax(fabs(log(number)), fabs(log(energy))));
    double F2, F3;
    if(ghl_m1_neutrino_fermi_dirac_reconstruct(number, energy, &theta, &eta)
             != ghl_m1_neutrino_fermi_dirac_success
       || ghl_m1_neutrino_fermi_dirac_integrals(eta, &F2, &F3)
                != ghl_m1_neutrino_fermi_dirac_success
       || !(theta > 0.0 && isfinite(eta))
       || fabs(F2 * theta * theta * theta - number) > tolerance * number
       || fabs(F3 * theta * theta * theta * theta - energy) > tolerance * energy) {
      ghl_warn(
            "Bracketed Fermi–Dirac inversion failed the moment round trip at J=%.17g\n",
            energy);
      return 1;
    }
  }

  /* Deep in the Boltzmann tail the inverse-map seed lands outside the
   * tabulated range and must fall back to the analytic bracket. There
   * n=2*exp(eta) and J=6*exp(eta), so eta=-80 reproduces n=2*exp(-80)
   * with J/n=3. */
  const double tail_number = 2.0 * exp(-80.0);
  if(ghl_m1_neutrino_fermi_dirac_equilibrium(tail_number, &eta, &J)
           != ghl_m1_neutrino_fermi_dirac_success
     || fabs(eta + 80.0) > 128.0 * DBL_EPSILON * 80.0
     || fabs(J / tail_number - 3.0) > 128.0 * DBL_EPSILON * 3.0) {
    ghl_warn("Boltzmann-tail equilibrium failed eta=-80 or J/n=3\n");
    return 1;
  }
  /* Even the smallest positive number moment admits a finite-temperature
   * Boltzmann spectrum. At J/n=3 its temperature ratio is one. */
  const double smallest_number = nextafter(0.0, 1.0);
  if(ghl_m1_neutrino_fermi_dirac_reconstruct(
           smallest_number, 3.0 * smallest_number, &theta, &eta)
           != ghl_m1_neutrino_fermi_dirac_success
     || fabs(theta - 1.0) > 512.0 * DBL_EPSILON || !(eta < -700.0)) {
    ghl_warn("Fermi–Dirac reconstruction failed at the smallest number moment\n");
    return 1;
  }

  /* A zero-temperature massless gas has n=x_F^3/3 and J=x_F^4/4. */
  const double fermi_edge = 2.0;
  const double n = fermi_edge * fermi_edge * fermi_edge / 3.0;
  const double minimum_J = fermi_edge * fermi_edge * fermi_edge * fermi_edge / 4.0;
  if(ghl_m1_neutrino_fermi_dirac_reconstruct(n, minimum_J, &theta, &eta)
           != ghl_m1_neutrino_fermi_dirac_success
     || theta != 0.0 || eta != INFINITY) {
    ghl_warn("Fermi–Dirac Pauli endpoint failed zero-temperature reconstruction\n");
    return 1;
  }
  theta = 13.0;
  eta = 7.0;
  if(ghl_m1_neutrino_fermi_dirac_reconstruct(n, minimum_J * 0.99, &theta, &eta)
           != ghl_m1_neutrino_fermi_dirac_below_pauli_bound
     || ghl_m1_neutrino_fermi_dirac_reconstruct(0.0, 1.0, &theta, &eta)
              != ghl_m1_neutrino_fermi_dirac_invalid_moments
     || theta != 13.0 || eta != 7.0) {
    ghl_warn("Inconsistent Fermi–Dirac input was accepted or changed the output\n");
    return 1;
  }
  return 0;
}

int main(void) {
  const long double pi = acosl(-1.0L);
  if(fabsl(fd(3, 0.0L) / (7.0L * powl(pi, 4) / 120.0L) - 1.0L) >= 2.e-14L
     || fabsl(fd(5, 0.0L) / (31.0L * powl(pi, 6) / 252.0L) - 1.0L) >= 2.e-14L) {
    ghl_warn("independent quadrature failed the exact eta=0 FD identities\n");
    return 1;
  }
  /* Degeneracies and temperatures are the existing dilute/cold spectral-test
   * witnesses. Heavy-only elastic scattering is exactly proportional to E^2
   * in every microphysics configuration, making its normalized mean T^2 F5/F3. */
  const double eta[] = { -2.0, -50.0, 500.0 };
  const double temperatures[] = { 0.1, 0.2 };
  int failures = check_fd_brackets() + check_fd_limits() + check_fd_invalid_inputs()
                 + check_fd_energy_range();
  for(unsigned j = 0; j < sizeof(eta) / sizeof(*eta); ++j) {
    const long double f2 = fd(2, eta[j]), f3 = fd(3, eta[j]), f5 = fd(5, eta[j]);
    if(!isfinite(f3) || !isfinite(f5) || f3 <= 0.0L || f5 <= 0.0L) {
      return 1;
    }
    const double baseline = (double)(temperatures[0] * temperatures[0] * f5 / f3);
    const double mean = (double)(temperatures[0] * f3 / f2);
    ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nux,
                                    .opacities_are_energy_squared = true,
                                    .n_eq = 1,
                                    .J_eq = mean,
                                    .mean_energy = mean,
                                    .kappa_s = baseline,
                                    .kappa_tr = baseline };
    const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
    for(unsigned k = 0; k < sizeof(temperatures) / sizeof(*temperatures); ++k) {
      ghl_m1_neutrino_opacities actual;
      const long double T = temperatures[k], expected = T * T * f5 / f3;
      const double J = (double)(T * f3 / f2);
      const int status
            = ghl_m1_compute_neutrino_spectral_opacities(&nu, &rates, J, 1, &actual);
      const long double relative
            = status == ghl_success ? fabsl(actual.kappa_s / expected - 1.0L) : INFINITY;
      if(status != ghl_success || !isfinite(relative) || relative >= 2.e-12L
         || actual.kappa_a_N != 0.0 || actual.kappa_a_E != 0.0) {
        ghl_warn(
              "independent spectral integral eta=%g T=%g status=%d error=%Lg\n", eta[j],
              (double)T, status, relative);
        ++failures;
      }
    }
  }
  return failures ? 1 : 0;
}
