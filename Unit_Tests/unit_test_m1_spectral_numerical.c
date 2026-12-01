#include "ghl_m1.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_fd.h"
#include <float.h>
#include <math.h>
#include <stdio.h>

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
  const ghl_m1_neutrino_fd_status invalid = ghl_m1_neutrino_fd_invalid_moments;
  double *const slots[][2] = { { NULL, &second }, { &first, NULL }, { &first, &first } };
  for(size_t slot = 0; slot < sizeof slots / sizeof slots[0]; ++slot) {
    double *const left = slots[slot][0], *const right = slots[slot][1];
    if(ghl_m1_neutrino_fd_integrals(0.0, left, right) != invalid
       || ghl_m1_neutrino_fd_equilibrium(1.0, left, right) != invalid
       || ghl_m1_neutrino_fd_reconstruct(1.0, 3.0, left, right) != invalid) {
      fprintf(stderr, "FD routines accepted invalid output slots %zu\n", slot);
      return 1;
    }
  }

  const double bad[] = { NAN, -INFINITY, -1.0 };
  for(size_t i = 0; i < sizeof bad / sizeof bad[0]; ++i) {
    if(ghl_m1_neutrino_fd_equilibrium(bad[i], &first, &second) != invalid
       || ghl_m1_neutrino_fd_reconstruct(bad[i], 3.0, &first, &second) != invalid
       || ghl_m1_neutrino_fd_reconstruct(1.0, bad[i], &first, &second) != invalid) {
      fprintf(stderr, "FD routines accepted invalid moment %g\n", bad[i]);
      return 1;
    }
  }

  /* eta^3 still fits at 1e80, while eta^4 overflows. At DBL_MAX both
   * moments overflow. A very dilute, energetic spectrum can also have
   * a temperature ratio too large to represent. */
  if(ghl_m1_neutrino_fd_integrals(1.e80, &first, &second) != invalid
     || ghl_m1_neutrino_fd_integrals(DBL_MAX, &first, &second) != invalid
     || ghl_m1_neutrino_fd_equilibrium(DBL_MAX, &first, &second) != invalid
     || ghl_m1_neutrino_fd_reconstruct(DBL_MIN, DBL_MAX, &first, &second) != invalid
     || ghl_m1_neutrino_fd_reconstruct(1.0, 0.0, &first, &second)
              != ghl_m1_neutrino_fd_below_pauli_bound
     || first != 17.0 || second != 19.0) {
    fprintf(stderr, "FD routines failed the range or output-preservation checks\n");
    return 1;
  }
  return 0;
}

static int check_fd_limits(void) {
  double eta = 7.0, J = 11.0, theta = 13.0;
  if(ghl_m1_neutrino_fd_equilibrium(0.0, &eta, &J) != ghl_m1_neutrino_fd_success
     || eta != -INFINITY || J != 0.0) {
    fprintf(
          stderr, "Fermi–Dirac vacuum equilibrium must have zero energy and negative "
                  "infinite degeneracy\n");
    return 1;
  }
  if(ghl_m1_neutrino_fd_reconstruct(0.0, 0.0, &theta, &eta) != ghl_m1_neutrino_fd_success
     || theta != 0.0 || eta != -INFINITY) {
    fprintf(stderr, "Fermi–Dirac vacuum reconstruction returned a nonvacuum spectrum\n");
    return 1;
  }

  /* Near the degenerate boundary a Newton step can leave the bracket.
   * Near zero degeneracy the next iterate can round to the current iterate.
   * The recovered spectra must still reproduce both supplied moments. */
  const double number = 1.0;
  const double energies[] = { 1.09299, 0x1.c77ecc8555e1ep+0 };
  for(size_t i = 0; i < sizeof energies / sizeof energies[0]; ++i) {
    const double energy = energies[i];
    double F2, F3;
    if(ghl_m1_neutrino_fd_reconstruct(number, energy, &theta, &eta)
             != ghl_m1_neutrino_fd_success
       || ghl_m1_neutrino_fd_integrals(eta, &F2, &F3) != ghl_m1_neutrino_fd_success
       || !(theta > 0.0 && isfinite(eta))
       || fabs(F2 * theta * theta * theta - number) > 128.0 * DBL_EPSILON * number
       || fabs(F3 * theta * theta * theta * theta - energy)
                > 128.0 * DBL_EPSILON * energy) {
      fprintf(
            stderr,
            "Bracketed Fermi–Dirac inversion failed the moment round trip at J=%.17g\n",
            energy);
      return 1;
    }
  }

  /* A zero-temperature massless gas has n=x_F^3/3 and J=x_F^4/4. */
  const double fermi_edge = 2.0;
  const double n = fermi_edge * fermi_edge * fermi_edge / 3.0;
  const double minimum_J = fermi_edge * fermi_edge * fermi_edge * fermi_edge / 4.0;
  if(ghl_m1_neutrino_fd_reconstruct(n, minimum_J, &theta, &eta)
           != ghl_m1_neutrino_fd_success
     || theta != 0.0 || eta != INFINITY) {
    fprintf(
          stderr, "Fermi–Dirac Pauli endpoint failed zero-temperature reconstruction\n");
    return 1;
  }
  theta = 13.0;
  eta = 7.0;
  if(ghl_m1_neutrino_fd_reconstruct(n, minimum_J * 0.99, &theta, &eta)
           != ghl_m1_neutrino_fd_below_pauli_bound
     || ghl_m1_neutrino_fd_reconstruct(0.0, 1.0, &theta, &eta)
              != ghl_m1_neutrino_fd_invalid_moments
     || theta != 13.0 || eta != 7.0) {
    fprintf(
          stderr, "Inconsistent Fermi–Dirac input was accepted or changed the output\n");
    return 1;
  }
  return 0;
}

int main(void) {
  const long double pi = acosl(-1.0L);
  if(fabsl(fd(3, 0.0L) / (7.0L * powl(pi, 4) / 120.0L) - 1.0L) >= 2.e-14L
     || fabsl(fd(5, 0.0L) / (31.0L * powl(pi, 6) / 252.0L) - 1.0L) >= 2.e-14L) {
    fprintf(stderr, "independent quadrature failed the exact eta=0 FD identities\n");
    return 1;
  }
  /* Degeneracies and temperatures are the existing dilute/cold spectral-test
   * witnesses. Heavy-only elastic scattering is exactly proportional to E^2
   * in every microphysics configuration, making its normalized mean T^2 F5/F3. */
  const double eta[] = { -2.0, -50.0, 500.0 };
  const double temperatures[] = { 0.1, 0.2 };
  int failures = check_fd_limits() + check_fd_invalid_inputs();
  for(unsigned j = 0; j < sizeof(eta) / sizeof(*eta); ++j) {
    const long double f2 = fd(2, eta[j]), f3 = fd(3, eta[j]), f5 = fd(5, eta[j]);
    if(!isfinite(f3) || !isfinite(f5) || f3 <= 0.0L || f5 <= 0.0L) {
      return 1;
    }
    const double baseline = (double)(temperatures[0] * temperatures[0] * f5 / f3);
    const double mean = (double)(temperatures[0] * f3 / f2);
    ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nux,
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
        fprintf(
              stderr, "independent spectral integral eta=%g T=%g status=%d error=%Lg\n",
              eta[j], (double)T, status, relative);
        ++failures;
      }
    }
  }
  return failures ? 1 : 0;
}
