#include "ghl_m1.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_kernel.h"
#include <float.h>
#include <math.h>
#include <stdio.h>

/* Independent FD integrals: adaptive Simpson on x=t/(1-t), without the
 * production GL nodes, panels, log accumulation, or fitted FD functions.
 * Cancel exp(eta) for dilute spectra; it cancels in every expected ratio. */
static long double weight(long double t, int power, long double eta) {
  if(t <= 0.0L || t >= 1.0L) return 0.0L;
  const long double x = t/(1.0L-t);
  const long double log_occ = eta < 0.0L
        ? -x-log1pl(expl(eta-x))
        : -fmaxl(x-eta,0.0L)-log1pl(expl(-fabsl(x-eta)));
  return expl(power*logl(x)+log_occ-2.0L*log1pl(-t));
}

static long double integrate(long double a, long double b,
                            long double fa, long double fm, long double fb,
                            long double whole, long double tolerance,
                            int power, long double eta) {
  const long double m = (a+b)/2.0L, l = (a+m)/2.0L, r = (m+b)/2.0L;
  if(l == a || r == b) return NAN;
  const long double fl = weight(l,power,eta), fr = weight(r,power,eta);
  const long double left = (m-a)*(fa+4.0L*fl+fm)/6.0L;
  const long double right = (b-m)*(fm+4.0L*fr+fb)/6.0L;
  const long double difference = left+right-whole;
  if(fabsl(difference) <= 15.0L*tolerance)
    return left+right+difference/15.0L;
  return integrate(a,m,fa,fl,fm,left,tolerance/2.0L,power,eta)
       + integrate(m,b,fm,fr,fb,right,tolerance/2.0L,power,eta);
}

static long double fd(int power, long double eta) {
  /* Split at x=eta when present so the narrow occupied region of eta=500
   * cannot be missed by an initially coarse transformed quadrature. */
  const long double edge = eta > 0.0L ? eta/(1.0L+eta) : 0.5L;
  const long double cuts[] = {0.0L, edge, 1.0L};
  long double result = 0.0L;
  for(int i=0;i<2;++i) {
    const long double a=cuts[i],b=cuts[i+1],m=(a+b)/2.0L;
    const long double fa=weight(a,power,eta),fm=weight(m,power,eta),fb=weight(b,power,eta);
    const long double whole=(b-a)*(fa+4.0L*fm+fb)/6.0L;
    /* 2e-12 is the pre-existing spectral-test accuracy target; resolve the
     * independent integral more tightly before testing the production path. */
    result += integrate(a,b,fa,fm,fb,whole,2.e-14L*fmaxl(1.0L,fabsl(whole)),power,eta);
  }
  return result;
}

int main(void) {
  const long double pi=acosl(-1.0L);
  if(fabsl(fd(3,0.0L)/(7.0L*powl(pi,4)/120.0L)-1.0L)>=2.e-14L
     || fabsl(fd(5,0.0L)/(31.0L*powl(pi,6)/252.0L)-1.0L)>=2.e-14L) {
    fprintf(stderr,"independent quadrature failed the exact eta=0 FD identities\n");
    return 1;
  }
  /* Degeneracies and temperatures are the existing dilute/cold spectral-test
   * witnesses. Heavy-only elastic scattering is exactly proportional to E^2
   * in every microphysics configuration, making its normalized mean T^2 F5/F3. */
  const double eta[] = {-2.0,-50.0,500.0};
  const double temperatures[] = {0.1,0.2};
  int failures=0;
  for(unsigned j=0;j<sizeof(eta)/sizeof(*eta);++j) {
    const long double f3=fd(3,eta[j]),f5=fd(5,eta[j]);
    if(!isfinite(f3) || !isfinite(f5) || f3<=0.0L || f5<=0.0L) return 1;
    ghl_m1_neutrino_spectral_data data = {
      .available=true,.temperature_MeV=temperatures[0],.eta=eta[j],
      .scattering_heavy=1.0,.sign=0
    };
    for(unsigned k=0;k<sizeof(temperatures)/sizeof(*temperatures);++k) {
      long double actual[3];
      const long double T=temperatures[k],expected=T*T*f5/f3;
      const int status=ghl_m1_neutrino_spectral_log_moments(&data,(double)T,actual);
      const long double relative=status==ghl_success ? fabsl(expl(actual[2])/expected-1.0L) : INFINITY;
      if(status!=ghl_success || !isfinite(relative) || relative>=2.e-12L
         || actual[0]!=-INFINITY || actual[1]!=-INFINITY) {
        fprintf(stderr,"independent spectral integral eta=%g T=%g status=%d error=%Lg\n",
                eta[j],(double)T,status,relative);
        ++failures;
      }
    }
  }
  return failures ? 1 : 0;
}
