#ifndef GHL_M1_MINERBO_ROOT_H
#define GHL_M1_MINERBO_ROOT_H

#include <math.h>

/*
 * J/E = j + w*dj, H^2/E^2 = h + w*(dh + w*hh).
 * The thin pressure weight w is a function of z = xi^2.
 */
typedef struct {
  double j, dj, h, dh, hh;
} ghl_m1_minerbo_polynomial;

#ifdef __CUDACC__
__host__ __device__
#endif
      static inline int
      ghl_m1_minerbo_propose(const ghl_m1_minerbo_polynomial p, double *xi) {
  double lo = 0.0, hi = 1.0;
  double z = p.h / (p.j * p.j);
  const double j1 = p.j + p.dj;
  // Leave endpoints, near-isotropy and uncertain brackets to Brent.
  if(!(z > 1.e-10 && z < 1.0 && j1 > 0.0
       && j1 * j1 - (p.h + p.dh + p.hh) > 1.e-10 * j1 * j1)) {
    return 0;
  }
  for(int n = 1; n <= 10; ++n) {
    const double x = sqrt(z);
    const double w = z * (3.0 - x + 3.0 * z) / 5.0;
    const double dw = (3.0 - 1.5 * x + 6.0 * z) / 5.0;
    const double J = p.j + w * p.dj;
    const double r = z * J * J - (p.h + w * (p.dh + w * p.hh));
    const double dr = J * J + dw * (2.0 * z * J * p.dj - p.dh - 2.0 * w * p.hh);
    if(!(dr > 0.1 * J * J)) {
      return 0;
    }
    const double step = r / dr;
    if(fabs(step) <= 2.e-15 * x) {
      *xi = x;
      return n;
    }
    if(r < 0.0) {
      lo = z;
    }
    else {
      hi = z;
    }
    z -= step;
    if(!(z > lo && z < hi)) {
      z = 0.5 * (lo + hi);
    }
  }
  return 0;
}
#endif
