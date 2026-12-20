#include <float.h>

#include "ghl_unit_tests.h"

static int current_sample = -1;
static int current_direction = -1;

static inline bool
checked_product(const double a, const double b, double *restrict result) {
  if(!isfinite(a) || !isfinite(b) || (a != 0.0 && fabs(b) > DBL_MAX / fabs(a))) {
    return false;
  }
  *result = a * b;
  return isfinite(*result);
}

static inline bool checked_quotient(
      const double numerator,
      const double denominator,
      double *restrict result) {
  if(!isfinite(numerator) || !isfinite(denominator) || denominator == 0.0
     || (numerator != 0.0 && fabs(denominator) < fabs(numerator) / DBL_MAX)) {
    return false;
  }
  *result = numerator / denominator;
  return isfinite(*result);
}

static inline void checked_multiply_divide(
      const double a,
      const double b,
      const double denominator,
      const char *restrict quantity,
      double *restrict result) {
  double product;
  if(!checked_product(a, b, &product)
     || !checked_quotient(product, denominator, result)) {
    ghl_error(
          "Invalid ET Legacy %s arithmetic at sample %d, direction %d\n", quantity,
          current_sample, current_direction);
  }
}

static inline ghl_error_codes_t compute_h_and_cs2(const ghl_eos_parameters *restrict eos,
                                     ghl_primitive_quantities *restrict prims,
                                     double *restrict h,
                                     double *restrict cs2) {

  checked_multiply_divide(prims->press, prims->vU[0], prims->vU[2], "enthalpy", h);
  double rho_vz, rho_vz_h;
  if(!checked_product(prims->rho, prims->vU[2], &rho_vz)
     || !checked_product(rho_vz, *h, &rho_vz_h)
     || !checked_quotient(rho_vz_h, 1e4, cs2)) {
    ghl_error(
          "Invalid ET Legacy sound-speed arithmetic at sample %d, direction %d\n",
          current_sample, current_direction);
  }
  return ghl_success;
}

static inline double inverse_spacing_for_direction(
      const int flux_dirn,
      const double invdx,
      const double invdy,
      const double invdz) {
  switch(flux_dirn) {
    case 0:
      return invdx;
    case 1:
      return invdy;
    case 2:
      return invdz;
    default:
      ghl_error("Invalid flux direction %d\n", flux_dirn);
  }
  return 0.0;
}

#define AM2 -0.0625
#define AM1  0.5625
#define A0   0.5625
#define A1  -0.0625
#define COMPUTE_FCVAL(METRICm2,METRICm1,METRIC,METRICp1) (AM2*(METRICm2) + AM1*(METRICm1) + A0*(METRIC) + A1*(METRICp1))

static inline void calculate_face_value(
      const int flux_dirn,
      const int dirlength,
      const int ghostzone,
      const double *restrict cell_var,
      double *restrict face_var) {

  const int xdir = (flux_dirn == 0);
  const int ydir = (flux_dirn == 1);
  const int zdir = (flux_dirn == 2);

  for(int k=ghostzone-1; k<dirlength-(ghostzone-2); k++)
    for(int j=ghostzone-1; j<dirlength-(ghostzone-2); j++)
      for(int i=ghostzone-1; i<dirlength-(ghostzone-2); i++) {
        const int indm2  = indexf(dirlength, i-2*xdir, j-2*ydir, k-2*zdir);
        const int indm1  = indexf(dirlength, i-xdir,   j-ydir,   k-zdir);
        const int index  = indexf(dirlength, i,        j ,       k);
        const int indp1  = indexf(dirlength, i+xdir,   j+ydir,   k+zdir);

        face_var[index] = COMPUTE_FCVAL(cell_var[indm2],
                                        cell_var[indm1],
                                        cell_var[index],
                                        cell_var[indp1]);
  }
}

// IllinoisGRMHD used signed, unnormalized u^0 in these reference files.
// Evaluate its quadratic directly for this algebraic comparison. Physical
// characteristic speeds require a future-directed, normalized four-velocity.
static void legacy_speeds(
      int dir,
      const ghl_metric_quantities *m,
      const ghl_eos_parameters *eos,
      ghl_primitive_quantities *right,
      ghl_primitive_quantities *left,
      double *cmin,
      double *cmax) {
  *cmin = *cmax = 0;
  for(int side = 0; side < 2; ++side) {
    ghl_primitive_quantities *p = side ? left : right;
    double h = NAN, cs2 = NAN;
    ghl_abort_if_error(compute_h_and_cs2(eos, p, &h, &cs2));
    double u[3], uD[4], b[4], b2;
    for(int j = 0; j < 3; ++j) {
      u[j] = p->u0 * (p->vU[j] + m->betaU[j]);
    }
    ghl_raise_lower_vector_3D(m->gammaDD, u, uD + 1);
    ghl_compute_smallb_and_b2(m, p, uD, b, &b2);
    const double va = b2 / (p->rho * h + b2), fast = cs2 * (1 - va) + va;
    const double q = (1 - fast) * SQR(p->u0), r = fast * m->lapseinv2;
    const double v = p->vU[dir], shift = m->betaU[dir];
    const double a = q + r, center = q * v - r * shift;
    const double c = q * v * v + r * shift * shift - fast * m->gammaUU[dir][dir];
    const double disc = center * center - a * c;
    if(!isfinite(disc) || !isfinite(a) || a == 0) {
      ghl_error("Undefined synthetic ET speeds at sample %d\n", current_sample);
    }
    const double width = sqrt(fmax(0.0, disc)) / fabs(a);
    *cmin = fmax(*cmin, width - center / a);
    *cmax = fmax(*cmax, width + center / a);
  }
}

int main(int argc, char **argv) {

  // Set up test data
  FILE* infile = fopen_with_check("ET_Legacy_flux_source_input.bin", "rb");

  int dirlength;
  int key = fread(&dirlength, sizeof(int), 1, infile);
  if(key != 1 || dirlength != 20) {
    ghl_error("Invalid ET_Legacy_flux_source_input.bin dimension (expected 20)\n");
  }
  const int ghostzone = 3;
  const int arraylength = dirlength*dirlength*dirlength;
  const double invdx = 1.0/0.1;
  const double invdy = 1.0/0.1;
  const double invdz = 1.0/0.1;
  if(inverse_spacing_for_direction(0, 2.0, 3.0, 5.0) != 2.0
     || inverse_spacing_for_direction(1, 2.0, 3.0, 5.0) != 3.0
     || inverse_spacing_for_direction(2, 2.0, 3.0, 5.0) != 5.0) {
    ghl_error("Directional inverse-spacing selection failed\n");
  }

  const double poison = 1e300;

  ghl_eos_parameters eos = { 0 };
  ghl_compute_h_and_cs2 = &compute_h_and_cs2;

  // Allocate memory for metric
  double *lapse = (double*) malloc(sizeof(double)*arraylength);
  double *betax = (double*) malloc(sizeof(double)*arraylength);
  double *betay = (double*) malloc(sizeof(double)*arraylength);
  double *betaz = (double*) malloc(sizeof(double)*arraylength);
  double *gxx   = (double*) malloc(sizeof(double)*arraylength);
  double *gxy   = (double*) malloc(sizeof(double)*arraylength);
  double *gxz   = (double*) malloc(sizeof(double)*arraylength);
  double *gyy   = (double*) malloc(sizeof(double)*arraylength);
  double *gyz   = (double*) malloc(sizeof(double)*arraylength);
  double *gzz   = (double*) malloc(sizeof(double)*arraylength);

  // Allocate memory for face-interpolated metric
  double *face_lapse = (double*) malloc(sizeof(double)*arraylength);
  double *face_betax = (double*) malloc(sizeof(double)*arraylength);
  double *face_betay = (double*) malloc(sizeof(double)*arraylength);
  double *face_betaz = (double*) malloc(sizeof(double)*arraylength);
  double *face_gxx   = (double*) malloc(sizeof(double)*arraylength);
  double *face_gxy   = (double*) malloc(sizeof(double)*arraylength);
  double *face_gxz   = (double*) malloc(sizeof(double)*arraylength);
  double *face_gyy   = (double*) malloc(sizeof(double)*arraylength);
  double *face_gyz   = (double*) malloc(sizeof(double)*arraylength);
  double *face_gzz   = (double*) malloc(sizeof(double)*arraylength);

  // Allocate memory for extrinsic curvature
  double *kxx   = (double*) malloc(sizeof(double)*arraylength);
  double *kxy   = (double*) malloc(sizeof(double)*arraylength);
  double *kxz   = (double*) malloc(sizeof(double)*arraylength);
  double *kyy   = (double*) malloc(sizeof(double)*arraylength);
  double *kyz   = (double*) malloc(sizeof(double)*arraylength);
  double *kzz   = (double*) malloc(sizeof(double)*arraylength);

  // Allocate memory for primitives
  double *rho   = (double*) malloc(sizeof(double)*arraylength);
  double *press = (double*) malloc(sizeof(double)*arraylength);
  double *vx    = (double*) malloc(sizeof(double)*arraylength);
  double *vy    = (double*) malloc(sizeof(double)*arraylength);
  double *vz    = (double*) malloc(sizeof(double)*arraylength);
  double *Bx    = (double*) malloc(sizeof(double)*arraylength);
  double *By    = (double*) malloc(sizeof(double)*arraylength);
  double *Bz    = (double*) malloc(sizeof(double)*arraylength);

  // Allocate memory for right face
  double *rho_r   = (double*) malloc(sizeof(double)*arraylength);
  double *press_r = (double*) malloc(sizeof(double)*arraylength);
  double *vx_r    = (double*) malloc(sizeof(double)*arraylength);
  double *vy_r    = (double*) malloc(sizeof(double)*arraylength);
  double *vz_r    = (double*) malloc(sizeof(double)*arraylength);
  double *Bx_r    = (double*) malloc(sizeof(double)*arraylength);
  double *By_r    = (double*) malloc(sizeof(double)*arraylength);
  double *Bz_r    = (double*) malloc(sizeof(double)*arraylength);

  // Allocate memory for left face
  double *rho_l   = (double*) malloc(sizeof(double)*arraylength);
  double *press_l = (double*) malloc(sizeof(double)*arraylength);
  double *vx_l    = (double*) malloc(sizeof(double)*arraylength);
  double *vy_l    = (double*) malloc(sizeof(double)*arraylength);
  double *vz_l    = (double*) malloc(sizeof(double)*arraylength);
  double *Bx_l    = (double*) malloc(sizeof(double)*arraylength);
  double *By_l    = (double*) malloc(sizeof(double)*arraylength);
  double *Bz_l    = (double*) malloc(sizeof(double)*arraylength);

  // Allocate memory for fluxes
  double *tau_flux = (double*) malloc(sizeof(double)*arraylength);
  double *rho_star_flux = (double*) malloc(sizeof(double)*arraylength);
  double *S_x_flux = (double*) malloc(sizeof(double)*arraylength);
  double *S_y_flux = (double*) malloc(sizeof(double)*arraylength);
  double *S_z_flux = (double*) malloc(sizeof(double)*arraylength);

  // Allocate memory for right-hand sides
  double *rho_star_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *tau_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *S_x_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *S_y_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *S_z_rhs = (double*) malloc(sizeof(double)*arraylength);

  key  = fread(gxx,     sizeof(double), arraylength, infile);
  key += fread(gxy,     sizeof(double), arraylength, infile);
  key += fread(gxz,     sizeof(double), arraylength, infile);
  key += fread(gyy,     sizeof(double), arraylength, infile);
  key += fread(gyz,     sizeof(double), arraylength, infile);
  key += fread(gzz,     sizeof(double), arraylength, infile);
  key += fread(lapse,   sizeof(double), arraylength, infile);
  key += fread(betax,   sizeof(double), arraylength, infile);
  key += fread(betay,   sizeof(double), arraylength, infile);
  key += fread(betaz,   sizeof(double), arraylength, infile);
  key += fread(kxx,     sizeof(double), arraylength, infile);
  key += fread(kxy,     sizeof(double), arraylength, infile);
  key += fread(kxz,     sizeof(double), arraylength, infile);
  key += fread(kyy,     sizeof(double), arraylength, infile);
  key += fread(kyz,     sizeof(double), arraylength, infile);
  key += fread(kzz,     sizeof(double), arraylength, infile);

  key += fread(rho,     sizeof(double), arraylength, infile);
  key += fread(press,   sizeof(double), arraylength, infile);
  key += fread(vx,      sizeof(double), arraylength, infile);
  key += fread(vy,      sizeof(double), arraylength, infile);
  key += fread(vz,      sizeof(double), arraylength, infile);
  key += fread(Bx,      sizeof(double), arraylength, infile);
  key += fread(By,      sizeof(double), arraylength, infile);
  key += fread(Bz,      sizeof(double), arraylength, infile);

  if(key != arraylength*24)
    ghl_error("An error has occured with reading in initial data. Please check that data\n"
                 "is up-to-date with current test version.\n");

  // Initialize rhs variables to 0 so we can safely use += operator
  for(int k=ghostzone; k<dirlength-ghostzone; k++)
    for(int j=ghostzone; j<dirlength-ghostzone; j++)
      for(int i=ghostzone; i<dirlength-ghostzone; i++) {
        const int index  = indexf(dirlength, i, j ,k);
        rho_star_rhs[index] = 0.0;
        tau_rhs[index] = 0.0;
        S_x_rhs[index] = 0.0;
        S_y_rhs[index] = 0.0;
        S_z_rhs[index] = 0.0;
  }

  // Function pointer to allow for loop over fluxes
  void (*calculate_HLLE_fluxes)(ghl_primitive_quantities *restrict, ghl_primitive_quantities *restrict,
                              const ghl_eos_parameters *restrict, const ghl_metric_quantities *restrict,
                              const double, const double, ghl_conservative_quantities *restrict);

  // Loop over flux directions (x,y,z)
  for(int flux_dirn=0; flux_dirn<3; flux_dirn++) {
    const int xdir = (flux_dirn == 0);
    const int ydir = (flux_dirn == 1);
    const int zdir = (flux_dirn == 2);
    const double invd = inverse_spacing_for_direction(flux_dirn, invdx, invdy, invdz);

    // Set function pointer to specific function for a given direction
    switch(flux_dirn) {
      case 0:
        calculate_HLLE_fluxes          = &ghl_calculate_HLLE_fluxes_dirn0_hybrid;
        break;
      case 1:
        calculate_HLLE_fluxes          = &ghl_calculate_HLLE_fluxes_dirn1_hybrid;
        break;
      case 2:
        calculate_HLLE_fluxes          = &ghl_calculate_HLLE_fluxes_dirn2_hybrid;
        break;
    }

    key  = fread(rho_r,   sizeof(double), arraylength, infile);
    key += fread(press_r, sizeof(double), arraylength, infile);
    key += fread(vx_r,    sizeof(double), arraylength, infile);
    key += fread(vy_r,    sizeof(double), arraylength, infile);
    key += fread(vz_r,    sizeof(double), arraylength, infile);
    key += fread(Bx_r,    sizeof(double), arraylength, infile);
    key += fread(By_r,    sizeof(double), arraylength, infile);
    key += fread(Bz_r,    sizeof(double), arraylength, infile);

    key += fread(rho_l,   sizeof(double), arraylength, infile);
    key += fread(press_l, sizeof(double), arraylength, infile);
    key += fread(vx_l,    sizeof(double), arraylength, infile);
    key += fread(vy_l,    sizeof(double), arraylength, infile);
    key += fread(vz_l,    sizeof(double), arraylength, infile);
    key += fread(Bx_l,    sizeof(double), arraylength, infile);
    key += fread(By_l,    sizeof(double), arraylength, infile);
    key += fread(Bz_l,    sizeof(double), arraylength, infile);

    if(key != arraylength*16)
      ghl_error("An error has occured with reading in initial data. Please check that data\n"
                   "is up-to-date with current test version.\n");

    // Calculate the values of the metric quantities at the faces by interpolating
    // from the cell-centered quantities
    calculate_face_value(flux_dirn, dirlength, ghostzone, lapse, face_lapse);
    calculate_face_value(flux_dirn, dirlength, ghostzone, betax, face_betax);
    calculate_face_value(flux_dirn, dirlength, ghostzone, betay, face_betay);
    calculate_face_value(flux_dirn, dirlength, ghostzone, betaz, face_betaz);
    calculate_face_value(flux_dirn, dirlength, ghostzone, gxx, face_gxx);
    calculate_face_value(flux_dirn, dirlength, ghostzone, gxy, face_gxy);
    calculate_face_value(flux_dirn, dirlength, ghostzone, gxz, face_gxz);
    calculate_face_value(flux_dirn, dirlength, ghostzone, gyy, face_gyy);
    calculate_face_value(flux_dirn, dirlength, ghostzone, gyz, face_gyz);
    calculate_face_value(flux_dirn, dirlength, ghostzone, gzz, face_gzz);

    // Upper bound includes 1 ghostzone for RHS calculation in following
    // loop.
    for(int k=ghostzone; k<dirlength-(ghostzone-1); k++)
      for(int j=ghostzone; j<dirlength-(ghostzone-1); j++)
        for(int i=ghostzone; i<dirlength-(ghostzone-1); i++) {
          const int index  = indexf(dirlength, i, j ,k);

          ghl_metric_quantities metric_face;
          ghl_initialize_metric(
                face_lapse[index], face_betax[index], face_betay[index], face_betaz[index],
                face_gxx[index], face_gxy[index], face_gxz[index],
                face_gyy[index], face_gyz[index], face_gzz[index],
                &metric_face);

          // B's get rescaled to match IGM's definition of B
          ghl_primitive_quantities prims_r, prims_l;
          ghl_initialize_primitives(
                rho_r[index], press_r[index], poison,
                vx_r[index], vy_r[index], vz_r[index],
                ONE_OVER_SQRT_4PI*Bx_r[index], ONE_OVER_SQRT_4PI*By_r[index], ONE_OVER_SQRT_4PI*Bz_r[index],
                poison, poison, poison, // entropy, Y_e, temp
                &prims_r);

          ghl_initialize_primitives(
                rho_l[index], press_l[index], poison,
                vx_l[index], vy_l[index], vz_l[index],
                ONE_OVER_SQRT_4PI*Bx_l[index], ONE_OVER_SQRT_4PI*By_l[index], ONE_OVER_SQRT_4PI*Bz_l[index],
                poison, poison, poison, // entropy, Y_e, temp
                &prims_l);

          // Generate randomized u^0
          current_sample = index;
          current_direction = flux_dirn;
          checked_multiply_divide(
                rho_r[index], Bx_r[index], vy_r[index], "right u0", &prims_r.u0);
          checked_multiply_divide(
                rho_l[index], Bx_l[index], vy_l[index], "left u0", &prims_l.u0);

          double cmin, cmax;
          legacy_speeds(flux_dirn, &metric_face, &eos, &prims_r, &prims_l, &cmin, &cmax);

          ghl_conservative_quantities cons_fluxes;
          calculate_HLLE_fluxes(
                &prims_r, &prims_l, &eos,
                &metric_face, cmin, cmax,
                &cons_fluxes);

          rho_star_flux[index]  = cons_fluxes.rho;
          tau_flux[index]       = cons_fluxes.tau;
          S_x_flux[index]       = cons_fluxes.SD[0];
          S_y_flux[index]       = cons_fluxes.SD[1];
          S_z_flux[index]       = cons_fluxes.SD[2];
    }

    for(int k=ghostzone; k<dirlength-ghostzone; k++)
      for(int j=ghostzone; j<dirlength-ghostzone; j++)
        for(int i=ghostzone; i<dirlength-ghostzone; i++) {
          const int index  = indexf(dirlength, i, j ,k);
          const int indp1  = indexf(dirlength, i+xdir, j+ydir, k+zdir);

          rho_star_rhs[index] += invd * (rho_star_flux[index] - rho_star_flux[indp1]);
          tau_rhs[index] += invd * (tau_flux[index] - tau_flux[indp1]);
          S_x_rhs[index] += invd * (S_x_flux[index] - S_x_flux[indp1]);
          S_y_rhs[index] += invd * (S_y_flux[index] - S_y_flux[indp1]);
          S_z_rhs[index] += invd * (S_z_flux[index] - S_z_flux[indp1]);
    }
  }

  for(int k=ghostzone; k<dirlength-ghostzone; k++)
    for(int j=ghostzone; j<dirlength-ghostzone; j++)
      for(int i=ghostzone; i<dirlength-ghostzone; i++) {
        const int index  = indexf(dirlength, i, j ,k);
        const int indip1  = indexf(dirlength, i+1, j, k);
        const int indjp1  = indexf(dirlength, i, j+1, k);
        const int indkp1  = indexf(dirlength, i, j, k+1);

        ghl_metric_quantities metric;
        ghl_initialize_metric(
              lapse[index], betax[index], betay[index], betaz[index],
              gxx[index], gxy[index], gxz[index],
              gyy[index], gyz[index], gzz[index],
              &metric);

        ghl_metric_quantities metric_derivs_x;
        metric_derivs_x.lapse         = invdx*(face_lapse[indip1] - face_lapse[index]);
        metric_derivs_x.betaU[0]      = invdx*(face_betax[indip1] - face_betax[index]);
        metric_derivs_x.betaU[1]      = invdx*(face_betay[indip1] - face_betay[index]);
        metric_derivs_x.betaU[2]      = invdx*(face_betaz[indip1] - face_betaz[index]);
        metric_derivs_x.gammaDD[0][0] = invdx*(face_gxx  [indip1] - face_gxx  [index]);
        metric_derivs_x.gammaDD[0][1] = invdx*(face_gxy  [indip1] - face_gxy  [index]);
        metric_derivs_x.gammaDD[0][2] = invdx*(face_gxz  [indip1] - face_gxz  [index]);
        metric_derivs_x.gammaDD[1][1] = invdx*(face_gyy  [indip1] - face_gyy  [index]);
        metric_derivs_x.gammaDD[1][2] = invdx*(face_gyz  [indip1] - face_gyz  [index]);
        metric_derivs_x.gammaDD[2][2] = invdx*(face_gzz  [indip1] - face_gzz  [index]);

        ghl_metric_quantities metric_derivs_y;
        metric_derivs_y.lapse         = invdy*(face_lapse[indjp1] - face_lapse[index]);
        metric_derivs_y.betaU[0]      = invdy*(face_betax[indjp1] - face_betax[index]);
        metric_derivs_y.betaU[1]      = invdy*(face_betay[indjp1] - face_betay[index]);
        metric_derivs_y.betaU[2]      = invdy*(face_betaz[indjp1] - face_betaz[index]);
        metric_derivs_y.gammaDD[0][0] = invdy*(face_gxx  [indjp1] - face_gxx  [index]);
        metric_derivs_y.gammaDD[0][1] = invdy*(face_gxy  [indjp1] - face_gxy  [index]);
        metric_derivs_y.gammaDD[0][2] = invdy*(face_gxz  [indjp1] - face_gxz  [index]);
        metric_derivs_y.gammaDD[1][1] = invdy*(face_gyy  [indjp1] - face_gyy  [index]);
        metric_derivs_y.gammaDD[1][2] = invdy*(face_gyz  [indjp1] - face_gyz  [index]);
        metric_derivs_y.gammaDD[2][2] = invdy*(face_gzz  [indjp1] - face_gzz  [index]);

        ghl_metric_quantities metric_derivs_z;
        metric_derivs_z.lapse         = invdz*(face_lapse[indkp1] - face_lapse[index]);
        metric_derivs_z.betaU[0]      = invdz*(face_betax[indkp1] - face_betax[index]);
        metric_derivs_z.betaU[1]      = invdz*(face_betay[indkp1] - face_betay[index]);
        metric_derivs_z.betaU[2]      = invdz*(face_betaz[indkp1] - face_betaz[index]);
        metric_derivs_z.gammaDD[0][0] = invdz*(face_gxx  [indkp1] - face_gxx  [index]);
        metric_derivs_z.gammaDD[0][1] = invdz*(face_gxy  [indkp1] - face_gxy  [index]);
        metric_derivs_z.gammaDD[0][2] = invdz*(face_gxz  [indkp1] - face_gxz  [index]);
        metric_derivs_z.gammaDD[1][1] = invdz*(face_gyy  [indkp1] - face_gyy  [index]);
        metric_derivs_z.gammaDD[1][2] = invdz*(face_gyz  [indkp1] - face_gyz  [index]);
        metric_derivs_z.gammaDD[2][2] = invdz*(face_gzz  [indkp1] - face_gzz  [index]);

        ghl_extrinsic_curvature curv;
        ghl_initialize_extrinsic_curvature(
              kxx[index], kxy[index], kxz[index],
              kyy[index], kyz[index], kzz[index],
              &curv);

        // B's get rescaled to match IGM's definition of B
        ghl_primitive_quantities prims;
        ghl_initialize_primitives(
              rho[index], press[index], poison,
              vx[index], vy[index], vz[index],
              ONE_OVER_SQRT_4PI*Bx[index], ONE_OVER_SQRT_4PI*By[index], ONE_OVER_SQRT_4PI*Bz[index],
              poison, poison, poison, // entropy, Y_e, temp
              &prims);
        current_sample = index;
        current_direction = 3;
        checked_multiply_divide(
              rho[index], Bx[index], vy[index], "source u0", &prims.u0);

        ghl_conservative_quantities cons_sources;
        ghl_calculate_source_terms(
            &eos, &prims, &metric,
            &metric_derivs_x, &metric_derivs_y, &metric_derivs_z,
            &curv, &cons_sources);

        tau_rhs[index] += cons_sources.tau;
        S_x_rhs[index] += cons_sources.SD[0];
        S_y_rhs[index] += cons_sources.SD[1];
        S_z_rhs[index] += cons_sources.SD[2];
  }

  fclose(infile);

  // Allocate memory for comparison data
  double *trusted_rho_star_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *trusted_tau_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *trusted_S_x_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *trusted_S_y_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *trusted_S_z_rhs = (double*) malloc(sizeof(double)*arraylength);

  double *pert_rho_star_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *pert_tau_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *pert_S_x_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *pert_S_y_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *pert_S_z_rhs = (double*) malloc(sizeof(double)*arraylength);

  FILE *outfile = fopen_with_check("ET_Legacy_flux_source_output.bin", "rb");

  key  = fread(trusted_rho_star_rhs, sizeof(double), arraylength, outfile);
  key += fread(trusted_tau_rhs,      sizeof(double), arraylength, outfile);
  key += fread(trusted_S_x_rhs,      sizeof(double), arraylength, outfile);
  key += fread(trusted_S_y_rhs,      sizeof(double), arraylength, outfile);
  key += fread(trusted_S_z_rhs,      sizeof(double), arraylength, outfile);

  if(key != arraylength*5)
    ghl_error("An error has occured with reading in initial data. Please check that data\n"
                 "is up-to-date with current test version.\n");

  fclose(outfile);

  outfile = fopen_with_check("ET_Legacy_flux_source_output_pert.bin", "rb");

  key  = fread(pert_rho_star_rhs, sizeof(double), arraylength, outfile);
  key += fread(pert_tau_rhs,      sizeof(double), arraylength, outfile);
  key += fread(pert_S_x_rhs,      sizeof(double), arraylength, outfile);
  key += fread(pert_S_y_rhs,      sizeof(double), arraylength, outfile);
  key += fread(pert_S_z_rhs,      sizeof(double), arraylength, outfile);

  if(key != arraylength*5)
    ghl_error("An error has occured with reading in initial data. Please check that data\n"
                 "is up-to-date with current test version.\n");

  fclose(outfile);

  for(int k=ghostzone; k<dirlength-ghostzone; k++)
    for(int j=ghostzone; j<dirlength-ghostzone; j++)
      for(int i=ghostzone; i<dirlength-ghostzone; i++) {
        const int index  = indexf(dirlength, i, j ,k);

        if( ghl_pert_test_fail(trusted_rho_star_rhs[index], rho_star_rhs[index], pert_rho_star_rhs[index]) )
          ghl_error("Test unit_test_ET_Legacy_flux_source has failed for variable rho_star_rhs.\n"
                       "  rho_star_rhs trusted %.14e computed %.14e perturbed %.14e\n"
                       "  rel.err. %.14e %.14e\n", trusted_rho_star_rhs[index], rho_star_rhs[index], pert_rho_star_rhs[index],
                                                   relative_error(trusted_rho_star_rhs[index], rho_star_rhs[index]),
                                                   relative_error(trusted_rho_star_rhs[index], pert_rho_star_rhs[index]));
        if( ghl_pert_test_fail(trusted_tau_rhs[index], tau_rhs[index], pert_tau_rhs[index]) )
          ghl_error("Test unit_test_ET_Legacy_flux_source has failed for variable tau_rhs.\n"
                       "  tau_rhs trusted %.14e computed %.14e perturbed %.14e\n"
                       "  rel.err. %.14e %.14e\n", trusted_tau_rhs[index], tau_rhs[index], pert_tau_rhs[index],
                                                   relative_error(trusted_tau_rhs[index], tau_rhs[index]),
                                                   relative_error(trusted_tau_rhs[index], pert_tau_rhs[index]));
        if( ghl_pert_test_fail(trusted_S_x_rhs[index], S_x_rhs[index], pert_S_x_rhs[index]) )
          ghl_error("Test unit_test_ET_Legacy_flux_source has failed for variable S_x_rhs.\n"
                       "  S_x_rhs trusted %.14e computed %.14e perturbed %.14e\n"
                       "  rel.err. %.14e %.14e\n", trusted_S_x_rhs[index], S_x_rhs[index], pert_S_x_rhs[index],
                                                   relative_error(trusted_S_x_rhs[index], S_x_rhs[index]),
                                                   relative_error(trusted_S_x_rhs[index], pert_S_x_rhs[index]));
        if( ghl_pert_test_fail(trusted_S_y_rhs[index], S_y_rhs[index], pert_S_y_rhs[index]) )
          ghl_error("Test unit_test_ET_Legacy_flux_source has failed for variable S_y_rhs.\n"
                       "  S_y_rhs trusted %.14e computed %.14e perturbed %.14e\n"
                       "  rel.err. %.14e %.14e\n", trusted_S_y_rhs[index], S_y_rhs[index], pert_S_y_rhs[index],
                                                   relative_error(trusted_S_y_rhs[index], S_y_rhs[index]),
                                                   relative_error(trusted_S_y_rhs[index], pert_S_y_rhs[index]));
        if( ghl_pert_test_fail(trusted_S_z_rhs[index], S_z_rhs[index], pert_S_z_rhs[index]) )
          ghl_error("Test unit_test_ET_Legacy_flux_source has failed for variable S_z_rhs.\n"
                       "  S_z_rhs trusted %.14e computed %.14e perturbed %.14e\n"
                       "  rel.err. %.14e %.14e\n", trusted_S_z_rhs[index], S_z_rhs[index], pert_S_z_rhs[index],
                                                   relative_error(trusted_S_z_rhs[index], S_z_rhs[index]),
                                                   relative_error(trusted_S_z_rhs[index], pert_S_z_rhs[index]));
  }
  ghl_info("ET_Legacy flux/source test has passed!\n");
  free(gxx); free(gxy); free(gxz);
  free(gyy); free(gyz); free(gzz);
  free(lapse);
  free(betax); free(betay); free(betaz);
  free(face_gxx); free(face_gxy); free(face_gxz);
  free(face_gyy); free(face_gyz); free(face_gzz);
  free(face_lapse);
  free(face_betax); free(face_betay); free(face_betaz);
  free(kxx); free(kxy); free(kxz);
  free(kyy); free(kyz); free(kzz);
  free(rho); free(press);
  free(vx); free(vy); free(vz);
  free(Bx); free(By); free(Bz);
  free(rho_r); free(press_r);
  free(vx_r); free(vy_r); free(vz_r);
  free(Bx_r); free(By_r); free(Bz_r);
  free(rho_l); free(press_l);
  free(vx_l); free(vy_l); free(vz_l);
  free(Bx_l); free(By_l); free(Bz_l);
  free(rho_star_flux); free(tau_flux);
  free(S_x_flux); free(S_y_flux); free(S_z_flux);
  free(rho_star_rhs); free(tau_rhs);
  free(S_x_rhs); free(S_y_rhs); free(S_z_rhs);
  free(trusted_rho_star_rhs); free(trusted_tau_rhs);
  free(trusted_S_x_rhs); free(trusted_S_y_rhs); free(trusted_S_z_rhs);
  free(pert_rho_star_rhs); free(pert_tau_rhs);
  free(pert_S_x_rhs); free(pert_S_y_rhs); free(pert_S_z_rhs);
}
