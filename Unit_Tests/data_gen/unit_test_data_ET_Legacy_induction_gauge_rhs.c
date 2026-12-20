#include "ghl_unit_tests.h"

int main(int argc, char **argv) {


  const int dirlength     = 21;
  const int arraylength = dirlength*dirlength*dirlength;

  const int gauss_center = 10;
  const double dX[3] = {0.1, 0.1, 0.1};

  double *gupxx = (double*) malloc(sizeof(double)*arraylength);
  double *gupxy = (double*) malloc(sizeof(double)*arraylength);
  double *gupxz = (double*) malloc(sizeof(double)*arraylength);
  double *gupyy = (double*) malloc(sizeof(double)*arraylength);
  double *gupyz = (double*) malloc(sizeof(double)*arraylength);
  double *gupzz = (double*) malloc(sizeof(double)*arraylength);

  double *psi = (double*) malloc(sizeof(double)*arraylength);
  double *lapse = (double*) malloc(sizeof(double)*arraylength);
  double *betax = (double*) malloc(sizeof(double)*arraylength);
  double *betay = (double*) malloc(sizeof(double)*arraylength);
  double *betaz = (double*) malloc(sizeof(double)*arraylength);

  double *phitilde = (double*) malloc(sizeof(double)*arraylength);
  double *Ax = (double*) malloc(sizeof(double)*arraylength);
  double *Ay = (double*) malloc(sizeof(double)*arraylength);
  double *Az = (double*) malloc(sizeof(double)*arraylength);

  double *alpha_interp = (double*) malloc(sizeof(double)*arraylength);
  double *betax_interp = (double*) malloc(sizeof(double)*arraylength);
  double *betay_interp = (double*) malloc(sizeof(double)*arraylength);
  double *betaz_interp = (double*) malloc(sizeof(double)*arraylength);

  double *alpha_Phi_minus_betaj_A_j_interp = (double*) malloc(sizeof(double)*arraylength);
  double *alpha_sqrtg_Ax_interp = (double*) malloc(sizeof(double)*arraylength);
  double *alpha_sqrtg_Ay_interp = (double*) malloc(sizeof(double)*arraylength);
  double *alpha_sqrtg_Az_interp = (double*) malloc(sizeof(double)*arraylength);

  double *phitilde_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *Ax_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *Ay_rhs = (double*) malloc(sizeof(double)*arraylength);
  double *Az_rhs = (double*) malloc(sizeof(double)*arraylength);

  // Data which should be written before it is used is poisoned to validate behavior.
  // RHSs for A are set to 0 because they are assumed to already contain the zero-gauge
  // contribution to the RHS before entering this function.
  const double poison = 1e200;
  // This cannot be in parallel because the randomized quantities need to happen in the
  // same order every time.
  for(int k=0; k<dirlength; k++)
    for(int j=0; j<dirlength; j++)
      for(int i=0; i<dirlength; i++) {
        const int index = indexf(dirlength,i,j,k);

        ghl_metric_quantities metric_adm;
        double agxx, agxy, agxz, agyy, agyz, agzz;
        ghl_randomize_metric(
              &lapse[index], &betax[index], &betay[index], &betaz[index],
              &agxx, &agxy, &agxz,
              &agyy, &agyz, &agzz);

        // For most tests, we just set the shift to zero to simplify testing;
        // however, this code has branches which explicitly depend on the shift,
        // so we need to actually make it non-zero.

        betax[index] = randf(-1e-3,1e-3);
        betay[index] = randf(-1e-3,1e-3);
        betaz[index] = randf(-1e-3,1e-3);

        ghl_initialize_metric(
              lapse[index], betax[index], betay[index], betaz[index],
              agxx, agxy, agxz, agyy, agyz, agzz,
              &metric_adm);

        ghl_ADM_aux_quantities metric_aux;
        ghl_compute_ADM_auxiliaries(&metric_adm, &metric_aux);

        const double phi = (1.0/12.0) * log(metric_adm.detgamma);

        const double psi2 = exp(2.0*phi);
        const double psi4 = SQR(psi2);

        psi[index]   = sqrt(psi2);
        gupxx[index] = psi4*metric_adm.gammaUU[0][0];
        gupxy[index] = psi4*metric_adm.gammaUU[0][1];
        gupxz[index] = psi4*metric_adm.gammaUU[0][2];
        gupyy[index] = psi4*metric_adm.gammaUU[1][1];
        gupyz[index] = psi4*metric_adm.gammaUU[1][2];
        gupzz[index] = psi4*metric_adm.gammaUU[2][2];

        const double x = abs(i - gauss_center) * dX[0];
        const double y = abs(j - gauss_center) * dX[1];
        const double z = abs(k - gauss_center) * dX[2];
        const double r2 = x*x + y*y + z*z;

        phitilde[index] = exp(-r2/(2.0*1.0));;
        Ax[index]       = exp(-r2/(2.0*4.0));
        Ay[index]       = exp(-r2/(2.0*5.0));;
        Az[index]       = exp(-r2/(2.0*2.0));;

        alpha_interp[index]  = poison;
        betax_interp[index] = poison;
        betay_interp[index] = poison;
        betaz_interp[index] = poison;

        alpha_Phi_minus_betaj_A_j_interp[index] = poison;
        alpha_sqrtg_Ax_interp[index]            = poison;
        alpha_sqrtg_Ay_interp[index]            = poison;
        alpha_sqrtg_Az_interp[index]            = poison;

        Ax_rhs[index]       = 0.0;
        Ay_rhs[index]       = 0.0;
        Az_rhs[index]       = 0.0;
        phitilde_rhs[index] = poison;
  }

  const int center = indexf(dirlength, gauss_center, gauss_center, gauss_center);
  const int neighbor = indexf(dirlength, gauss_center + 1, gauss_center, gauss_center);
  if(!isfinite(phitilde[center]) || !isfinite(Ax[center]) || !isfinite(Ay[center])
     || !isfinite(Az[center]) || !isfinite(phitilde[neighbor]) || !isfinite(Ax[neighbor])
     || !isfinite(Ay[neighbor]) || !isfinite(Az[neighbor])
     || (phitilde[center] == phitilde[neighbor] && Ax[center] == Ax[neighbor]
         && Ay[center] == Ay[neighbor] && Az[center] == Az[neighbor])) {
    ghl_error("Generated induction potentials must be finite and spatially varying.\n");
  }

  FILE* outfile = fopen_with_check("ET_Legacy_induction_gauge_rhs_input.bin", "wb");

  fwrite(&dirlength, sizeof(int), 1, outfile);
  fwrite(gupxx, sizeof(double), arraylength, outfile);
  fwrite(gupxy, sizeof(double), arraylength, outfile);
  fwrite(gupxz, sizeof(double), arraylength, outfile);
  fwrite(gupyy, sizeof(double), arraylength, outfile);
  fwrite(gupyz, sizeof(double), arraylength, outfile);
  fwrite(gupzz, sizeof(double), arraylength, outfile);

  fwrite(psi,   sizeof(double), arraylength, outfile);
  fwrite(lapse, sizeof(double), arraylength, outfile);
  fwrite(betax, sizeof(double), arraylength, outfile);
  fwrite(betay, sizeof(double), arraylength, outfile);
  fwrite(betaz, sizeof(double), arraylength, outfile);

  fwrite(phitilde, sizeof(double), arraylength, outfile);
  fwrite(Ax,       sizeof(double), arraylength, outfile);
  fwrite(Ay,       sizeof(double), arraylength, outfile);
  fwrite(Az,       sizeof(double), arraylength, outfile);

  fclose(outfile);

  for(int index=0; index<arraylength; index++) {

    gupxx[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    gupxy[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    gupxz[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    gupyy[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    gupyz[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    gupzz[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    lapse[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    psi[index]      *= (1.0 + randf(-1,1)*1.0e-14);
    betax[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    betay[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    betaz[index]    *= (1.0 + randf(-1,1)*1.0e-14);
    phitilde[index] *= (1.0 + randf(-1,1)*1.0e-14);
    Ax[index]       *= (1.0 + randf(-1,1)*1.0e-14);
    Ay[index]       *= (1.0 + randf(-1,1)*1.0e-14);
    Az[index]       *= (1.0 + randf(-1,1)*1.0e-14);
  }

  outfile = fopen_with_check("ET_Legacy_induction_gauge_rhs_input_pert.bin", "wb");

  fwrite(gupxx, sizeof(double), arraylength, outfile);
  fwrite(gupxy, sizeof(double), arraylength, outfile);
  fwrite(gupxz, sizeof(double), arraylength, outfile);
  fwrite(gupyy, sizeof(double), arraylength, outfile);
  fwrite(gupyz, sizeof(double), arraylength, outfile);
  fwrite(gupzz, sizeof(double), arraylength, outfile);

  fwrite(psi,   sizeof(double), arraylength, outfile);
  fwrite(lapse, sizeof(double), arraylength, outfile);
  fwrite(betax, sizeof(double), arraylength, outfile);
  fwrite(betay, sizeof(double), arraylength, outfile);
  fwrite(betaz, sizeof(double), arraylength, outfile);

  fwrite(phitilde, sizeof(double), arraylength, outfile);
  fwrite(Ax,       sizeof(double), arraylength, outfile);
  fwrite(Ay,       sizeof(double), arraylength, outfile);
  fwrite(Az,       sizeof(double), arraylength, outfile);

  fclose(outfile);

  free(gupxx);
  free(gupxy);
  free(gupxz);
  free(gupyy);
  free(gupyz);
  free(gupzz);
  free(psi);
  free(lapse);
  free(betax);
  free(betay);
  free(betaz);
  free(phitilde);
  free(Ax);
  free(Ay);
  free(Az);
  free(alpha_interp);
  free(betax_interp);
  free(betay_interp);
  free(betaz_interp);
  free(alpha_Phi_minus_betaj_A_j_interp);
  free(alpha_sqrtg_Ax_interp);
  free(alpha_sqrtg_Ay_interp);
  free(alpha_sqrtg_Az_interp);
  free(phitilde_rhs);
  free(Ax_rhs);
  free(Ay_rhs);
  free(Az_rhs);
}
