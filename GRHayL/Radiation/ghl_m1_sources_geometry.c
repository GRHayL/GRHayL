#include "ghl_m1.h"
#include "ghl_m1_utils.h"

static bool
ghl_m1_validate_metric_derivatives(const ghl_metric_quantities *restrict metric_derivs) {

  if(!isfinite(metric_derivs->lapse)) {
    return false;
  }
  for(int j = 0; j < 3; j++) {
    if(!isfinite(metric_derivs->betaU[j])) {
      return false;
    }
    for(int k = 0; k < 3; k++) {
      if(!isfinite(metric_derivs->gammaDD[j][k])) {
        return false;
      }
    }
  }
  return true;
}

static ghl_error_codes_t ghl_m1_validate_inputs(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_metric_quantities *restrict metric_derivs_x,
      const ghl_metric_quantities *restrict metric_derivs_y,
      const ghl_metric_quantities *restrict metric_derivs_z,
      const ghl_extrinsic_curvature *restrict curv,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure) {

  if(!ghl_m1_validate_metric_derivatives(metric_derivs_x)
     || !ghl_m1_validate_metric_derivatives(metric_derivs_y)
     || !ghl_m1_validate_metric_derivatives(metric_derivs_z)) {
    return ghl_error_m1_invalid_metric;
  }

  for(int i = 0; i < 3; i++) {
    for(int j = 0; j < 3; j++) {
      if(!isfinite(curv->K[i][j])) {
        return ghl_error_m1_invalid_metric;
      }
    }
  }

  ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(m1_params, metric, rad_state, 64.0, NULL);
  if(error != ghl_success) {
    return error;
  }

  return ghl_m1_validate_closure_tensor(metric, rad_state, closure);
}

/*
 * Keep ordinary terms undensitized until after cancellation. If a
 * product would underflow, combine its exponents with the volume first.
 */
typedef struct {
  ghl_m1_compensated_pair sum, small;
  double volume;
} geometry_sum;

static void add_source_product(geometry_sum *source, double a, double b) {
  if(source->volume > 1.0 && a != 0.0 && b != 0.0 && fabs(a * b) < DBL_MIN) {
    const double term = ghl_m1_scaled_product_ratio(a, b, source->volume, 1.0, false);
    ghl_m1_add_product(&source->small, term, 1.0);
  }
  else {
    ghl_m1_add_product(&source->sum, a, b);
  }
}

static double densitized_source(const geometry_sum *source) {
  return source->volume * (source->sum.hi + source->sum.lo)
         + (source->small.hi + source->small.lo);
}

static void add_pressure_contraction(
      geometry_sum *source,
      double factor,
      const double P[3][3],
      const double tensor[3][3],
      const double *beam_flux,
      double E) {
  ghl_m1_compensated_pair contraction = { 0 };
  if(beam_flux != NULL) {
    // Contract F^i F^j T_ij before division by E. A tensor orthogonal
    // to the beam must contribute zero even if individual P^ij round.
    double max_flux = 0.0, max_tensor = 0.0;
    for(int i = 0; i < 3; ++i) {
      max_flux = fmax(max_flux, fabs(beam_flux[i]));
      for(int j = 0; j < 3; ++j) {
        if(beam_flux[i] != 0.0 && beam_flux[j] != 0.0) {
          max_tensor = fmax(max_tensor, fabs(tensor[i][j]));
        }
      }
    }
    if(max_tensor == 0.0) {
      return;
    }
    // Scale the flux and tensor separately. The coordinate components
    // of a beam need not have the same magnitude as its energy.
    const int ef = ilogb(max_flux);
    const int et = ilogb(max_tensor);
    double f[3];
    for(int i = 0; i < 3; ++i) {
      f[i] = scalbn(beam_flux[i], -ef);
    }
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        if(f[i] != 0.0 && f[j] != 0.0) {
          ghl_m1_add_triple_product(&contraction, f[i], f[j], scalbn(tensor[i][j], -et));
        }
      }
    }
    int ee, ea;
    const double energy = frexp(E, &ee);
    const double lapse_factor = frexp(factor, &ea);
    const int exponent = 2 * ef + et - ee + ea;
    const double value = (contraction.hi + contraction.lo) * lapse_factor / energy;
    const double term = scalbn(value, exponent);
    if(fabs(term) < DBL_MIN && source->volume > 1.0) {
      int eg;
      const double volume = frexp(source->volume, &eg);
      ghl_m1_add_product(&source->small, scalbn(value * volume, exponent + eg), 1.0);
    }
    else {
      ghl_m1_add_product(&source->sum, term, 1.0);
      // Retain the division residual when the lapse gradient cancels
      // most of the pressure contribution.
      const double residual = fma(contraction.hi, lapse_factor, -value * energy)
                              + fma(-value, energy, value * energy)
                              + contraction.lo * lapse_factor;
      ghl_m1_add_product(&source->sum, scalbn(residual / energy, exponent), 1.0);
    }
    return;
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      const double product = P[i][j] * tensor[i][j];
      if(!isfinite(product)
         || ((fabs(factor) > 1.0 || source->volume > 1.0) && P[i][j] != 0.0
             && tensor[i][j] != 0.0 && fabs(product) < DBL_MIN)) {
        int ep, et, ef, eg;
        const double mantissa = frexp(P[i][j], &ep) * frexp(tensor[i][j], &et)
                                * frexp(factor, &ef) * frexp(source->volume, &eg);
        ghl_m1_add_product(&source->small, scalbn(mantissa, ep + et + ef + eg), 1.0);
      }
      else {
        ghl_m1_add_product(&contraction, P[i][j], tensor[i][j]);
      }
    }
  }
  add_source_product(source, factor, contraction.hi);
  add_source_product(source, factor, contraction.lo);
}

ghl_error_codes_t ghl_m1_compute_geometry_sources(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_metric_quantities *restrict metric_derivs_x,
      const ghl_metric_quantities *restrict metric_derivs_y,
      const ghl_metric_quantities *restrict metric_derivs_z,
      const ghl_extrinsic_curvature *restrict curv,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_sources *restrict geometry_sources) {
  if(m1_params == NULL || metric == NULL || metric_derivs_x == NULL
     || metric_derivs_y == NULL || metric_derivs_z == NULL || curv == NULL
     || rad_state == NULL || closure == NULL || geometry_sources == NULL) {
    return ghl_error_m1_null_pointer;
  }

  ghl_error_codes_t error = ghl_m1_validate_inputs(
        m1_params, metric, metric_derivs_x, metric_derivs_y, metric_derivs_z, curv,
        rad_state, closure);
  if(error != ghl_success) {
    return error;
  }

  const ghl_metric_quantities *metric_derivs[3]
        = { metric_derivs_x, metric_derivs_y, metric_derivs_z };

  double F_con[3];
  for(int i = 0; i < 3; ++i) {
    F_con[i] = ghl_m1_compensated_dot3(metric->gammaUU[i], rad_state->F);
    if(!isfinite(F_con[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  const double alpha = metric->lapse;
  const double sqrt_detgamma = metric->sqrt_detgamma;

  const bool beam = ghl_m1_is_null_beam(metric, rad_state)
                    && ghl_m1_matches_beam_pressure(rad_state, closure, F_con);
  const double *beam_flux = beam ? F_con : NULL;
  geometry_sum energy = { .volume = sqrt_detgamma };
  add_pressure_contraction(&energy, alpha, closure->P, curv->K, beam_flux, rad_state->E);
  for(int i = 0; i < 3; i++) {
    add_source_product(&energy, -F_con[i], metric_derivs[i]->lapse);
  }
  const double S_E = densitized_source(&energy);
  if(!isfinite(S_E)) {
    return ghl_error_m1_invalid_state;
  }

  double S[3];
  for(int i = 0; i < 3; i++) {
    const ghl_metric_quantities *restrict d_i = metric_derivs[i];
    geometry_sum momentum = { .volume = sqrt_detgamma };
    add_source_product(&momentum, -rad_state->E, d_i->lapse);
    for(int j = 0; j < 3; j++) {
      add_source_product(&momentum, rad_state->F[j], d_i->betaU[j]);
    }
    add_pressure_contraction(
          &momentum, 0.5 * alpha, closure->P, d_i->gammaDD, beam_flux, rad_state->E);
    S[i] = densitized_source(&momentum);
    if(!isfinite(S[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  geometry_sources->S_E = S_E;
  for(int i = 0; i < 3; i++) {
    geometry_sources->S[i] = S[i];
  }

  return ghl_success;
}
