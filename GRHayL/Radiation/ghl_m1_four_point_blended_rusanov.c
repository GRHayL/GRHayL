#include "ghl_m1.h"
#include "ghl_m1_rusanov_private.h"
#include "ghl_m1_utils.h"

static bool ghl_m1_same_nonzero_sign(const double left, const double right) {
  return (left > 0.0 && right > 0.0) || (left < 0.0 && right < 0.0);
}

static bool ghl_m1_opposite_nonzero_sign(const double left, const double right) {
  return (left > 0.0 && right < 0.0) || (left < 0.0 && right > 0.0);
}

static double ghl_m1_minmod_scaled_ratio(
      const double theta,
      const double slope,
      const double central_slope) {
  const double ratio = slope / central_slope;
  if(isnormal(ratio)) {
    return theta * ratio;
  }

  // Recover the scaled ratio when the quotient alone loses range.
  return ghl_m1_scaled_product_ratio(theta, fabs(slope), 1.0, fabs(central_slope), true);
}

/*
 * The public Radiation Rusanov wrapper documents undensitized operands.
 * Keep this volume-weighted wrapper local while sharing the unit-agnostic
 * scalar arithmetic with that public wrapper.
 */
static ghl_error_codes_t ghl_m1_compute_neutrino_four_point_rusanov_flux(
      const double state_L[ghl_m1_neutrino_transport_component_count],
      const double state_R[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed,
      double flux[ghl_m1_neutrino_transport_component_count]) {
  // The transport core supplies local arrays and validated finite operands.
  double candidate_flux[ghl_m1_neutrino_transport_component_count];
  for(int component = 0; component < ghl_m1_neutrino_transport_component_count;
      ++component) {
    candidate_flux[component] = ghl_rusanov_candidate_finite(
          state_L[component], state_R[component], physical_flux_L[component],
          physical_flux_R[component], speed);
    if(!isfinite(candidate_flux[component])) {
      return ghl_error_m1_invalid_state;
    }
  }

  for(int component = 0; component < ghl_m1_neutrino_transport_component_count;
      ++component) {
    flux[component] = candidate_flux[component];
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_four_point_flux_limiter(
      const ghl_m1_parameters *restrict m1_params,
      const double dum,
      const double duc,
      const double dup,
      double *restrict phi,
      bool *restrict sawtooth) {
  if(m1_params == NULL || phi == NULL || sawtooth == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(dum) || !isfinite(duc) || !isfinite(dup)
     || !isfinite(m1_params->minmod_theta) || m1_params->minmod_theta < 0.0
     || m1_params->minmod_theta > 2.0) {
    return ghl_error_m1_invalid_state;
  }

  double candidate_phi = 0.0;
  bool candidate_sawtooth = false;
  if(ghl_m1_same_nonzero_sign(dup, duc) && ghl_m1_same_nonzero_sign(dum, duc)) {
    /*
     * theta == 0 selects phi = 0 for every stencil.  Forming the
     * ratios first lets an overflowing ratio turn 0 * inf into NaN, and fmin
     * then selects its other argument, giving the undissipated flux at
     * phi = 1.  Decide on theta before any division.
     */
    if(m1_params->minmod_theta == 0.0) {
      candidate_phi = 0.0;
    }
    else {
      const double left = ghl_m1_minmod_scaled_ratio(m1_params->minmod_theta, dum, duc);
      const double right = ghl_m1_minmod_scaled_ratio(m1_params->minmod_theta, dup, duc);
      candidate_phi = fmin(1.0, fmin(left, right));
    }
  }
  else if(
        ghl_m1_opposite_nonzero_sign(dup, duc)
        && ghl_m1_opposite_nonzero_sign(dum, duc)) {
    candidate_sawtooth = true;
  }

  *phi = candidate_phi;
  *sawtooth = candidate_sawtooth;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_four_point_opacity_suppression(
      const ghl_m1_parameters *restrict m1_params,
      const double kappa_face,
      const double delta,
      double *restrict A) {
  if(m1_params == NULL || A == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(kappa_face) || kappa_face < 0.0 || !isfinite(delta) || delta <= 0.0
     || !isfinite(m1_params->mindiss) || m1_params->mindiss < 0.0
     || m1_params->mindiss > 1.0) {
    return ghl_error_m1_invalid_state;
  }

  double candidate_A = 1.0;
  // Divide by the smaller factor first when the width would overflow.
  // Its reciprocal can still be a representable subnormal.
  const double smaller = fmin(delta, kappa_face);
  const double larger = fmax(delta, kappa_face);
  if(smaller > 1.0 && larger > DBL_MAX / smaller) {
    candidate_A = (1.0 / smaller) / larger;
  }
  else {
    const double optical_width = delta * kappa_face;
    if(optical_width > 1.0) {
      candidate_A = 1.0 / optical_width;
    }
  }
  candidate_A = fmax(candidate_A, m1_params->mindiss);
  *A = candidate_A;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_four_point_blended_flux(
      const double flux_high,
      const double flux_low,
      const double phi,
      const bool sawtooth,
      const double A,
      double *restrict flux_num) {
  if(flux_num == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(flux_high) || !isfinite(flux_low) || !isfinite(phi) || phi < 0.0
     || phi > 1.0 || !isfinite(A) || A < 0.0 || A > 1.0) {
    return ghl_error_m1_invalid_state;
  }

  const double dissipation = sawtooth ? 1.0 : A;
  if(ghl_m1_opposite_nonzero_sign(flux_high, flux_low)) {
    // Accumulate the weighted fluxes separately to avoid rounding their
    // difference. Keep the low part of 1-phi for small positive phi.
    const ghl_m1_compensated_pair weight = ghl_m1_compensated_sum(1.0, -phi);
    ghl_m1_compensated_pair sum = { flux_high, 0.0 };
    ghl_m1_add_triple_product(&sum, -flux_high, weight.hi, dissipation);
    ghl_m1_add_triple_product(&sum, flux_low, weight.hi, dissipation);
    if(weight.lo != 0.0) {
      ghl_m1_add_triple_product(&sum, -flux_high, weight.lo, dissipation);
      ghl_m1_add_triple_product(&sum, flux_low, weight.lo, dissipation);
    }
    *flux_num = sum.hi + sum.lo;
    return ghl_success;
  }
  // Form the high-order weight independently. A small positive phi can
  // disappear in 1 - phi even when its flux contribution is significant.
  const double low_weight = dissipation * (1.0 - phi);
  const double high_weight = (1.0 - dissipation) + dissipation * phi;
  const double difference = flux_high - flux_low;
  if(low_weight < DBL_MIN && dissipation > 0.0 && phi < 1.0) {
    // Here 1 - low_weight rounds to one. Combine the exponents before
    // rounding the low flux contribution to avoid losing it entirely.
    *flux_num
          = flux_high
            + ghl_m1_scaled_product_ratio(dissipation, 1.0 - phi, flux_low, 1.0, false);
  }
  else if(low_weight <= 0.5) {
    *flux_num = flux_high - low_weight * difference;
  }
  else {
    *flux_num = flux_low + high_weight * difference;
  }
  return ghl_success;
}

static ghl_error_codes_t ghl_m1_compute_neutrino_four_point_transport_core(
      const ghl_m1_parameters *restrict m1_params,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      double rusanov_flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  // Keep all candidates local until every component has passed validation so
  // a failed volume-weighted calculation leaves all outputs unchanged.
  if(m1_params == NULL || state_stencil == NULL || physical_flux_L == NULL
     || physical_flux_R == NULL || flux_tilde == NULL) {
    return ghl_error_m1_null_pointer;
  }

  if(!isfinite(speed_L) || speed_L < 0.0 || !isfinite(speed_R) || speed_R < 0.0
     || !isfinite(kappa_face) || kappa_face < 0.0 || !isfinite(delta_x)
     || delta_x <= 0.0) {
    return ghl_error_m1_invalid_state;
  }

  const double face_speed = fmax(speed_L, speed_R);

  // Validate all volume-weighted operands before invoking the private
  // componentwise Rusanov arithmetic.
  double state_L[ghl_m1_neutrino_transport_component_count];
  double state_R[ghl_m1_neutrino_transport_component_count];
  double flux_L[ghl_m1_neutrino_transport_component_count];
  double flux_R[ghl_m1_neutrino_transport_component_count];
  for(int component = 0; component < ghl_m1_neutrino_transport_component_count;
      ++component) {
    state_L[component] = state_stencil[1][component];
    state_R[component] = state_stencil[2][component];
    flux_L[component] = physical_flux_L[component];
    flux_R[component] = physical_flux_R[component];
    if(!isfinite(state_stencil[0][component]) || !isfinite(state_stencil[1][component])
       || !isfinite(state_stencil[2][component])
       || !isfinite(state_stencil[3][component]) || !isfinite(flux_L[component])
       || !isfinite(flux_R[component])) {
      return ghl_error_m1_invalid_state;
    }
  }

  double flux_low[ghl_m1_neutrino_transport_component_count];
  const ghl_error_codes_t rusanov_error
        = ghl_m1_compute_neutrino_four_point_rusanov_flux(
              state_L, state_R, flux_L, flux_R, face_speed, flux_low);
  if(rusanov_error != ghl_success) {
    return ghl_error_m1_invalid_state;
  }

  double candidate_flux[ghl_m1_neutrino_transport_component_count];
  ghl_m1_four_point_transport_diagnostics candidate_diagnostics;
  candidate_diagnostics.face_speed = face_speed;

  double opacity_suppression = 0.0;
  ghl_error_codes_t error = ghl_m1_compute_four_point_opacity_suppression(
        m1_params, kappa_face, delta_x, &opacity_suppression);
  if(error != ghl_success) {
    return error;
  }

  for(int component = 0; component < ghl_m1_neutrino_transport_component_count;
      ++component) {
    double phi = 0.0;
    bool sawtooth = false;
    const double dum = state_stencil[1][component] - state_stencil[0][component];
    const double duc = state_stencil[2][component] - state_stencil[1][component];
    const double dup = state_stencil[3][component] - state_stencil[2][component];
    // A stencil slope beyond double range is rejected.
    if(!isfinite(dum) || !isfinite(duc) || !isfinite(dup)) {
      return ghl_error_m1_invalid_state;
    }
    error = ghl_m1_compute_four_point_flux_limiter(
          m1_params, dum, duc, dup, &phi, &sawtooth);
    if(error != ghl_success) {
      return error;
    }

    const double flux_high
          = ghl_rusanov_average_finite(flux_L[component], flux_R[component]);
    double blended_flux = 0.0;
    // The helpers above establish finite fluxes, phi and suppression in
    // [0,1]; the output is a local object. Validation cannot fail here.
    (void)ghl_m1_compute_four_point_blended_flux(
          flux_high, flux_low[component], phi, sawtooth, opacity_suppression,
          &blended_flux);

    // Apply the optical width to the flux before its reciprocal loses
    // precision. The two factors are both greater than one here.
    if(!sawtooth && opacity_suppression < DBL_MIN && m1_params->mindiss == 0.0) {
      const double low = (flux_low[component] / kappa_face) / delta_x;
      const double high = (flux_high / kappa_face) / delta_x;
      blended_flux = fma(1.0 - phi, low - high, flux_high);
    }
    candidate_flux[component] = blended_flux;
    candidate_diagnostics.phi[component] = phi;
    candidate_diagnostics.sawtooth[component] = sawtooth;
  }
  candidate_diagnostics.opacity_suppression = opacity_suppression;

  for(int component = 0; component < ghl_m1_neutrino_transport_component_count;
      ++component) {
    flux_tilde[component] = candidate_flux[component];
    if(rusanov_flux_tilde != NULL) {
      rusanov_flux_tilde[component] = flux_low[component];
    }
  }
  if(diagnostics != NULL) {
    *diagnostics = candidate_diagnostics;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux(
      const ghl_m1_parameters *restrict m1_params,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  return ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux_with_proper_spacing(
        m1_params, state_stencil, physical_flux_L, physical_flux_R, speed_L, speed_R,
        kappa_face, delta_x, flux_tilde, diagnostics);
}

ghl_error_codes_t
ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux_with_proper_spacing(
      const ghl_m1_parameters *restrict m1_params,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_l,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  return ghl_m1_compute_neutrino_four_point_transport_core(
        m1_params, state_stencil, physical_flux_L, physical_flux_R, speed_L, speed_R,
        kappa_face, delta_l, flux_tilde, NULL, diagnostics);
}

static ghl_error_codes_t compute_densitized_transport_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      double rusanov_flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  // Validate before preparing operands or touching caller outputs.
  if(m1_params == NULL || metric_face == NULL || state_stencil == NULL
     || physical_flux_L == NULL || physical_flux_R == NULL || flux_tilde == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const double volume = metric_face->sqrt_detgamma;
  if(!isfinite(volume) || volume <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }

  double candidate[ghl_m1_neutrino_transport_component_count];
  double anchor[ghl_m1_neutrino_transport_component_count];
  ghl_m1_four_point_transport_diagnostics candidate_diagnostics;
  const ghl_error_codes_t error = ghl_m1_compute_neutrino_four_point_transport_core(
        m1_params, state_stencil, physical_flux_L, physical_flux_R, speed_L, speed_R,
        kappa_face, delta_x, candidate, rusanov_flux_tilde != NULL ? anchor : NULL,
        diagnostics != NULL ? &candidate_diagnostics : NULL);
  if(error != ghl_success) {
    return error;
  }
  for(int component = 0; component < ghl_m1_neutrino_transport_component_count;
      ++component) {
    candidate[component] *= volume;
    if(!isfinite(candidate[component])) {
      return ghl_error_m1_invalid_state;
    }
    if(rusanov_flux_tilde != NULL) {
      anchor[component] *= volume;
      if(!isfinite(anchor[component])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }
  for(int component = 0; component < ghl_m1_neutrino_transport_component_count;
      ++component) {
    flux_tilde[component] = candidate[component];
    if(rusanov_flux_tilde != NULL) {
      rusanov_flux_tilde[component] = anchor[component];
    }
  }
  if(diagnostics != NULL) {
    *diagnostics = candidate_diagnostics;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_four_point_transport_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  return ghl_m1_compute_neutrino_four_point_transport_flux_with_proper_spacing(
        m1_params, metric_face, state_stencil, physical_flux_L, physical_flux_R, speed_L,
        speed_R, kappa_face, delta_x, flux_tilde, diagnostics);
}

ghl_error_codes_t ghl_m1_compute_neutrino_four_point_transport_flux_with_proper_spacing(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_l,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  return compute_densitized_transport_flux(
        m1_params, metric_face, state_stencil, physical_flux_L, physical_flux_R, speed_L,
        speed_R, kappa_face, delta_l, flux_tilde, NULL, diagnostics);
}

ghl_error_codes_t ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux_pair(
      const ghl_m1_parameters *restrict m1_params,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      double rusanov_flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  return ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux_pair_with_proper_spacing(
        m1_params, state_stencil, physical_flux_L, physical_flux_R, speed_L, speed_R,
        kappa_face, delta_x, flux_tilde, rusanov_flux_tilde, diagnostics);
}

ghl_error_codes_t
ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux_pair_with_proper_spacing(
      const ghl_m1_parameters *restrict m1_params,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_l,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      double rusanov_flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  if(rusanov_flux_tilde == NULL) {
    return ghl_error_m1_null_pointer;
  }
  return ghl_m1_compute_neutrino_four_point_transport_core(
        m1_params, state_stencil, physical_flux_L, physical_flux_R, speed_L, speed_R,
        kappa_face, delta_l, flux_tilde, rusanov_flux_tilde, diagnostics);
}

ghl_error_codes_t ghl_m1_compute_neutrino_four_point_transport_flux_pair(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_x,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      double rusanov_flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  return ghl_m1_compute_neutrino_four_point_transport_flux_pair_with_proper_spacing(
        m1_params, metric_face, state_stencil, physical_flux_L, physical_flux_R, speed_L,
        speed_R, kappa_face, delta_x, flux_tilde, rusanov_flux_tilde, diagnostics);
}

ghl_error_codes_t
ghl_m1_compute_neutrino_four_point_transport_flux_pair_with_proper_spacing(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const double state_stencil[4][ghl_m1_neutrino_transport_component_count],
      const double physical_flux_L[ghl_m1_neutrino_transport_component_count],
      const double physical_flux_R[ghl_m1_neutrino_transport_component_count],
      const double speed_L,
      const double speed_R,
      const double kappa_face,
      const double delta_l,
      double flux_tilde[ghl_m1_neutrino_transport_component_count],
      double rusanov_flux_tilde[ghl_m1_neutrino_transport_component_count],
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics) {
  if(rusanov_flux_tilde == NULL) {
    return ghl_error_m1_null_pointer;
  }
  return compute_densitized_transport_flux(
        m1_params, metric_face, state_stencil, physical_flux_L, physical_flux_R, speed_L,
        speed_R, kappa_face, delta_l, flux_tilde, rusanov_flux_tilde, diagnostics);
}
