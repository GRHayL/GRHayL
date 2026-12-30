#ifndef GHL_M1_FLUX_H_
#define GHL_M1_FLUX_H_

#include "ghl_m1_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @addtogroup Radiation
 *  @{ */

/**
 * @ingroup m1_transport
 * @brief Compute the characteristic wavespeeds used by the M1 transport flux.
 *
 * This routine returns conservative light-cone speed estimates,
 * -beta^d +/- alpha sqrt(gamma^{dd}). It does not compute closure-dependent
 * M1 eigenvalue estimates or apply an optical-depth cap.
 *
 * metric_face must provide a coherent face metric with SPD and
 * inverse-consistent gammaDD and gammaUU tensors.
 */
ghl_error_codes_t ghl_m1_compute_raw_lightcone_speeds(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      double *restrict s_minus_raw,
      double *restrict s_plus_raw);

/**
 * @ingroup m1_transport
 * @brief Compute a thin-limit estimate of the M1 signal speed along a coordinate
 * direction d.
 *
 * For unit flux direction n, the estimate is the larger
 * of |+alpha n^d - beta^d| and |-alpha n^d - beta^d|, capped by the local
 * light-cone speed. It vanishes transverse to a beam in flat space with
 * zero shift.
 *
 * Resolved finite-width states use the full metric light cone, including
 * near-streaming states. The directional projection applies only at the beam endpoint.
 */
ghl_error_codes_t ghl_m1_compute_thin_limit_characteristic_speed(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_direction_t direction,
      double *restrict signal_speed);

/** @ingroup m1_transport */
ghl_error_codes_t ghl_m1_clip_hll_speeds(
      const double s_minus_raw,
      const double s_plus_raw,
      double *restrict s_minus,
      double *restrict s_plus);

/** @ingroup m1_transport */
ghl_error_codes_t ghl_m1_compute_wavespeeds(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      double *restrict s_minus,
      double *restrict s_plus);

/**
 * @ingroup m1_transport
 * @brief Undensitized pointwise physical E/F_i flux in one coordinate direction.
 */
ghl_error_codes_t ghl_m1_compute_physical_flux(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      double *restrict flux_E,
      double flux_F[3]);

/**
 * @ingroup m1_transport
 * @brief Symmetric M1 Rusanov E/F_i flux from caller-supplied physical fluxes.
 */
ghl_error_codes_t ghl_m1_compute_rusanov_flux(
      const ghl_m1_rad_state *restrict state_L,
      const ghl_m1_rad_state *restrict state_R,
      const double physical_flux_E_L,
      const double physical_flux_F_L[3],
      const double physical_flux_E_R,
      const double physical_flux_F_R[3],
      const double speed,
      double *restrict flux_E,
      double flux_F[3]);

/**
 * @ingroup m1_transport
 * @brief Compute a component-wise symmetric Rusanov interface flux.
 *
 * The component arrays contain undensitized conserved quantities and their
 * corresponding physical fluxes on the left and right sides. The same
 * nonnegative speed is applied to every component. Inputs and candidates are
 * checked before writing the flux, so an error leaves the output buffer
 * unchanged.
 *
 * @param state_L Undensitized left state with @p component_count components.
 * @param state_R Undensitized right state with @p component_count components.
 * @param physical_flux_L Undensitized physical flux corresponding to
 *        @p state_L.
 * @param physical_flux_R Undensitized physical flux corresponding to
 *        @p state_R.
 * @param component_count Positive number of components in each array.
 * @param speed Nonnegative interface speed applied componentwise.
 * @param flux Output numerical flux with @p component_count components. It is
 *        not densitized by this helper.
 * @return @c ghl_success after writing @p flux. An error leaves @p flux unchanged.
 */
ghl_error_codes_t ghl_calculate_Rusanov_flux(
      const double *restrict state_L,
      const double *restrict state_R,
      const double *restrict physical_flux_L,
      const double *restrict physical_flux_R,
      const int component_count,
      const double speed,
      double *restrict flux);

/**
 * @ingroup m1_transport
 * @brief Scalar symmetric Rusanov flux, used by neutrino number transport.
 */
ghl_error_codes_t ghl_m1_compute_number_rusanov_flux(
      const double N_L,
      const double N_R,
      const double physical_flux_L,
      const double physical_flux_R,
      const double speed,
      double *restrict number_flux);

/**
 * @ingroup m1_transport
 * @brief GRHayL ordering for the five grey-neutrino transport components.
 */
typedef enum {
  ghl_m1_neutrino_transport_N = 0,
  ghl_m1_neutrino_transport_E,
  ghl_m1_neutrino_transport_Fx,
  ghl_m1_neutrino_transport_Fy,
  ghl_m1_neutrino_transport_Fz,
  ghl_m1_neutrino_transport_component_count
} ghl_m1_neutrino_transport_component_t;

/** @ingroup m1_transport */
typedef struct ghl_m1_four_point_transport_diagnostics {
  double phi[ghl_m1_neutrino_transport_component_count];
  bool sawtooth[ghl_m1_neutrino_transport_component_count];
  double opacity_suppression;
  double face_speed;
} ghl_m1_four_point_transport_diagnostics;

/**
 * @ingroup m1_transport
 * @brief Compute the blended flux at one face from a four-point stencil.
 *
 * State and physical-flux inputs are undensitized and use
 * {N,E,Fx,Fy,Fz}. The stencil is {j-1,j,j+1,j+2}; physical_flux_L/R and
 * speed_L/R belong to j and j+1. delta_x is coordinate spacing, not proper
 * face-normal thickness. The returned flux is multiplied by the face
 * sqrt(det(gamma)) exactly once. Supply uncapped
 * light-cone speeds. The separate diffusion correction is not part of this
 * operator.
 *
 * @param m1_params Initialized M1 limiter parameters, including
 *        the four-point stencil settings.
 * @param metric_face Coherent face metric, including a positive
 *        @c sqrt_detgamma used for the single output densitization.
 * @param state_stencil Four states in stencil order {j-1,j,j+1,j+2}; each
 *        row uses the component order {N,E,Fx,Fy,Fz}.
 * @param physical_flux_L Undensitized physical flux at cell j, in the same
 *        five-component order.
 * @param physical_flux_R Undensitized physical flux at cell j+1, in the same
 *        five-component order.
 * @param speed_L Uncapped light-cone speed associated with cell j.
 * @param speed_R Uncapped light-cone speed associated with cell j+1.
 * @param kappa_face Face transport opacity in code inverse-length units,
 *        consistent with @p delta_x.
 * @param delta_x Coordinate spacing in the selected direction. This is not
 *        proper normal spacing.
 * @param flux_tilde Output densitized face flux in {N,E,Fx,Fy,Fz} order.
 * @param diagnostics Optional output diagnostics. Pass NULL when they are not
 *        needed.
 * @return @c ghl_success after writing the flux. On error the output flux and
 *         diagnostics remain unchanged.
 */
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
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/** @ingroup m1_transport
 * @brief Use proper face-normal spacing with physical opacity.
 * Supply delta_l from ghl_m1_compute_face_normal_delta_l. Other arguments and
 * output conventions match ghl_m1_compute_neutrino_four_point_transport_flux.
 */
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
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/**
 * @ingroup m1_transport
 * @brief Evaluate a four-point blended face flux from volume-weighted operands.
 *
 * The caller must supply the four stencil states after applying the desired
 * cell-volume factors and both physical face fluxes after applying the
 * desired face-volume factor. The stencil is {j-1,j,j+1,j+2}; the prepared
 * physical_flux_L/R and speed_L/R belong to j and j+1. The function applies
 * the same Rusanov flux, componentwise limiter, opacity suppression, and
 * high/low blend as
 * @c ghl_m1_compute_neutrino_four_point_transport_flux, but does not inspect
 * or multiply by a face metric. The returned flux is therefore already
 * weighted according to the caller's volume-weighted operands. The opacity
 * and coordinate-spacing controls retain the same units and meaning as in
 * the pointwise API. Supply uncapped light-cone
 * speeds. The separate diffusion correction is not part of this operator.
 *
 * This entry point is intentionally separate from the pointwise API: do not
 * pass volume-weighted operands to the pointwise function, which applies its
 * one face-metric densitization factor.
 *
 * @param m1_params Initialized M1 limiter parameters, including
 *        the four-point stencil settings.
 * @param state_stencil Four already volume-weighted states in stencil order
 *        {j-1,j,j+1,j+2}; each row uses {N,E,Fx,Fy,Fz}.
 * @param physical_flux_L Volume-weighted physical flux at cell j.
 * @param physical_flux_R Volume-weighted physical flux at cell j+1.
 * @param speed_L Uncapped light-cone speed associated with cell j.
 * @param speed_R Uncapped light-cone speed associated with cell j+1.
 * @param kappa_face Face transport opacity in code inverse-length units,
 *        consistent with @p delta_x.
 * @param delta_x Coordinate spacing in the selected direction. This is not
 *        proper normal spacing.
 * @param flux_tilde Output volume-weighted face flux in {N,E,Fx,Fy,Fz} order.
 * @param diagnostics Optional output diagnostics. Pass NULL when they are not
 *        needed.
 * @return @c ghl_success after writing the flux. On error the output flux and
 *         diagnostics remain unchanged.
 */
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
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/** @ingroup m1_transport
 * @brief Use proper face-normal spacing with physical opacity.
 * Supply delta_l from ghl_m1_compute_face_normal_delta_l. Other arguments and
 * output conventions match
 * ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux.
 */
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
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/**
 * @ingroup m1_transport
 * @brief Compute the candidate and the full scalar Rusanov flux together.
 *
 * Operands and densitization match ghl_m1_compute_neutrino_four_point_transport_flux.
 * Both five-component outputs are required and must be disjoint; neither
 * output nor optional diagnostics changes on error. The anchor uses the same
 * uncapped face speed and physical operands as the candidate, with no opacity
 * suppression or high-order correction. The host applies the common factor,
 * computes the flux divergence, checks the domain and updates the conserved variables.
 */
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
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/** @ingroup m1_transport
 * @brief Use proper face-normal spacing with physical opacity.
 * Supply delta_l from ghl_m1_compute_face_normal_delta_l. Other arguments and
 * output conventions match ghl_m1_compute_neutrino_four_point_transport_flux_pair.
 */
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
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/**
 * @ingroup m1_transport
 * @brief Paired candidate/anchor variant for already volume-weighted operands.
 *
 * The same input requirements apply as for
 * ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux; no
 * additional metric or volume factor is applied. Output disjointness and
 * behavior on failure match the pointwise paired calculation.
 */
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
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/** @ingroup m1_transport
 * @brief Use proper face-normal spacing with physical opacity.
 * Supply delta_l from ghl_m1_compute_face_normal_delta_l. Other arguments and
 * output conventions match
 * ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux_pair.
 */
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
      ghl_m1_four_point_transport_diagnostics *restrict diagnostics);

/**
 * @ingroup m1_transport
 * @brief Compute one component of the four-point blended flux so a
 * caller can inspect the limiter decision independently of the full flux
 * update.
 */
ghl_error_codes_t ghl_m1_compute_four_point_flux_limiter(
      const ghl_m1_parameters *restrict m1_params,
      const double dum,
      const double duc,
      const double dup,
      double *restrict phi,
      bool *restrict sawtooth);

/** @ingroup m1_transport */
ghl_error_codes_t ghl_m1_compute_four_point_opacity_suppression(
      const ghl_m1_parameters *restrict m1_params,
      const double kappa_face,
      const double delta_x,
      double *restrict A);

/** @ingroup m1_transport */
ghl_error_codes_t ghl_m1_compute_four_point_blended_flux(
      const double flux_high,
      const double flux_low,
      const double phi,
      const bool sawtooth,
      const double A,
      double *restrict flux_num);

/**
 * @ingroup m1_transport
 * @brief Compute the proper face-normal thickness for a coordinate-direction face.
 *
 * For a face normal to x^d, this returns
 * delta_l = delta_x^d / sqrt(gamma^{dd}) using the supplied face metric.
 */
ghl_error_codes_t ghl_m1_compute_face_normal_delta_l(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double delta_x_d,
      double *restrict delta_l);

/**
 * @ingroup m1_transport
 * @brief Compute the thick-limit comoving radiation energy and validity flag.
 *
 * A return value of @ref ghl_success means that the arithmetic completed;
 * callers must still inspect `Jthick_is_valid`.  The candidate is usable by
 * the optional diffusion correction only when that flag is true, which
 * requires a finite, strictly positive value.  A completed calculation may
 * therefore return `ghl_success` with `*Jthick_is_valid == false`.
 */
ghl_error_codes_t ghl_m1_compute_Jthick(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      double *restrict Jthick,
      bool *restrict Jthick_is_valid);

/**
 * @ingroup m1_transport
 * @brief Compute the harmonic face diffusion coefficient from transport opacities.
 */
ghl_error_codes_t ghl_m1_compute_harmonic_diffusion_coefficient(
      const double chi_tr_L,
      const double chi_tr_R,
      double *restrict D_face);

/**
 * @ingroup m1_transport
 * @brief Apply the optional Fick diffusion correction to an HLL energy flux.
 *
 * This gradient-only interface assumes negligible acceleration. For static
 * matter in a varying lapse use ghl_m1_compute_static_diffusion_flux.
 * The caller selects this route explicitly; the ordinary public HLL/Rusanov
 * fluxes remain unchanged. On any non-success return, every non-NULL output
 * argument is unchanged. When no correction is needed, return the input HLL
 * flux and `a_face = 1` when requested. Otherwise return
 * the corrected flux and its blend factor.
 */
ghl_error_codes_t ghl_m1_compute_diffusion_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double hll_flux_tildeE,
      const double E_star,
      const double Jthick_L,
      const bool Jthick_L_is_valid,
      const double Jthick_R,
      const bool Jthick_R_is_valid,
      const double gradJthick_face[3],
      const double W_face,
      const double V_face[3],
      const double chi_tr_face,
      const double D_face,
      const double delta_l,
      double *restrict corrected_flux_tildeE,
      double *restrict a_face);

/**
 * @ingroup m1_transport
 * @brief Energy diffusion for static matter in a static, zero-shift metric.
 *
 * Supply coordinate covectors for the gradients of J and log(lapse) at the face.
 * The driving force is grad J + 4 J grad log(lapse), with the arithmetic face
 * mean of the two J values. Neutrino callers supply the face transport opacity.
 */
ghl_error_codes_t ghl_m1_compute_static_diffusion_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double hll_flux_tildeE,
      const double E_star,
      const double Jthick_L,
      const bool Jthick_L_is_valid,
      const double Jthick_R,
      const bool Jthick_R_is_valid,
      const double gradJthick_face[3],
      const double grad_log_lapse[3],
      const double chi_tr_face,
      const double D_face,
      const double delta_l,
      double *restrict corrected_flux_tildeE,
      double *restrict a_face);

#ifdef __cplusplus
}
#endif

/** @} */

#endif // GHL_M1_FLUX_H_
