# Radiation M1 Host Boundary

`GRHayL/Radiation` is a host-neutral library exposing pointwise and
host-prepared transport operations. It does not own mesh loops, reconstruction,
ghost zones, boundaries, AMR, schedules, stage sequencing, matter variables, or
`Con2Prim`.

## Host-owned transport

The host stores or converts its evolved variables, assembles the four-point
stencil, prepares the two adjacent physical fluxes and uncapped speeds, and
selects the transport boundary that matches its discretization. For pointwise
operands it calls `ghl_m1_compute_neutrino_four_point_transport_flux`; this
returns all five components in `{N,E,Fx,Fy,Fz}` and densitizes the face flux
exactly once. For distinct cell and face volumes, it instead forms
`U_prepared[j] = V_cell[j] * U[j]` and
`F_prepared[L/R] = V_face * F[L/R]`, then calls
`ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux`. The latter
returns an already volume-weighted face flux and applies no metric factor.
The host performs the final finite-volume divergence/update and owns the
finite-positive volume and finite-product checks. It must not pass prepared
operands through the pointwise API. Both operations use metric light-cone
speeds, the four-point blended Rusanov formula, and no separate diffusion
correction.

The generic two-state Rusanov route remains available to other shared callers,
but it is not the canonical neutrino M1 transport route. No host policy choice
can replace the canonical face operation with an optical-depth speed cap or a
separate diffusion correction; the optional diffusion helper is not a
replacement for that face operation.

Compute [stage opacities](neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces)
before forming the face opacity. The default provider can select inelastic
scattering, so a density-only call can fail even without electron pair emission.

## Host-owned source stage

For each one-body update, the host supplies frozen primitives, rates, the
pre-transport state, the transport-predicted state, `dt`, and the conserved
baryon-density normalization. For `nux`, and for electron-flavor rates that
contain only the independent charged-current/scattering fields, call
`ghl_m1_solve_neutrino_source_update`; it returns a temporary state, an
exchange packet, and diagnostics. For [partner-dependent rates](neutrino-interaction-channels.md#validation-identities),
call
`ghl_m1_solve_neutrino_pair_source_update` for `nue` and `anue` together. The
paired operation returns both temporary states, exchange packets, and
diagnostics transactionally and includes the independent one-body sources.
Legacy non-charged-current electron-number rates are rejected by the
single-species contract and are not a substitute for the paired fields.
Neither operation updates matter or tracks a host stage.

`dt` is the coordinate-time stage timestep. The library applies the metric
lapse once, as `dt_alpha = alpha * dt`, for source-policy decisions, predictors,
explicit updates, and the implicit solve. The host must not pre-apply the lapse.
Before first use, the host must initialize its caller-owned neutrino diagnostics
and provider cache with their public initializers; one cache/diagnostics record
must be used per independent cell or thread unless access is synchronized.

The host must:

1. solve all three species before publishing any result;
2. reject provider or solve failures without a partial update;
3. aggregate the packets and compute one admissible limiter interval;
4. intersect the interval with EOS and recovery restrictions;
5. apply the same `theta` to every radiation, matter, and `Y_e` increment;
6. recover matter primitives on a temporary candidate; and
7. publish the coupled result only after all checks succeed.

`dN_rad_total` is distinct from `dL_rad_cc`. The default `Y_e` increment uses
charged-current exchange. The single-species source dispatcher can select
`ghl_m1_neutrino_ye_from_signed_total_number` to derive `dYe_matter` from the
species-weighted total-number increment instead; `dL_rad_cc` remains separate.
The paired operator uses charged-current exchange and gives pair reactions no
`Y_e` increment. Use the [exchange equations](m1-exchange-equations.md) and
[dispatcher](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_source_update.c)
for the selected composition policy.

The host supplies the material rates for the stage. The
[local implicit solver](m1-implicit-newton-and-failure-policy.md) owns
the residual, Jacobian, line search and fallback substeps.

## Host implementation boundary

No host driver is included in this checkout. A downstream host is responsible
for the species loop, packet aggregation, admissibility interval, temporary
matter recovery, rollback, and one shared limiter scalar described above. Those
responsibilities remain outside the GRHayL build and dependency boundary.

The library documentation and focused checks therefore make no grid-level,
schedule-level, AMR, complete-evolution, or physical-validation claim.

## Local contract sources

- [`Radiation_integration_contract.md`](../../../docs/raw/Radiation_integration_contract.md)
- [`ghl_m1.h`](../../../GRHayL/include/ghl_m1.h)
- [`Radiation_pair_source_model.md`](../../../docs/raw/Radiation_pair_source_model.md)
