# Neutrino M1 Contract

This page defines the host-neutral grey, one-group, three-species local
contract. The source of truth is `GRHayL/include/ghl_m1.h` and the
implementations named by the two Radiation make manifests.

## State and ordering

Species are ordered `{nue, anue, nux}`. Each local state is
`{N, E, Fx, Fy, Fz}` and is undensitized. `N` is the transported number
density, `E` is Eulerian radiation energy density, and `F_i` are covariant
Eulerian flux components. A host may store densitized values but must
undensitize before calling local kernels and apply the declared metric factor
once when storing returned face or matter quantities.

The number floor is separate from the energy/flux realizability repair. The
default electron-fraction convention uses only the charged-current lepton
exchange; the `ghl_m1_neutrino_ye_from_signed_total_number` source option is
an opt-in alternative that derives `dYe_matter` from signed total-number
bookkeeping. Under the default, total radiation-number exchange remains a
separate diagnostic and is not folded into `Y_e`.

## Frozen inputs

The source-policy dispatcher receives a frozen metric, frozen fluid primitives,
frozen rate bundle, validated `state_input`, validated `state_transport`, the
coordinate-time stage `dt`, and positive baryon-density normalization. Lower-
level homogeneous and thin source calls receive one validated `state_in`,
which is their source base; they do not receive a separate transport-predicted
state. The paired electron-flavor source call receives `state_input[2]` and
`state_transport[2]` arrays in its coupled interface and uses the transport
array as its paired source base.
The library forms `dt_alpha = alpha * dt` and uses that lapse-weighted interval
for all local radiation-source evolution, stiffness decisions, and implicit
residuals. These pointwise source routines perform no EOS lookup, host-matter update, grid
traversal, boundary operation, or stage tracking.

The optional `enforce_mean_energy_bounds` setting checks the comoving endpoint
ratio `J*Gamma_N/N` after repair. This applies to the ordinary implicit update,
the thin/thick/scattering compatibility paths, and both thin-update wrappers.
Each positive bound is enforced independently; a nonpositive lower or upper
bound disables that bound. An out-of-bounds endpoint is rejected without
clamping. Endpoint validation rejects nonfinite `N` and `N < N_floor`; after
that floor check, only `N == 0` skips the ratio calculation. Any other
accepted nonzero `N`, including `N == N_floor`, is checked against the enabled
bounds. The separate mean-energy diagnostic may mark `N <= N_floor` invalid.

With fixed grey coefficients in the branched source policy, the endpoint-number projection applies to the
thin, thick, scattering, and general implicit endpoints. A
`thermalized_number_threshold < 0` disables the equilibrium mean-energy
projection for the number update. A nonnegative threshold selects it when
`dt_alpha*kappa_a_N >= thermalized_number_threshold`; zero selects it even when
opacity and `dt` are zero, so the projection can change `N` without a
time-integrated number source. The threshold comparison is scaled to avoid
overflow or underflow during selection, but a genuinely nonrepresentable final
endpoint remains an error. The projection remains distinct from backward-Euler
number integration and the separate `N_floor` repair.

## Fixed numerical path

Canonical neutrino transport calls use the same primary numerical method:

- metric light-cone wave speeds, with no optical-depth cap;
- realizability repair by the `E^2(1-epsilon)/F^2` flux rescale;
- a full four-dimensional primary closure with the radiation trace invariant
  enforced on every published tensor. A finite tensor that fails pressure or
  Eulerian covariance positivity, or an exact-zero-flux candidate that fails tensor validation, uses
  the built-in Eulerian Minerbo admissibility fallback and is reported with
  `four_point_compatibility=false`; and
- four-point blended Rusanov transport, with no separate diffusion correction.

`ghl_m1_compute_neutrino_diffusion_flux` is a public optional helper and is
tested separately; it is not selected by the canonical four-point transport
operation and does not define an alternative neutrino transport route.

The [local implicit solver](m1-implicit-newton-and-failure-policy.md)
selects its residual and Jacobian according to the active interactions.

The realizability margin, energy floor, closure root and residual tolerances,
closure iteration limits, finite-difference step sizes, Newton iteration limits
and tolerances, and four-point limiter/opacity-suppression parameters remain
ordinary configurable numerical controls within their documented ranges. They
tune this method; they do not select an alternative method.

The pressure and Eulerian covariance positivity guards belong to closure
construction. Supplied-closure consumers check finite pressure entries, trace,
and symmetry without repeating those guards. The caller supplies an admissible
closure matching the metric, primitives, and E/F state; see the
[public API prerequisites](m1-public-api-quick-reference.md#prerequisites-and-outputfailure-boundaries)
and `ghl_m1_validate_closure_tensor` in
[ghl_m1_utils.h](../../../GRHayL/Radiation/ghl_m1_utils.h).

## Four-point transport

The canonical face operation consumes four neighboring values for each
component, physical cell-centered fluxes on the two sides, adjacent uncapped
metric light-cone speeds, face opacity, coordinate spacing, and the face metric
factor. Inputs are undensitized and use `{N,E,Fx,Fy,Fz}`. The result is one
final face flux, densitized exactly once. The host assembles the stencil and
computes the final divergence.

For the input opacity, use the [stage calls](neutrino-interaction-closures.md#state-based-transport-and-collision-interfaces).
For distinct cell and face volumes, use the [prepared face operation](m1-host-stage-and-volume-weighted-integration.md).

The operation returns limiter/sawtooth and opacity-suppression diagnostics. A
wavespeed cap or separately enabled diffusion correction is not part of the
canonical route. The generic two-state Rusanov operation remains available to
other shared callers but is not an alternative neutrino M1 path.

## Transactional source update

Electron pair, plasmon, and bremsstrahlung channels use
`ghl_m1_solve_neutrino_pair_source_update`, with inputs ordered `{nue, anue}`.
It advances independent charged-current/scattering sources and then a shared
pair reaction. Both number increments from the pair stage are equal; its
electron-fraction increment is zero. Either both final states and exchange
packets are published or both source bases are retained with zero packets.
Number-floor injections are rejected. The
[pair collision model](neutrino-pair-source-model.md) covers shared number,
the frozen-normalization split and the partner density used for extinction.
See the [single-species restrictions](neutrino-interaction-channels.md#validation-identities)
when choosing the update.

Single-species source calls reject separated pair coefficients and legacy
aggregate electron-number coefficients containing non-charged-current
reactions. The following dispatcher options describe the single-species path;
they do not select a different paired collision model.

The source-policy dispatcher is transactional and uses the transport-predicted
state as its source base. Homogeneous and thin wrappers are transactional
around their single `state_in` source base. Newton uses a line search and
can retry with substeps. Any thin, thick, or scattering-regime reductions are
internal source handling; they do not expose a second M1 transport or closure
method.

`interaction_sources_already_applied` is rejected with a dedicated
double-application error so an explicit source is not applied again by the
local implicit stage. Existing closure-fallback and terminal-recovery behavior
continues to follow the source-update contract.

For the dispatcher, every successful update is measured relative to
`state_transport`, not `state_input`. The dispatcher returns the updated state,
radiation increments, the total radiation-number increment, the charged-current
lepton increment, equal-and-opposite densitized matter energy/momentum
increments, and path diagnostics. It never owns an RK counter or publishes a
Newton guess.

## Failure and fallback behavior

Dispatcher outputs are initialized transactionally to `state_transport` and a
zero exchange packet. Invalid inputs, rate/provider failure, closure rejection,
Newton failure, disallowed fallback, and double application leave those values
unchanged/zero. The existing terminal no-update return is preserved and is
identified separately from a hard failure. A successful branch reports its
source-regime handling and whether a closure fallback was used.

## Exchange and units

Radiation increments in the exchange packet are undensitized. Matter energy
and momentum increments are densitized with the supplied metric determinant;
the electron-fraction recommendation uses charged-current lepton exchange
and baryon normalization by default. The single-species source dispatcher can
select `ghl_m1_neutrino_ye_from_signed_total_number`, which instead uses
`rates->lepton_weight * dN_rad_total`; `dL_rad_cc` remains available separately.
See [exchange equations](m1-exchange-equations.md) and
[the source dispatcher](../../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_source_update.c).
The paired electron-flavor operator retains its charged-current composition
exchange and adds no pair contribution to `dYe_matter`.

The baryon normalization is the undensitized Eulerian baryon number density
`n_b_cons = W*rho/m_b`. Convert a densitized host variable before passing it;
the charged-current radiation-number increment used in `dYe` is undensitized.

The host aggregates three species before limiting. It computes one admissible
scalar interval from radiation positivity/realizability, matter energy and
momentum, electron-fraction bounds, and EOS/Con2Prim restrictions. That same
scalar multiplies every species' radiation increment and every paired matter
and electron-fraction increment before matter recovery and publication.

## Provider and stage boundary

See the [rate-provider contract](rate-provider-contract.md) for the full
provider boundary. The provider owns rate construction, caching, units, and
provider diagnostics.
The host chooses when to refresh the provider and passes one frozen bundle to
each local solve. Rates are refreshed only at the declared next stage. The
host initializes caller-owned `ghl_m1_neutrino_diagnostics` and
`ghl_neutrino_rate_provider_cache` records before first use and does not share
either mutable record across concurrent calls without synchronization. The
default provider is the table-backed NRPyLeakage provider (HDF5 required). Synthetic models live
only in test-local support.

## Ground Truth

- `GRHayL/include/ghl_m1.h`
- `docs/raw/Radiation_integration_contract.md`
- `GRHayL/Radiation/make.code.defn`
- `GRHayL/Radiation/Neutrinos/make.code.defn`
- `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_source_update.c`,
  `ghl_m1_neutrino_pair_source.c`, and
  `ghl_m1_neutrino_implicit_{residual,jacobian,solve}.c` (source-update
  behaviors); `ghl_m1_neutrino_rates.c` and `ghl_m1_neutrino_repair.c`
  (rate validation and repair); `ghl_m1_neutrino_lepton_increment.c` and
  `ghl_m1_neutrino_exchange.c` (exchange assembly)
- `GRHayL/include/make.code.defn`
