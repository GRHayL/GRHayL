# Radiation M1 unit tests

The focused tests cover grey neutrino transport, microphysics and local
source updates. See `wiki/tests/index.md` for the other GRHayL
test groups.

The opt-in complete local source integrator is described in
[the source-integration contract](Radiation_source_integration.md).
`unit_test_m1_time_integrator` covers its stage-consistent number and exchange
evolution alongside the existing E/F-only API. Its continuous-time comparisons
are distinct from raw corrected-THC agreement; neither changes ordinary defaults.

## Two M1 evidence layers

### Local analytic, invariant, and transactional tests

Local tests construct their cases in the executable or in test-local helpers.
They cover identities, limiting cases, admissibility and error paths,
transactional/no-op behavior, solver properties, and provider behavior. A
locally generated state, output, or EOS table is test input or a local oracle;
it is not an independent cross-code reference.

These owners provide local-only checks:

- `unit_test_m1_closure_fallback`
- `unit_test_m1_collision_rhs`
- `unit_test_m1_charged_current_coefficients` (HDF5 physical backend)
- `unit_test_m1_spectral_numerical`: independent adaptive Simpson FD moments,
  checked against exact zero-degeneracy identities, then used to validate the
  r² point-target elastic opacity closure at dilute and degenerate witnesses.
  Integration exists in this independent test oracle only; production opacity
  completion performs no quadrature.
- `unit_test_m1_error_handling`
- `unit_test_m1_fd_jacobian`
- `unit_test_m1_neutrino_source_update`
- `unit_test_m1_material_rates`
- `unit_test_m1_rate_provider`

The five stored-reference owners also retain local checks around their replay.
Those local checks remain local evidence even when the same executable consumes
a stored fixture.

In particular, `--generated-fixture` on the rate-provider test creates a
deterministic table for provider coverage. It does not generate a trusted M1
output and does not establish a provider or rate cross-code claim.

### Offline stored THC_M1 replays

Retained data is delivered separately from the library source. Replay uses
`--fixture-dir PATH`, or `--fixture PATH` for Jthick. The stored-reference
owners are:

| Owner | Stored operation families | Claim boundary |
| --- | --- | --- |
| `unit_test_m1_neutrino_seeded_invariants` | Pointwise closure/moments/stress/geometry/speeds, instantaneous frozen-rate sources, and the stress-energy tensor | The documented pointwise, source, and stress-energy operations, including their named local-policy exceptions. |
| `unit_test_m1_neutrino_rusanov_flux` | Neutrino and number-current Rusanov fixtures | The Rusanov operation with the caller-prepared operands recorded by the fixture. |
| `unit_test_m1_thcm1_blended_rusanov` | Constant-volume and variable-volume four-point transport | The corresponding pointwise or prepared-face discrete transport operation, including paired baseline/perturbed response. |
| `unit_test_rusanov_flux` | Generic Rusanov fixture | The generic Rusanov operation with its supplied E/F operands. |
| `unit_test_m1_diffusion_flux` | Standalone thick-limit `Jthick` fixture | The `Jthick` operation at the six stored baseline/perturbed pairs. |

Each stored record retains a baseline/perturbed input pair and THC_M1 outputs.
Rusanov adapters evaluate GRHayL at both paired inputs. They preserve
the baseline comparison using the retained
perturbation response as its error envelope and additionally require strict
endpoint and propagated-response agreement under the fixture's named policy.
The response bound propagates endpoint uncertainty. It does not measure
derivative accuracy independently. Pointwise, instantaneous-source,
stress-energy, and prepared-transport adapters evaluate current GRHayL at both
paired inputs and compare the current baseline/perturbed response with the
retained THC response. Records marked as local policy test only the GRHayL two-state
implementation. A replay
therefore proves only the named library operation and its serialized input
convention; it does not validate upstream preparation that the fixture stores
as caller input.

## Fixture provenance

The [fixture list](../../.github/prepare_m1_fixtures.sh) selects thirteen
raw files under `radiation/` at the [pinned TestData revision](../../.github/radiation-testdata-ref).
The [TestData provenance](https://github.com/GRHayL/TestData/blob/ae6164beb1c32ada23338bbf516348356608fef2/docs/radiation/PROVENANCE.md)
describes the producer, binary layout and regeneration procedure.
The four-point tests use both fixed-volume and varying-volume shards.
The separate varying-volume control file from the original publication
is outside the current replay.

Set `M1_FIXTURE_DIR` or the action's `fixture-dir` input to supply a local
raw or gzip directory and skip downloads. The runner reads stored THC_M1
outputs. It never calls THC_M1 or generates expected values from GRHayL.

The shared `ghl_pert_test_fail_with_tolerance` comparison is used for the
retained baseline/response policy after exact scaling when representable. The
pointwise and strict paired fixture policies use an inclusive, input-normalized
bound (the pointwise bound also has a symmetric relative term and a floor),
which that helper cannot express. Their local comparator preserves the stored
policy. The baseline/response comparator uses its own range fallback only when
scaling would overflow or erase a nonzero value.

## Scoped inventory and local regressions

`unit_test_m1_charged_current_coefficients` checks the physical backend's
unblocked material beta emission and LTE-weighted effective extinction for both
electron flavors and signed electron degeneracies. It covers amplitude-relaxation
slopes, stiff positive number endpoints, and equal/opposite energy and signed
electron-lepton collision exchange. See the
[charged-current model](Radiation_charged_current_model.md) for assumptions;
its FD-helper algebraic checks are distinct from independent spectral quadrature
or a production-EOS accuracy assessment.

The existing M1 test executables exercise shared Radiation kernels and grey
three-species neutrino operations. Their randomized, analytic, invariant, and
transactional checks remain part of normal execution. Stored THC_M1 comparisons
run in the same executables. The section on stored references below describes
the operations covered.
The standalone Jthick payload is the direct paired replay for the thick-limit
scalar. The existing comparisons match its six baseline/perturbed retained
values and paired responses. Local tests cover the optional Fick flux.

Local regressions in `unit_test_m1_neutrino_seeded_invariants` cover nonzero
fluxes whose squared norms underflow or whose `E/F^2` intermediates overflow,
while retaining the distinct exact-zero closure policy. The
`unit_test_m1_neutrino_source_update` regressions check mean-energy bounds at
the final paired endpoint, including valid endpoints reached through an
out-of-bounds intermediate state and transactional rejection of invalid final
endpoints.

The closure regression checks that normalized pressure and closure scalars
remain unchanged when energy scaling crosses the `E^2` overflow boundary in
a nonidentity metric. Source-update regressions check charged-current lepton
conservation at stiff backward-Euler endpoints, separately from number-floor
repairs and the optional equilibrium-number projection.

The generic Rusanov boundary checks retain finite results when an intermediate
dissipation product overflows and when cancellation requires a half-scaled
retry. Configure with `--cflags='-ffp-contract=off'` to verify that correctness
does not depend on the compiler implicitly fusing a multiply and subtraction.
Truly overflowing candidates are rejected without modifying the output buffer.

### Double arithmetic and demonstrated callers

Production Radiation arithmetic uses `double`, not platform-dependent
`long double` or `LDBL_*` acceptance gates. Normalized metric/closure checks
use `DBL_EPSILON`-scaled tolerances and reject inputs outside their accuracy
domain. Range-preserving arithmetic is restricted to the following existing
caller needs; it does not relax realizability, convergence, or endpoint gates.

| Retained operation | Production need | Existing regression owner |
| --- | --- | --- |
| Overflow-safe average, explicit FMA and half-scaled Rusanov retry in `ghl_calculate_Rusanov_flux.c` | Two-state E/F and number wrappers and the canonical four-point core share the scalar expression; prepared face operands carry host volume factors. A representable result must not be rejected solely because its state jump, dissipation product, or rounded flux average overflows. The direct finite path retains its ordinary rounding. | `unit_test_rusanov_flux.c` checks the overflowing-jump result, fused overflowing-product result, half-scaled finite-jump result, and unchanged output on genuine overflow; `unit_test_m1_thcm1_blended_rusanov.c` checks the production four-point subnormal-speed path. |
| Exponent-aligned difference of products in `ghl_m1_utils.h` | Physical E/F and number fluxes subtract `alpha*current - beta*state`; both products can overflow while the coordinate flux is finite. | `check_private_norm_boundaries` in `unit_test_m1_error_handling.c` calls the public physical-flux kernel with overflowing products and checks its finite energy/momentum outputs exactly. |
| Explicit closure FMA and energy-normalized equations | Boosted isotropic radiation cancels large terms in the thick tensor; energy normalization avoids squared-energy overflow without choosing extended precision. | `check_boosted_isotropic_endpoint` in `unit_test_m1_closure_fallback.c` checks the thick endpoint across boosts and energy scales with `DBL_EPSILON`-scaled gates. |
| Double-mantissa/exponent positive products, sums, ratios and comparisons in `ghl_m1_neutrino_implicit.h` | Backward-Euler emission/absorption ratios, charged-current absorption, pair effective opacity, and opt-in stiffness/projection thresholds need intermediate range beyond that of a materialized product. Published endpoints remain finite checked doubles; the ordinary source path preserves its existing rounding and zero-underflow policy. | `unit_test_m1_neutrino_source_update.c` checks scaled emission/absorption endpoints, `test_pair_scaled_opacity_fallback`, public policy selection, and helper boundary arms; `unit_test_m1_fd_jacobian.c` exercises endpoint projection recovery/rejection. |
| Normalized metric norms in `ghl_m1_utils.h` | Realizability and Eulerian/transport velocity require a norm even when the unnormalized quadratic form overflows or underflows. Normalized Cholesky evaluation and double accuracy gates avoid platform-specific acceptance. | `unit_test_m1_error_handling.c` checks private norm boundaries and realizability repair; `unit_test_m1_closure_fallback.c` and seeded invariants check nonzero fluxes and scaled states. |

Rejecting every nonfinite intermediate would change these established finite
endpoint contracts, not merely simplify their implementation. No blanket
range-extension promise is made: other overflowing contractions, ill-conditioned
metrics outside accuracy gates, and nonrepresentable final fluxes/endpoints still
return the documented errors. The existing `-ffp-contract=off` build route
checks these explicit-double paths without relying on implicit contraction.

## Build and run

From the repository root, for a build without HDF5:

```sh
./configure --noomp --disable-hdf5 --prefix="$PWD"
make test/unit_test_m1_closure_fallback test/unit_test_m1_diffusion_flux test/unit_test_m1_error_handling test/unit_test_m1_fd_jacobian test/unit_test_m1_neutrino_rusanov_flux test/unit_test_m1_neutrino_seeded_invariants test/unit_test_m1_neutrino_source_update test/unit_test_m1_material_rates test/unit_test_m1_rate_provider test/unit_test_m1_thcm1_blended_rusanov test/unit_test_rusanov_flux
```

For HDF5 support, omit `--disable-hdf5` and configure its installation normally.
Use a fresh build when changing compiler or configuration. These named
targets build only the M1 owners and their required library/test support.
Run local checks from the repository root with `LD_LIBRARY_PATH` pointing to
`build/lib`. For retained replay, pass `--fixture-dir PATH` to the seeded,
neutrino Rusanov, blended transport and generic Rusanov executables, and
`--fixture PATH` to the diffusion executable. Requested missing or incomplete
fixtures are errors. No Einstein Toolkit build is required.
The pinned TestData revision stores raw `.bin` files under `radiation/`.
With `M1_FIXTURE_DIR` unset, the runner downloads each named M1 file into a
temporary directory, including `transported_r2_reference.bin` for the
spectral opacity comparison. Setting `M1_FIXTURE_DIR` selects a local
directory. If the local radiation set lacks the opacity reference, set
`NEUTRINO_FIXTURE_DIR` to the directory containing that file. The preparation helper can also
expand gzip files from earlier revisions into a temporary directory.
The readers validate the M1 magic, operation, policy and record layout.

To replay an existing sibling TestData checkout without downloads, run from
the GRHayL root:

```sh
M1_FIXTURE_DIR="$(pwd)/../TestData/radiation" \
NEUTRINO_FIXTURE_DIR="$(pwd)/../TestData/Neutrinos" \
  bash .github/run_m1_tests.sh --noomp
```

This uses only the local package. No publication, revision pin, or remote
fixture download is performed; the runner prepares compressed members once and
removes only its temporary output on exit.

For standalone replay, create an empty destination and retain ownership of its
cleanup:

Any raw or gzip local package works as the fixture source, including a
sibling `../TestData/radiation` checkout.

```sh
set -e
fixture_source="$(pwd)/../TestData/radiation"
fixture_dir=$(mktemp -d "${TMPDIR:-/tmp}/grhayl-m1.XXXXXX")
trap 'rm -rf -- "$fixture_dir"' EXIT
bash .github/prepare_m1_fixtures.sh "$fixture_source" "$fixture_dir"
export LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
./test/unit_test_m1_neutrino_seeded_invariants --fixture-dir "$fixture_dir"
./test/unit_test_m1_diffusion_flux --fixture "$fixture_dir/jthick_thcm1.bin"
```

Keep the destination until all requested replay executables finish. The same
helper accepts raw members and copies them into the supplied
empty destination. Gzip preparation preserves every record and binary64 value;
it changes neither the fixture grammar nor the numerical comparisons. The
stored package has a user-required ceiling of 10 MiB, including its sidecars;
expanded fixtures still require approximately 169.61 MiB outside TestData.

The ordinary runner uses `build/lib` and passes `--generated-fixture` to the
rate-provider test: HDF5 builds create and remove a
deterministic test-local EOS table and exercise the table-backed provider.
Without HDF5, the same invocation runs the available table-free checks. The
provider executable retains its optional external EOS-table argument. This
table is provider-test input, not an independent reference output.

An in-table cell is not necessarily representable by the rate provider. The
random sampler independently identifies a required negative Fermi--Dirac
exponential tail that rounds to zero (neutrino equilibrium moments, or
electron/positron moments when the pair channel is enabled). Those cells must
return the microphysics error without changing caller-owned rates or cache;
all other sampled cells retain the success and rate-bundle assertions.
Unexplained errors are not skipped or accepted. A successful table-backed
control and cached-tail rejection witnesses also run with the generated table.
Malformed-table witnesses modify and restore the queried midpoint's actual
interpolation corners, rather than assuming it lies in the first table cell.

## NRPyLeakage adapter scope

The [M1 rate backend](../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.c)
passes EOS composition to the prepared material functions declared in
`ghl_nrpyleakage_material.h`. The [build guide](../../wiki/gems/radiation-m1/api-build-boundary.md#material-api-prerequisite)
explains how to supply these functions and the shared pair headers.
The M1 rate bundle excludes optical-depth suppression, leakage luminosity
and leakage GRMHD source assembly.

## Stored reference boundary

`unit_test_m1_thcm1_blended_rusanov` loads the varying-volume inputs from
`transport_four_point_varying_d0.bin`, `transport_four_point_varying_d1.bin` and
`transport_four_point_varying_d2.bin`. It uses the existing 50-field
transport input layout: face volume, speed, opacity, spacing, theta, minimum
dissipation, four cell volumes, four five-component stencil states, and two
five-component physical face fluxes. The test adapter validates the volumes
and prepares `V_cell U` and `V_face F` before calling the required
`ghl_m1_compute_neutrino_four_point_volume_weighted_transport_flux`
transport API. For requested replay, missing variable-volume shards are a hard test failure; no
retained reference output is generated or substituted at runtime.

Reference comparisons supplement local tests. Matching a pointwise or prepared
face output does not establish full-grid evolution, continuum convergence, or
whole-code equivalence. Operations with different numerical or physical models
retain local tests and an explicit comparison limitation. The discrete-operator
equivalence workflow, live THC_M1 execution, host evolution, and provider/rate
workflows remain separate claims.

With explicit fixture arguments, these executables replay stored
baseline/perturbed outputs attributed to THC_M1:
`unit_test_m1_neutrino_seeded_invariants`,
`unit_test_m1_neutrino_rusanov_flux`, `unit_test_m1_thcm1_blended_rusanov`, and
`unit_test_rusanov_flux` use the published package, while
`unit_test_m1_diffusion_flux` uses the standalone six-pair `Jthick` fixture.
The established corpora have these distinctions:

| Stored family | Pairs | Changed-input pairs | Identical-input controls |
| --- | ---: | ---: | ---: |
| Pointwise | 56 | 31 | 25 |
| Instantaneous sources | 168 | 120 | 48 |
| Constant-volume transport | 57,384 | 38,880 | 18,504 |
| Varying-volume transport | 38,880 | 38,880 | 0 |
| Neutrino Rusanov, original corpus | 1,024 | 1,024 | 0 |
| Neutrino Rusanov, supplemental nonzero current | 1,024 | 1,024 | 0 |
| Generic Rusanov | 1,024 | 683 | 341 |
| Stress-energy tensor | 1,024 | 1,024 | 0 |
| Thick-limit `Jthick` | 6 | 6 | 0 |

The instantaneous-source family includes six named exact-zero-flux
moving-fluid policy differences plus the three derived species records of the
named covariance anchor (the retained datum includes the closure input and
rates, so the current corrected closure fallback changes the comoving moments
feeding the source evaluation), and the pointwise family adds two named
exact-zero-flux moving-fluid policy differences plus one named covariance
fallback-policy difference. Those records exercise local policy checks; they
are not THC agreement claims, and their stored THC outputs are not compared
numerically. Identical-input records
are controls, and changed inputs need not change every output. Rusanov replay
evaluates current GRHayL at both inputs, preserves the retained baseline/response
envelope check, and checks both endpoints and the propagated paired response.
The propagated bound measures endpoint/response consistency, not independent
derivative accuracy. Pointwise,
instantaneous-source, stress-energy, and prepared transport are paired
replays: current GRHayL is evaluated at both paired inputs, and the current
baseline/perturbed response is compared with the retained THC response. The
prepared face operands still limit Rusanov/transport agreement to the discrete
operation, rather than independently validating physical flux and closure
preparation.

For the pointwise owner, ordinary records evaluate current GRHayL at both
baseline and perturbed inputs, and compare the current response with the paired
THC_M1 response. Three named records are explicit fallback-policy
classifications instead. Two are the exact-zero-flux moving-fluid records with
the reference pressure-trace discrepancy; they keep their established checks
of fallback status, finite outputs, reference pressure trace, and isotropic
closure factor. The third,
`rngpkt-v2-rd-radiation-anchor-realizability-cone-a01`, is the known record
whose baseline and perturbed endpoints share the identity spatial metric and
an x-aligned flux but whose reference pressure is nonrealizable: the Eulerian
covariance of that reference is negative along the radiation flux direction.
Its classification uses a negative-Cxx/E witness computed from the retained
reference independently of the production covariance validator, and the test
separately validates current fallback status and metadata, a finite symmetric
current fallback pressure with a valid trace, diagonal covariance positivity,
and the analytic Eulerian Minerbo fallback pressure and closure factor.
None is a cross-code replay verdict, and no trusted expected value is
refreshed from current GRHayL output. Records outside the named
fallback-policy classifications keep strict paired cross-code comparison.

The seeded-invariants owner also replays `stress_energy.bin`. Its complete
21-value state/ADM/velocity input is evaluated through the public neutrino
stress-energy wrapper at both paired endpoints, lowered with the full ADM
four-metric, and compared with the retained THC_M1 `assemble_rT` endpoints and
response. This remains a discrete stress-energy check; it does not claim host
evolution or continuum agreement.

There is no stored THC finite-step pair/implicit endpoint corpus. Independent
local collision-model oracles and solver checks cover those operations. The
explicit source-update, repair, and failure-path checks therefore remain local
evidence. Each consumer validates its requested fixture
grammar and operation-specific contracts before comparison.

## CI

The [Ubuntu GCC workflow](../../.github/workflows/github-actions-Ubuntu-gcc.yml)
runs the [M1 action](../../.github/actions/run_m1/action.yml) in both HDF5 modes
with GCC and Clang on Ubuntu and macOS and with Intel on Ubuntu. The Ubuntu
24.04 GCC and Clang jobs with HDF5 also run the interaction reference replays.
GCC checks 100% line and branch coverage before uploading the M1 report.
Clang exports coverage for the library and test executables in both HDF5
modes. Codecov finalization waits for the M1 matrix. The [runner](../../.github/run_m1_tests.sh) passes its arguments
to `./configure -r`, builds with `make tests` and runs the M1 executables.
It downloads the raw Radiation fixtures at the revision in
`.github/radiation-testdata-ref`. Set `M1_FIXTURE_DIR` to replay a local
raw or gzip directory.

The [Ubuntu Clang workflow](../../.github/workflows/github-actions-Ubuntu-clang.yml)
selects the M1 provider, interaction boundary, material rate and error handling
tests in its Ubuntu 24.04 neutrino luminosity job. See the
[M1 test guide](../../wiki/gems/radiation-m1/tests-and-fixtures.md#build-and-execution)
for the build prerequisites and the distinction between these checks and
the full M1 suite.

The provider tests distinguish test-local reference implementations from real
production calls. Enabled builds exercise the real table-backed provider with
`--generated-fixture`; disabled builds exercise its supported error boundary
and the private disabled-backend stubs, including unchanged outputs and
validation precedence. Table/cache/recovery operations are compiled only in
the supported enabled implementation. The transport test resets the actual
stencil row extent; its focused UBSan evidence uses counters separate from the
coverage measurement.

The source-update fault-injection cases in
`Unit_Tests/m1_source_update_fault_injection.h` and the repair post-norm cases
in `Unit_Tests/unit_test_m1_error_handling.c` use Linux ELF interposition and
`dlsym(RTLD_NEXT)`. Untargeted calls delegate to the real library. Their callers
guard them with `__linux__`; macOS builds execute the ordinary checks without
these interposition cases. The FD-Jacobian owner also exercises pair quadratic
range rejection, scaled endpoint-number recovery, and the generic Newton
driver's own admissibility and metric checks after successful callbacks.
M1 exposes no public hook pointers for these cases: mutable/global hooks would
conflict with the caller-owned state in the public API. ELF interposition is
the accepted Linux-only injection mechanism; the ordinary source-update
coverage remains portable to macOS.

## Separate workflows and evidence limits

The replay covers the discrete operations listed above. GRHayL tests its
finite-step source updates, Jacobians, repair and error handling locally.
The THC_M1 files contain no reference endpoints for those implicit solves.
A host evolution, mesh convergence study or independent assessment of
the rate model requires separate validation.

## Replay comparison policies

The normalized trusted/perturbed bar delegates to
`ghl_pert_test_fail_with_tolerance`. Its adapter preserves the established
absolute-bound equality, zero-reference and floating-point normalization
boundary behavior where the shared helper differs.
Zero-reference values are normalized to the recorded input scale before the
canonical helper delegation, so the helper's absolute zero-reference semantics
reproduce the established normalized response rule.

The paired-response comparison uses both endpoint magnitudes symmetrically,
with a `1e-300` floor. It propagates their uncertainty into the bound on
the response. The asymmetric trusted-baseline helper cannot express this
rule. The stored policy names, including `source_a1_a2_rate_normalized_v1`
and `strict_relative_2e-12_propagated_response_v1`, select test tolerances
independently of the solver tolerances.

## Spectral opacity numerical range checks

`unit_test_m1_spectral_opacity` covers explicit energy-squared kernels,
mixed elastic targets, material recoil, exact LTE and empty anchors, and
transactional errors on inconsistent or unrepresentable coefficients.
Quadrature-tail reconstruction tests were retired with that removed treatment.
The opacity test also checks overflow, underflow and invalid moments.
`unit_test_m1_spectral_numerical` checks Fermi–Dirac inversion against independent quadrature.

## Optional heavy-flavor inelastic scattering

`unit_test_m1_heavy_inelastic` checks fixed-number thermal equilibrium, heating
and cooling signs, exact homogeneous number conservation, equal/opposite matter
energy and momentum increments, unchanged solver residual acceptance, moving
matter, domain rejection and transactional rollback. The separate
[`neps_reference`](../../Unit_Tests/neps_reference/) harness supplies the
independent scattering kernel. See the
[scattering model](Radiation_heavy_inelastic_scattering.md) for the table domain.
