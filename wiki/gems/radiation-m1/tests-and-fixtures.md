# Radiation M1 Tests And Fixtures

This page routes the grey neutrino M1 test binaries, stored reference data,
generated provider table, CI commands, and evidence limits. The source files,
`.github/run_tests.sh`, fixture metadata, `configure`, and CI actions are
the authorities; this page does not replace the numerical contracts or
function-level header documentation.

Read this page with the [Radiation M1 hub](../radiation-m1.md), the
[neutrino M1 contract](neutrino-m1-contract.md), the
[API/build boundary](api-build-boundary.md), and the
[M1 unit-test guide](../../../docs/raw/Radiation_unit_tests.md). The
[`run_m1` composite action](../../../.github/actions/run_m1/action.yml) replays the
pinned TestData publication by default: it retries the ordinary
[`.github/radiation-testdata-ref`](../../../.github/radiation-testdata-ref)
acquisition and forwards its optional `fixture-dir` input to the runner as
`M1_FIXTURE_DIR`. A nonempty
`fixture-dir` input instead replays a supplied raw or gzip directory and skips
downloads. The ordinary runner with unset `M1_FIXTURE_DIR` downloads and
prepares every pinned member by default; individual executable invocations
without fixture arguments remain local-only.

## Build and execution

`configure` discovers the ordinary `unit_test_*.c` targets. Build only the
affected `test/unit_test_*` targets and their required library dependencies;
the [unit-test guide](../../../docs/raw/Radiation_unit_tests.md#build-and-run)
lists the M1 scope. No Einstein Toolkit build is needed.

The single [runner](../../../.github/run_tests.sh) takes
`[all|m1] [configure arguments...]`: `all` (the default) executes the M1 tests
alongside the existing suite, and `m1` builds with `make tests` and runs only
the Radiation M1 tests. Each compiler workflow in
[`.github/workflows/`](../../../.github/workflows/) has a `radiation-m1` job
that calls the
[`run_m1` action](../../../.github/actions/run_m1/action.yml), which selects the
compiler and HDF5 mode and ends with `run_tests.sh m1`, in independent
HDF5-enabled and disabled builds. Only the
[Ubuntu GCC workflow](../../../.github/workflows/github-actions-Ubuntu-gcc.yml)
job builds with coverage flags and then runs the
[M1 coverage action](../../../.github/actions/m1-code-coverage/action.yml), which
generates and uploads the gcovr report for `GRHayL/Radiation/`, including
executable private headers, and enforces its gates; exemptions require
independently checked proofs. The other `radiation-m1` jobs are plain test runs.
See the [unit-test guide](../../../docs/raw/Radiation_unit_tests.md#ci) for
measurement and provider evidence boundaries. Local checks need no stored
fixture publication. Workflow configuration and local runner verification are
separate from an observed remote CI pass.

Stored-reference consumers accept `--fixture-dir PATH`; the diffusion owner
accepts `--fixture PATH` for Jthick. The provider's `--generated-fixture` creates
local EOS input and does not generate trusted expected M1 outputs.

The runner downloads the raw `radiation/*.bin` files named by its preparation
script at the revision in `.github/radiation-testdata-ref` and replays them
from a temporary directory. Set `M1_FIXTURE_DIR` to use a local radiation
directory. The preparation helper also accepts older gzip files supplied
locally. [Runner](../../../.github/run_tests.sh) · [Fixture preparation](../../../.github/prepare_m1_fixtures.sh)
The readers check each shard's policy and record inventory, so a directory
with matching filenames from another revision can fail replay.
The [standalone instructions](../../../docs/raw/Radiation_unit_tests.md#build-and-run)
show preparation, executable arguments, and temporary-directory cleanup.

## Neutrino interaction reference replays

The neutrino interaction suite reads **raw** binaries from the TestData
revision in `.github/neutrino-replay-testdata-ref`. Each file pairs the baseline
and perturbed physical inputs with the corresponding reference values. The
readers evaluate both endpoints and check that the varied input changes.
The suite covers
coherent heavy-nucleus and alpha scattering, nucleon decay, electron-pair
annihilation, transported opacity and neutrino–electron/positron scattering
for each grey species. HDF5 builds also replay stimulated charged-current
rates, pair occupation, cold irradiation and default leakage rates. Builds
with the recoil tables enabled also replay the independent recoil factors.
The [neutrino interaction workflow](../../../.github/workflows/neutrino-interactions.yml)
selects the inputs for each build.

For a fresh Linux build with HDF5 and neutral-current recoil enabled, run
these commands from the GRHayL root.

```sh
./configure --noomp --enable-nc-grey-recoil-form-factors
make grhayl test/unit_test_m1_archived_interactions test/unit_test_m1_spectral_opacity \
  test/unit_test_nrpyleakage_physics test/unit_test_nrpyleakage_interactions test/unit_test_nrpyleakage_nc_recoil
export LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
bash .github/run_neutrino_reference_replays.sh enabled enabled
```

Pass the actual HDF5 mode first and the recoil-table mode second, each as
`enabled` or `disabled`. The script extracts the pinned files from an available TestData checkout
or downloads them from GitHub. To replay a local copy, set `NEUTRINO_FIXTURE_DIR` to the matching
raw directory. For a custom build directory, set `NEPS_GHL_LIB` and the
runtime library path to its `lib/` directory. The scattering replays read
stored independent values with `NEPS_REGENERATE=0`.

Evidence (CI behavior): `neutrino-interactions.yml::run_neutrino_reference_replays.sh`; corroboration: `github-actions-Ubuntu-gcc.yml::NEPS_GHL_LIB`.

### THC_M1 reference data

The [fresh fixture production record](../../../docs/raw/Radiation_fresh_fixture_production.md)
describes new THC_M1 runs, receipts, consumed inputs, raw outputs, source
snapshots, and exporters for every payload. The accepted package is published
as individual `radiation/*.bin` members in `GRHayL/TestData` and is
downloaded and replayed by default; the `docs/radiation/PROVENANCE.md` at the pinned
revision describes the published fixture families, producer, regeneration
route, and binary layout. The imported
[TestData revision file](../../../.github/radiation-testdata-ref)
selects the THC_M1 fixtures consumed by the four-point transport, stress-energy,
pointwise, Rusanov and diffusion tests.
An explicitly
supplied older package remains historical replay only. Neither fixture replay
nor the fresh producer run proves host-level evolution or continuum validation.

## Claim dispositions

These scoped owners combine their existing local checks with the published
package replay:

| Owner | Stored family | Stored claim |
| --- | --- | --- |
| `unit_test_m1_neutrino_seeded_invariants` | Pointwise closure/moments/stress/geometry/speeds, covariant stress-energy, and instantaneous sources | The documented pointwise, CL-04 stress-energy, and instantaneous frozen-rate operations, with named local-policy exceptions kept as separate checks. |
| `unit_test_m1_neutrino_rusanov_flux` | Neutrino and number-current Rusanov | The Rusanov arithmetic for the caller-prepared operands in the fixture. |
| `unit_test_m1_thcm1_blended_rusanov` | Constant-volume and prepared variable-volume transport | The corresponding discrete four-point transport calls and their input/volume conventions. |
| `unit_test_rusanov_flux` | Generic Rusanov | The generic Rusanov call for its serialized E/F operands. |

The ordinary runner also exercises the collision RHS, charged-current and
inelastic coefficients, spectral residual and solve, local time integration,
provider cache and policy, transport limiter and dense solves. The diffusion
test additionally replays the standalone `Jthick` fixture. The provider's
`--generated-fixture` creates an EOS table for local checks. For the exact
executables and arguments, see [`run_m1_tests`](../../../.github/run_tests.sh).

## Standalone test coverage

| Test source | Direct behavior exercised | Inputs and fixture route |
| --- | --- | --- |
| [`unit_test_m1_collision_rhs.c`](../../../Unit_Tests/unit_test_m1_collision_rhs.c) | Simultaneous ordinary/pair collision sources, charged-current lepton separation, equal-and-opposite matter exchange, and all-species error atomicity. | Local analytic/invariant checks; no host or continuum claim. |
| [`unit_test_m1_closure_fallback.c`](../../../Unit_Tests/unit_test_m1_closure_fallback.c) | Eulerian Minerbo admissibility fallback: exact symmetry of published primary and fallback pressure tensors, finite-flux and exact-zero-flux publication, sampled aligned/antialigned primary-path expectations, and transverse covariance admissibility and fallback metadata. | No stored fixture. The flat, unit-energy transverse sweep checks covariance using principal minors and accepts primary or fallback publication; it does not impose a universal fluid-speed cutoff. |
| [`unit_test_m1_diffusion_flux.c`](../../../Unit_Tests/unit_test_m1_diffusion_flux.c) | `Jthick`, harmonic diffusion coefficient, face-normal proper distance, shared diffusion flux, and the public neutrino diffusion wrapper. It covers active/inactive gates, moving/curved metrics, invalid inputs, overflow rejection, and transactional/no-op behavior. | External `jthick_thcm1.bin` stores the paired `Jthick` inputs/outputs; `--fixture PATH` selects it and the ordinary runner supplies it under `M1_FIXTURE_DIR`. No text copy is tracked in this checkout. The optional Fick helper remains local coverage. |
| [`unit_test_m1_error_handling.c`](../../../Unit_Tests/unit_test_m1_error_handling.c) | Shared M1 initialization, closure, repair, stress, diagnostics, geometry/matter sources, fixture parsing, invalid-state/error-code mappings, overflow handling, and unchanged-output rejection. | No external fixture. The test owns deterministic boundary cases. |
| [`unit_test_m1_fd_jacobian.c`](../../../Unit_Tests/unit_test_m1_fd_jacobian.c) | Finite-difference residual/Jacobian construction, public implicit convergence, Newton input and callback validation, admissible projection, retry/backtracking, small-correction no-root and energy-floor rejection, and transactional failure paths. | No stored fixture. The test supplies frozen rates and local states. |
| [`unit_test_m1_neutrino_rusanov_flux.c`](../../../Unit_Tests/unit_test_m1_neutrino_rusanov_flux.c) | Five-component neutrino Rusanov flux, number-current construction, physical number flux, closure reuse, validation boundaries, seeded paired cases, and stored neutrino/current Rusanov comparisons. | External retained `rusanov_neutrino.bin` and `rusanov_neutrino_current.bin`; `--fixture-dir PATH` selects their directory. |
| [`unit_test_m1_neutrino_seeded_invariants.c`](../../../Unit_Tests/unit_test_m1_neutrino_seeded_invariants.c) | Pointwise closure, comoving moments, stress-energy, geometry sources, wave speeds, source exchange, species and transactional invariants, plus the retained instantaneous source corpus and covariant stress-energy fixtures. This owner holds the exact-zero and seeded-state cases; binary64 provider arithmetic underflow/overflow rejection belongs to the rate-provider owner below. Local checks cover `ghl_m1_compute_neutrino_explicit_rhs_sources` geometry-only and interaction-enabled composition, optional number output, and unchanged outputs on failure. | `pointwise_closure_moments.bin`, `stress_energy.bin`, and `m1_thcm1_instantaneous_sources.bin`. The retained pointwise, stress-energy, and source corpus formats and record extents are defined by the adapter schemas and the [fixture-family documents](../../../docs/raw/m1_thcm1/README.md), including the named fallback-policy classifications (the covariance-rejected reference record and its derived instantaneous-source species records among them). The explicit RHS checks are local, not retained THC_M1 endpoint comparisons. |
| [`unit_test_m1_neutrino_source_update.c`](../../../Unit_Tests/unit_test_m1_neutrino_source_update.c) | Deterministic property cases for explicit thin updates, frozen-rate source updates, diagnostics, mean-energy policy, pair-source updates, terminal/no-update publication, lepton exchange, and invalid inputs. | No stored fixture. The test creates admissible states and rate bundles locally. |
| [`unit_test_m1_rate_provider.c`](../../../Unit_Tests/unit_test_m1_rate_provider.c) | Test-local synthetic reference checks plus independent production-provider cache, channel, bounds, physical recovery, diagnostics and raw-kernel checks, including binary64 provider arithmetic underflow/overflow rejection. | `--generated-fixture` creates and removes a deterministic StellarCollapse-compatible HDF5 table whose grid extents the executable defines. An external table path is also accepted by the executable. In no-HDF5 mode the table-backed block is unavailable and test-local reference checks and production disabled-HDF5 transactions remain. |
| [`unit_test_m1_thcm1_blended_rusanov.c`](../../../Unit_Tests/unit_test_m1_thcm1_blended_rusanov.c) | Pointwise and variable-volume four-point transport, limiter and opacity branches, densitization and publication on success. | Directional shards `transport_four_point_d{0,1,2}.bin` and `transport_four_point_varying_d{0,1,2}.bin`. The [preparation script](../../../.github/prepare_m1_fixtures.sh) lists the files the runner consumes. |
| [`unit_test_rusanov_flux.c`](../../../Unit_Tests/unit_test_rusanov_flux.c) | Shared component-wise Rusanov arithmetic, M1 physical/Rusanov boundary validation, typed M1 flux cases, and stored generic Rusanov comparisons. | `rusanov_generic.bin`; `--fixture-dir PATH` selects the fixture directory. |

The fixture consumers validate the versioned binary layout, record counts, policies,
finiteness, IDs, and the operation-specific checks defined by each adapter.
The shared reader also accepts the legacy Jthick text layout. The diffusion
replay uses the binary member from the transport fixture directory.
Case and pair ID uniqueness is checked through sorted borrowed IDs without
changing replay order. The Rusanov consumers evaluate both input roles, retain
the baseline-envelope gate, and additionally enforce the named strict paired
endpoint/response policy. Its propagated response bound checks consistency of
the endpoints and their difference, not independent derivative accuracy.
Requested replay reads external retained data; it never regenerates expected
values from current GRHayL outputs.

## Fixture inventory

The large retained payload archive is no longer part of this repository. A
replacement set with all pointwise, instantaneous-source, stress-energy,
Rusanov, constant-volume transport, variable-volume transport, and Jthick
families has been generated from fresh THC_M1 executions; its binary
payloads are stored as `radiation/*.bin` members in `GRHayL/TestData`,
and its producer-evidence
archive is retained outside the repository. The published fixture families,
producer, regeneration route, and binary layout are described by
`docs/radiation/PROVENANCE.md` at the pinned TestData revision,
and the operation formats and claim boundaries are documented in:

- [Fixture overview](../../../docs/raw/m1_thcm1/README.md)
- [Transport](../../../docs/raw/m1_thcm1/TRANSPORT.md)
- [Instantaneous sources](../../../docs/raw/m1_thcm1/SOURCE.md)
- [Rusanov](../../../docs/raw/m1_thcm1/RUSANOV.md)
- [Stress-energy](../../../docs/raw/m1_thcm1/STRESS_ENERGY.md)

A sibling historical copy is not producer evidence. The fresh set has
captured commands, receipts, sidecars, source snapshots, consumed inputs, and
raw THC_M1 outputs for every family. The CI action and the ordinary runner
acquire the pinned TestData publication by default; local invocations can
supply a fixture directory explicitly.
Local replay alone is not fresh THC_M1 execution. Offline exporters are
maintenance tools, never normal test dependencies.

## Configuration and evidence limits

- `configure` discovers these as ordinary `unit_test_*.c` targets. The exact
  HDF5 filtering and `GHL_DISABLE_HDF5` behavior comes from `configure`; do
  not infer mode availability from source presence alone.
- The HDF5-enabled provider test reaches the production table-backed provider
  through its generated table. The no-HDF5 route deliberately returns the
  disabled-HDF5 error before the table-backed assembly path.
- Explicit replay arguments select retained-reference checks; requested missing
  or incomplete fixtures fail. Workflow selection is execution configuration,
  not evidence that a remote run has completed.
- These tests establish library-level unit, invariant, transactional, and
  retained-reference behavior. They do not establish Cactus/Einstein Toolkit
  host integration, mesh evolution, reconstruction, AMR, schedules, coupled
  matter stepping, or external physical validation.

## Ground Truth

- [`GRHayL/include/ghl_m1.h`](../../../GRHayL/include/ghl_m1.h)
- [`GRHayL/include/ghl_neutrino_rate_provider.h`](../../../GRHayL/include/ghl_neutrino_rate_provider.h)
- [`docs/raw/Radiation_integration_contract.md`](../../../docs/raw/Radiation_integration_contract.md)
- [`docs/raw/Radiation_traceability.md`](../../../docs/raw/Radiation_traceability.md)
- [`docs/raw/Radiation.dox`](../../../docs/raw/Radiation.dox)
- [`docs/raw/Radiation_unit_tests.md`](../../../docs/raw/Radiation_unit_tests.md)
- [`.github/run_tests.sh`](../../../.github/run_tests.sh)
- [Neutrino interaction workflow](../../../.github/workflows/neutrino-interactions.yml)
- [Ubuntu GCC workflow](../../../.github/workflows/github-actions-Ubuntu-gcc.yml)
- [Test index](../../tests/index.md)
