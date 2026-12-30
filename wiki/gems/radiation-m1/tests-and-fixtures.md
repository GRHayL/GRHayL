# Radiation M1 Tests And Fixtures

> Build and run M1 tests, select TestData inputs and interpret the comparison limits. · Status: confirmed
> Up: [Radiation M1](../radiation-m1.md)

## Summary

Choose the runner by the quantity to check. The [M1 test helpers](../../tests/data-generators-and-helpers.md#radiation-m1-test-helpers)
describe how tests construct radiation states, read comparison data and
force source-update failures on Linux.

| Goal | Entry point | Reference data |
| --- | --- | --- |
| M1 library tests and discrete transport comparisons | [M1 runner](../../../.github/run_m1_tests.sh) | Pinned `radiation/` or local `M1_FIXTURE_DIR` |
| Shared material and leakage checks | [NRPyLeakage runner](../../../.github/run_nrpyleakage_tests.sh) | Separately pinned `Neutrinos/` or local `NEUTRINO_FIXTURE_DIR` |
| M1 and leakage interaction comparisons | [Reference replay script](../../../Unit_Tests/run_neutrino_reference_replays.sh) | Pinned `Neutrinos/` and `radiation/` panels or local overrides |
| Independent neutrino–electron scattering coefficients | [NEPS comparison script](../../../Unit_Tests/neps_reference/build_and_run.sh) | `NEPS_FIXTURE_DIR` or regenerated nuX points |

## Detail

### Build and execution

Run these commands at the repository root with the
[build prerequisites](api-build-boundary.md#material-api-prerequisite).
The runner downloads
test fixtures separately from these build inputs.

Evidence (generated evidence): `tools/scattering/generate_scattering_tables.py::main` and `run_m1_tests.sh::m1-tests`.

Choose the command for the desired HDF5 mode. Use separate clean builds
when comparing modes. The runner passes `-r` to `configure`, which permits
reconfiguration without cleaning previous objects.

```sh
bash .github/run_m1_tests.sh --noomp
bash .github/run_m1_tests.sh --noomp --disable-hdf5
```

The runner forwards the options, builds with `make m1-tests`, sets the loader
path to the configured library and runs the selected tests. It downloads the
members listed in [fixture preparation](../../../.github/prepare_m1_fixtures.sh)
and `transported_r2_reference.bin` at
[the Radiation revision](../../../.github/radiation-testdata-ref).
The download path requires the transported opacity comparison.
Local runs look for the reference in `M1_FIXTURE_DIR` and then in
`NEUTRINO_FIXTURE_DIR` when supplied. Older local radiation sets can run
without that comparison if neither location supplies a reference and
`NEUTRINO_FIXTURE_DIR` is unset.
Set `M1_FIXTURE_DIR="$PWD/../TestData/radiation"` on the command or pass the
action's `fixture-dir` input to use a local directory. A complete raw set
takes precedence. The helper can expand gzip members in a temporary
directory. The runner cleans up its own temporary data.

Evidence (descriptive behavior): `run_m1_tests.sh::M1_FIXTURE_DIR`; corroboration: `configure::--reconfigure`.

To run one local check, build its `test/unit_test_*` target after
configuration and follow the [standalone guide](../../../docs/raw/Radiation_unit_tests.md#build-and-run).
`unit_test_m1_rate_provider --generated-fixture` constructs a temporary EOS
table in an HDF5 build. It also accepts a supplied table. The alpha-scattering check reuses the generated table. Without HDF5 the provider test checks the
disabled backend and synthetic cases. In that mode the charged-current
coefficient test reports that its physical checks are unavailable and exits
successfully.

Evidence (descriptive behavior): `m1_provider_table.c::test_production_alpha_scattering`; corroboration: `unit_test_m1_charged_current_coefficients.c::main`.

See [CI job routing](../../architecture/ci-workflows.md#job-routing-across-test-groups)
for the M1 matrix and the additional Clang selection.

### Neutrino interaction reference replays

The Ubuntu 24.04 GCC and Clang builds with HDF5 run the
[reference script](../../../Unit_Tests/run_neutrino_reference_replays.sh).
It stages the [Neutrinos data](../../../.github/neutrino-replay-testdata-ref)
and [Radiation data](../../../.github/radiation-testdata-ref) in a temporary
directory. It converts the [NuLib comparison CSV files](../../../Unit_Tests/neutrino_reference/README.md)
to binary records for the archived readers. The staging script checks every
staged binary against the [SHA-256 manifest](../../../Unit_Tests/neutrino_reference/SHA256SUMS).

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::radiation-m1` and `run_neutrino_reference_replays.sh::stage_leakage.py` and `stage_leakage.py::sha256`.

For local runs, configure with HDF5 and neutral-current recoil enabled.
The script sets the Linux loader path to `build/lib` and builds the tests.

```sh
./configure --noomp --enable-nc-grey-recoil-form-factors
bash Unit_Tests/run_neutrino_reference_replays.sh
```

For offline runs set `NEUTRINO_FIXTURE_DIR` to the pinned `Neutrinos/`
directory and `M1_FIXTURE_DIR` to the pinned `radiation/` directory.
For each independent NEPS file, the transported alpha comparison and the
electron-pair occupation reference, the script searches `M1_FIXTURE_DIR`
first and `NEUTRINO_FIXTURE_DIR` second. If `M1_FIXTURE_DIR` is set, a
missing file stops the replay. Otherwise it downloads missing files.
At the original Radiation revision, `transported_alpha_nulib_comparison.bin`
comes from an earlier `Neutrinos/` revision. Include this file locally
for an offline replay.

Evidence (descriptive behavior): `run_neutrino_reference_replays.sh::transported_alpha_nulib_comparison.bin`.

The script leaves both directories unchanged. It runs the additional
comparisons only. The [M1 suite](../../../.github/run_m1_tests.sh) checks
transported opacity and the [leakage suite](../../../.github/run_nrpyleakage_tests.sh)
checks the shared interaction rates.

Both builds compile the [archived M1 driver](../../../Unit_Tests/unit_test_m1_archived_interactions.c).
Without HDF5 it returns success without reading data. With HDF5 it takes
a directory argument and uses the shared replay reader for occupation,
stimulated capture and forward annihilation. The `--comparisons` option
adds NuLib alpha and inelastic scattering and WeakRates thermal pairs.
The [leakage comparisons](neutrino-interaction-closures.md#grey-inverse-pair-reactions)
cover the historical inverse-annihilation models. M1 omits that sink.

Evidence (descriptive behavior): `unit_test_m1_archived_interactions.c::main`.

The script also runs the [independent NEPS comparison](../../../Unit_Tests/neps_reference/README.md)
for `nue`, `anue` and `nux`. To isolate electron neutrinos, run this
command against a built library.

```sh
NEPS_FLAVOR=nue NEPS_FIXTURE_DIR="$PWD/../TestData/Neutrinos" \
  bash Unit_Tests/neps_reference/build_and_run.sh
```

Standalone defaults are `nux` and the sibling `Neutrinos` directory,
with a historical `radiation` fallback only when no directory is supplied
and the requested member is missing. To regenerate independent points, set
`NUX_NURATES_SRC` to the external kernel source directory and run with
`NEPS_REGENERATE=1`. [Production table generation](../../architecture/generated-boundaries.md#neutrino-scattering-tables)
is a separate procedure. This comparison runs outside `make tests`.

Evidence (descriptive behavior): `Unit_Tests/neps_reference/build_and_run.sh::NEPS_REGENERATE`; corroboration: `Unit_Tests/neps_reference/build_and_run.sh::NEPS_FIXTURE_DIR`.

For standalone runs, `NEPS_GHL_LIB` selects the library directory. The
compiler looks for configured headers in `../include/ghl` relative to it.
`NEPS_GHL_DSO` overrides the library file used for linking and leaves the
header search unchanged. `NEPS_BUILD` selects the working directory and
`NEPS_RESULTS` selects the output JSON file. The combined script uses
`NEPS_BUILD` as the parent directory for per-flavor results.

Evidence (descriptive behavior): `Unit_Tests/neps_reference/build_and_run.sh::NEPS_GHL_DSO`; corroboration: `Unit_Tests/neps_reference/build_and_run.sh::NEPS_RESULTS`.

### THC_M1 reference data

The [TestData revision file](../../../.github/radiation-testdata-ref)
selects the THC_M1 fixtures for four-point transport, stress-energy,
pointwise moments, Rusanov fluxes and diffusion. At that revision,
`docs/radiation/PROVENANCE.md` in TestData describes the producer,
binary layout and regeneration procedure. See the
[replay guide](../../../docs/raw/Radiation_unit_tests.md) for local
fixture selection and the distinction between control and replay data.
Replaying an older package checks the corresponding historical inputs.
These discrete comparisons do not establish continuum convergence or
validate a host evolution.

Use `--fixture-dir PATH` with the seeded-invariant, neutrino Rusanov,
blended transport and generic Rusanov executables. Pass `--fixture PATH`
to the diffusion test for the single `jthick_thcm1.bin` member. The physical
source comparisons cover instantaneous projection with supplied coefficients.
Implicit endpoints, closure exceptions and the bounds of comparison are
discussed in [compatibility evidence](compatibility-evidence.md).

Evidence (descriptive behavior): `run_m1_tests.sh::unit_test_m1_diffusion_flux`.

### Material, interaction and solver tests

| Test source | Direct behavior exercised |
| --- | --- |
| [`unit_test_m1_material_rates.c`](../../../Unit_Tests/unit_test_m1_material_rates.c) | With HDF5, checks LTE number conversion and heavy-flavor multiplicity, ordinary and stimulated absorption, decay and recoil selection, and fixed and energy-squared scattering. Without HDF5, expects `ghl_error_used_disabled_hdf5`. |
| [`unit_test_m1_charged_current_coefficients.c`](../../../Unit_Tests/unit_test_m1_charged_current_coefficients.c) | Stimulated charged-current coefficients and material-emission normalization. |
| [`unit_test_m1_provider_snapshot_isolation.c`](../../../Unit_Tests/unit_test_m1_provider_snapshot_isolation.c) | Provider configuration, adapter identity and invalid medium selections. |
| [`unit_test_m1_interaction_boundaries.c`](../../../Unit_Tests/unit_test_m1_interaction_boundaries.c) | Pair, collision and opacity limits, including dilute plasmon loss in HDF5 builds. |
| [`unit_test_m1_heavy_inelastic.c`](../../../Unit_Tests/unit_test_m1_heavy_inelastic.c) | Fixed-number thermalization, electron and heavy coefficients, Pauli boundary and domain omissions. |
| [`unit_test_m1_spectral_opacity.c`](../../../Unit_Tests/unit_test_m1_spectral_opacity.c) | Selective energy-squared scaling, range limits and output preservation on error. Compares against `transported_r2_reference.bin` in CI and when supplied locally. |
| [`unit_test_m1_spectral_numerical.c`](../../../Unit_Tests/unit_test_m1_spectral_numerical.c) | Fermi–Dirac inversion against independent quadrature, energy limits and failure handling. |
| [`unit_test_m1_spectral_residual.c`](../../../Unit_Tests/unit_test_m1_spectral_residual.c) | Coupled residual, finite differences across the scattering boundary and unresolved probes. |
| [`unit_test_m1_spectral_solve.c`](../../../Unit_Tests/unit_test_m1_spectral_solve.c) | Coupled E/F/N dispatch, predictor range and stiff failures. |
| [`unit_test_m1_time_integrator.c`](../../../Unit_Tests/unit_test_m1_time_integrator.c) | Backward Euler, SDIRK2 and ROS2-W, rest and moving references, step limits and rollback. |
| [`unit_test_m1_accuracy_operations.c`](../../../Unit_Tests/unit_test_m1_accuracy_operations.c) | State-dependent opacity, species stress-energy and pair number boundaries. |
| [`unit_test_m1_transport_solver_limits.c`](../../../Unit_Tests/unit_test_m1_transport_solver_limits.c) | Cone and face limiters, dense solves and thick-limit dissipation. |

### Pointwise, transport and update tests

| Test source | Direct behavior exercised | Inputs and fixture route |
| --- | --- | --- |
| [`unit_test_m1_collision_rhs.c`](../../../Unit_Tests/unit_test_m1_collision_rhs.c) | Simultaneous ordinary/pair collision sources, charged-current lepton separation, equal-and-opposite matter exchange, and all-species error atomicity. | Local analytic/invariant checks; no host or continuum claim. |
| [`unit_test_m1_closure_fallback.c`](../../../Unit_Tests/unit_test_m1_closure_fallback.c) | Boosted fluid-frame Minerbo pressure and derivatives with the initialized parameters. Tests of the original interpolation check exact symmetry of published primary and fallback pressure tensors, finite-flux and exact-zero-flux publication, sampled aligned/antialigned primary-path expectations, and transverse covariance admissibility and fallback metadata. | No stored fixture. The flat, unit-energy transverse sweep checks covariance using principal minors and accepts primary or fallback publication; it does not impose a universal fluid-speed cutoff. |
| [`unit_test_m1_diffusion_flux.c`](../../../Unit_Tests/unit_test_m1_diffusion_flux.c) | `Jthick`, harmonic diffusion coefficient, face-normal proper distance, shared diffusion flux, and the public neutrino diffusion wrapper. It covers active/inactive gates, moving/curved metrics, invalid inputs, overflow rejection, and transactional/no-op behavior. | External `jthick_thcm1.bin` stores the paired `Jthick` inputs/outputs; `--fixture PATH` selects it and the ordinary runner supplies it under `M1_FIXTURE_DIR`. No text copy is tracked in this checkout. The optional Fick helper remains local coverage. |
| [`unit_test_m1_error_handling.c`](../../../Unit_Tests/unit_test_m1_error_handling.c) | Shared M1 initialization, closure, repair, stress, diagnostics, geometry/matter sources, fixture parsing, invalid-state/error-code mappings, overflow handling, and unchanged-output rejection. | No external fixture. The test owns deterministic boundary cases. |
| [`unit_test_m1_fd_jacobian.c`](../../../Unit_Tests/unit_test_m1_fd_jacobian.c) | Finite-difference residual/Jacobian construction, public implicit convergence, Newton input and callback validation, admissible projection, retry/backtracking, small-correction no-root and energy-floor rejection, and transactional failure paths. | No stored fixture. The test supplies frozen rates and local states. |
| [`unit_test_m1_neutrino_rusanov_flux.c`](../../../Unit_Tests/unit_test_m1_neutrino_rusanov_flux.c) | Five-component neutrino Rusanov flux, number-current construction, physical number flux, closure reuse, validation boundaries, seeded paired cases, and stored neutrino/current Rusanov comparisons. | External retained `rusanov_neutrino.bin` and `rusanov_neutrino_current.bin`; `--fixture-dir PATH` selects their directory. |
| [`unit_test_m1_neutrino_seeded_invariants.c`](../../../Unit_Tests/unit_test_m1_neutrino_seeded_invariants.c) | Closure, moments, geometry, speeds, stress-energy, instantaneous sources and exchange. Local explicit RHS checks cover geometry alone, interaction composition and output preservation. | `pointwise_closure_moments.bin`, `stress_energy.bin` and `m1_thcm1_instantaneous_sources.bin`. See [fallback classifications](compatibility-evidence.md). |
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

### Configuration and evidence limits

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

## Sources

- [Scattering grid preparation](../../../tools/scattering/generate_scattering_tables.py)
- [Preparation dependencies](../../../tools/scattering/requirements.txt)
- [M1 runner](../../../.github/run_m1_tests.sh)
- [NRPyLeakage runner](../../../.github/run_nrpyleakage_tests.sh)
- [Binary staging](../../../Unit_Tests/neutrino_reference/stage_leakage.py)
- [Local comparisons](../../../Unit_Tests/run_neutrino_reference_replays.sh)
- [Independent scattering harness](../../../Unit_Tests/neps_reference/build_and_run.sh)
- [Archived interaction comparisons](../../../Unit_Tests/unit_test_m1_archived_interactions.c)
- [Provider checks](../../../Unit_Tests/unit_test_m1_rate_provider.c)
- [Pair and opacity boundary checks](../../../Unit_Tests/unit_test_m1_interaction_boundaries.c)
- [Material-rate comparisons](../../../Unit_Tests/unit_test_m1_material_rates.c)
- [Charged-current coefficients](../../../Unit_Tests/unit_test_m1_charged_current_coefficients.c)
- [Reconfiguration options](../../../configure)
- [Test configuration and replay rules](../../../docs/raw/Radiation_unit_tests.md)

## See Also

- See also: [Unit test catalog](../../tests/unit-test-catalog.md)
- See also: [M1 diagnostics](m1-diagnostics-and-verification.md)
- See also: [Comparison limits](compatibility-evidence.md)
