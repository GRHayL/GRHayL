# CI Workflows

> GitHub Actions compiler/OS matrices, job routing, format check, composite actions, Codecov configuration, and read-only YAML inspection. · Status: contested
> Up: [Architecture](index.md)

## Summary

GRHayL defines compiler and OS matrices under `.github/workflows/`, shared steps under `.github/actions/`, coverage status in `codecov.yml`, and the replay driver in `.github/run_tests.sh`. The compiler workflows run independently. Ubuntu GCC sends the final Codecov notification.

## Detail

### Compiler And OS Workflow Matrix

| Workflow | Compiler | OS matrix | Coverage invocation |
| --- | --- | --- | --- |
| `github-actions-Ubuntu-gcc.yml` | `gcc` | `ubuntu-22.04`, `ubuntu-24.04` | Most C test jobs invoke `code-coverage`. `radiation-m1` runs the GCC coverage gate. `compose-regularized-eos` checks Python coverage locally and uploads nothing to Codecov. (Ev: `github-actions-Ubuntu-gcc.yml::compose-regularized-eos`) |
| `github-actions-Ubuntu-clang.yml` | `clang` | `ubuntu-22.04`, `ubuntu-24.04` | Test jobs invoke `code-coverage`. The Ubuntu 24.04 `c2p_nn_guess` job runs with `--disable-hdf5` and inspects tabulated HLLE symbols. (Ev: `github-actions-Ubuntu-clang.yml::c2p-failure`) |
| `github-actions-Ubuntu-intel.yml` | `intel` / `icx` | `ubuntu-22.04`, `ubuntu-24.04` | Selected jobs invoke `code-coverage`; Intel collection body is commented out. (Ev: `github-actions-Ubuntu-intel.yml`) |
| `github-actions-MacOS-gcc.yml` | Homebrew GCC | `macos-15`, `macos-26` | Test jobs invoke `code-coverage`. Local collection is commented out. (Ev: `github-actions-MacOS-gcc.yml`) |
| `github-actions-MacOS-clang.yml` | Homebrew LLVM clang | `macos-15`, `macos-26` | No job invokes `code-coverage`. (Ev: `github-actions-MacOS-clang.yml`) |

Claim status: contested; contradiction: CONTR-0005. See [CONTR-0005](../contradictions.md#contr-0005).

Each compiler workflow runs on pushes to `main`, pull requests and the shared schedule. The path filters skip documentation-only changes. Only Ubuntu GCC accepts changes confined to `implementations/**`. Its `changed-paths` job skips the M1 matrix on those changes. Each macOS workflow builds the library separately for each test job.

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::changed-paths`; corroboration: `github-actions-MacOS-clang.yml::implementations/**` and `github-actions-MacOS-gcc.yml::neutrinos`.

### Job Routing Across Test Groups

| Job | Scoped tests |
| --- | --- |
| `ET-Legacy` | `conservs`, `primitives`, `induction_gauge_rhs`, `HLL_flux`, `reconstruction`, `flux_source` (Ev: `github-actions-Ubuntu-gcc.yml::ET-Legacy`) |
| `c2p-routines` / `c2p-failure` | Conservative limits, hybrid multi-method, primitive limits/`u0`, conservs/`Tmunu`; `hybrid_failure`, `c2p_nn_guess` |
| `tabulated-eos` / `piecewise-polytrope-eos` / `con-to-prim-tabulated` | Tabulated EOS read/interpolation, piecewise-polytrope EOS, tabulated Con2Prim |
| `grhayl-core` / `code-failure` | Core EOS/default, atmosphere, metric, routine-name suite; expected error-code keys |
| `flux` / `reconstruction` | `hybrid_flux`, `tabulated_flux` (pinned via `.github/et-legacy-testdata-ref`; only `tabulated_flux` fetches LS220); `PLM_reconstruction`, `WENOZ_reconstruction` |
| `neutrinos` | Optically thin gas, constant-density sphere, and luminosity replays. Selected Ubuntu legs also run the [focused interaction tests](../gems/neutrinos/tests-and-reference-data.md#focused-tests). |
| `radiation-m1` | Each compiler workflow runs the [M1 suite](../../.github/run_m1_tests.sh) in both HDF5 modes with GCC and Clang on Ubuntu 22.04, Ubuntu 24.04, macOS 15 and macOS 26. Both Ubuntu images also run Intel. The Ubuntu 24.04 GCC and Clang builds with HDF5 run the [interaction replays](../gems/radiation-m1/tests-and-fixtures.md#neutrino-interaction-reference-replays). (Ev: `github-actions-Ubuntu-gcc.yml::radiation-m1`) |
| `neutrinos` (Ubuntu 24.04 Clang, optically thin gas) | Tests the M1 rate provider without recoil. (Ev: `github-actions-Ubuntu-clang.yml::unit_test_m1_rate_provider`) |
| `induction-interpolators` / `induction-flux` | Cell/vertex interpolation variants and vector-potential HLL flux variants |
| `compose-regularized-eos` (Ubuntu-GCC only) | Python CompOSE 100% line/branch coverage, synthetic conversion, and StellarCollapse C integration |

The Ubuntu GCC and Clang workflows build the [shared material API](../gems/radiation-m1/api-build-boundary.md#material-api-prerequisite)
and its M1 callers from a single checkout.

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::radiation-m1` and `github-actions-Ubuntu-clang.yml::unit_test_m1_rate_provider`.

### Format Check

`clang-format.yml` runs on every pull request and every push to `main`, without `paths-ignore`, and compiles nothing. It installs one fixed clang-format version, formats every tracked `.c`, `.h`, and `.cc` file, and fails if a file changes. The log shows the changes as a diff. Other clang-format versions can give a different layout, so format with the version that the workflow installs. The formatting settings are described in [Build And Configure](build-and-configure.md).

Evidence (CI behavior): `clang-format.yml::--exit-code`.

### Composite Actions, Coverage Caveats, And `codecov.yml`

Each compiler workflow calls [prepare-scattering](../../.github/workflows/prepare-scattering.yml)
once. On a cache miss it generates the six grids on Ubuntu. The key covers
the requirements, NRPyLeakage manifest, preparation script and grid generator.
OS setup downloads the run's `scattering-v1` artifact for each build.
The [build](generated-boundaries.md#neutrino-scattering-tables) validates the data.

Evidence (CI behavior): `prepare-scattering.yml::steps.scattering.outputs.cache-hit` and `.github/actions/OS_setup/action.yml::scattering-v1`.

- `.github/actions/OS_setup/action.yml` on Linux runners deletes each regular file under `/etc/apt/sources.list.d` that contains `packages.microsoft.com` or `dl.google.com`, then installs compiler and HDF5 dependencies.
- `.github/actions/compile_GRHayL/action.yml` runs `configure`, `make tests datagen`, and `make install` (data generators are compiled only, not executed).
- Linux GCC jobs use gcovr and the default Codecov report search. Clang merges the profiles from each executable and exports `coverage.lcov`. Jobs that test inline functions supply the relevant executables through `extra-objects`.
- The `run_m1` action adds `-ftest-coverage -fprofile-arcs` only for the Ubuntu 24.04 GCC build with HDF5. After the interaction replays, gcovr checks 100% line, function and branch coverage for Radiation, all `ghl_m1*.h` headers and `abort_if_error.c`. The dedicated `m1` Codecov upload includes the report even when the threshold fails. Both Ubuntu 24.04 Clang M1 builds include the test executables in the LLVM export to cover inline functions. Codecov finalization waits for the M1 matrix and skips notification on failure or cancellation.
- `codecov.yml` defines per-gem components, ignores test paths, targets 100% global patch coverage, defers notifications until explicit finalization, and documents validation via `curl -X POST --data-binary @codecov.yml https://codecov.io/validate`. Codecov receives the general C reports and the dedicated M1 report. The Ubuntu-GCC `compose-regularized-eos` job enforces 100% Python line and branch coverage with `coverage report --fail-under=100` and uploads no report.

Changed lines in the shared NRPyLeakage kernels and the separate installed
M1 headers contribute to the repository-wide patch check. Clang exports
the shared library plus the selected test binaries and maps build-directory
header paths back to `GRHayL/include/`.

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::--fail-under-branch` and `.github/actions/code-coverage/action.yml::EXTRA_OBJECTS`.

Evidence (CI behavior): `.github/actions/run_m1/action.yml::-ftest-coverage`; corroboration: `github-actions-Ubuntu-clang.yml::unit_test_m1_rate_provider`.

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::compose-regularized-eos`.

Evidence (CI behavior): `.github/actions/OS_setup/action.yml::sources.list.d`.

Evidence (CI behavior): `.github/actions/code-coverage/action.yml::codecov/codecov-action@v5`; corroboration: `github-actions-Ubuntu-clang.yml::LLVM_PROFILE_FILE`.

Claim status: contested; contradiction: CONTR-0006. See [CONTR-0006](../contradictions.md#contr-0006).

The macOS compile action selects the versioned GCC executable under the Homebrew GCC prefix or the Clang executable under the LLVM prefix. The Clang invocation passes the LLVM include path and coverage flags together in one `--cflags` argument.

Evidence (CI behavior): `.github/actions/compile_GRHayL/action.yml::--cflags`.

Ubuntu GCC's `codecov-finalize` requires successful local jobs. When
`changed-paths` selects M1, it also waits for macOS GCC, macOS Clang,
Ubuntu Clang and Ubuntu Intel for the same commit and event. It skips a
disabled workflow only when no matching run exists. Active workflows
with no run remain pending. A failed peer or a timeout blocks the
notification. Implementation-only changes skip this wait because the
peer workflows exclude those paths.

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::codecov-finalize`; corroboration: `codecov.yml::manual_trigger`.

### Scripted Runner And Read-Only YAML Check

[Runner And Build Outputs](../tests/runner-and-build-outputs.md#githubrun_testssh-reference-selectors-and-matrix-differences) defines what the local replay driver `.github/run_tests.sh` builds, downloads, runs, skips, and cleans, and why it needs a disposable checkout.

Inspect workflow YAML without executing shell commands using PyYAML's `BaseLoader` (which preserves `on` as text instead of YAML 1.1 boolean):

```bash
python3 -c 'import pathlib, yaml
for p in sorted(pathlib.Path(".github/workflows").glob("*.yml")):
    d = yaml.load(p.read_text(), Loader=yaml.BaseLoader)
    print(p, sorted(d["on"]), sorted(d["jobs"]))'
```

## Sources

- [.github/workflows/github-actions-Ubuntu-gcc.yml](../../.github/workflows/github-actions-Ubuntu-gcc.yml) - Ubuntu GCC matrix, `paths-ignore`, `compose-regularized-eos`, `codecov-finalize`
- [.github/workflows/github-actions-Ubuntu-clang.yml](../../.github/workflows/github-actions-Ubuntu-clang.yml) - Ubuntu Clang matrix and `--disable-hdf5` `c2p_nn_guess` leg
- [.github/workflows/github-actions-Ubuntu-intel.yml](../../.github/workflows/github-actions-Ubuntu-intel.yml) - Ubuntu Intel/ICX matrix
- [.github/workflows/github-actions-MacOS-gcc.yml](../../.github/workflows/github-actions-MacOS-gcc.yml) - macOS GCC matrix
- [.github/workflows/github-actions-MacOS-clang.yml](../../.github/workflows/github-actions-MacOS-clang.yml) - macOS Clang matrix
- [configure](../../configure) - M1 and NRPyLeakage build rules
- [.github/actions/run_m1/action.yml](../../.github/actions/run_m1/action.yml) - compiler options and HDF5 selection
- [.github/run_m1_tests.sh](../../.github/run_m1_tests.sh) - Radiation tests and reference data

- [.github/workflows/clang-format.yml](../../.github/workflows/clang-format.yml) - format check of the C files
- [.github/actions/OS_setup/action.yml](../../.github/actions/OS_setup/action.yml) - OS dependency installation
- [.github/actions/compile_GRHayL/action.yml](../../.github/actions/compile_GRHayL/action.yml) - compiler selection, build flags and installation
- [.github/actions/code-coverage/action.yml](../../.github/actions/code-coverage/action.yml) - compiler-specific coverage collection and Codecov upload
- [.github/run_tests.sh](../../.github/run_tests.sh) - scripted local test replay driver
- [.github/et-legacy-testdata-ref](../../.github/et-legacy-testdata-ref) - pinned TestData reference for flux/ET_Legacy downloads
- [codecov.yml](../../codecov.yml) - coverage components, patch target, deferred notifications
- [GitHub Actions workflow syntax](https://docs.github.com/en/actions/reference/workflows-and-actions/workflow-syntax#onpushpull_requestpull_request_targetpathspaths-ignore) - `paths-ignore` push/PR semantics

## See Also

- Depends on: [Build And Configure](build-and-configure.md)
- Validated by: [Runner And Build Outputs](../tests/runner-and-build-outputs.md)
- See also: [GRHayLib Verification](../implementations/grhaylib-verification.md)
- See also: [Contradictions](../contradictions.md#contr-0005)
