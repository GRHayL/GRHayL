# CI Workflows

> GitHub Actions compiler/OS matrices, job routing, composite actions, Codecov configuration, and read-only YAML inspection. · Status: contested
> Up: [Architecture](index.md)

## Summary

GRHayL defines compiler and OS matrices under `.github/workflows/`, shared steps under `.github/actions/`, coverage status in `codecov.yml`, and the replay driver in `.github/run_tests.sh`. Ubuntu GCC coordinates the workflows that publish coverage. macOS Clang runs independently.

## Detail

### Compiler And OS Workflow Matrix

| Workflow | Compiler | OS matrix | Coverage invocation |
| --- | --- | --- | --- |
| `github-actions-Ubuntu-gcc.yml` | `gcc` | `ubuntu-22.04`, `ubuntu-24.04` | Most C test jobs invoke `code-coverage`. `radiation-m1` has its own compiler matrix and coverage step. `compose-regularized-eos` checks Python coverage locally and uploads nothing to Codecov. (Ev: `github-actions-Ubuntu-gcc.yml::compose-regularized-eos`) |
| `github-actions-Ubuntu-clang.yml` | `clang` | `ubuntu-22.04`, `ubuntu-24.04` | Test jobs invoke `code-coverage`. The Ubuntu 24.04 `c2p_nn_guess` job runs with `--disable-hdf5` and inspects tabulated HLLE symbols. (Ev: `github-actions-Ubuntu-clang.yml::c2p-failure`) |
| `github-actions-Ubuntu-intel.yml` | `intel` / `icx` | `ubuntu-22.04`, `ubuntu-24.04` | Selected jobs invoke `code-coverage`; Intel collection body is commented out. (Ev: `github-actions-Ubuntu-intel.yml`) |
| `github-actions-MacOS-gcc.yml` | Homebrew GCC | `macos-15`, `macos-26` | The macOS test job invokes `code-coverage` after all groups pass. Local collection is commented out. (Ev: `github-actions-MacOS-gcc.yml`) |
| `github-actions-MacOS-clang.yml` | Homebrew LLVM clang | `macos-15`, `macos-26` | No job invokes `code-coverage`. (Ev: `github-actions-MacOS-clang.yml`) |

Claim status: contested; contradiction: CONTR-0005. See [CONTR-0005](../contradictions.md#contr-0005).

Ubuntu GCC and macOS Clang trigger on pushes to `main`, pull requests, and cron `33 15 1,15 * *`. On push and pull request events, both skip changes limited to ignored files such as documentation. Ubuntu GCC's `changed-paths` job selects the M1 matrix and the reusable macOS GCC, Ubuntu Clang, and Ubuntu Intel workflows for scheduled runs and changes outside the ignored paths. An eligible change confined to `implementations/**` runs the standalone Ubuntu GCC jobs and skips the M1 matrix.

Both macOS workflows use one build per compiler and OS. The runner records failures by group and continues with independent tests. Only tabulated Con2Prim requires pyghl. Failure to prepare SLy4 skips the groups that require that table.

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::changed-paths`; corroboration: `github-actions-MacOS-clang.yml::implementations/**`.

Each macOS compiler and OS combination installs dependencies and builds GRHayL once, then runs the test groups through `.github/run_tests.sh --macos-ci`.

Evidence (CI behavior): `github-actions-MacOS-gcc.yml::macos-tests`; corroboration: `github-actions-MacOS-clang.yml::macos-tests`.

### Job Routing Across Test Groups

| Job | Scoped tests |
| --- | --- |
| `ET-Legacy` | `conservs`, `primitives`, `induction_gauge_rhs`, `HLL_flux`, `reconstruction`, `flux_source` (Ev: `github-actions-Ubuntu-gcc.yml::ET-Legacy`) |
| `c2p-routines` / `c2p-failure` | Conservative limits, hybrid multi-method, primitive limits/`u0`, conservs/`Tmunu`; `hybrid_failure`, `c2p_nn_guess` |
| `tabulated-eos` / `piecewise-polytrope-eos` / `con-to-prim-tabulated` | Tabulated EOS read/interpolation, piecewise-polytrope EOS, tabulated Con2Prim |
| `grhayl-core` / `code-failure` | Core EOS/default, atmosphere, metric, routine-name suite; expected error-code keys |
| `flux` / `reconstruction` | `hybrid_flux`, `tabulated_flux` (pinned via `.github/et-legacy-testdata-ref`; only `tabulated_flux` fetches LS220); `PLM_reconstruction`, `WENOZ_reconstruction` |
| `neutrinos` | Optically thin gas, constant-density sphere, and luminosity replays. Selected Ubuntu legs also run the [focused interaction tests](../gems/neutrinos/tests-and-reference-data.md#focused-tests). |
| `radiation-m1` | Runs the [M1 suite](../../.github/run_m1_tests.sh) in both HDF5 modes with GCC and Clang on Ubuntu 22.04, Ubuntu 24.04, macOS 15 and macOS 26. Both Ubuntu images also run Intel. The Ubuntu 24.04 GCC and Clang builds with HDF5 run the [interaction replays](../gems/radiation-m1/tests-and-fixtures.md#neutrino-interaction-reference-replays). (Ev: `github-actions-Ubuntu-gcc.yml::radiation-m1`) |
| `neutrinos` (Ubuntu 24.04 Clang, luminosity job) | Runs [M1 callers of shared rates](../gems/radiation-m1/tests-and-fixtures.md#build-and-execution) for the provider, interaction boundaries, error handling and material rates. (Ev: `github-actions-Ubuntu-clang.yml::unit_test_m1_material_rates`) |
| `induction-interpolators` / `induction-flux` | Cell/vertex interpolation variants and vector-potential HLL flux variants |
| `compose-regularized-eos` (Ubuntu-GCC only) | Python CompOSE 100% line/branch coverage, synthetic conversion, and StellarCollapse C integration |

Both workflows build the [shared material API](../gems/radiation-m1/api-build-boundary.md#material-api-prerequisite)
and its M1 callers from a single checkout.

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::radiation-m1` and `github-actions-Ubuntu-clang.yml::unit_test_m1_material_rates`.

### Composite Actions, Coverage Caveats, And `codecov.yml`

- `.github/actions/OS_setup/action.yml` on Linux runners deletes each regular file under `/etc/apt/sources.list.d` that contains `packages.microsoft.com` or `dl.google.com`, then installs compiler and HDF5 dependencies.
- `.github/actions/compile_GRHayL/action.yml` runs `configure`, `make tests datagen`, and `make install` (data generators are compiled only, not executed).
- On Linux the coverage action writes `coverage.xml` with gcovr for GCC and `coverage.lcov` with LLVM tools for Clang. It uploads native compiler coverage to Codecov and retains reports for focused NRPyLeakage jobs. The Intel and macOS collection bodies in the composite action are commented out.
- The `run_m1` action adds `-ftest-coverage -fprofile-arcs` for GCC on Linux. After the interaction replays, gcovr checks 100% line and branch coverage for Radiation, `ghl_m1.h` and `abort_if_error.c`. The dedicated `m1` Codecov upload includes the report even when the threshold fails. Both Ubuntu 24.04 Clang M1 builds include the test executables in the LLVM export to cover inline functions. Codecov finalization waits for the M1 matrix and skips notification on failure or cancellation. The Clang luminosity job invokes `code-coverage` after the M1 callers and the luminosity test.
- `codecov.yml` defines per-gem components, ignores test paths, targets 100% global patch coverage, defers notifications until explicit finalization, and documents validation via `curl -X POST --data-binary @codecov.yml https://codecov.io/validate`. Codecov receives the general C reports and the dedicated M1 report. The Ubuntu-GCC `compose-regularized-eos` job enforces 100% Python line and branch coverage with `coverage report --fail-under=100` and uploads no report.

Evidence (CI behavior): `.github/actions/run_m1/action.yml::-ftest-coverage`; corroboration: `github-actions-Ubuntu-clang.yml::unit_test_m1_material_rates`.

Evidence (CI behavior): `github-actions-Ubuntu-gcc.yml::compose-regularized-eos`.

Evidence (CI behavior): `.github/actions/OS_setup/action.yml::sources.list.d`.

Evidence (CI behavior): `.github/actions/code-coverage/action.yml::codecov/codecov-action@v5`.

Claim status: contested; contradiction: CONTR-0006. See [CONTR-0006](../contradictions.md#contr-0006).

The macOS compile action selects the versioned GCC executable under the Homebrew GCC prefix or the Clang executable under the LLVM prefix. The Clang invocation passes the LLVM include path and coverage flags together in one `--cflags` argument.

Evidence (CI behavior): `.github/actions/compile_GRHayL/action.yml::--cflags`.

Ubuntu GCC's `codecov-finalize` job uses `needs` to wait for the Ubuntu GCC matrix, the CompOSE job, and the reusable coverage workflows. It sends the Codecov notification after the selected dependencies finish without failure or cancellation. The path filter can skip the reusable workflows for implementation-only changes.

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
