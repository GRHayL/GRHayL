# Build And CI

Repo ground truth: `README.md`, `configure`, `generate_makefile.sh`,
`Doxyfile`, [.github/run_tests.sh](../.github/run_tests.sh), `.github/actions/*/action.yml`, and
`.github/workflows/*.yml`.

## Configure Flow

`configure` is the primary build entry point. It probes host OS, required
commands, compiler, math library linking, OpenMP support for test/data-generator compilation and linking,
and optional HDF5 support. It then parses [GRHayL/make.code.defn](../GRHayL/make.code.defn) recursively
through `scripts/parser`, creates the build tree, symlinks public headers into
the configured build include area, and writes the top-level `Makefile`.

Common flags visible in `configure`:

| Flag | Effect |
| --- | --- |
| `-h`, `--help` | Print flag help. |
| `-u`, `--usage` | Print basic usage, or named examples for `ubuntu`, `mac`, `falcon`, `sawtooth`, or `lemhi`. |
| `-l`, `--license` | Print `LICENSE`. |
| `-r`, `--reconfigure` | Permit reconfiguration; previous options are not restored and stale objects are not cleaned. |
| `-s`, `--silent` | Generate less verbose Makefile command output. |
| `--noomp` | Disable OpenMP flags for test/data-generator compilation and linking. |
| `--disable-hdf5` | Disable HDF5 and omit tabulated sources/tests selected by the script. |
| `--enable-weak-magnetism-cc` / `--disable-weak-magnetism-cc` | Enable or disable the opt-in charged-current weak-magnetism correction (`NRPyLeakage_enable_weak_magnetism_ab`). |
| `--enable-weak-magnetism-scattering` / `--disable-weak-magnetism-scattering` | Enable or disable the opt-in free-nucleon-scattering correction (`NRPyLeakage_enable_weak_magnetism_sc`). |
| `--enable-charged-lepton-mass` / `--disable-charged-lepton-mass` | Enable or disable finite electron/positron mass in charged-current phase space (`NRPyLeakage_enable_charged_lepton_mass`). |
| `--prefix=<dir>` | Installation prefix. |
| `--builddir=<dir>` | Build directory; default is `build`. |
| `--buildtype=<type>` | Compiler flag preset. Current help and parser disagree: help advertises `nocflags`, but the parser rejects it; the parser accepts undocumented `plain`, which supplies no preset flags. |
| `--cflags="<flags>"` | Extra safe compiler flags. Unsafe floating-point modes are rejected. |
| `--clibs="<libs>"` | Extra linker flags. |
| `--hdf5dir=<dir>` | HDF5 base directory containing include and lib subdirectories. |
| `--hdf5inc=<dir>` | HDF5 include directory. Must be paired with `--hdf5lib` for custom paths. |
| `--hdf5lib=<dir>` | HDF5 lib directory. Must be paired with `--hdf5inc` for custom paths. |

`configure` writes Makefile targets for `all`, `grhayl`, `tests`, `datagen`,
`clean`, `realclean`, `install`, and `uninstall`. `tests` and `datagen` are
populated from `Unit_Tests/unit_test_*.c` and
`Unit_Tests/data_gen/unit_test_data_*.c`, filtered by the HDF5 setting.

The three opt-in leakage settings default off. `configure` generates
`<builddir>/include/ghl/ghl_build_config.h` with the selected values, puts that
directory first in the library include search path, and installs the same
generated header beside the public headers. Public static-inline leakage
helpers include this header; an explicit compiler `-D` that conflicts with the
configured value fails at compile time. Existing matching definitions passed
through `--cflags` remain supported and are reflected in the generated header;
contradictory repeated definitions or configure/`--cflags` values are rejected.
Direct source builds that bypass `configure` use the checked-in default-off
header and can still set feature macros globally. A consumer compiling against
configured source-tree headers must put `<builddir>/include/ghl` before
`GRHayL/include`; installed consumers use the installed `include/ghl` directory.
The low-level `NRPyLeakage_cc_free_nucleon_kinematics` macro remains a
direct-build option and is not one of these configure switches.

The remaining build-type mismatch concerns the no-flags name: help advertises
`nocflags`, while the parser rejects it and accepts undocumented `plain`.
Production emits its documented
`-Wall -std=c99 -march=native -fno-finite-math-only -O3` flags so runtime
finite-value checks retain their required semantics.
All build types reject explicit unsafe floating-point flag tokens listed by
`./configure --help` when supplied through `CC` or `--cflags`, including
fast-math and finite-only umbrella modes and the individual transformations on
which those modes rely. A compile probe also rejects final flag sets that define
fast-math or positive finite-only macros, and an execution probe requires
gradual underflow. For Intel LLVM, `configure` appends
`-fp-model=precise -no-ftz` after user flags because optimized ICX builds
otherwise use fast arithmetic and flush subnormals. Build routes that bypass
`configure`, including Cactus and downstream executable links, must enforce the
same semantics; `-no-ftz` must reach the program containing `main`.

Configuration, compilation, installation, consumer linking, and execution are
separate evidence classes:

- successful `configure` proves generated target selection only;
- `make grhayl`, `make tests`, and `make datagen` prove compilation/linking of
  selected targets, not test execution;
- `make install` proves only files copied into the chosen prefix;
- a consumer compile/link against that prefix proves a referenced symbol is
  linkable in that host/mode; and
- only running the consumer or test proves the exercised runtime path.

Do not infer a later class from an earlier one. Workflow YAML and a configured
target likewise prove intent/selection, not a successful historical run.

## Legacy Makefile Generator

`generate_makefile.sh` is a separate, currently **broken** Makefile generator.
It finds every path containing `make.code.defn`, excludes paths matching
`ET/`, scans `SRCS` blocks, and writes a top-level `Makefile` intended to build
`lib/libgrhayl.a`.

This script is not the same path as `configure`. Its source-selection and
Makefile-writing logic:

- includes [implementations/GRHayLib/src/initialize_and_shutdown.c](../implementations/GRHayLib/src/initialize_and_shutdown.c) because it
  scans manifests outside [GRHayL/](../GRHayL);
- emits `-I./include`, although public headers live under [GRHayL/include/](../GRHayL/include) in
  this checkout;
- has no shebang while using Bash `[[ ... ]]` syntax, so interpreter selection
  depends on caller-shell fallback; and
- has no no-HDF5 source filtering.

The script does not validate the selected source roots or emitted include
path; generation exit status alone cannot validate the Makefile. Do not run `make` from this output. Exact repair-versus-retirement
intent is unknown and needs maintainer confirmation.

## `make.code.defn` Inclusion

`make.code.defn` files are the source registry for the configured build.
`configure` starts at `GRHayL/make.code.defn`, follows `subdirs`, and appends
each child `sources`, `headers`, and `install_headers` entry. The generated
Makefile compiles listed C sources under `GRHayL/` into the configured build
directory and links `build/lib/libghl.so` or the host shared-library extension.

During configuration, every `GRHayL/include/*.h` is symlinked into
`<builddir>/include/ghl`. `make install` instead copies the public headers
parsed from [GRHayL/include/make.code.defn](../GRHayL/include/make.code.defn) into `<prefix>/include/ghl`; it
excludes `ghl_unit_tests.h` and the internal storage-definition companion
`ghl_eos_functions_declaration.h`. Installation then copies the versioned
shared library and symlink into `<prefix>/lib`. Installed presence does not by
itself classify a header as production versus test-only API. The installed
`ghl_build_config.h` is generated for the same configuration as the library
and replaces the source-tree fallback copied by the header manifest.
`make install` also copies the FDINT notice, stored as `THIRD_PARTY_NOTICES`, into
`<prefix>/share/doc/grhayl` so binary installations retain the FDINT BSD-3
notice.

`ghl_unit_tests.h` remains available to source-tree tests only; its helpers are
not production library API.

`generate_makefile.sh` instead scans all repo `make.code.defn` files found by
`find`, except `ET/` paths, and turns listed sources into static-library object
rules under `build/`.

## HDF5 Contract

Default `configure` builds use HDF5. Without custom paths, it tries
`pkg-config hdf5` when that command is available. `--hdf5dir` or the paired
`--hdf5inc`/`--hdf5lib` select custom paths instead; `--hdf5dir` takes
precedence if both forms are supplied. It compiles and links a
small HDF5 probe; that probe is not executed and does not read a table.

With `--disable-hdf5`, `configure`:

- adds `-DGHL_DISABLE_HDF5` to `CFLAGS`;
- filters implementation sources with the exact path/name predicate in
  `configure`; despite their paths, it explicitly retains
  `Con2Prim/Tabulated/tabulated_primitive_guess_helpers.c`, sources under
  `Con2Prim/Tabulated/neural_network_guess/`, and the direct tabulated HLLE
  flux implementations. The disabled direct-tabulated-solver stubs also remain
  because their source path does not match the exclusion tokens;
- excludes `unit_test_*tabulated*.c`, `unit_test_con2prim_debug.c`, and the
  table-backed NRPyLeakage tests `constant_density_sphere`, `luminosities`, and
  `optically_thin_gas` from the generated unit-test list. The NRPyLeakage
  `physics` and `classifier_fallback` tests remain available;
- excludes tabulated data generators from the generated data-generator list.

For Neutrinos-specific HDF5/EOS details, route public table-backed API behavior
through [Neutrinos API and data](gems/neutrinos/api-and-data.md), and fixture or
SLy4 table setup through [Neutrinos tests and fixtures](gems/neutrinos/tests-and-fixtures.md).

Manual or downstream no-HDF5 builds must mirror current script behavior: define
`GHL_DISABLE_HDF5` and reproduce its source-selection predicate. The README
lists the retained Con2Prim helpers and the exact exclusion patterns. Loader
entry points become disabled-feature stubs; pure NN inference from an
independently valid in-memory model does not inherently require HDF5. The
public direct tabulated solver entry points are non-mutating disabled-feature
stubs, while the public direct tabulated HLLE flux variants retain their
real implementations. They still require compatible caller-established EOS
callbacks: built-in table-backed dispatch cannot be installed in this mode.
See the [tabulated HLLE boundary](gems/flux-source/hlle-flux-variant-matrix.md)
for custom callback integration.

GRHayLib is separate implementation-specific build routing. Its Cactus
`configuration.ccl` hard-codes `requires HDF5`; that thorn requirement is not
the same contract as core GRHayL configured `--disable-hdf5` support. Route
Cactus CCL, aggregate header, and thorn source-registry questions through
[GRHayLib Cactus build boundary](implementations/grhaylib/cactus-build-boundary.md).

## GitHub Actions Matrix

Workflows live in [.github/workflows/](../.github/workflows):

| Workflow | Compiler | OS matrix | Coverage step status |
| --- | --- | --- | --- |
| `github-actions-Ubuntu-gcc.yml` | `gcc` | `ubuntu-22.04`, `ubuntu-24.04` | the existing job groups invoke the shared coverage action; the focused CompOSE job uploads only its Python XML; the `radiation-m1` job runs the `run_m1` action in both HDF5 modes and adds its own Radiation-filtered coverage step |
| `github-actions-Ubuntu-clang.yml` | `clang` | `ubuntu-22.04`, `ubuntu-24.04` | all jobs except `radiation-m1` invoke coverage action |
| `github-actions-Ubuntu-intel.yml` | `intel` / `icx` | `ubuntu-22.04`, `ubuntu-24.04` | only some jobs invoke coverage action |
| `github-actions-MacOS-gcc.yml` | Homebrew GCC | `macos-15`, `macos-26` | all jobs except `radiation-m1` invoke coverage action; local collection body is commented |
| `github-actions-MacOS-clang.yml` | Homebrew LLVM clang | `macos-15`, `macos-26` | no jobs invoke coverage action |

The compiler labels describe selected action branches, not successful compiler
setup. In [.github/actions/compile_GRHayL/action.yml](../.github/actions/compile_GRHayL/action.yml),
the macOS GCC `CC` command substitution contains an unmatched quote in its
`egrep` expression. The macOS clang branch supplies `--cflags` repeatedly;
`configure` retains the last value, so the later include flag replaces the
requested coverage flags. These source defects limit what the declared
macOS matrix establishes; see [Current Contradictions](contradictions.md).

The Ubuntu-Clang `c2p-failure` matrix configures its Ubuntu 24.04
`c2p_nn_guess` variant without HDF5. That variant selects NN test execution,
inspects exported tabulated HLLE definitions, and invokes coverage collection
and upload; it does not execute a tabulated flux test or establish upload
success. The other variants retain HDF5-enabled builds.

Each workflow ignores pushes and pull requests when **all** changed paths match
its `paths-ignore` list, including `docs/**`, `wiki/**`, and
Markdown/reStructuredText patterns. The Ubuntu-GCC workflow no longer ignores
`implementations/**`; the other compiler workflows still do. A mixed
change with any non-ignored path can trigger the workflow; path filters apply
to `push`/`pull_request`, while the
separately declared schedule remains eligible independently. These semantics
come from the
[GitHub Actions workflow syntax](https://docs.github.com/en/actions/reference/workflows-and-actions/workflow-syntax#onpushpull_requestpull_request_targetpathspaths-ignore),
not merely from local YAML key names. Every compiler workflow uses cron
`33 15 1,15 * *`. Their `push` event is restricted to branch `main`; their
`pull_request` event has no branch filter in local YAML. Do not infer project
support beyond the OS/compiler
pairs encoded in these workflow matrices and the usage examples in `configure`.
An implementation-only change containing a non-ignored path can therefore
trigger Ubuntu-GCC on an eligible push or pull request. For example, the
extensionless implementation `README` and `.tex` paths are not ignored there,
while Markdown-only changes remain ignored. Its listed test jobs use core
`configure`/unit-test paths; they do not build or validate the GRHayLib Cactus
thorn. The other compiler workflows ignore implementation-only push/PR changes.

Job routing (CompOSE is Ubuntu-GCC-specific):

| Job | Test scope |
| --- | --- |
| `radiation-m1` | Radiation M1 tests only, through the `run_m1` action and `.github/run_tests.sh m1`, in HDF5-enabled and disabled builds; see the paragraph after this table |
| `ET-Legacy` | `conservs`, `primitives`, `induction_gauge_rhs`, `HLL_flux`, `reconstruction`, `flux_source` |
| `c2p-routines` | `apply_conservative_limits`, `con2prim_multi_method_hybrid`, `enforce_primitive_limits_and_compute_u0`, `compute_conservs_and_Tmunu` |
| `c2p-failure` | `hybrid_failure`, `c2p_nn_guess` |
| `tabulated-eos` | tabulated EOS table read/interpolation |
| `piecewise-polytrope-eos` | piecewise-polytrope EOS |
| `grhayl-core` | Core EOS/default, atmosphere, metric, and routine-name suite; stress-energy fixture validation belongs to `c2p-routines` |
| `flux` | `hybrid_flux`, `tabulated_flux` |
| `reconstruction` | `PLM_reconstruction`, `WENOZ_reconstruction` |
| `neutrinos` | Table-free NRPyLeakage physics checks (blocking, Fermi edges, detailed balance, invalid inputs, asymmetric optical-depth stencil), optically thin gas, constant density sphere, and luminosities; see [Neutrinos tests and fixtures](gems/neutrinos/tests-and-fixtures.md) |
| `con-to-prim-tabulated` | tabulated C2P routines |
| `code-failure` | expected error-code failures |
| `induction-interpolators` | cell/vertex interpolation variants; see [Induction verification workflows](gems/induction/verification-workflows.md) |
| `induction-flux` | vector-potential HLL flux variants; see [Induction verification workflows](gems/induction/verification-workflows.md) |
| `compose-regularized-eos` | 100% Python line/branch coverage, synthetic fixed-profile conversion, and unchanged StellarCollapse C integration |

Every compiler workflow has a `radiation-m1` job with an OS and HDF5
enabled/disabled matrix. The job calls
[`.github/actions/run_m1/action.yml`](../.github/actions/run_m1/action.yml),
which selects the compiler, passes `--noomp` (plus `--disable-hdf5` for the
disabled leg), uses the Homebrew compilers and HDF5 on macOS and the coverage
flags on Linux gcc, and ends with `.github/run_tests.sh m1`. That mode builds
with `make tests` and runs only the Radiation M1 tests with the generated
provider input. Only the Ubuntu GCC job adds a coverage step: the
dedicated [M1 coverage action](../.github/actions/m1-code-coverage/action.yml)
generates a gcovr Cobertura report filtered to the Radiation sources plus
`ghl_m1.h` and `abort_if_error.c`; the Rusanov source is included under
Radiation. It enforces full executable-line and branch coverage across that
report scope and uploads only that XML under the `m1` flag,
with discovery disabled and upload errors fatal. The Radiation Codecov
component selects that flag, preventing unrelated zero-hit reports from
diluting its coverage. Other `radiation-m1` jobs are plain test runs; legacy
jobs keep the shared action's compiler-specific collection and upload
discovery, but that action removes the Radiation gcov notes and data before
gcovr or the uploader gather them, and the clang export ignores the files the
M1 report owns (Radiation, `ghl_m1.h`, `abort_if_error.c`) plus the
`ghl_nrpyleakage.h` constants header, because llvm-cov lists lines there that
gcov never treats as executable and no job can hit. The runner acquires the published
retained fixtures by default; a supplied `M1_FIXTURE_DIR` (or action
`fixture-dir`) bypasses downloads, and no whole-toolkit build is required.
See the
[M1 unit-test guide](../docs/raw/Radiation_unit_tests.md#ci) for exact boundaries;
local verification and an observed remote CI pass are distinct evidence.

Flux fixture downloads use the immutable TestData reference recorded in
[.github/et-legacy-testdata-ref](../.github/et-legacy-testdata-ref); only the `tabulated_flux` matrix leg downloads
the LS220 EOS table.

Composite actions:

- [.github/actions/OS_setup/action.yml](../.github/actions/OS_setup/action.yml) installs compiler/HDF5 dependencies.
- [.github/actions/compile_GRHayL/action.yml](../.github/actions/compile_GRHayL/action.yml) runs `configure`, `make tests
  datagen`, and `make install`.
- [.github/actions/run_m1/action.yml](../.github/actions/run_m1/action.yml) builds the configure arguments for the
  selected compiler and HDF5 mode, then runs `.github/run_tests.sh m1`; it does
  not run coverage reporting itself.
- [.github/actions/code-coverage/action.yml](../.github/actions/code-coverage/action.yml) selects compiler/OS-specific
  collection steps, several of which contain only comments, then invokes
  `codecov/codecov-action@v5` unconditionally when the composite action itself
  is called with its default discovery/upload behavior. Linux GCC retains
  gcovr `--keep`; Linux Clang exports LCOV without M1-specific exclusions.
  Action invocation is not proof that a usable coverage artifact was
  collected or uploaded.
- [.github/actions/m1-code-coverage/action.yml](../.github/actions/m1-code-coverage/action.yml) owns the dedicated GCC Radiation
  report, executable-line and branch gates, and explicit `m1` upload. It does
  not change the shared action's legacy collection behavior.
- `codecov.yml` at repo root configures Codecov report behavior for those
  uploads, including per-gem coverage components and ignored test paths. Its
  header comment requires validating any change with
  `curl -X POST --data-binary @codecov.yml https://codecov.io/validate`.
  The CompOSE flag and component require project and patch coverage of 100%
  with zero threshold; global patch coverage also targets 100%.
  The Radiation component requires project coverage of 100% with zero threshold
  and selects only reports carrying the `m1` flag.
- `codecov.yml` defers Codecov notifications until an explicit final trigger.
  The Ubuntu GCC `codecov-finalize` job depends on its listed local jobs and
  uses `always()`. Its API polling waits for returned macOS GCC, Ubuntu Clang,
  and Ubuntu Intel runs matching the source head, event, and creation window
  to reach `completed`, then invokes the notification action. It neither
  requires successful conclusions nor requires each named workflow to appear
  in the returned API page; missing or unreturned runs do not block it.
  macOS Clang is excluded because its coverage collection steps are disabled.

## `.github/run_tests.sh`

[.github/run_tests.sh](../.github/run_tests.sh), invoked as `[all|m1] [configure arguments...]`, is a broad repository
replay driver, not a complete workflow matrix and not a fixture generator. The
default `all` suite performs the steps below and ends by running the Radiation
M1 tests; `m1` instead runs `make tests` and
only the Radiation M1 tests, downloading and preparing the pinned
`radiation/*.bin.gz` members by default unless `M1_FIXTURE_DIR` supplies a
raw or gzip package prepared by [.github/prepare_m1_fixtures.sh](../.github/prepare_m1_fixtures.sh). The remaining
arguments are passed to `./configure -r`.

The [Radiation CI action](../.github/actions/run_m1/action.yml) forwards its
optional `fixture-dir` input as `M1_FIXTURE_DIR` and invokes the runner's `m1`
mode, so the runner retries the ordinary
[radiation-testdata-ref](../.github/radiation-testdata-ref) pinned download by
default with no action-side TestData checkout. The runner requires that selector
to name a reachable published `GRHayL/TestData` revision; acquisition fails
rather than skipping replay when it is unavailable.

1. Runs `./configure -r`.
2. Runs `make tests datagen` (data generators are compiled, not executed).
3. Exports `LD_LIBRARY_PATH` and `DYLD_LIBRARY_PATH` with `build/lib`.
4. Runs the fixture-independent boundary-check binaries
   `unit_test_coverage_{core,eos,con2prim,flux_reconstruction,leakage}`; these
   need no retained fixture, and the `m1` suite skips this loop entirely.
5. Downloads binary fixtures from the repo-visible `GRHayL/TestData` raw URL
   base.
6. Downloads EOS tables from the repo-visible `stellarcollapse.org/EOS` URLs
   where needed, decompressing `*.bz2` files.
7. Runs the compiled tests under `test/`, including the direct
   `unit_test_c2p_nn_guess` route.
8. Runs `unit_test_code_error` over error-code keys `0` through `90`, expecting
   each invocation to fail at process level.
9. Runs `pyghl append SLy4_3335_rho391_temp163_ye66.h5` before
   `./test/unit_test_con2prim_tabulated SLy4_3335_rho391_temp163_ye66.h5 1`;
   this records only the visible runner/workflow setup command for NN-enabled
   tabulated replay.
10. Continues selected compiled-test runs.
11. An `EXIT` trap removes tracked download/decompression paths and its private
    expected-error directory on success or failure. This does not guarantee
    unchanged preexisting contents: existing regular fixtures bypass downloads,
    `pyghl append` receives the reused SLy4 table, and tests can write their
    own artifacts. See [runner ownership and fixture selection](tests/runner-and-generated-artifacts.md).

The `all` suite then runs the Radiation M1 tests through the runner's shared
`run_m1_tests` block, which performs the pinned fixture acquisition or
`M1_FIXTURE_DIR` replay described above; the `m1` suite runs only that block
after `make tests`, skipping `datagen` and the legacy steps. See
[M1 tests and fixtures](gems/radiation-m1/tests-and-fixtures.md) for the
per-executable replay arguments.

The runner directly invokes every configured default test binary except
`unit_test_WENOZ_reconstruction` (workflow matrices invoke it),
`unit_test_tabulated_eos_compose` (the focused CompOSE workflow does), or
`unit_test_con2prim_debug` (no runner/workflow invocation is visible). The
composite-action YAML configures `tests` and `datagen` compilation, but neither
that action nor the local runner executes data-generator binaries. Tracked YAML
therefore establishes a workflow-configured compile route only. After an
observed successful action or local `make datagen`, those binaries are
`compiled-unrun` until a separate command executes them.

## Coverage Caveats

Coverage is configured through workflow flags, the shared
[.github/actions/code-coverage/action.yml](../.github/actions/code-coverage/action.yml), and the dedicated
[.github/actions/m1-code-coverage/action.yml](../.github/actions/m1-code-coverage/action.yml).
Repo evidence shows these caveats:

- Linux GCC uses `gcovr`; Ubuntu image handling differs for `ubuntu22`.
- Linux clang uses `llvm-profdata` and `llvm-cov`, with a comment that expected
  coverage files are still not generated.
- Linux Intel action body is commented, with a note questioning compatibility.
- macOS GCC and clang coverage commands are commented, with notes about needing
  installed tool versions or `llvm-cov gcov`.
- Some workflow coverage steps are commented out, especially macOS clang and
  most Ubuntu Intel jobs.
- Only the Ubuntu GCC `radiation-m1` job collects and uploads the dedicated
  Radiation M1 coverage report, through the M1 coverage action; the
  `radiation-m1` jobs in the other workflows are plain test runs.
- The focused Ubuntu GCC CompOSE job bypasses coverage-file discovery: it
  uploads only `compose-coverage.xml` under the `compose` flag, disables
  search, and fails the job on an upload error.
- All workflows ignore pull requests containing only their ignored documentation
  patterns. Only Ubuntu-GCC can select its normal jobs for implementation-only
  changes containing a non-ignored path; it does not inspect GRHayLib symlinks
  or build/test the Cactus thorn.

## Ground Truth References

- GitHub Actions path-filter semantics:
  https://docs.github.com/en/actions/reference/workflows-and-actions/workflow-syntax#onpushpull_requestpull_request_targetpathspaths-ignore
