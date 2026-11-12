# GRHayL

---

[![Ubuntu-gcc](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-Ubuntu-gcc.yml/badge.svg)](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-Ubuntu-gcc.yml)
[![Ubuntu-intel](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-Ubuntu-intel.yml/badge.svg)](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-Ubuntu-intel.yml)
[![Ubuntu-clang](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-Ubuntu-clang.yml/badge.svg)](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-Ubuntu-clang.yml)
[![MacOS-gcc](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-MacOS-gcc.yml/badge.svg)](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-MacOS-gcc.yml)
[![MacOS-clang](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-MacOS-clang.yml/badge.svg)](https://github.com/GRHayL/GRHayL/actions/workflows/github-actions-MacOS-clang.yml)
[![codecov](https://codecov.io/gh/GRHayL/GRHayL/branch/main/graph/badge.svg)](https://codecov.io/gh/GRHayL/GRHayL)

The General Relativistic Hydrodynamic Library (GRHayL) is an infrastructure-agnostic
magnetohydrodynamics code library designed for modular development of GRMHD code.
The library is divided into independent modules, or "gems", which provide various
features needed for GRMHD simulations.

The core GRHayL "chalice" provides core connective tissue in the form of C structs
and very simple functions that act only on these structs. Adding onto GRHayL_Core are
several gems which provide specific features. These currently include Atmosphere, Con2Prim,
EOS, Flux_Source, Induction, Neutrinos, Radiation, and Reconstruction. Each gem implements
infrastructure-agnostic functions for computing quantities for GRMHD simulations.

More information about the details of the library functions are provided in the
[online wiki](https://github.com/GRHayL/GRHayL/wiki).

## Building and Installing `GRHayL`

`GRHayL` includes a `configure` script which sets up a Makefile. For a full list of options,
use the `-h` option for a list of all compilation flags.

Three opt-in leakage corrections have configure switches:

```shell
$ ./configure --enable-weak-magnetism-cc --enable-weak-magnetism-scattering \
    --enable-charged-lepton-mass
```

They default off. `configure` records their values in generated
`ghl_build_config.h`; `make install` installs that header beside the public
headers so static-inline helpers and the compiled library use one selection.
For direct source builds that do not use `configure`, define the corresponding
`NRPyLeakage_enable_weak_magnetism_ab`,
`NRPyLeakage_enable_weak_magnetism_sc`, and
`NRPyLeakage_enable_charged_lepton_mass` macros consistently for every library
and consumer translation unit. Matching legacy definitions passed through
`--cflags='-D…=0|1'` are accepted and recorded; conflicting configure options
and `--cflags` definitions are rejected. See [Neutrinos build guidance](wiki/gems/neutrinos/implementation-flow.md#feature-configuration).

### Dependencies

`GRHayL` contains an optional `HDF5` dependency, and the default configuration builds with `HDF5`
active. To compile without `HDF5` use the `--disable-hdf5` flag. To compile `HDF5` on your local machine
use the command

```shell
$ sudo apt-get install libhdf5-serial-dev
```

`GRHayL` is also actively tested on MacOS using the [Homebrew](https://brew.sh/)
package manager. To install `HDF5` on MacOS we recommend using

```shell
$ brew install hdf5
```

We have not tested `GRHayL` with [macports](https://www.macports.org/), although
we do not expect users to have issues when using it.

The `HDF5` dependency arises from the tabulated Equation of State (EOS) gem, as
it currently only supports EOS tables in that format. We are also working on
supporting additional table formats. The offline
[CompOSE regularizer](tools/compose/README.md) converts one fixed
CompOSE-generated HDF5 schema for SRO(SLy4) SNA table 141 into the existing
StellarCollapse HDF5 schema. Both conversion and runtime loading still require
`HDF5`; no native or no-`HDF5` CompOSE backend is provided.

The converter's production output is named
`sro-sly4-sna-141-regularized-v1`. It deliberately changes thermodynamic,
derivative, chemical, and composition fields to satisfy the legacy runtime's
causality, positivity, closure, and temperature-inversion gates. Treat it as a
regularized surrogate EOS, not as the unmodified official table 141.

`HDF5` support is enabled by default. Default configured builds require an
available `HDF5` installation and add the necessary `HDF5` include and link
flags through `configure`. Manual builds or downstream projects that bypass
`configure` must also provide the required `HDF5` include and link flags when
building with `HDF5`-backed tabulated EOS support.

Configured no-`HDF5` builds define `GHL_DISABLE_HDF5` only when
`--disable-hdf5` is passed to `configure`; they apply a filter to the normal
recursive `make.code.defn` source list. Manual no-`HDF5` builds must define
`GHL_DISABLE_HDF5` and reproduce that manifest-derived filter. The authoritative
predicate is the `usehdf5=0` block in `configure`: it retains
`Con2Prim/Tabulated/tabulated_primitive_guess_helpers.c` and manifest-listed
sources under `Con2Prim/Tabulated/neural_network_guess/` and the six direct
tabulated HLLE flux implementations. The disabled direct-solver stubs also
remain because their source path does not match the exclusion tokens. Otherwise it excludes
paths matching `/Tabulated/`, `/tabulated/`, `_tabulated`, `tabulated_`,
`tabulated_eos`, `tabulated_flux`, or `ghl_nrpyeos_tabulated`.

Consequently, shared `Con2Prim/guess_primitives.c`, the mixed
`Con2Prim/con2prim_multi_method.c`, tabulated primitive-guess helpers, and NN
sources `c2p_nn_free.c`, `c2p_nn_guess_x.c`, `c2p_nn_guess_primitives.c`,
`c2p_nn_load_from_eos_hdf5.c`, and `c2p_nn_validate_model.c` remain compiled.
NN HDF5 loaders become stubs that report the disabled feature. Supported tabulated EOS
initialization and recovery still reject no-`HDF5` use; retained low-level
symbols do not promise standalone tabulated recovery. The five public direct
tabulated solver entry points remain link-visible as non-mutating
disabled-feature stubs; the six direct tabulated HLLE flux variants remain their real
implementations. Pure inference from an
independently valid in-memory model does not itself require HDF5.
The tabulated HLLE symbols are retained for link compatibility, not supported
no-HDF5 execution: they require an initialized compatible tabulated EOS
dispatch and must not be called in a no-HDF5 build.

### System-wide Installation (default)

As an example, suppose you wish to install `GRHayL` on your system using
`gcc`. To do so, run the following commands:

```shell
$ CC=gcc ./configure
$ make
$ make install
```

### Local Installation

As an example, a local installation that uses the next-generation intel
compilers is achieved as follows:

```shell
$ CC=icx ./configure --prefix=<local_path>
$ make
$ make install
```

## CI Testing

`GRHayL` uses Github Actions to perform continuous integration (CI) testing for validating the code.
The Unit_Tests directory contains the unit tests which are used for the CI. The subdirectory
"data_gen" contains the functions for generating the test data. The actual test data is kept in
the [Test_Data](https://github.com/GRHayL/Test_Data) repository. Tests with "ET_Legacy" in the name
only generate input data, as the output is generated from the `GRHayLTestPatch` branch of `IllinoisGRMHD`
in the `Einstein Toolkit` for validation with the old code. All the tests function by generating
output data and perturbed output data. The perturbed data is generated by perturbing the input data by

perturbed input = input X (1 + 1e-14).

This output serves as error bars for the functions, and the tests validate that the computed output falls
within this range.

The ordinary `.github/run_tests.sh m1` runner downloads the pinned
`radiation/*.bin.gz` members from `GRHayL/TestData` at the full commit in
`.github/radiation-testdata-ref` and runs the full stored replay by default.
Supplying `M1_FIXTURE_DIR` with a raw or gzip package bypasses downloads and
requests replay of the supplied package instead; individual executable
invocations without fixture arguments remain local-only. See the M1 tests and
fixtures guide in the repository wiki for the exact route and evidence limits.

The Radiation CI action forwards its optional `fixture-dir` input as
`M1_FIXTURE_DIR` and invokes the runner's `m1` mode, so it retries the pinned
download by default and performs no TestData checkout of its own. A nonempty
`fixture-dir` replays the supplied package without downloads. The pinned
revision must be a full published `GRHayL/TestData` commit; a missing or
malformed pin fails explicitly rather than skipping replay.

## Implementations

Most codes will simply link to the compiled library. However, some infrastructures (such as
the `Einstein Toolkit`) interface with the library more easily by directly compiling the code.
The implementations directory contains specific implementations of `GRHayL` in infrastructures
that prefer this method of interfacing with `GRHayL`.
