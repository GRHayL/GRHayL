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
EOS, Flux_Source, Induction, Neutrinos, and Reconstruction. Each gem implements
infrastructure-agnostic functions for computing quantities for GRMHD simulations.

More information about the details of the library functions are provided in the
[online wiki](https://github.com/GRHayL/GRHayL/wiki).

## Building and Installing `GRHayL`

`GRHayL` includes a `configure` script which sets up a Makefile. For a full list of options,
use the `-h` option for a list of all compilation flags.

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

### Static library

From the repository root, run

```shell
$ ./generate_makefile.sh
$ make
```

This builds `lib/libgrhayl.a` with the same sources, headers and compiler
checks as `./configure`. You can still pass an HDF5 installation prefix as
the sole argument, for example `./generate_makefile.sh /usr/local/opt/hdf5`.
Alternatively, pass configure options such as `--disable-hdf5`. Set `CC` when
running the script to select the compiler. To change an existing configuration,
repeat the desired options with `-r`, for example
`./generate_makefile.sh -r --hdf5dir=/usr/local/opt/hdf5`.

If you already ran `./configure`, use `make libgrhayl` to build the archive
directly. The script calls `./configure --static-default`, which changes what
`make` and `make all` build. The `grhayl`, `tests`, `datagen` and `install`
targets still use the shared library. Both `make clean` and `make veryclean`
remove the archive and compiled outputs while keeping the configuration.

When linking an application, put `lib/libgrhayl.a` after its object files,
followed by the HDF5 libraries (for example `$(pkg-config --libs hdf5)`) and
`-lm`. For a build without HDF5, compile the application with
`-DGHL_DISABLE_HDF5` and omit the HDF5 libraries.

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

Both `--buildtype=nocflags` and `--buildtype=plain` omit preset compiler flags.
Repeated `--cflags` and `--clibs` append in command-line order. Use either
`--cflags=-DONE` or `--cflags -DONE`. Floating-point checks apply to the full set.
When HDF5 discovery finds several installations, select one with `--hdf5dir`
or set both `--hdf5inc` and `--hdf5lib` to unambiguous directories.

Repeating an identical configuration preserves the Makefile timestamp. Rebuild
from clean objects if a compiler or dependency was replaced in place.

## Recovery and reconstructed faces

Hybrid face reconstruction can give a pressure below the cold curve even
when every cell center is cold. The built-in enthalpy and sound-speed routine
bounds positive density, chooses the corresponding polytropic piece and
raises nonnegative pressure to the cold value if needed. A projection also
updates specific energy and the Hybrid entropy proxy. Pass the same mutable
states to wave speeds and HLLE. Negative pressure, nonpositive density and
acausal sound speeds still fail. Simple uses its ideal-fluid bounds.

Simple Palenzuela and Noble reject recovered densities outside either runtime
bound. Tabulated Palenzuela with prescribed temperature requires an in-range
temperature. Its entropy solve rejects a density outside the runtime interval
when an admissible density is kinematically possible. Other bounded tabulated
solutions can set `thermodynamic_limited`. Recompute conservatives after
projection or speed limiting, or try a backup if the original conservatives
must be preserved. A successful projected state can change mass and energy.

## Tabulated entropy transport

For source-free advection of specific entropy `s`, evolve
`sqrt(gamma) rho W s`. After EOS initialization set
`eos.use_mass_weighted_entropy = true` and use
`ghl_compute_conservs_for_eos` and `ghl_compute_conservs_and_Tmunu_for_eos`.
Both take the EOS pointer first. The generated tabulated entropy fluxes
weight both the advective and jump terms by density. Entropy recovery
divides the undensitized variable by `D = rho W`. Reconstruct specific
entropy at faces.

The default and the original converters retain `sqrt(gamma) W s` for
compatibility. Hybrid and Simple always retain their entropy proxy.
Rebuild callers and use the same convention for initial data, evolution,
boundaries and every checkpoint level. Set `GRHayLib::use_mass_weighted_entropy`
only with migrated thorns. Reject legacy restarts or convert each old
entropy field using the contemporaneous primitive density before restarting.
Do not switch conventions during evolution.

## CI Testing

GitHub Actions runs the programs in `Unit_Tests/`. The local script
`.github/run_tests.sh` includes WENO-Z and the CompOSE Python and C checks.
Install the Python dependencies from `tools/compose/requirements.txt`.
It requires `pyghl==0.4.0` for neural-network replay. Keep the original SLy4
table free of neural-network data for the error and leakage tests. The scripts
append the network to a temporary copy.

The local script and workflows select [TestData](https://github.com/GRHayL/TestData)
revisions in `.github/*-testdata-ref` and check each downloaded or reused
TestData file against `.github/testdata.sha256`. When changing a reference,
verify the equations, field ordering, units and binary layout before updating
the revision and file list. The StellarCollapse archives come from a separate
source. The reduced SFHo sample in `Unit_Tests/sample_table/` has an anomalous
integer energy shift and superluminal nodes. Use it only as a numerical example.

Generators in `Unit_Tests/data_gen/` commonly perturb inputs with
`input * (1 + randf(-1,1) * epsilon)`. The scale and allowed sign depend on
the field. ET_Legacy conservs and reconstruction use `1e-14`, while ET_Legacy
primitives and tabulated flux inputs use `1e-12`. Some limits use one-sided
perturbations. Perturbed outputs estimate sensitivity to the input change.

The two SLy4 luminosity references in `Unit_Tests/Neutrinos/` use the
finite dilute limits of the Fermi moment ratios. In a disposable build
directory, run `./test/unit_test_nrpyleakage_luminosities SLy4_3335_rho391_temp163_ye66.h5 0`
to generate the pair. The binaries contain the original metric, fluid and
optical depth inputs and revised luminosities. The replay uses key `1`.
Move stale root-level copies aside before replay. Both the local driver
and CI check the saved files against the same checksum list.

For ET_Legacy, preserve the original and perturbed inputs. Run each through
the `GRHayLTestPatch` branch of `IllinoisGRMHD` in the Einstein Toolkit at a
recorded revision. Standalone replay reads the original inputs and both
external outputs.

Ubuntu GCC and Clang collect C coverage. The CompOSE Python branch check
runs separately on Ubuntu GCC. Intel and macOS run tests only. The final
notification depends on tests and uploads from the applicable Ubuntu GCC
and Clang jobs for the same event. Intel and macOS report independently. GitHub Actions records Codecov client success, while service-side
receipt requires separate confirmation.

## Implementations

Most codes will simply link to the compiled library. However, some infrastructures (such as
the `Einstein Toolkit`) interface with the library more easily by directly compiling the code.
The implementations directory contains specific implementations of `GRHayL` in infrastructures
that prefer this method of interfacing with `GRHayL`.
