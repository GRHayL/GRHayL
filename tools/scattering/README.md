# GRHayL scattering tables

Standalone GRHayL and the GRHayLib thorn compile six NRPyLeakage grids
and three neutrino–electron and positron scattering (NEPS) arrays into
read-only data. The library needs no external scattering files at runtime.
EOS tables and independent TestData fixtures are separate.

## Prepare the data once

Run commands from the repository root. Choose one of the following options.
Use a clean build directory when switching inputs.

**Prepared source archive.** The build checks `scripts/scattering/headers/*.h`
against [headers.sha256](../../scripts/scattering/headers.sha256) with `sha256sum` or `shasum`,
then copies the headers into the build directory. This path needs no Python.

**Git checkout with a local bundle.** Use Python 3.8 or newer with the
standard `lzma` module. The [preparation script](../../scripts/scattering/prepare_tables.py) checks
all nine arrays against the source manifests and verifies all seven
headers before replacing any existing header.

```sh
python3 scripts/scattering/prepare_tables.py --bundle grhayl-scattering-v1.tar
```

**Existing NRPyLeakage grids.** Put the six `.f32.xz` files under
`scripts/scattering/nrpyleakage/` or export `GHL_NRPYLEAKAGE_TABLES`
as the absolute path to their directory. Keep that setting throughout the
build. It overrides prepared NRPyLeakage headers. The [NEPS inputs](../../GRHayL/Radiation/Neutrinos/neps/)
ship with the checkout. The build expands compressed grids with Python 3.8
or newer and `lzma`.

**Git checkout without grids or a bundle.** Use Python 3.12 with the
[NumPy and SciPy versions used in CI](requirements.txt) already installed.
The quadrature runs offline and can take several minutes.

```sh
python3 tools/scattering/generate_scattering_tables.py
```

After standalone configuration, `make prepare-tables` runs the same generator
for the configured recoil setting. Run this target separately before `make`.
For GRHayLib, prepare all six grids before configuring Cactus.

Use `--output DIRECTORY` to prepare a separate copy. For standalone builds
configured with `--disable-nc-grey-recoil-form-factors`, `--coherent-only`
suffices. Disabling HDF5 alone leaves recoil enabled.

## NRPyLeakage grids

The [NRPyLeakage manifest](../../GRHayL/Neutrinos/NRPyLeakage/scattering.json) lists the dimensions
in C order, C names, interpolation constants and SHA-256 digests of the
uncompressed little-endian binary32 arrays. Each `.f32.xz` file contains
one XZ stream. Git ignores these generated files.

[generate_scattering_tables.py](generate_scattering_tables.py) computes
the coherent ratios and integrates the recoil factors. To reproduce the
original tables, it rounds both the logarithm and the positive recoil factor
to nine significant digits before conversion to binary32. See the
[quadrature and grid conventions](../../wiki/gems/neutrinos/generator-provenance.md#optional-scattering-tables).

[prepare_tables.py](../../scripts/scattering/prepare_tables.py) checks each stream, its dimensions
and its digest before writing hexadecimal C float literals. If a check
fails, the previous headers remain intact.

## Offline distribution

With all six grids and the tracked NEPS inputs available, create a new
bundle and prepare the local headers in one step.

```sh
python3 scripts/scattering/prepare_tables.py --pack grhayl-scattering-v1.tar
```

For a prepared source archive, include `scripts/scattering/headers/*.h` alongside
the tracked files. Git ignores the generated headers. Keep the source tree
and its checksum file together. Neither archive contains test fixtures
downloaded by the runners.

The standalone build generates private headers under the configured build
directory. Cactus generates them under `SCRATCH_BUILD/build/GRHayLib/include`.
The headers are excluded from the public installation.

## NEPS coefficients

The [NEPS manifest](../../GRHayL/Radiation/Neutrinos/neps/manifest.json) contains the grid axes, physical
constants, array dimensions in C order and SHA-256 digests. The generator
and header writer use the same grid. To expand only the NEPS header, run

```sh
python3 scripts/scattering/prepare_tables.py --table neps --output build/include/ghl
```

`maps.f64.xz` stores the binary64 moment inversions, cold continuation
and exponential lookup used by `_write_maps`. The maps and the original
electron projection input are fixed inputs. Retrieve the maps from a
clone containing the original table revision with

```sh
git show 9727f8a2fb17cd9423c8a6de896dc49030750405:tools/neps/v1/maps.f64.xz > maps.f64.xz
```

For regeneration, use the [pinned Python dependencies](requirements.txt)
and write to a separate directory. See the [quadrature, projection and rate
encoding](../../wiki/architecture/generated-boundaries.md#neutrino-scattering-tables)
for both flavor groups. Compare the decoded little-endian arrays against
the manifest digests. Math libraries can affect the last digit.

### Heavy flavors

Use a C++17 compiler and an external copy of `nuX_NuRates/src` as described in the
[reference instructions](../../Unit_Tests/neps_reference/README.md#optional-fixture-regeneration).
The adapter builder checks the four source header digests. The table generator
prints the resolved path and SHA-256 of the actual shared library passed to
`--kernel`. Its digest depends on the compiler and build options. Save the
digest with the run log when comparing builds.

```sh
out=$(mktemp -d)
export NUX_NURATES_SRC=/path/to/nuX_NuRates/src
CXX=g++ python3 Unit_Tests/neps_reference/build_kernel.py "$out/neps_reference_kernel.so"
OPENBLAS_NUM_THREADS=1 python3 tools/scattering/generate_scattering_tables.py \
  --kernel "$out/neps_reference_kernel.so" \
  --output "$out"
```

Compare `$out/heavy.f32.xz` with `GRHayL/Radiation/Neutrinos/neps/heavy.f32.xz`.

### Electron flavors

Retrieve and verify the archived `electron_projection_input.npz` before
running the projection.

```sh
out=$(mktemp -d)
input="$out/electron_projection_input.npz"
git show 9727f8a2fb17cd9423c8a6de896dc49030750405:tools/neps/electron_projection_input.npz > "$input"
printf '%s  %s\n' bb614c5661deb7e099bbbb808c3826654e5aa8f9aceee1bac3bd93d966a728e0 "$input" | sha256sum -c - &&
OPENBLAS_NUM_THREADS=1 python3 tools/scattering/generate_scattering_tables.py \
  --input "$input" --output "$out"
```

Compare `$out/electron.u16.xz` with `GRHayL/Radiation/Neutrinos/neps/electron.u16.xz`.

The [independent nuX replay](../../Unit_Tests/neps_reference/README.md) documents
how to test a configured library against separately integrated reference points.
That harness runs manually and is separate from the default `make tests` suite.
