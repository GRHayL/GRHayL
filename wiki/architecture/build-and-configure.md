# Build And Configure

> Supported `./configure` build system, recursive `make.code.defn` parsing, `--disable-hdf5` filtering, floating-point checks, and style settings. · Status: confirmed
> Up: [Architecture](index.md)

## Summary

`configure` is the supported GRHayL build generator: it probes compiler, math, OpenMP, and HDF5 toolchains, parses recursive `GRHayL/**/make.code.defn` manifests through `scripts/parser`, symlinks public headers into `<builddir>/include/ghl`, and emits a top-level `Makefile` with `all`, `grhayl`, `libgrhayl`, `tests`, `datagen`, `clean`, `veryclean`, `realclean`, `install`, and `uninstall` targets. Repository formatting rules live in `.clang-format` and `.editorconfig`.

## Detail

### `configure` Options And Floating-Point Guards

`configure` probes host OS, commands, C compilers, `-lm`, OpenMP (for test and data-generator compilation/linking), and optional HDF5 support, then populates `tests` and `datagen` targets from `Unit_Tests/unit_test_*.c` and `Unit_Tests/data_gen/unit_test_data_*.c` filtered by HDF5 mode:

| Flag | Effect |
| --- | --- |
| `-h`, `--help`, `-u`, `--usage`, `-l`, `--license` | Print flag help, basic/host usage (`ubuntu`, `mac`, `falcon`, `sawtooth`, `lemhi`), or `LICENSE`. (Ev: `configure::--help`) |
| `-r`, `--reconfigure`, `-s`, `--silent` | Reconfigure with the supplied options or reduce command echo. Regenerating `Makefile` causes the next build to recompile the requested objects. (Ev: `configure::--reconfigure`) |
| `--static-default` | Select `libgrhayl` as the default target for `make all`. (Ev: `configure::--static-default`) |
| `--noomp`, `--disable-hdf5` | Disable OpenMP for tests/generators; disable HDF5 and filter tabulated sources/tests. (Ev: `configure::--disable-hdf5`) |
| `--prefix=<dir>`, `--builddir=<dir>` | Set install prefix and build directory (default `build`). (Ev: `configure::--builddir`) |
| `--buildtype=<type>`, `--cflags="<flags>"`, `--clibs="<libs>"` | Select compiler flag preset and append extra safe compile/link flags. (Ev: `configure::--buildtype`) |
| `--hdf5dir=<dir>`, `--hdf5inc=<dir>`, `--hdf5lib=<dir>` | Set custom HDF5 root (`--hdf5dir` takes precedence) or paired include/lib paths. (Ev: `configure::--hdf5dir`) |

The `nocflags` and `plain` build types omit preset compiler flags. Repeated `--cflags` and `--clibs` append in order. Scalar options take their last value. Custom HDF5 paths must identify a single distinct header and library. A static library is considered only if no platform shared library was found.

Evidence (descriptive behavior): `configure::probe_file`; corroboration: `configure::nocflags`.

The `production` build type emits `-Wall -std=c99 -march=native -fno-finite-math-only -O3` so runtime finite-value checks keep IEEE semantics. Every build type rejects explicit unsafe floating-point flags listed by `./configure --help` (fast-math, finite-math-only, and component flags) supplied via `CC`, `--cflags` or `--clibs`, runs a compile probe rejecting fast-math/finite-only predefined macros, and runs an execution probe requiring gradual underflow. For Intel LLVM (`icx`), `configure` appends `-fp-model=precise -no-ftz` after user flags so optimized builds preserve IEEE arithmetic and subnormals; build routes bypassing `configure` (including Cactus and downstream executables linking `main`) must enforce equivalent semantics.

Evidence (descriptive behavior): `configure::--buildtype`; corroboration: `configure::-fno-finite-math-only`.

### Recursive `make.code.defn` Parsing And Installation

`configure` starts at `GRHayL/make.code.defn`, parses `subdirs`, `sources`, `headers`, and `install_headers` via `scripts/parser` and `scripts/match_all.awk`, and writes `Makefile` rules. By default `make` (`make grhayl`) then compiles the listed C files into `<builddir>` and links `<builddir>/lib/libghl.so` (or host shared-library extension).

`generate_makefile.sh` runs `./configure --static-default` and maps a single positional HDF5 prefix to `--hdf5dir`. In either configuration, `make libgrhayl` uses the same object list as `make grhayl`. It builds a fresh archive before replacing `lib/libgrhayl.a` so removed sources cannot leave old members behind. The `tests`, `datagen` and `install` targets still build the shared library.

Evidence (descriptive behavior): `configure::STATICLIB`. See also the [static build instructions](../../README.md#static-library).

- During `configure`, every `GRHayL/include/*.h` is symlinked into `<builddir>/include/ghl`.
- During `make install`, only headers listed in `GRHayL/include/make.code.defn` (`install_headers`) are copied into `<prefix>/include/ghl`, excluding `ghl_unit_tests.h` and internal storage companion `ghl_eos_functions_declaration.h`.
- `make install` also copies the versioned shared library and symlink into `<prefix>/lib` and installs `THIRD_PARTY_NOTICES` (FDINT BSD-3 notice) into `<prefix>/share/doc/grhayl`.

Evidence (descriptive behavior): `GRHayL/include/make.code.defn::install_headers`; corroboration: `parser` and `configure::THIRD_PARTY_NOTICES`.

### HDF5 Detection And `--disable-hdf5` Filtering

Default builds enable HDF5: without custom paths, `configure` tries `pkg-config hdf5` when available, then compiles and links (without executing) a small HDF5 probe. With `--disable-hdf5`, `configure`:

- adds `-DGHL_DISABLE_HDF5` to `CFLAGS`;
- filters implementation sources with its path/name predicate while explicitly retaining `Con2Prim/Tabulated/tabulated_primitive_guess_helpers.c`, `Con2Prim/Tabulated/neural_network_guess/`, and direct tabulated HLLE flux sources; the non-mutating disabled-feature direct tabulated Con2Prim stubs (`Con2Prim/hdf5_disabled_stubs.c`) pass the same predicate because their path carries no `tabulated` token;
- excludes `unit_test_*tabulated*.c`, `unit_test_con2prim_debug.c`, and table-backed NRPyLeakage tests (`constant_density_sphere`, `luminosities`, `optically_thin_gas`) while keeping `physics` and `classifier_fallback`;
- excludes tabulated data generators from `DGEXES`.

Manual or downstream no-HDF5 builds must define `GHL_DISABLE_HDF5` and mirror this exact source-selection predicate (`README.md` documents the retained helpers and exclusion tokens). Direct tabulated HLLE flux routines remain linkable in no-HDF5 mode for link compatibility only, not supported execution; see [HLLE Flux Variant Matrix](../gems/flux-source/hlle-flux-variant-matrix.md). By contrast, [GRHayLib Cactus Build](../implementations/grhaylib-cactus-build.md) hard-codes `requires HDF5`.

Evidence (descriptive behavior): `configure::GHL_DISABLE_HDF5`; corroboration: `README.md::GHL_DISABLE_HDF5`.

### Style Configs And Read-Only Checks

Repository code-formatting and editor settings live in `.clang-format` and `.editorconfig` (plus `.gitattributes` and `.gitignore`). Side-effect-free build-script checks safe in the shared tree:

```bash
./configure --help
./scripts/parser awk GRHayL/make.code.defn subdirs
./scripts/parser awk GRHayL/include/make.code.defn install_headers
for s in configure generate_makefile.sh scripts/parser; do sh -n "$s" || exit; done
bash -n .github/run_tests.sh
```

Evidence (descriptive behavior): `.clang-format`; corroboration: `.editorconfig`.

## Sources

- [configure](../../configure) - options, `--buildtype`, floating-point probes, HDF5 filtering, and `Makefile` generation
- [generate_makefile.sh](../../generate_makefile.sh) - static build and positional HDF5 prefix
- [scripts/parser](../../scripts/parser) - manifest parser wrapper invoking `scripts/match_all.awk`
- [GRHayL/make.code.defn](../../GRHayL/make.code.defn) - top-level library `subdirs` manifest
- [GRHayL/include/make.code.defn](../../GRHayL/include/make.code.defn) - `install_headers` manifest
- [README.md](../../README.md) - build, install, and `--disable-hdf5` documentation
- [THIRD_PARTY_NOTICES](../../THIRD_PARTY_NOTICES) - FDINT BSD-3 notice installed under `<prefix>/share/doc/grhayl`
- [.clang-format](../../.clang-format) - C/C++ formatting configuration
- [.editorconfig](../../.editorconfig) - editor whitespace and indentation settings

## See Also

- Depends on: [Public API Map](public-api-map.md)
- Depends on: [Generated Boundaries](generated-boundaries.md)
- Contrasts with: [GRHayLib Cactus Build](../implementations/grhaylib-cactus-build.md)
- See also: [CI Workflows](ci-workflows.md)
