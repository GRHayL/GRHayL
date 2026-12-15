# Generated Boundaries

> Separation between hand-authored source files and generated Doxygen, Makefile, test binary, downloaded data, and NRPy-derived C outputs. · Status: confirmed
> Up: [Architecture](index.md)

## Summary

GRHayL distinguishes hand-authored sources (`GRHayL/`, `docs/raw/`, `implementations/GRHayLib/`, `Unit_Tests/`, `tools/compose/`) from generated build and documentation outputs (`Makefile`, `build/`, `test/`, `lib/`, `docs/html/`, `docs/latex/`), downloaded reference data, and NRPy-derived C code in `Flux_Source/` and `Neutrinos/NRPyLeakage/`. Always validate Doxygen in a unique temporary `OUTPUT_DIRECTORY`, verify staged `Flux_Source` generator output before replacing its checked-in C, and edit `NRPyLeakage` C as described in [Generator Provenance](../gems/neutrinos/generator-provenance.md).

## Detail

### Doxygen Input, Layout, And Temporary Validation

`Doxyfile` sets `INPUT = GRHayL docs/raw`, `RECURSIVE = YES`, `EXCLUDE = GRHayL/include/ghl_unit_tests.h GRHayL/Con2Prim/Tabulated/con2prim_CerdaDuran3D.cc`, `EXCLUDE_PATTERNS = *.py`, `USE_MDFILE_AS_MAINPAGE = docs/raw/mainpage.md`, `OUTPUT_DIRECTORY = docs`, HTML enabled, and LaTeX disabled. Root `DoxygenLayout.xml` (header notes Doxygen 1.8.17) is auto-parsed when present; review it alongside `Doxyfile` whenever docs layout changes.

Because `OUTPUT_DIRECTORY = docs` encloses the tracked source subtree `docs/raw/`, never run repository `Doxyfile` in place for validation. Redirect output to a unique temporary directory while keeping repo-root-relative inputs:

```sh
(
  audit_tmp=$(mktemp -d "${TMPDIR:-/tmp}/grhayl-doxygen.XXXXXX") || exit 1
  trap 'rm -rf -- "$audit_tmp"' EXIT
  trap 'exit 129' HUP
  trap 'exit 130' INT
  trap 'exit 143' TERM
  { cat Doxyfile; printf '\nOUTPUT_DIRECTORY = "%s/output"\n' "$audit_tmp"; } | doxygen -
)
```

Compare Doxygen warnings only across identical Doxygen versions and configurations; record `doxygen --version` in task notes, never in `wiki/`.

Evidence (descriptive behavior): `Doxyfile::OUTPUT_DIRECTORY`; corroboration: `DoxygenLayout.xml`.

### Build, Cleanup, And GRHayLib Symlink Boundaries

| Generator / path | Output paths | Cleanup & safety boundary |
| --- | --- | --- |
| `configure`, then `make` | `configure` writes `Makefile`, `<builddir>/` (default `build/`; `.check`, header symlinks), `test/`, and `test/data_gen/`; `make` adds objects and `<builddir>/lib/libghl*` | `make clean` deletes library objects/libs and normal test binaries/helper objects while keeping `TEXEOBJS` and `data_gen` files; `make realclean` removes `<builddir>/` (default `build/`), `test/`, and `Makefile`; neither removes downloaded root data files. (Ev: `configure::realclean`) |
| `generate_makefile.sh` | `Makefile` only (broken); its recipes target `build/` object directories and `lib/libgrhayl.a` | Emits GRHayLib source and invalid `-I./include`; reproduce only in a disposable checkout and never run `make`. (Ev: `generate_makefile.sh::libgrhayl.a`) |
| `implementations/GRHayLib/src/` | Tracked `make.code.defn` + symlinks to `GRHayL/` modules and `GRHayL/include` | Repository inputs, not generated copies; see [GRHayLib Cactus Build](../implementations/grhaylib-cactus-build.md). (Ev: `implementations/GRHayLib/src/make.code.defn::SUBDIRS`) |

Claim status: contested; contradiction: CONTR-0002. See [CONTR-0002](../contradictions.md#contr-0002).

### Test Binaries, Downloaded Data, And Sample Tables

[Runner And Build Outputs](../tests/runner-and-build-outputs.md#build-targets-output-classes-and-execution-stages) defines the test-binary targets, the downloads and `EXIT` cleanup of `.github/run_tests.sh`, and generation-mode outputs, and [HDF5 Sample Tables](../tests/hdf5-sample-tables.md#table-inventory-and-provenance) defines which EOS tables are generated, downloaded, or checked in.

### NRPy-Derived C Code In `Flux_Source` And `Neutrinos`

- **`Flux_Source`:** [Generated NRPy Boundary](../gems/flux-source/generated-nrpy-boundary.md#staging-command-and-symbolic-structure) defines the NRPy 2 generator, staging command, output set, manifest check, and staged build for the checked-in source-term, characteristic-speed, and HLLE flux C files.
- **`Neutrinos/NRPyLeakage`:** Checked-in C files and headers govern compiled behavior, including hand-applied C corrections not regenerated from ancestral notebooks; see [Generator Provenance](../gems/neutrinos/generator-provenance.md) and [Physics Model And Sources](../gems/neutrinos/physics-model-and-sources.md).

### Neutrino scattering tables

The [inelastic scattering kernel](../gems/radiation-m1/neutrino-interaction-closures.md#inelastic-neutrinoelectron-and-positron-scattering)
reads compiled tables for neutrino scattering on electrons and positrons
(NEPS). The standalone Makefile and the [Cactus configuration script](../../implementations/GRHayLib/configure.sh)
use [Python 3](../../tools/neps/emit_tables.py) to expand the compressed
coefficients into a private header. Only the inelastic kernel depends on
this header in the standalone library. The [Cactus dependencies](../../implementations/GRHayLib/src/make.configuration.deps)
regenerate the scratch header when the emitter or its coefficient inputs change.
No table file is read at runtime.

Evidence (descriptive behavior): `configure::NEPS_TABLE` and `tools/neps/emit_tables.py::write_tables`.

Follow the [regeneration commands](../../tools/neps/README.md) in a separate
output directory. The two generators share a projection operator that blends
nodal values with a 75% contribution from the least-squares fit to a
piecewise linear basis.

For the heavy group, `generate_table.py` integrates the external nuX kernel
via a C++ adapter, averaging heavy neutrino and antineutrino rates before
taking their logarithms. It projects the log rates on the existing
fixed-number degeneracy and log-temperature-ratio axes. The grid in
electron degeneracy includes the heavy-only extension and keeps its
quadratic runtime interpolation.

The heavy correction has weight `min(1, abs(log(Tnu/T)))` on interior
nodes. The equilibrium plane and all six exterior faces keep their
integrated values. The stored log rates are float32. Regeneration changes
the tabulated coefficients without adding a projection to the runtime
lookup.

Evidence (generated evidence): `tools/neps/generate_table.py::project_heavy_log_rates`; corroboration: `generate_neps_projected_table.py::projection_operator`.

For the electron flavors, `generate_neps_projected_table.py` reads
the external `electron_projection_input.npz` supplied through `--input` and refines the electron degeneracy,
fixed-number degeneracy and log-temperature-ratio axes by factors of
four, two and two. It stores energy and momentum log rates as little-endian
16-bit codes in units of 1/4096. The build emits one C string per temperature row.
The [reference replay](../gems/radiation-m1/tests-and-fixtures.md#neutrino-interaction-reference-replays)
uses separately integrated spectra.

Evidence (generated evidence): `tools/neps/README.md::electron_projection_input.npz`; corroboration: `generate_neps_projected_table.py::generate_codes`.

## Sources

- [Neutrino M1 build list](../../GRHayL/Radiation/Neutrinos/make.code.defn)
- [Interpolation and decoding](../../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.c)
- [NEPS generation instructions](../../tools/neps/README.md)
- [Heavy table generator](../../tools/neps/generate_table.py)
- [Electron projection](../../tools/neps/generate_neps_projected_table.py)
- [Doxyfile](../../Doxyfile) - `INPUT`, `EXCLUDE`, `EXCLUDE_PATTERNS`, `USE_MDFILE_AS_MAINPAGE`, `OUTPUT_DIRECTORY`
- [DoxygenLayout.xml](../../DoxygenLayout.xml) - auto-parsed Doxygen layout file
- [configure](../../configure) - generated build tree, `clean`, and `realclean` targets
- [generate_makefile.sh](../../generate_makefile.sh) - broken legacy static `Makefile` generator
- [implementations/GRHayLib/src/make.code.defn](../../implementations/GRHayLib/src/make.code.defn) - Cactus thorn `SUBDIRS` manifest

## See Also

- Depends on: [Build And Configure](build-and-configure.md)
- Implements: [Generated NRPy Boundary](../gems/flux-source/generated-nrpy-boundary.md)
- See also: [Generator Provenance](../gems/neutrinos/generator-provenance.md)
- See also: [Runner And Build Outputs](../tests/runner-and-build-outputs.md)
