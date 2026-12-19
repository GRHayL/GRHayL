# Neutrino–electron and positron scattering tables

The standalone Makefile and the GRHayLib configuration script run
[emit_tables.py](emit_tables.py) with Python 3 and its standard `lzma` module.
The script reads the [versioned grid](v1/grid.json) and the little-endian XZ
files next to it. It writes a private header in the build directory.
To expand the data manually, run
`python3 tools/neps/emit_tables.py build/include/ghl/ghl_m1_neutrino_inelastic_table.h`.
The compiled kernel uses read-only arrays and performs no file I/O.

The grid and `maps.f64.xz` are fixed inputs. The latter stores the equilibrium
and transported moment inversions, the cold continuation and the exponential
lookup in binary64, in the order given by `write_maps`. Keep them together
when comparing regenerated rates.

## Recompute the rates from the reference kernels

The runtime uses a warm-grid heavy-flavor table and two projected electron-flavor
tables. Regeneration uses Python 3, NumPy, SciPy, and a C++17 compiler for the
heavy-flavor kernel adapter. Run the commands from the repository root. Write
outputs to a separate directory so comparisons can precede installation.

### Heavy flavors

Supply an external copy of `nuX_NuRates/src` as described in the
[reference instructions](../../Unit_Tests/neps_reference/README.md#optional-fixture-regeneration).
The adapter builder checks the four source header digests. The table generator
prints the resolved path and SHA-256 of the actual shared library passed to
`--kernel`. Its digest depends on the compiler and build options. Save the
digest with the run log when comparing builds.

```sh
out=$(mktemp -d)
export NUX_NURATES_SRC=/path/to/nuX_NuRates/src
CXX=g++ python3 Unit_Tests/neps_reference/build_kernel.py "$out/neps_reference_kernel.so"
OPENBLAS_NUM_THREADS=1 python3 tools/neps/generate_table.py \
  --kernel "$out/neps_reference_kernel.so" \
  --output "$out/heavy.f32.xz"
```

The heavy-flavor generator uses the external nuX kernel, with a 48-point
Gauss–Legendre rule on each integration panel. It averages the heavy neutrino and
antineutrino kernels before taking the logarithm and rounding the two log rates
to float32. To reduce interpolation error between nodes, it applies the
[projection operator](generate_neps_projected_table.py) along equilibrium
degeneracy and log temperature ratio with one subdivision per cell. These are
the two axes where the heavy lookup uses linear interpolation. The projection
uses the existing 75% blend with the linear least-squares fit. Both matrix
products use float64, and the result is rounded to float32.

For each interior node, the generator blends from the original log rates
toward the projected values with weight `min(1, abs(log(Tnu/T)))`. This
preserves the integrated equilibrium plane. The six outer faces keep their
original values. The final table stores float32 log rates on the same grid.
The projection runs only during generation.

Compare the grid axes, constants, and float32
coefficients when auditing this output. Formatting and platform math libraries can
affect reproducibility at the last digit. A normal invocation generates the
entire heavy table, including the heavy-only planes above the shared
`mu_e/T = 30` endpoint listed in `ghl_neps_heavy_eta_e_tail`. The plane at
30 stays the single shared last plane of the common grid. The generator
integrates and projects the tail on the same number and log-temperature
grids and stores the resulting log rates after the
common-grid block in electron, number, and temperature order.

### Electron flavors

The projected generator requires an external `electron_projection_input.npz`
archive. Its SHA-256 is `bb614c5661deb7e099bbbb808c3826654e5aa8f9aceee1bac3bd93d966a728e0`.
Set `input` to the location of the archive before running the projection.

```sh
out=$(mktemp -d)
input=/path/to/electron_projection_input.npz
printf '%s  %s\n' bb614c5661deb7e099bbbb808c3826654e5aa8f9aceee1bac3bd93d966a728e0 "$input" | sha256sum -c - &&
OPENBLAS_NUM_THREADS=1 python3 tools/neps/generate_neps_projected_table.py \
  --input "$input" --output-dir "$out"
```

Compare `$out/electron.u16.xz` with `tools/neps/v1/electron.u16.xz`.

The archive contains the three axes and the combined cold/warm float32 log-rate
grid. The rate dimensions are species (`nue`, `anue`), electron degeneracy,
equilibrium neutrino degeneracy, log temperature ratio, and coefficient (energy
relaxation, momentum relaxation). The projection refines the three axes by factors
of 4, 2, and 2 and combines cubic interpolation with projection onto linear basis
functions. It encodes each log rate as a little-endian unsigned 16-bit integer in
units of 1/4096. During expansion each temperature row becomes a single C string literal. Even
if all 580 bytes need four-character escapes, the source line fits the
C99 minimum of 4095 characters. The compiler stores the decoded bytes in
read-only memory. The projection input is used only for regeneration.

The [independent nuX replay](../../Unit_Tests/neps_reference/README.md) documents
how to test a configured library against separately integrated reference points.
That harness runs manually and is separate from the default `make tests` suite.
