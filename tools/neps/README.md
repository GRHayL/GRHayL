# Neutrino–electron and positron scattering tables

The runtime uses a warm-grid heavy-flavor table and two projected electron-flavor
tables. Regeneration uses Python 3, NumPy, SciPy, and a C++17 compiler for the
heavy-flavor kernel adapter. Run the commands from the repository root. Write
outputs to a separate directory so comparisons can precede installation.

```sh
out=$(mktemp -d)
g++ -O3 -std=c++17 -shared -fPIC \
  Unit_Tests/neps_reference/neps_reference_kernel.cpp \
  -o "$out/neps_reference_kernel.so"
OPENBLAS_NUM_THREADS=1 python3 tools/neps/generate_table.py \
  --kernel "$out/neps_reference_kernel.so" \
  --output "$out/ghl_m1_neutrino_inelastic_table.h"
OPENBLAS_NUM_THREADS=1 python3 tools/neps/generate_neps_projected_table.py \
  --output-dir "$out"
```

The heavy-flavor generator uses the vendored nuX kernel, with a 48-point
Gauss–Legendre rule on each integration panel. It averages the heavy neutrino and
antineutrino kernels before taking the logarithm, then stores the two coefficients
at each node as float32 values. Compare the grid axes, constants, and float32
coefficients when auditing this output. Formatting and platform math libraries can
affect reproducibility at the last digit. The committed heavy table appends
planes above the shared `mu_e/T = 30` endpoint. To regenerate these planes,
use `KernelQuadrature` and `float_token` from the same generator. Integrate
the additional coordinates in `ghl_neps_heavy_eta_e_tail` on the original
number and log-temperature grids, store the heavy coefficients at indices
`2` and `5` in `KernelQuadrature.value`, and append their float32 natural
logarithms in electron, number, and temperature order.

The projected generator uses [the archived projection input](electron_projection_input.npz).
The archive contains the three axes and the combined cold/warm float32 log-rate
grid. The rate dimensions are species (`nue`, `anue`), electron degeneracy,
equilibrium neutrino degeneracy, log temperature ratio, and coefficient (energy
relaxation, momentum relaxation). The projection refines the three axes by factors
of 4, 2, and 2 and combines cubic interpolation with projection onto linear basis
functions. It encodes each log rate as a little-endian unsigned 16-bit integer in
units of 1/4096. The escaped C literals put the bytes in read-only storage and
avoid a runtime loader. The projection input is used only for regeneration.

The [independent nuX replay](../../Unit_Tests/neps_reference/README.md) documents
how to test a configured library against separately integrated reference points.
That harness runs manually and is separate from the default `make tests` suite.
