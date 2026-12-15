# Supplemental interaction comparisons

[The replay script](../run_neutrino_reference_replays.sh) converts the
tabulated expected values to little-endian records in a temporary directory.
It verifies the resulting files against the original SHA-256 digests before
running the same readers used for TestData. The [manifest](SHA256SUMS)
also covers the [NRPyLeakage fixtures](../nrpyleakage_reference.md) and
the independent NEPS panels from the [Radiation data](../../.github/radiation-testdata-ref).
Both runners use this manifest for downloads and local binary fixtures.

- [Scattering](neps_nulib_reference.csv) contains the native and extended
  quadratures from [nulib_check.py](../neps_reference/nulib_check.py).
  Each row stores two unsigned 64-bit integers followed by eight doubles.
  The header has magic `GHLNES01` and 120 cases.
- [Recoil](nc_recoil_nulib_nurates.csv) contains five baseline and perturbed
  pairs of 15 doubles. The header has magic `GHLNCR02` and five cases.
  The calculation uses the NuLib differential numerator and NuRates form
  factors normalized to the static transport integral. The two energy
  quadratures use 256 and 384 nodes to check convergence.

The kernel sources are [NuLib](https://github.com/evanoconnor/NuLib/tree/c433e59aec523fe5e16b52bd82f044021164ae89)
and the [external nuX_NuRates headers](../neps_reference/README.md).
The [shifted capture test](../nrpyleakage_reference.md) already contains
the NuRates ratios for the pinned material states.
