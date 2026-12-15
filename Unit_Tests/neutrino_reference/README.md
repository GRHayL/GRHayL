# Supplemental interaction comparisons

These three small reference panels come from the local TestData Neutrinos
collection. The two pinned TestData revisions lack these files. Keep their
original SHA-256 digests alongside the three independent NEPS digests for
the files downloaded from the pinned Radiation revision. The combined
replay checks all six before opening the binary records.

The external inputs use [NuLib](https://github.com/evanoconnor/NuLib/tree/c433e59aec523fe5e16b52bd82f044021164ae89)
and [nuX_NuRates](https://github.com/jaykalinani/nuX/tree/80dbfa9a819a21bd217c6c1ab250346947e921d6/nuX_NuRates/src).
Each file begins with an eight-byte magic and a little-endian uint64 count.

| File | Independent calculation |
| --- | --- |
| `neps_nulib_reference.bin` | 120 NuLib scattering records from [nulib_check.py](../neps_reference/nulib_check.py), with native and extended quadrature |
| `capture_shift_nurates.bin` | Two pairs of shifted to unshifted charged-current opacity ratios using NuRates massless phase space |
| `nc_recoil_nulib_nurates.bin` | Five pairs of recoil corrections using the NuLib differential numerator and NuRates form factors normalized to the static transport integral |

The last two panels were produced with the TestData `generate_matched.py`
calculation at 256 and 384 energy nodes. They are test inputs for the
existing leakage comparisons. The production kernels remain in NRPyLeakage.
