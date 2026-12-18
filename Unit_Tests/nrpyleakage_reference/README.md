# Standalone NRPyLeakage references

The focused tests read binary reference data from TestData's `Neutrinos/`
directory. The required files depend on the HDF5 and recoil settings.

The versioned reference files start with an eight-byte identifier and a
little-endian 64-bit case count. V1 normally stores one endpoint per case.
The original LS220 capture file, `material_capture_reference.bin` (`GHLCCT01`),
stores two endpoints per case. V2 and V3 store adjacent baseline and
perturbed endpoints. The V3 NuLib and WeakRates
panels retain the first occurrence of each distinct complete pair.

The focused runner uses the full commit SHA in
[neutrino-replay-testdata-ref](../../.github/neutrino-replay-testdata-ref).
The runner verifies downloads against the manifest from that revision.
For local data it checks the required files and verifies their checksums
when the directory contains `SHA256SUMS`.
The readers also accept V1 and V2 files for direct historical replays.
CI downloads the SLy4 EOS table separately.
The [SLy4 replay script](../../.github/download_nrpyleakage_data.sh) checks
the unperturbed and perturbed luminosity files by Git blob ID so both
use the same dilute scattering limit.

[Canonical reference data provenance](https://github.com/GRHayL/TestData/blob/176ef77dc907722e484db3dc58469443ca6ff146/Neutrinos/PROVENANCE.md) ·
[TestData license](https://github.com/GRHayL/TestData/blob/main/LICENSE)

| File stem | Source and quantity compared |
| --- | --- |
| `heavy_nucleus_angular_reference` | Independent angular integral of the point-target transport cross section at 315 states. |
| `heavy_nucleus_weakrates_reference` | Exact Fermi–Dirac grey means, native WeakRates and its conversion to the GRHayL weak-charge and angular conventions, across 1,200 distinct pairs (1,512 in V2). |
| `alpha_scattering_nulib_reference`, `alpha_scattering_independent` | NuLib point-alpha cross section at 45 distinct pairs (90 in V2) and an independent absolute opacity witness. Each paired endpoint scales the target density. |
| `nc_recoil_independent` | Invariant cross section with Sachs form factors, independent angular integration and energy integration split at the Fermi surface. Five paired states cover both targets, moments and electron-flavor signs, plus the heavy-group average. |
| `nc_recoil_cold_reference` | Independent recoil factors at cold knots, across the warm-table boundary, and for asymmetric electron-flavor degeneracies. |
| `nrpyleakage_default_interactions_reference` | Seventeen leakage outputs at two temperatures from the library preceding runtime interaction switches (GRHayL revision `7b37b7e70dfb5aa434bce6e6189603a478f340cf`). |
| `electron_pair_annihilation_reference` | Archived forward number and energy coefficients for 22 blocked pair states from the pair-model comparison. The evaluator must reproduce forward emission and zero electron–positron extinction on these records. |
| `pair_annihilation_energy_reference` | LS220 dilute and cold-shell populations, independent two-body quadrature and signed NuRates sources. Checks material extraction, forward vacancy with supplied moments and occupation bounds, and zero annihilation extinction. The archived microscopic loss illustrates the omitted inverse reaction. |
| `grey_pair_cold_nurates` | Cold irradiation moments and a microscopic energy-loss witness. At fixed dimensionless spectra the paired endpoints check the eighth-power temperature scaling of forward number emission and ninth-power scaling of the archived energy rate. |
| `nucleon_decay_moment_reference` | Paired independent quadrature and convention-matched NuRates number and energy moments for beta decay and inverse decay. |
| `nucleon_decay_leakage_unperturbed`, `nucleon_decay_leakage_perturbed` | Independent high-precision public-API checks of both electron flavors, including the threshold, transparent emission, diffusion, and subnormal rates. |

Set `NEUTRINO_FIXTURE_DIR` to use the `Neutrinos/` directory of a local
TestData checkout.
Both hosted and local replays require the decay moment file and, with HDF5 enabled,
both public leakage files. The runner compares both endpoints with independent
values and applies the inherited luminosity perturbation check and
relative roundoff allowance to the public outputs. The public pairs vary
density at roundoff scale. The archived moment comparison tests the
response to a larger change in the reaction gap.

From the GRHayL root, configure and build the library and focused tests.

```sh
./configure --noomp --enable-nc-grey-recoil-form-factors
make grhayl test/unit_test_code_error \
  test/unit_test_nrpyleakage_archived_kernels \
  test/unit_test_nrpyleakage_classifier_fallback \
  test/unit_test_nrpyleakage_interactions test/unit_test_nrpyleakage_legacy_rates \
  test/unit_test_nrpyleakage_material_rates \
  test/unit_test_nrpyleakage_nc_recoil \
  test/unit_test_nrpyleakage_physics
```

Run the tests with the configured HDF5 and recoil modes, in that order.
For a build with `--disable-hdf5`, change the first argument to `disabled`.
For `--disable-nc-grey-recoil-form-factors`, change the second to `disabled`.

```sh
LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
  bash .github/run_nrpyleakage_tests.sh enabled enabled
```

To use a local checkout of the pinned TestData revision, run this command
instead.

```sh
NEUTRINO_FIXTURE_DIR=../TestData/Neutrinos \
  LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
  bash .github/run_nrpyleakage_tests.sh enabled enabled
```

Without HDF5, the runner exercises the pure pair evaluator, table-free kernels
and disabled-EOS errors. With recoil enabled, the runner verifies both recoil
files and compares the extended material grids with direct quadrature of the
invariant cross section. With recoil disabled, the recoil test checks the
unsupported-query error and preservation of caller outputs.

The material-rate executable exercises the public interface in the
standalone suite. It checks the separate number and energy coefficients,
LTE eligibility, the scattering decomposition, dilute absorption across
underflow of the shifted and unshifted fugacities, subnormal recovery and
unchanged outputs on errors. The disabled-HDF5 build checks the unsupported
EOS return. This test needs no external binary reference file.

## Supplemental comparisons

With HDF5 enabled, pass the complete `Neutrinos/` directory from the pinned
TestData revision to the archived kernel test. The focused runner downloads
only a subset of that directory.

```sh
LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
  ./test/unit_test_nrpyleakage_archived_kernels ../TestData/Neutrinos --comparisons
```

For the two LS220 temperature pairs, `material_capture_reference.bin` supplies
the states and absolute opacities. The test also compares 16 independent
NuRates shifted-to-unshifted opacity ratios stored in `shifted_capture`,
keyed by electron fraction, temperature and density grid indices. These
values come from the four records of the original `capture_shift_nurates.bin`
(SHA-256 `a29be6a1e2c22aec263d0865e1b0084b41043d59cb594e8c4bb069aab4d0e129`).
The eight input fields in each record match the pinned state exactly.
NuRates uses massless phase space from `AbsOpacitySingleLep` and evaluates
the charged-lepton vacancy at the representative energy. Fixed target
factors cancel in the ratio. Both comparisons use a 1% relative tolerance.

## Additional channel tests

Use TestData revision `807c8a58783cb9bbc4ad1cdc3df57aa8d330de60` for the
five files listed below and `stimulated_cc_reference.bin`. The focused CI
download omits these files. Build with HDF5 and NC recoil enabled.

```sh
data=../TestData/Neutrinos
export LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
./test/unit_test_nrpyleakage_archived_kernels "$data" --channels
./test/unit_test_nrpyleakage_nc_recoil "$data/nc_recoil_independent.bin" \
  "$data/nc_recoil_cold_reference.bin" "$data/nc_recoil_warm_independent.bin"
```

The capture test checks both slope ratios against exact FD and NuRates
values before applying the FD fit correction. The prepared material tests
use the chemical potentials and free fractions stored in the reference files.
They need no EOS table. Rest-frame damping and half-equilibrium sources
are derived from the material rates.

| File stem | Header | Records |
| --- | --- | --- |
| `coherent_fd_midpoints_reference` | GHLCFM01 | 2,048 interpolation midpoints with degeneracy, F4/F2 and F5/F3 |
| `nc_recoil_warm_independent` | GHLNCW02 | 1,429 temperature pairs in the same layout as `nc_recoil_independent.bin` |
| `material_ls220_comparison` | GHLMLS01 | 168 states with density, T, Ye, muhat, mu_e, X_n and X_p |
| `thermal_channels_comparison` | GHLTHC01 | 144 states with density, T, Ye and mu_e/T |
| `two_energy_comparison` | GHLTEC01 | 15 states with T and mu_e/T at density 10¹² g/cm³ and Ye = 0.1 |

Densities are in g/cm³ and temperatures and chemical potentials in MeV.
Each comparison stores binary64 inputs followed by pairs of grey outputs
and reference values. The regression tolerance for grey outputs is 1e-10
relative. The reader reports differences from external models separately.
In the two-energy panel the first six pairs give number and two energy
gains at amplitudes 0 and 0.5. The last four give BRT06 inverse number and
energy extinction at amplitudes 0.5 and 1.
