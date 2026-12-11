# Standalone NRPyLeakage references

The TestData repository stores the independent binary files, SHA-256
manifest, case maps, provenance, and license in `Neutrinos/`.
Each binary stores an eight-byte identifier and a little-endian 64-bit
case count. V1 stores one endpoint per case. V2 and V3 store adjacent
baseline and perturbed endpoints. The V3 NuLib and WeakRates panels retain
the first occurrence of each distinct complete pair.

The focused runner uses the full commit SHA in
[neutrino-replay-testdata-ref](../../.github/neutrino-replay-testdata-ref).
The runner downloads the required reference files and the SHA-256 manifest from
`Neutrinos/` at that revision. The readers also accept v1 and v2 reference files
for local historical replays. The separate SLy4 EOS table and legacy reference files
use the existing CI downloads.

[Canonical reference data provenance](https://github.com/GRHayL/TestData/blob/19edfbd2644daff15b81ed6e536933cf8a2cbfca/Neutrinos/PROVENANCE.md) ·
[TestData license](https://github.com/GRHayL/TestData/blob/main/LICENSE)

| File stem | Source and quantity compared |
| --- | --- |
| `heavy_nucleus_angular_reference` | Independent angular integral of the point-target transport cross section at 315 states. |
| `heavy_nucleus_weakrates_reference` | Exact Fermi–Dirac grey means, native WeakRates and its conversion to the GRHayL weak-charge and angular conventions, across 1,200 distinct pairs (1,512 in V2). |
| `alpha_scattering_nulib_reference`, `alpha_scattering_independent` | NuLib point-alpha cross section at 45 distinct pairs (90 in V2) and an independent absolute opacity witness. Each paired endpoint scales the target density. |
| `nc_recoil_independent` | Invariant cross section with Sachs form factors, independent angular integration and energy integration split at the Fermi surface. Five paired states cover both targets, moments and electron-flavor signs, plus the heavy-group average. |
| `nrpyleakage_default_interactions_reference` | Seventeen leakage outputs at two temperatures from the library preceding runtime interaction switches (GRHayL revision `7b37b7e70dfb5aa434bce6e6189603a478f340cf`). |
| `electron_pair_annihilation_reference` | Archived forward number and energy coefficients for 22 blocked pair states from the pair-model comparison. The evaluator must reproduce forward emission and zero electron–positron extinction on these records. |
| `pair_annihilation_energy_reference` | LS220 dilute and cold-shell populations, independent two-body quadrature and signed NuRates sources. Checks material extraction, forward vacancy with supplied moments and occupation bounds, and zero annihilation extinction. The archived microscopic loss illustrates the omitted inverse reaction. |
| `grey_pair_cold_nurates` | Cold irradiation moments and a microscopic energy-loss witness. At fixed dimensionless spectra the paired endpoints check the eighth-power temperature scaling of forward number emission and ninth-power scaling of the archived energy rate. |
| `nucleon_decay_moment_reference` | Paired independent quadrature and convention-matched NuRates number and energy moments for beta decay and inverse decay. |
| `nucleon_decay_leakage_unperturbed`, `nucleon_decay_leakage_perturbed` | Independent high-precision public-API checks of both electron flavors, including the threshold, transparent emission, diffusion, and subnormal rates. |

Set `NEUTRINO_FIXTURE_DIR` to use the `Neutrinos/` directory of a local
TestData checkout. The runner checks every required file against that
directory's `SHA256SUMS`. The directory also contains `PROVENANCE.md`.
The local replay requires the decay moment file and, with HDF5 enabled,
both public leakage files. It compares both endpoints with independent
values and applies the inherited luminosity perturbation check and
relative roundoff allowance to the public outputs. The public pairs vary
density at roundoff scale. The archived moment comparison tests the
response to a larger change in the reaction gap. The current download pin predates these files. The hosted runner
includes the decay replay when the pinned manifest lists the new files.

Build the library and focused executables from a configured GRHayL root

```sh
./configure --noomp --enable-nc-grey-recoil-form-factors
make grhayl test/unit_test_nrpyleakage_archived_kernels \
  test/unit_test_nrpyleakage_classifier_fallback \
  test/unit_test_nrpyleakage_interactions test/unit_test_nrpyleakage_legacy_rates \
  test/unit_test_nrpyleakage_material_rates \
  test/unit_test_nrpyleakage_nc_recoil \
  test/unit_test_nrpyleakage_physics
LD_LIBRARY_PATH="$PWD/build/lib" bash .github/run_nrpyleakage_tests.sh enabled enabled
NEUTRINO_FIXTURE_DIR=../TestData/Neutrinos LD_LIBRARY_PATH="$PWD/build/lib" \
  bash .github/run_nrpyleakage_tests.sh enabled enabled
```

Pass the configured HDF5 and recoil modes in that order (`enabled` or
`disabled`). Without HDF5, the runner exercises the pure pair evaluator,
table-free kernels and disabled-EOS errors. With recoil disabled, the recoil
test checks the unsupported-query error and preservation of caller outputs.

The material-rate executable exercises the public interface in the
standalone suite. It checks the separate number and energy coefficients,
LTE eligibility, the scattering decomposition, subnormal recovery and
unchanged outputs on errors. The disabled-HDF5 build checks the unsupported
EOS return. This test needs no external binary reference file.
