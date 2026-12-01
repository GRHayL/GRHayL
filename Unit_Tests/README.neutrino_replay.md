# Neutrino interaction reference replays

Build only the GRHayL library and the archived interaction test.

```sh
./configure --noomp --enable-nc-grey-recoil-form-factors
make grhayl test/unit_test_m1_archived_interactions
LD_LIBRARY_PATH="$PWD/build/lib" \
  ./test/unit_test_m1_archived_interactions ../TestData/radiation
```

Use the configured library directory if it differs from `build/lib`. The
stimulated charged-current and pair-occupation provider checks run with HDF5.
The remaining checks also run with HDF5 and recoil disabled.

Each file starts with eight ASCII magic bytes and a little-endian 64-bit
unsigned row count. Records use packed little-endian IEEE-754 binary64
fields and unsigned 64-bit integers for species, mode, and flags.

| TestData file | Cases | Reference and comparison |
| --- | ---: | --- |
| `heavy_nucleus_angular_reference.bin` | 315 | The coherent-scattering campaign's `angular_spectral.csv`. Replays density, composition, and incident energy against independent angular integration of the point-nucleus transport cross section. |
| `heavy_nucleus_weakrates_reference.bin` | 1,512 | The coherent-scattering campaign's `code_comparison.csv`. Checks current grey opacities against exact FD integration, verifies the archived conversion of WeakRates to GRHayL conventions, and reports the native WeakRates discrepancy. |
| `alpha_scattering_nulib_reference.bin` | 90 | Both alpha series from the interaction port's `wiki-comparisons/nulib-results.csv`. The comparison asserts matched-convention agreement and reports the difference with native NuLib constants and density normalization. |
| `nucleon_decay_moment_reference.bin` | 900 | The nucleon-decay campaign's `physics_grey.csv`, grouped by state and reaction mode. Each record compares both moments against independently integrated phase space and NuRates with common Fermi–Dirac normalization. Positive and negative reaction gaps select opposite electron flavors. |
| `stimulated_cc_reference.bin` | 6 | Both electron flavors at the three fixed-material electron degeneracies from `unit_test_m1_charged_current_coefficients`. The independent analytic spectral integral and the matched NuRates `j+χ` integral provide opacity ratios relative to zero degeneracy. The test reports exact-FD discrepancies and checks the production assembly after accounting for the inherited FD fits. |
| `electron_pair_annihilation_reference.bin` | 22 | Admitted blocked electron-pair states from the pair campaign's `model_comparison.csv` and `reference_channels_raw.log`. The test checks the default inverse rates against the independent weighted expressions and reports the differences from microscopic NuRates. The stored number-only results document the retired model, including its wrong sign in the hot, dilute state. |
| `electron_pair_occupation_reference.bin` | 2 | Isotropic electron-flavor spectra in 2 MeV matter with identical number and energy densities. Each record holds the per-species number density (cm⁻³), energy density (MeV cm⁻³), dimensionless occupation bound, and independent forward and inverse number rates (cm⁻³ s⁻¹). The M1 replay checks the thin-spectrum inverse loss against the analytic blocking bound and the net rate against independent quadrature. The cold/hot mixture exercises a loose bound. |

CI runs the required replays through `.github/run_neutrino_reference_replays.sh`.
The default replay uses the commit in `.github/neutrino-replay-testdata-ref`.
The runner selects fixture inputs in the following order.

1. `NEUTRINO_FIXTURE_DIR`, a raw fixture directory replayed as given.
2. `NEUTRINO_TESTDATA_REPO`, the absolute path of a local TestData
   repository containing the pinned commit.
3. A sibling `../TestData` or `../testdata` checkout containing the pinned
   commit; `../TestData` is preferred when both contain it. A sibling without
   the pinned commit is ignored.
4. Published per-file downloads from `GRHayL/TestData` at the pinned commit.

With a TestData repository, the required files are extracted from the pinned
commit, so local edits in TestData do not affect the replay. Clean CI
checkouts use the published downloads, so the pinned commit must be
reachable in the `GRHayL/TestData` network, for example on the main branch
or in an open pull request. Until a revision is published there, keep a
local TestData checkout containing it next to the GRHayL checkout.
The M1 transport suite uses its own pin in `.github/radiation-testdata-ref`.

```sh
./configure --noomp --enable-nc-grey-recoil-form-factors
make grhayl test/unit_test_m1_archived_interactions test/unit_test_m1_spectral_opacity \
  test/unit_test_nrpyleakage_physics test/unit_test_nrpyleakage_interactions \
  test/unit_test_nrpyleakage_nc_recoil
LD_LIBRARY_PATH="$PWD/build/lib" NEPS_GHL_LIB="$PWD/build/lib" \
  bash .github/run_neutrino_reference_replays.sh enabled enabled
```

Pass the HDF5 and recoil build modes in that order, each as `enabled` or
`disabled`. Set `NEUTRINO_TESTDATA_REPO` when the local TestData checkout is
not a sibling of the repository root.

The independent pair rates come from quadrature of the massless Pons et al.
monopole kernel. To reproduce the binary with NumPy and SciPy, run
`python3 Unit_Tests/data_gen/electron_pair_occupation_reference.py OUTPUT.bin`.

Generate the transported-opacity fixture from exact binary64 fractions with
`python3 Unit_Tests/data_gen/generate_transported_r2_reference.py OUTPUT.bin`.

The NEPS replays and their binary layout are documented in
[`neps_reference/README.md`](neps_reference/README.md).

With HDF5, the hot, dilute pair case also runs the M1 material provider and
collision source for 2 MeV matter. It uses the moments and microscopic net
rate in the same binary record. This exercises forward blocking and the
hard-spectrum inverse number rate together.
