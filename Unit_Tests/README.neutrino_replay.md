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

Each raw `.bin` starts with eight ASCII magic bytes and a little-endian
unsigned 64-bit pair count. A baseline record and its perturbed record are
adjacent, in that order. The readers run both through the same physics checks
and reject an identical value of the input selected for perturbation. The
paired magic ends in `2`. Readers also accept the older single-endpoint magic
ending in `1`. Records contain packed little-endian binary64 values and
unsigned 64-bit species, mode and flag fields. The NEPS header also identifies
the species. The case counts below are counts of pairs.

| TestData file | Cases | Reference and comparison |
| --- | ---: | --- |
| `heavy_nucleus_angular_reference.bin` | 315 | The coherent-scattering campaign's `angular_spectral.csv`. Replays density, composition, and incident energy against independent angular integration of the point-nucleus transport cross section. |
| `heavy_nucleus_weakrates_reference.bin` | 1,512 | The coherent-scattering campaign's `code_comparison.csv`. Checks current grey opacities against exact FD integration, verifies the archived conversion of WeakRates to GRHayL conventions, and reports the native WeakRates discrepancy. |
| `alpha_scattering_nulib_reference.bin` | 90 | Both alpha series from the interaction port's `wiki-comparisons/nulib-results.csv`. The comparison asserts matched-convention agreement and reports the difference with native NuLib constants and density normalization. |
| `nucleon_decay_moment_reference.bin` | 900 | The nucleon-decay campaign's `physics_grey.csv`, grouped by state and reaction mode. Each record compares both moments against independently integrated phase space and NuRates with common Fermi–Dirac normalization. Positive and negative reaction gaps select opposite electron flavors. |
| `stimulated_cc_reference.bin` | 6 | Both electron flavors at the three fixed-material electron degeneracies from `unit_test_m1_charged_current_coefficients`. The independent analytic spectral integral and the matched NuRates `j+χ` integral provide opacity ratios relative to zero degeneracy. The test reports exact-FD discrepancies and checks the production assembly after accounting for the inherited FD fits. |
| `electron_pair_annihilation_reference.bin` | 22 | Admitted blocked electron-pair states from the pair campaign's `model_comparison.csv` and `reference_channels_raw.log`. The test checks forward number and energy emission and zero extinction. It also reconstructs the archived energy-weighted number loss and reports its discrepancy from microscopic NuRates. |
| `electron_pair_occupation_reference.bin` | 2 | Isotropic electron-flavor spectra in 2 MeV matter with identical number and energy densities. Each record holds the per-species number density (cm⁻³), energy density (MeV cm⁻³), dimensionless occupation bound, and independent forward and inverse number rates (cm⁻³ s⁻¹). The M1 replay checks the forward vacancy bound for the thin spectrum and the density-based gain for the cold/hot mixture. The inverse moments document the microscopic loss for each spectrum. |
| `pair_annihilation_energy_reference.bin` | 2 | LS220 matter at 10¹³ g cm⁻³ and electron fraction 0.04. The 2 MeV case contains a dilute 10 MeV Fermi–Dirac spectrum. The 0.05 MeV case contains a 60–80 MeV shell. Both carry signed NuRates net sources, independent two-body integrals for inverse number and total energy loss, and upper bounds on forward emission. |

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
Set `NEPS_GHL_LIB` to the library directory for a custom build.
The NEPS replay build honors `CC` and `CXX`, including compiler commands
with wrappers or arguments. An unset `CC` falls back to the compiler
recorded by the GRHayL configure run in the generated Makefile where
available; the defaults are `cc` and `c++`.

The independent pair rates come from quadrature of the massless Pons et al.
monopole kernel. To reproduce the binary with NumPy and SciPy, run
`python3 Unit_Tests/data_gen/electron_pair_occupation_reference.py OUTPUT.bin`.

Generate the transported-opacity fixture from exact binary64 fractions with
`python3 Unit_Tests/data_gen/generate_transported_r2_reference.py OUTPUT.bin`.

The NEPS replays and their binary layout are documented in
[`neps_reference/README.md`](neps_reference/README.md).

With HDF5, the hot, dilute pair case also runs the M1 material provider and
collision source for 2 MeV matter. It uses the moments and microscopic net
rate in the same binary record. The microscopic net rate is negative. The production check verifies positive forward emission bounded by the vacuum rate.

## Reproducing the perturbed endpoints

The file inventory and the perturbation for each family are in
`docs/radiation/` in the matching TestData checkout. All original physical
inputs and reference values are preserved at the baseline endpoint. For
single-state alpha and default leakage, each paired endpoint now includes
the density and temperature, respectively. The cold irradiation record
starts with the material temperature. The fixed-coefficient annihilation
record ends with the temperature for the hot, dilute M1 witness, or zero
for cases specified entirely by their coefficients.

The ten archived reference panels can be regenerated from the baseline
endpoints in the published binaries. Use a separate output directory, NumPy,
SciPy, C and C++17 compilers and the headers in `nuX_NuRates/src` at
the NuRates revision linked below. Build GRHayL revision
`7b37b7e70dfb5aa434bce6e6189603a478f340cf` in a separate checkout with its
default interaction settings and HDF5 enabled (`./configure --noomp`, then
`make grhayl`). This is the leakage library that predates runtime switches.
It provides the default leakage regression and the common Fermi–Dirac
normalization used for inverse nucleon decay.

```sh
python3 Unit_Tests/data_gen/paired_interaction_references.py \
  ../TestData/radiation /tmp/paired-radiation \
  --legacy-build /path/to/pre-switch-GRHayL/build \
  --nurates-include /path/to/nuX_NuRates/src
```

For coherent point targets at fixed composition, opacity scales with density.
For massless pairs at fixed dimensionless spectra, number and energy rates
scale as the eighth and ninth powers of the common energy scale. These
identities propagate the archived analytic and external-code values. The
recoil, decay and stimulated capture references use fresh quadrature.
Direct generators cover the other six files, including the three NEPS flavors, the
transported-opacity panel and the two quadrature-based electron-pair panels.
The perturbed occupation and degenerate pair cases change the incoming
occupation amplitudes while holding the matter and spectral shape fixed.
[NuRates reference revision](https://github.com/jaykalinani/nuX/tree/80dbfa9a819a21bd217c6c1ab250346947e921d6/nuX_NuRates/src)

## Electron-flavor pair annihilation in degenerate matter

The degenerate pair fixture starts with `GHLPEA02` and a 64-bit pair count.
Each endpoint stores 16 binary64 values in the following order. The material
fields are density, electron fraction, temperature, nuclear chemical potential
difference and electron chemical potential. The incident spectrum supplies
per-flavor number and energy density, peak occupation and width. The rates
are unblocked inverse number, blocked inverse number and total energy,
upper bounds on forward number and total energy, and signed NuRates net
number and total energy.
Number rates are per flavor in cm⁻³ s⁻¹. Total energy rates sum the electron
neutrino and antineutrino in MeV cm⁻³ s⁻¹. The M1 collision source and the
explicit NRPyLeakage helper replay both endpoints for each spectrum, first from the two
grey moments, then with the supplied peak occupation. The archived width is retained for comparisons with the retired model. The leakage
optical depth is 40 so both APIs use the same beta-equilibrium chemical
potentials for the material coefficients.

The replay checks the shared forward number gain and each species' forward energy gain, with zero annihilation extinction. In the cold shell the M1 number emissivity is tiny and positive, the M1 energy emissivity rounds to zero and leakage uses its cgs fallback for forward emission.

The table records the baseline comparison before removal of the inverse number and energy sinks. The signed errors compare the magnitude of the former net loss with each reference. NuRates integrates the net source.
The independent quadrature integrates inverse loss and separately bounds
the forward gain. On the diluted spectrum that bound amounts to 0.086% of
inverse number loss and 0.035% of inverse energy loss. On the shell the
forward gain is negligible at the displayed precision.

| Incident spectrum | Number vs. NuRates | Total energy vs. NuRates | Number vs. independent inverse loss | Total energy vs. independent inverse loss |
| --- | ---: | ---: | ---: | ---: |
| Dilute Fermi–Dirac, grey moments | +0.0092% | +1.17% | −1.60% | −0.41% |
| Cold shell, grey moments | −2.12% | +30.68% | −3.61% | +28.68% |
| Cold shell, supplied width and peak | +1.57% | +1.57% | +0.019% | +0.020% |

A Fermi–Dirac spectrum at 22.5127 MeV with zero chemical potential and
dilution factor 0.0004795914 has the same number and energy densities as
the 60–80 MeV shell. Independent integration in the same cold matter gives
total inverse energy losses of 1.9632 × 10³⁶ and 1.5210 × 10³⁶ MeV cm⁻³ s⁻¹,
respectively. Both spectra have mean energy 70.946 MeV.

A separate comparison used different occupied spectra for νₑ and ν̄ₑ. Bounding the grey sink with the supplied widths and forward gain reduced the νₑ inverse energy error from 10.06% to 4.64% on one spectrum and the ν̄ₑ error from 7.68% to 6.44% on the other, relative to NuRates. Independent integration retained the parity-odd angular term that cancels for the identical spectra in this fixture. Its inverse moments agreed with NuRates within 1.3 × 10⁻⁹ relative on those two spectra. The bound failed the roundoff requirement. [Decision and consequences for merger heating](../wiki/gems/neutrinos/reference-agreement.md#electron-flavor-inverse-annihilation)

To regenerate this fixture, use NumPy, SciPy, h5py, a C++17 compiler, the
LS220 stellar-collapse table and the `nuX_NuRates/src` headers. The C++ driver
calls `PairKernels` in `kernel_pair.hpp`. The independent Python quadrature
integrates the incoming energies, relative angle, and final charged-lepton
direction separately. Both integrals are checked at two quadrature orders.
[NuRates reference revision](https://github.com/jaykalinani/nuX/tree/80dbfa9a819a21bd217c6c1ab250346947e921d6/nuX_NuRates/src)

```sh
OPENBLAS_NUM_THREADS=1 python3 Unit_Tests/data_gen/pair_annihilation_energy_reference.py \
  OUTPUT.bin --eos LS220_234r_136t_50y_analmu_20091212_SVNr26.h5 \
  --nurates-include /path/to/nuX_NuRates/src
```
