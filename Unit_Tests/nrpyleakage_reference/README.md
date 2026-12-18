# Standalone NRPyLeakage references

The focused tests read binary reference data from TestData's `Neutrinos/`
directory. The required files depend on the HDF5 and recoil settings.

Interaction files contain a native C int row count followed by case-major
binary64 values. Paired files end in `_unperturbed.bin` and `_perturbed.bin`.
For executables taking a path, pass the unperturbed name. The reader opens
the companion in the same directory. Single comparison tables end in
`_output.bin`. Each reader checks the row count and consumes the complete
file. The [generators](../data_gen/nrpyleakage/) and the TestData
`Neutrinos/PROVENANCE.md` describe the columns and sources.

The [focused runner](../../.github/run_nrpyleakage_tests.sh) and the SLy4
replays use one [TestData revision](../../.github/neutrino-replay-testdata-ref).
Set `NEUTRINO_FIXTURE_DIR` to use a local copy of the focused files.
CI downloads the SLy4 EOS table separately. Run the aggregate tests in a
clean directory because the runner reuses existing SLy4 replay files.

| File stem | Source and quantity compared |
| --- | --- |
| `heavy_nucleus_angular` | Independent angular integral of the point-target transport cross section at 315 states. |
| `heavy_nucleus_weakrates` | Exact Fermi–Dirac grey means, native WeakRates and its conversion to the GRHayL weak-charge and angular conventions, across 1,200 distinct pairs. |
| `alpha_scattering_nulib`, `alpha_scattering` | NuLib point-alpha cross section at 45 distinct pairs and an independent absolute opacity witness. Each paired endpoint scales the target density. |
| `nc_recoil` | Invariant cross section with Sachs form factors, independent angular integration and energy integration split at the Fermi surface. Five paired states cover both targets, moments and electron-flavor signs, plus the heavy-group average. |
| `nc_recoil_cold` | Independent recoil factors at cold knots, across the warm-table boundary, and for asymmetric electron-flavor degeneracies. |
| `nrpyleakage_default_interactions` | Seventeen leakage outputs at two temperatures from the library preceding runtime interaction switches. |
| `electron_pair_annihilation` | Archived forward number and energy coefficients for 22 blocked pair states from the pair-model comparison. The evaluator must reproduce forward emission and zero electron–positron extinction on these records. |
| `pair_annihilation_energy` | LS220 dilute and cold-shell populations, independent two-body quadrature and signed NuRates sources. Checks material extraction, forward vacancy with supplied moments and occupation bounds, and zero annihilation extinction. The archived microscopic loss illustrates the omitted inverse reaction. |
| `grey_pair_cold` | Cold irradiation moments and a microscopic energy-loss witness. At fixed dimensionless spectra the paired endpoints check the eighth-power temperature scaling of forward number emission and ninth-power scaling of the archived energy rate. |
| `nucleon_decay_moment` | Paired independent quadrature and convention-matched NuRates number and energy moments for beta decay and inverse decay. |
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
make grhayl \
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
and disabled-EOS errors. With recoil enabled, the runner verifies all three recoil
pairs and compares the extended material grids with direct quadrature of the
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
TestData revision to the archived kernel test. The focused runner runs both supplemental modes automatically.

```sh
LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
  ./test/unit_test_nrpyleakage_archived_kernels ../TestData/Neutrinos --comparisons
```

For the two LS220 temperature pairs, `material_capture_unperturbed.bin` and `material_capture_perturbed.bin` supply
the states and absolute opacities. The test also compares 16 independent
NuRates shifted-to-unshifted opacity ratios stored in `shifted_capture`,
keyed by electron fraction, temperature and density grid indices. These
values are recorded in TestData’s `Neutrinos/PROVENANCE.md` under LS220 capture.
The eight input fields in each record match the pinned state exactly.
NuRates uses massless phase space from `AbsOpacitySingleLep` and evaluates
the charged-lepton vacancy at the representative energy. Fixed target
factors cancel in the ratio. Both comparisons use a 1% relative tolerance.

## Additional channel tests

The HDF5 runner includes the channel comparisons. With recoil enabled
it also passes the warm sweep to the recoil executable.

```sh
data=../TestData/Neutrinos
export LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
./test/unit_test_nrpyleakage_archived_kernels "$data" --channels
./test/unit_test_nrpyleakage_nc_recoil "$data/nc_recoil_unperturbed.bin" \
  "$data/nc_recoil_cold_unperturbed.bin" "$data/nc_recoil_warm_unperturbed.bin"
```

The capture test checks both slope ratios against exact FD and NuRates
values before applying the FD fit correction. The prepared material tests
use the chemical potentials and free fractions stored in the reference files.
They need no EOS table. Rest-frame damping and half-equilibrium sources
are derived from the material rates.

| Family or output stem | Records |
| --- | --- |
| `coherent_fd_midpoints_output` | 2,048 interpolation midpoints with degeneracy, F4/F2 and F5/F3 |
| `nc_recoil_warm` | 1,429 temperature pairs in the same layout as `nc_recoil_unperturbed.bin` |
| `material_ls220_output` | 168 states with density, T, Ye, muhat, mu_e, X_n and X_p |
| `thermal_channels_output` | 144 states with density, T, Ye and mu_e/T |
| `two_energy_output` | 15 states with T and mu_e/T at density 10¹² g/cm³ and Ye = 0.1 |

Densities are in g/cm³ and temperatures and chemical potentials in MeV.
Each comparison stores binary64 inputs followed by pairs of grey outputs
and reference values. The regression tolerance for grey outputs is 1e-10
relative. The reader reports differences from external models separately.
In the two-energy panel the first six pairs give number and two energy
gains at amplitudes 0 and 0.5. The last four give BRT06 inverse number and
energy extinction at amplitudes 0.5 and 1.
