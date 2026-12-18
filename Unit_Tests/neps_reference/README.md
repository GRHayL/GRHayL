# neps_reference — independent NEPS reference replay

Test-only validation of the production inelastic
neutrino–electron/positron (NEPS) coefficient API against a fresh, independent
reference. The [combined replay](../run_neutrino_reference_replays.sh)
downloads the panels from the pinned TestData `radiation/` directory.
Offline fixture generation uses `generate_reference.py`.

## Reference sources

- The recorded nuX revision is `80dbfa9a819a21bd217c6c1ab250346947e921d6`.
  The external `nuX_NuRates/src/kernel_nes.hpp` supplies the isotropic kernel.
  [build_kernel.py](build_kernel.py) records the SHA-256 digests of the four
  headers used to generate the fixtures.
- Grey formalism: Chiesa et al. 2025 <https://arxiv.org/html/2412.04570v2>.
- Production boundary under test: `ghl_m1.h`
  `ghl_m1_compute_neutrino_inelastic_coefficients`, plus the caller-owned
  workspace variant in `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.h`.
- Unit constants transcribed from the public header
  `GRHayL/include/ghl_nrpyleakage.h`.

## Layout

- `neps_reference_kernel.cpp` — test-only extern "C" glue exposing vendor FD
  integrals, constants, and raw in/out kernels (both orientations).
- `generate_reference.py` — independent triangular
  `(u=E+E_prime, v=(E_prime-E)/(E+E_prime))` Gauss-Legendre integration,
  main order 96 with a companion order 72. Emits the
  `neps_<flavor>_independent.bin` fixture and `generator_metrics.json` in
  the build directory. The sampling seed is 20261118.
- `neps_reference_replay.c` — production-API replay linked against a
  configured libghl using the matching checkout headers. Also contains a
  small, clearly labeled map-only adapter block that isolates raw table
  interpolation error from the complete FD/units path.
- `build_and_run.sh` — standalone build and run; writes JSON results under its build directory.

## Case construction

Per state `(eta_e, eta_eq, theta, T_MeV)` the generator stores independently
constructed code-unit quantities: `n_code = 4·A·T_m^3·L^3·theta^3·F2(eta_cur)`
(identically `4·A·T_m^3·L^3·F2(eta_eq)` by the fixed-number relation),
`J_code = 4·A·T_m^3·L^3·T_m·F3(eta_cur)·theta^4·MeV_erg/E0`,
expected `lambda`, `drag`, `J_eq_number` (all with `A`, `K` from the vendor
and public NRPy unit constants only), and `Q_code`. Heavy reference rate is
the mean of vendor slots 2 and 3, with multiplicity 4. Electron neutrinos
and antineutrinos use their individual vendor slots and multiplicity 1.

Each baseline has a paired material temperature scaled by 65/64. Both states use
the same dimensionless scattering integral. The generator evaluates all
dimensional quantities at each temperature. The baseline classes are `offgrid` (384 fresh interior injections),
`sign` (112 heating/cooling/equilibrium cells),
`boundary` (24 exact/roundoff/out-of-domain axis hits).

## What is asserted vs reported

Contract booleans (exit code): production sign matches reference and the
documented heating/cooling direction; out-of-domain fails with output bytes
untouched (transactional); exact vacuum and disabled channel return zero
coefficients; inconsistent `J>0,n=0` rejected transactionally;
momentum safeguard `Q + Gamma·J >= 0`; cached and uncached results equal on
every named coefficient field (full-struct memcmp differences, if any, are
padding-only and reported as a non-physical diagnostic, never a failure).

For each successful reference case, the replay requires relative errors of at
most 0.5% in production `lambda` and `drag`, and a normalized energy-source
error `|Q_prod − Q_ref|/(lambda_ref·J_eq_ref)` of at most 0.005. This tolerance
applies to the pinned reference spectra. The replay also reports per-class
errors in `J_eq_number`, `temperature_ratio`, `eta_number_equilibrium`, and
algebraic energy-source coherence. The reference generator reports fresh
72→96 quadrature convergence; paired neutrino-number balance
`net_lo + net_hi` over gross paired traffic (vendor-kernel reversibility;
vanishes identically independent of equilibrium); map-only interpolation
errors.

## Reproduce

The harness is a manual external-reference check. Build GRHayL using the
normal configure and make commands before running it. From the repository root:

```sh
./configure --noomp --buildtype=opt
make grhayl
bash Unit_Tests/neps_reference/build_and_run.sh
```

Set `NEPS_FLAVOR=nue` or `NEPS_FLAVOR=anue` to replay the
corresponding electron-flavor panel. Each flavor uses the complete
temperature-ratio range of its production lookup.

The standalone script checks the sibling `TestData/Neutrinos` directory
first and then `TestData/radiation`. Set `NEPS_FIXTURE_DIR` to select a
specific directory. Stored-fixture
replay requires a C99 compiler and Python 3.

The replay build honors `CC` and `CXX` from the environment, including
compiler commands with wrappers or arguments such as `ccache gcc`. An unset
`CC` falls back to the compiler recorded by the GRHayL configure run in the
generated Makefile where available; the defaults are `cc` and `c++`.

`NEPS_BUILD` selects the working directory and defaults to a new temporary
directory. Results are written there as `reference-results-$NEPS_FLAVOR.json`
unless `NEPS_RESULTS` is set. If you configured a custom build directory, set
`NEPS_GHL_LIB` to its `lib` subdirectory. `NEPS_GHL_DSO` optionally selects a
specific shared library. The replay uses the matching generated build-config
header from the build directory.

The electron-flavor fixtures test the material-degeneracy endpoint at 30.
The heavy-lepton fixture tests the separately tabulated extension at 64.
The heavy off-grid sample is retained on its original interval for comparison.

## Optional fixture regeneration

Stored-fixture replay and the GRHayL build run without nuX. To integrate the
kernel again, supply an authorized external copy of `nuX_NuRates/src`, a C++17
compiler, NumPy and SciPy. The directory must contain `bns_nurates.hpp`,
`constants.hpp`, `functions.hpp` and `kernel_nes.hpp`. The adapter build checks
all four digests before compiling. These checks identify the header contents.
Consult the external distribution for its license and provenance.

```bash
export NUX_NURATES_SRC=/path/to/nuX_NuRates/src
NEPS_REGENERATE=1 NEPS_FLAVOR=nux bash Unit_Tests/neps_reference/build_and_run.sh
```

The script generates and replays the selected fixture in `NEPS_BUILD` and
includes the integration metrics in the results. Select `nue` or `anue` for
the electron flavors.

## Binary fixture format

The interaction files begin with eight ASCII magic bytes and a 64-bit pair
count. Each baseline row is followed by its perturbed row. Integer fields and
IEEE-754 binary64 fields are little-endian. The NEPS files also store a 64-bit
species index after the count (0 for νₑ, 1 for ν̄ₑ, 2 for the heavy group).
Both endpoints of a NEPS pair carry the same row index and class.

| File | Magic | Endpoint layout |
| --- | --- | --- |
| `neps_<flavor>_independent.bin` | `GHLNEPS2` | Row index, class and expected-failure flag, then the 16 binary64 fields in `read_case`. |
| `alpha_scattering_independent.bin` | `GHLALP02` | Density (g/cm³) and point-alpha coefficient (cm⁻¹ MeV⁻²) at alpha mass fraction 0.4. |
| `grey_pair_cold_nurates.bin` | `GHLGPR02` | Material temperature (MeV), comoving number and energy densities, spectral width and microscopic inverse energy loss per electron flavor. |
| `nc_recoil_independent.bin` | `GHLNCR02` | Temperature (MeV), νₑ and ν̄ₑ degeneracies, then 12 Sachs-form-factor opacity factors ordered by species, moment and target. |
| `nrpyleakage_default_interactions_reference.bin` | `GHLNRI02` | Temperature (MeV), six standalone opacities, six combined-call opacities, three luminosities, and the lepton and energy sources from pre-switch leakage. |

Pass the material recoil fixture to `unit_test_nrpyleakage_nc_recoil`
in a build configured with
`--enable-nc-grey-recoil-form-factors`. Pass the pre-change leakage file to
`unit_test_nrpyleakage_interactions` in an HDF5 build.

For the following direct commands, use the historical tagged fixtures.
For split TestData files, use the combined replay below.

For the cold pair replay, run
`test/unit_test_nrpyleakage_interactions --cold-pair-reference /path/to/TestData/Neutrinos/grey_pair_cold_nurates.bin`
with HDF5 enabled. The input state and expected NuRates loss are in the fixture.

Pass `TestData/Neutrinos/alpha_scattering_independent.bin` as the optional
argument to `test/unit_test_nrpyleakage_physics` to replay the stored
high-precision point-alpha coefficient.

## Combined interaction replay

With HDF5 and neutral-current recoil enabled, run
`bash Unit_Tests/run_neutrino_reference_replays.sh` from the configured
GRHayL root. It checks the required SHA-256 entries, runs the standalone
and M1 archive readers including their optional `--comparisons` panels,
and runs the three independent NuRates scattering replays.

To run against local copies of the split fixtures, set both directories.

```bash
NEUTRINO_FIXTURE_DIR=/path/to/leakage/Neutrinos \
M1_FIXTURE_DIR=/path/to/m1/radiation \
bash Unit_Tests/run_neutrino_reference_replays.sh
```

The runners temporarily convert native leakage records to the tagged format
expected by the archived readers and verify them against the original manifest.
They also accept the historical tagged inputs. With neither variable set,
the combined replay downloads fixtures from the pinned TestData revisions.

The offline NuLib comparison in `nulib_check.py` writes
`neps_nulib_reference.bin` to the specified output directory. Each of
the 120 records holds the quadrature selector, species, material and
radiation inputs, and absolute reference values for both rates, the
fixed-number energy target and Q. The replay uses the same separate
native and extended bounds as the generator. To regenerate it, build GRHayL
with HDF5 and set `NULIB` to a clean checkout of
[NuLib](https://github.com/evanoconnor/NuLib/tree/c433e59aec523fe5e16b52bd82f044021164ae89).
Set `NUX_NURATES_SRC` as above. Run from the GRHayL root with GCC, a C++17
compiler, gfortran, NumPy and SciPy available.

```bash
out=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 python3 Unit_Tests/neps_reference/nulib_check.py "$out" "$NULIB"
```

The comparison uses NuLib's zeroth angular moment and obtains upscattering
by detailed balance. It compares the native 128-node electron quadrature
with a 768-node calculation over a longer tail. Both use the independent
triangular reduction for neutrino energies and check convergence at
orders 48 and 80.
