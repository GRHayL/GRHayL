# neps_reference — independent NEPS reference replay

Test-only validation of the production inelastic
neutrino–electron/positron (NEPS) coefficient API against a fresh, independent
reference. The test executable reads binary fixtures from
`TestData/radiation`. Offline fixture generation uses `generate_reference.py`.

## Authority and citations (immutable; no stored hashes per AGENTS.md)

- Pinned unmodified vendor kernel: nuX `nuX_NuRates`
  <https://github.com/jaykalinani/nuX/tree/80dbfa9a819a21bd217c6c1ab250346947e921d6/nuX_NuRates/src>
  (`kernel_nes.hpp`; LGPL v3 license preserved in `vendor/LICENSE.nuX.md`).
- Grey formalism: Chiesa et al. 2025 <https://arxiv.org/html/2412.04570v2>.
- Production boundary under test: `ghl_m1.h`
  `ghl_m1_compute_neutrino_inelastic_coefficients`, plus the caller-owned
  workspace variant in `GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.h`.
- Unit constants transcribed from the public header
  `GRHayL/include/ghl_nrpyleakage.h` (lines 108–120).

## Layout

- `vendor/` — byte-unmodified pinned nuX headers + license (`vendor/README.md`).
- `neps_reference_kernel.cpp` — test-only extern "C" glue exposing vendor FD
  integrals, constants, and raw in/out kernels (both orientations).
- `generate_reference.py` — independent triangular
  `(u=E+E_prime, v=(E_prime-E)/(E+E_prime))` Gauss-Legendre integration,
  main order 96 with a companion order 72. Emits the
  `neps_<flavor>_independent.bin` fixture and `generator_metrics.json` in
  the build directory. The sampling seed is 20261118.
- `unit_test_neps_reference.c` — production-API replay linked against a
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

Classes: `offgrid` (384 fresh interior injections),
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

Measured (reported, never gated — no accuracy threshold has
requester/project/reference authority): per-class relative errors of the
production `lambda`, `drag`, `J_eq_number`, `temperature_ratio`,
`eta_number_equilibrium`; algebraic energy-source coherence and the
independently normalized `|Q_prod − Q_ref|/(lambda_ref·J_eq_ref)`; fresh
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

Set `NEPS_FLAVOR=nue` or `NEPS_FLAVOR=anue` to generate and replay the
corresponding electron-flavor panel. Each flavor uses the complete
temperature-ratio range of its production lookup.

By default, the script reads the sibling `TestData/radiation` directory.
Set `NEPS_FIXTURE_DIR` to use another fixture directory. Stored-fixture
replay requires a C99 compiler and Python 3.

Set `NEPS_REGENERATE=1` to integrate the pinned external kernel again and
replay the resulting fixture from the build directory. Regeneration also
requires a C++17 compiler, NumPy, and SciPy. The script writes the generator
metrics into the combined results when it performs this integration.
`NEPS_BUILD` selects the working directory and defaults to a new temporary
directory. Results are written there as `reference-results-$NEPS_FLAVOR.json`
unless `NEPS_RESULTS` is set. If you configured a custom build directory, set
`NEPS_GHL_LIB` to its `lib` subdirectory. `NEPS_GHL_DSO` optionally selects a
specific shared library. The replay uses the matching generated build-config
header from the build directory.

The electron-flavor fixtures test the material-degeneracy endpoint at 30.
The heavy-lepton fixture tests the separately tabulated extension at 64.
The heavy off-grid sample is retained on its original interval for comparison.

## Binary fixture format

Files in `TestData/radiation` begin with the eight ASCII magic bytes and a
64-bit unsigned record count. Integer fields and IEEE-754 binary64 fields
are packed little-endian. The NEPS files also store a 64-bit species index
after the count (0 for νₑ, 1 for ν̄ₑ, 2 for the heavy-lepton group).

| File | Magic | Record layout |
| --- | --- | --- |
| `neps_<flavor>_independent.bin` | `GHLNEPS1` | Row index, class, and expected-failure flag as unsigned integers, followed by the 16 binary64 fields in `read_case`. |
| `alpha_scattering_independent.bin` | `GHLALP01` | One point-alpha opacity coefficient in inverse centimeters per MeV squared, at density 10¹² g/cm³ and alpha mass fraction 0.4. |
| `grey_pair_cold_nurates.bin` | `GHLGPR01` | Comoving number and energy density, spectral width, and inverse-annihilation energy loss for either electron flavor, from the matched cold-irradiation NuRates case. |
| `nc_recoil_independent.bin` | `GHLNCR01` | Temperature in MeV, νₑ and ν̄ₑ degeneracies, and 12 independent Sachs-form-factor opacity factors ordered by species, moment (number then energy), and target (proton then neutron). |
| `nrpyleakage_default_interactions_reference.bin` | `GHLNRI01` | Six standalone opacities, six combined-call opacities, three luminosities, and the lepton and energy sources recorded before runtime reaction selection. |

Pass the material recoil fixture to `unit_test_nrpyleakage_nc_recoil`
in a build configured with
`--enable-nc-grey-recoil-form-factors`. Pass the pre-change leakage file to
`unit_test_nrpyleakage_interactions` in an HDF5 build with that option disabled.

For the cold pair replay, run
`test/unit_test_nrpyleakage_interactions --cold-pair-reference /path/to/TestData/radiation/grey_pair_cold_nurates.bin`
with HDF5 enabled. The input state and expected NuRates loss are in the fixture.

Pass `TestData/radiation/alpha_scattering_independent.bin` as the optional
argument to `test/unit_test_nrpyleakage_physics` to replay the stored
high-precision point-alpha coefficient.
