#!/usr/bin/env bash
# Local cross-code and analytical checks for an HDF5 build with NC recoil.
set -euo pipefail
cd "$(dirname "$0")/.."
export NEUTRINO_FIXTURE_DIR="${NEUTRINO_FIXTURE_DIR:-$PWD/../TestData/Neutrinos}"
export LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fixtures=$NEUTRINO_FIXTURE_DIR
if command -v sha256sum >/dev/null; then
  checksum=(sha256sum)
else
  checksum=(shasum -a 256)
fi
# The leakage runner verifies its own required members.
for name in alpha_scattering_grey_reference.bin heavy_nucleus_weakrates_clean_comparison.bin \
    material_capture_reference.bin capture_shift_nurates.bin electron_pair_grey_reference.bin \
    thermal_pair_weakrates_comparison.bin nc_recoil_nulib_nurates.bin nc_recoil_cold_reference.bin \
    electron_pair_occupation_reference.bin stimulated_cc_reference.bin transported_r2_reference.bin \
    transported_alpha_nulib_comparison.bin neps_{nue,anue,nux}_independent.bin neps_nulib_reference.bin; do
  digest=$(awk -v name="$name" '$2 == name {print $1}' "$fixtures/SHA256SUMS")
  if [[ ! $digest =~ ^[0-9a-f]{64}$ ]]; then
    echo "Expected one SHA-256 entry for $name" >&2
    exit 1
  fi
  (cd "$fixtures" && printf '%s  %s\n' "$digest" "$name" | "${checksum[@]}" -c)
done
make test/unit_test_nrpyleakage_{material_rates,legacy_rates,classifier_fallback,archived_kernels,physics,interactions,nc_recoil} \
     test/unit_test_m1_{archived_interactions,spectral_opacity,heavy_inelastic,interaction_boundaries,collision_rhs,charged_current_coefficients}
bash ".github/run_nrpyleakage_tests.sh" enabled enabled
./test/unit_test_nrpyleakage_archived_kernels "$fixtures" --comparisons
./test/unit_test_nrpyleakage_nc_recoil "$fixtures/nc_recoil_nulib_nurates.bin" "$fixtures/nc_recoil_cold_reference.bin"
./test/unit_test_m1_archived_interactions "$fixtures" --comparisons
./test/unit_test_m1_spectral_opacity "$fixtures/transported_r2_reference.bin"
./test/unit_test_m1_charged_current_coefficients
./test/unit_test_m1_interaction_boundaries
./test/unit_test_m1_collision_rhs
./test/unit_test_m1_heavy_inelastic

results="${NEPS_BUILD:-$(mktemp -d)}"
for species in nue anue nux; do
  NEPS_REGENERATE=0 NEPS_FIXTURE_DIR="$fixtures" NEPS_FLAVOR=$species \
    NEPS_RESULTS="$results/$species/reference-results-$species.json" NEPS_BUILD="$results/$species" \
    bash Unit_Tests/neps_reference/build_and_run.sh
done
