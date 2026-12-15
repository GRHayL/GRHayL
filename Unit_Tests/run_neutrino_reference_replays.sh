#!/usr/bin/env bash
# Local cross-code and analytical checks for an HDF5 build with NC recoil.
set -euo pipefail
cd "$(dirname "$0")/.."
export LD_LIBRARY_PATH="$PWD/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fixtures=$(mktemp -d)
trap 'rm -rf -- "$fixtures"' EXIT
references=Unit_Tests/neutrino_reference
neutrinos=$(<.github/neutrino-replay-testdata-ref)
radiation=$(<.github/radiation-testdata-ref)
[[ $neutrinos =~ ^[0-9a-f]{40}$ && $radiation =~ ^[0-9a-f]{40}$ ]]
url=https://raw.githubusercontent.com/GRHayL/TestData

# Stage just the additional panels here. The leakage runner verifies its own inputs.
for name in alpha_scattering_grey_reference.bin heavy_nucleus_weakrates_clean_comparison.bin \
    material_capture_reference.bin electron_pair_grey_reference.bin thermal_pair_weakrates_comparison.bin \
    electron_pair_occupation_reference.bin stimulated_cc_reference.bin \
    electron_pair_annihilation_reference.bin pair_annihilation_energy_reference.bin \
    nc_recoil_cold_reference.bin transported_r2_reference.bin transported_alpha_nulib_comparison.bin; do
  if [[ -n ${NEUTRINO_FIXTURE_DIR:-} ]]; then
    cp "$NEUTRINO_FIXTURE_DIR/$name" "$fixtures/"
  else
    curl -fsSL --retry 5 -o "$fixtures/$name" "$url/$neutrinos/Neutrinos/$name"
  fi
done
for name in neps_{nue,anue,nux}_independent.bin; do
  if [[ -n ${NEUTRINO_FIXTURE_DIR:-} && -f $NEUTRINO_FIXTURE_DIR/$name ]]; then
    cp "$NEUTRINO_FIXTURE_DIR/$name" "$fixtures/"
  elif [[ -n ${M1_FIXTURE_DIR:-} && -f $M1_FIXTURE_DIR/$name ]]; then
    cp "$M1_FIXTURE_DIR/$name" "$fixtures/"
  else
    curl -fsSL --retry 5 -o "$fixtures/$name" "$url/$radiation/radiation/$name"
  fi
done

# Feed the tabulated comparison values through the same binary readers as TestData.
python3 - "$references" "$fixtures" <<'PYTHON'
import csv
from pathlib import Path
import struct
import sys

source, destination = map(Path, sys.argv[1:])
for name, magic, cases, layout in (
    ("neps_nulib_reference", b"GHLNES01", 120, "<2Q8d"),
    ("nc_recoil_nulib_nurates", b"GHLNCR02", 5, "<15d"),
):
    with (source / (name + ".csv")).open() as panel, (destination / (name + ".bin")).open("wb") as output:
        rows = csv.reader(panel)
        next(rows)
        output.write(struct.pack("<8sQ", magic, cases))
        for row in rows:
            values = [int(x) if layout == "<2Q8d" and i < 2 else float(x) for i, x in enumerate(row)]
            output.write(struct.pack(layout, *values))
PYTHON
if command -v sha256sum >/dev/null; then
  checksum=(sha256sum)
else
  checksum=(shasum -a 256)
fi
for file in "$fixtures"/*.bin; do
  name=${file##*/}
  digest=$(awk -v name="$name" '$2 == name {print $1}' "$references/SHA256SUMS")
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
