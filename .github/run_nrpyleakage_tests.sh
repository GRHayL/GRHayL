#!/usr/bin/env bash
# Run from the configured GRHayL root with its library on the loader path.
set -euo pipefail

if [[ $# != 2 || ( $1 != enabled && $1 != disabled ) || ( $2 != enabled && $2 != disabled ) ]]; then
  echo "Usage: $0 {enabled|disabled} {enabled|disabled} (HDF5, NC recoil)" >&2
  exit 2
fi

if command -v sha256sum >/dev/null 2>&1; then
  checksum=(sha256sum)
elif command -v shasum >/dev/null 2>&1; then
  checksum=(shasum -a 256)
else
  echo "NRPyLeakage reference data verification requires sha256sum or shasum" >&2
  exit 1
fi

required=(
  alpha_scattering_independent.bin
  alpha_scattering_nulib_reference.bin
  electron_pair_annihilation_reference.bin
  heavy_nucleus_angular_reference.bin
  heavy_nucleus_weakrates_reference.bin
)
if [[ $1 == enabled ]]; then
  required+=(grey_pair_cold_nurates.bin nrpyleakage_default_interactions_reference.bin
             pair_annihilation_energy_reference.bin)
fi
if [[ $2 == enabled ]]; then
  required+=(nc_recoil_independent.bin)
fi

fixtures=${NEUTRINO_FIXTURE_DIR:-}
if [[ -n $fixtures ]]; then
  manifest="$fixtures/SHA256SUMS"
else
  ref=$(<.github/neutrino-replay-testdata-ref)
  if [[ ! $ref =~ ^[0-9a-f]{40}$ ]]; then
    echo "Expected a full TestData commit SHA in .github/neutrino-replay-testdata-ref" >&2
    exit 1
  fi
  fixtures=$(mktemp -d)
  trap 'rm -rf -- "$fixtures"' EXIT
  url="https://raw.githubusercontent.com/GRHayL/TestData/$ref/Neutrinos"
  manifest="$fixtures/SHA256SUMS"
  curl -fL --retry 5 -o "$manifest" "$url/SHA256SUMS"
fi

if [[ ! -r $manifest ]]; then
  echo "Missing NRPyLeakage reference data manifest: $manifest" >&2
  exit 1
fi
archived_options=()
# The historical download pin predates the decay fixtures.
if [[ -n ${NEUTRINO_FIXTURE_DIR:-} ]] || grep -Eq '  nucleon_decay_(moment_reference|leakage_(unperturbed|perturbed))\.bin$' "$manifest"; then
  required+=(nucleon_decay_moment_reference.bin)
  if [[ $1 == enabled ]]; then
    required+=(nucleon_decay_leakage_unperturbed.bin nucleon_decay_leakage_perturbed.bin)
  fi
  archived_options+=(--nucleon-decay)
fi
if [[ -z ${NEUTRINO_FIXTURE_DIR:-} ]]; then
  for name in "${required[@]}"; do
    curl -fL --retry 5 -o "$fixtures/$name" "$url/$name"
  done
fi

for name in "${required[@]}"; do
  expected=$(awk -v name="$name" '$2 == name {print $1}' "$manifest")
  if [[ ! $expected =~ ^[0-9a-f]{64}$ ]]; then
    echo "Expected one SHA-256 entry for $name in $manifest" >&2
    exit 1
  fi
  if [[ ! -r $fixtures/$name ]]; then
    echo "Missing NRPyLeakage reference file: $fixtures/$name" >&2
    exit 1
  fi
  if ! (cd "$fixtures" && printf '%s  %s\n' "$expected" "$name" | "${checksum[@]}" -c --status); then
    echo "SHA-256 mismatch for NRPyLeakage reference file: $fixtures/$name" >&2
    exit 1
  fi
done

./test/unit_test_nrpyleakage_material_rates
./test/unit_test_nrpyleakage_legacy_rates
if [[ $1 == disabled ]]; then
  bash .github/run_nrpyleakage_error_tests.sh
fi
./test/unit_test_nrpyleakage_classifier_fallback
./test/unit_test_nrpyleakage_archived_kernels "$fixtures" "${archived_options[@]}"
./test/unit_test_nrpyleakage_physics "$fixtures/alpha_scattering_independent.bin"
if [[ $1 == enabled ]]; then
  ./test/unit_test_nrpyleakage_interactions \
    "$fixtures/nrpyleakage_default_interactions_reference.bin" \
    "$fixtures/grey_pair_cold_nurates.bin"
else
  ./test/unit_test_nrpyleakage_interactions
fi
if [[ $2 == enabled ]]; then
  ./test/unit_test_nrpyleakage_nc_recoil "$fixtures/nc_recoil_independent.bin"
else
  ./test/unit_test_nrpyleakage_nc_recoil
fi
