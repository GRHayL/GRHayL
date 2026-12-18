#!/usr/bin/env bash
# Run from the configured GRHayL root with its library on the loader path.
set -euo pipefail

if [[ $# != 2 || ( $1 != enabled && $1 != disabled ) || ( $2 != enabled && $2 != disabled ) ]]; then
  echo "Usage: $0 {enabled|disabled} {enabled|disabled} (HDF5, NC recoil)" >&2
  exit 2
fi

required=(
  alpha_scattering_unperturbed.bin alpha_scattering_perturbed.bin
  alpha_scattering_nulib_{unperturbed,perturbed}.bin
  electron_pair_annihilation_{unperturbed,perturbed}.bin
  heavy_nucleus_angular_{unperturbed,perturbed}.bin
  heavy_nucleus_weakrates_{unperturbed,perturbed}.bin
  nucleon_decay_moment_{unperturbed,perturbed}.bin
)
if [[ $1 == enabled ]]; then
  required+=(
    grey_pair_cold_unperturbed.bin grey_pair_cold_perturbed.bin
    nrpyleakage_default_interactions_{unperturbed,perturbed}.bin
    pair_annihilation_energy_{unperturbed,perturbed}.bin
    nucleon_decay_leakage_{unperturbed,perturbed}.bin
    coherent_fd_midpoints_output.bin stimulated_cc_{unperturbed,perturbed}.bin
    material_ls220_output.bin thermal_channels_output.bin two_energy_output.bin
    alpha_scattering_grey_{unperturbed,perturbed}.bin
    heavy_nucleus_weakrates_matched_output.bin thermal_pair_weakrates_output.bin
    material_capture_{unperturbed,perturbed}.bin electron_pair_grey_{unperturbed,perturbed}.bin
  )
fi
if [[ $2 == enabled ]]; then
  required+=(
    nc_recoil_unperturbed.bin nc_recoil_perturbed.bin
    nc_recoil_cold_unperturbed.bin nc_recoil_cold_perturbed.bin
    nc_recoil_warm_unperturbed.bin nc_recoil_warm_perturbed.bin
  )
fi

fixtures=${NEUTRINO_FIXTURE_DIR:-}
if [[ -z $fixtures ]]; then
  ref=$(<.github/neutrino-replay-testdata-ref)
  if [[ ! $ref =~ ^[0-9a-f]{40}$ ]]; then
    echo "Expected a full TestData commit SHA in .github/neutrino-replay-testdata-ref" >&2
    exit 1
  fi
  fixtures=$(mktemp -d)
  trap 'rm -rf -- "$fixtures"' EXIT
  url="https://raw.githubusercontent.com/GRHayL/TestData/$ref/Neutrinos"
  for name in "${required[@]}"; do
    curl -fL --retry 5 -o "$fixtures/$name" "$url/$name"
  done
fi

./test/unit_test_nrpyleakage_material_rates
./test/unit_test_nrpyleakage_legacy_rates
./test/unit_test_nrpyleakage_classifier_fallback
./test/unit_test_nrpyleakage_archived_kernels "$fixtures" --nucleon-decay
./test/unit_test_nrpyleakage_physics "$fixtures/alpha_scattering_unperturbed.bin"
if [[ $1 == enabled ]]; then
  ./test/unit_test_nrpyleakage_archived_kernels "$fixtures" --channels
  ./test/unit_test_nrpyleakage_archived_kernels "$fixtures" --comparisons
  ./test/unit_test_nrpyleakage_interactions \
    "$fixtures/nrpyleakage_default_interactions_unperturbed.bin" \
    "$fixtures/grey_pair_cold_unperturbed.bin"
else
  ./test/unit_test_nrpyleakage_interactions
fi
if [[ $2 == enabled ]]; then
  ./test/unit_test_nrpyleakage_nc_recoil \
    "$fixtures/nc_recoil_unperturbed.bin" "$fixtures/nc_recoil_cold_unperturbed.bin" \
    "$fixtures/nc_recoil_warm_unperturbed.bin"
else
  ./test/unit_test_nrpyleakage_nc_recoil
fi
