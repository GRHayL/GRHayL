#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 2 || ( $1 != enabled && $1 != disabled ) || ( $2 != enabled && $2 != disabled ) ]]; then
  echo "Usage: $0 {enabled|disabled} {enabled|disabled} (HDF5, recoil)" >&2
  exit 2
fi

hdf5=$1
recoil=$2
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$repo"

members=(
  heavy_nucleus_angular_reference.bin
  heavy_nucleus_weakrates_reference.bin
  alpha_scattering_independent.bin
  alpha_scattering_nulib_reference.bin
  nucleon_decay_moment_reference.bin
  electron_pair_annihilation_reference.bin
  transported_r2_reference.bin
  neps_nue_independent.bin
  neps_anue_independent.bin
  neps_nux_independent.bin
)
if [[ $hdf5 == enabled ]]; then
  members+=(
    electron_pair_occupation_reference.bin
    pair_annihilation_energy_reference.bin
    stimulated_cc_reference.bin
    grey_pair_cold_nurates.bin
    nrpyleakage_default_interactions_reference.bin
  )
fi
if [[ $recoil == enabled ]]; then
  members+=(nc_recoil_independent.bin)
fi

work_dir=$(mktemp -d "${TMPDIR:-/tmp}/grhayl-neutrino-replays.XXXXXXXX")
trap 'rm -rf -- "$work_dir"' EXIT
if [[ -n ${NEUTRINO_FIXTURE_DIR:-} ]]; then
  fixture_dir=$NEUTRINO_FIXTURE_DIR
else
  ref=$(cat .github/neutrino-replay-testdata-ref)
  if [[ ! $ref =~ ^[0-9a-f]{40}$ ]]; then
    echo "Neutrino replay TestData revision must be a full commit SHA" >&2
    exit 1
  fi
  fixture_dir="$work_dir/radiation"
  extract_members_from_repo() {
    local source_repo=$1
    local archive_paths=()
    local member
    for member in "${members[@]}"; do
      archive_paths+=("radiation/$member")
    done
    git -C "$source_repo" archive "$ref" -- "${archive_paths[@]}" \
      | tar -xf - -C "$work_dir"
  }
  sibling_testdata=""
  for candidate_sibling in "$repo/../TestData" "$repo/../testdata"; do
    if git -C "$candidate_sibling" cat-file -e "$ref^{commit}" 2>/dev/null; then
      sibling_testdata=$candidate_sibling
      break
    fi
  done
  if [[ -n ${NEUTRINO_TESTDATA_REPO:-} ]]; then
    if ! extract_members_from_repo "$NEUTRINO_TESTDATA_REPO"; then
      echo "Cannot extract required neutrino reference fixtures at TestData $ref from $NEUTRINO_TESTDATA_REPO" >&2
      exit 1
    fi
    echo "Neutrino reference fixtures: pinned TestData $ref extracted from $NEUTRINO_TESTDATA_REPO"
  elif [[ -n $sibling_testdata ]]; then
    if ! extract_members_from_repo "$sibling_testdata"; then
      echo "Cannot extract required neutrino reference fixtures at TestData $ref from sibling checkout $sibling_testdata" >&2
      exit 1
    fi
    echo "Neutrino reference fixtures: pinned TestData $ref extracted from sibling checkout $sibling_testdata"
  else
    mkdir "$fixture_dir"
    echo "Neutrino reference fixtures: downloading pinned TestData $ref from GRHayL/TestData"
    for member in "${members[@]}"; do
      if ! curl --fail --location --silent --show-error --retry 5 \
            "https://raw.githubusercontent.com/GRHayL/TestData/$ref/radiation/$member" \
            --output "$fixture_dir/$member"; then
        echo "Cannot fetch required neutrino reference fixture $member at TestData $ref" >&2
        exit 1
      fi
    done
  fi
fi

for member in "${members[@]}"; do
  if [[ ! -f $fixture_dir/$member || ! -r $fixture_dir/$member || ! -s $fixture_dir/$member ]]; then
    echo "Required neutrino reference fixture is missing, empty, or unreadable: $fixture_dir/$member" >&2
    exit 1
  fi
done

./test/unit_test_m1_archived_interactions "$fixture_dir"
./test/unit_test_m1_spectral_opacity "$fixture_dir/transported_r2_reference.bin"
./test/unit_test_nrpyleakage_physics "$fixture_dir/alpha_scattering_independent.bin"
if [[ $hdf5 == enabled ]]; then
  ./test/unit_test_nrpyleakage_interactions "$fixture_dir/nrpyleakage_default_interactions_reference.bin"
  ./test/unit_test_nrpyleakage_interactions --cold-pair-reference "$fixture_dir/grey_pair_cold_nurates.bin"
fi
if [[ $recoil == enabled ]]; then
  ./test/unit_test_nrpyleakage_nc_recoil "$fixture_dir/nc_recoil_independent.bin"
fi
for flavor in nue anue nux; do
  if ! NEPS_FLAVOR=$flavor NEPS_BUILD="$work_dir/neps-$flavor" NEPS_FIXTURE_DIR="$fixture_dir" \
        NEPS_REGENERATE=0 bash Unit_Tests/neps_reference/build_and_run.sh; then
    echo "Inelastic scattering reference replay failed: $fixture_dir/neps_${flavor}_independent.bin" >&2
    exit 1
  fi
  cat "$work_dir/neps-$flavor/replay_metrics.json"
done
