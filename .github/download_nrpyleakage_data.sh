#!/usr/bin/env bash
# Download the unperturbed and perturbed SLy4 reference files for one replay.
set -euo pipefail

test_name=$1
testdata_ref=${2:-main}
if [[ $test_name == nrpyleakage_luminosities ]]; then
  # Use the luminosities for the dilute scattering limit.
  testdata_ref=$(cat .github/nrpyleakage-luminosities-testdata-ref)
fi
test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${testdata_ref}"

for variant in unperturbed perturbed; do
  file="${test_name}_${variant}.bin"
  if [[ ! -f $file ]]; then
    curl -fL --retry 5 -O "$test_data_base_url/Neutrinos/$file"
  fi
  if [[ $test_name == nrpyleakage_luminosities ]]; then
    # Use git hash-object on each TestData file when updating the pair.
    case "$variant" in
      unperturbed) blob=f92c1cfcb9ed48d0e5dd2ef55d9978d2518cd65e ;;
      perturbed)   blob=b1d026f088e8f5eb203b8e482b0a6a5e4ecfd9d3 ;;
    esac
    if [[ $(git hash-object --no-filters "$file") != "$blob" ]]; then
      echo "Expected GRHayL/TestData/Neutrinos/$file at Git blob $blob" >&2
      exit 1
    fi
  fi
done
