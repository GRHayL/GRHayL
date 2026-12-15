#!/usr/bin/env bash
set -euo pipefail

compiler=$1
xml=$2
# Map installed header symlinks back to their tracked source paths.
for header in build/include/ghl/*.h; do
  if [[ ! -L "$header" ]]; then
    continue
  fi
  source_path=$(realpath --relative-to="$PWD" "$header")
  if [[ "$compiler" == 'gcc' ]]; then
    sed -i "s|filename=\"$header\"|filename=\"$source_path\"|g" "$xml"
  else
    for report in coverage.lcov nrpyleakage-*-library.lcov; do
      if [[ -f "$report" ]]; then
        sed -i "s|^SF:$PWD/$header$|SF:$source_path|" "$report"
      fi
    done
  fi
done
