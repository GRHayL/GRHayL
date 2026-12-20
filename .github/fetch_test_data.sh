#!/bin/bash
# Use the same reference files for local and hosted replays.
set -euo pipefail

verify_file() {
  local expected
  expected=$(awk -v path="$1" '$2 == path { print $1 }' .github/testdata.sha256)
  if [[ ! $expected =~ ^[a-f0-9]{64}$ ]]; then
    echo "Missing SHA-256 for $1" >&2
    exit 1
  fi
  printf '%s  %s\n' "$expected" "${1##*/}" | shasum -a 256 -c -
}

for path in "$@"; do
  filename="${path##*/}"
  case "$path" in
    StellarCollapse/*.h5)
      if [[ ! -f $filename && ! -f $filename.bz2 ]]; then
        curl -fL --retry 5 -O "https://stellarcollapse.org/EOS/$filename.bz2"
      fi
      if [[ -f $filename.bz2 ]]; then
        verify_file "$path.bz2"
      fi
      if [[ ! -f $filename ]]; then
        bunzip2 -k "$filename.bz2"
      fi
      verify_file "$path"
      continue ;;
    ET_Legacy/*) group=et-legacy ;;
    con2prim/*) group=con2prim ;;
    flux_source/*) group=flux ;;
    Neutrinos/*) group=neutrinos ;;
    EOS/*|grhayl_core/*|induction/*|reconstruction/*) group=standalone ;;
    *) echo "Unknown TestData path $path" >&2; exit 1 ;;
  esac
  revision=$(cat ".github/$group-testdata-ref")
  if [[ ! $revision =~ ^[a-f0-9]{40}$ ]]; then
    echo "Missing TestData revision for $path" >&2
    exit 1
  fi
  if [[ ! -f $filename ]]; then
    curl -fL --retry 5 -O "https://raw.githubusercontent.com/GRHayL/TestData/$revision/$path"
  fi
  verify_file "$path"
done
