#!/usr/bin/env bash
# Run from the GRHayL root with the unmodified SLy4 table.
set -euo pipefail

repo_root=$PWD
# macOS can clear DYLD_LIBRARY_PATH when starting /bin/bash. Set it here
# before running the test executable outside the build tree.
if [[ $OSTYPE == darwin* ]]; then
  export DYLD_LIBRARY_PATH="$repo_root/build/lib${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
fi

# The malformed-table cases create and remove test.h5 in the current directory.
code_error_workdir=$(mktemp -d)
trap 'rm -rf -- "$code_error_workdir"' EXIT
ln -s "$repo_root/SLy4_3335_rho391_temp163_ye66.h5" \
  "$code_error_workdir/SLy4_3335_rho391_temp163_ye66.h5"
for i in {0..90}; do
  status=0
  output=$(cd "$code_error_workdir" && "$repo_root/test/unit_test_code_error" "$i") || status=$?
  printf '%s\n' "$output"
  # pass_test exits 1. expect_error_code reports the enum before aborting.
  expected=1
  if [[ "$output" =~ returned\ expected\ error\ code\ ([0-9]+) ]]; then
    expected=${BASH_REMATCH[1]}
  fi
  if [[ "$output" != *"Test $i passed: "* || "$status" != "$expected" ]]; then
    echo "Error test $i failed (exit $status, expected $expected and a pass marker)" >&2
    exit 1
  fi
done
bash .github/run_nrpyleakage_error_tests.sh
