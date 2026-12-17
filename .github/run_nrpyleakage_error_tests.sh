#!/usr/bin/env bash
# Run from the configured GRHayL root with its library on the loader path.
set -euo pipefail

check_diagnostic() {
  local key="$1" expected="$2" message="$3" status=0
  local diagnostic
  diagnostic=$(./test/unit_test_code_error "$key" 2>&1 >/dev/null) || status=$?
  if [[ "$status" != "$expected" || "$diagnostic" != *"$message"* ]]; then
    printf 'Test %s failed: expected exit %s and diagnostic %s, got exit %s\n%s\n' \
      "$key" "$expected" "$message" "$status" "$diagnostic" >&2
    return 1
  fi
}

# Run each error case separately so LLVM can write its coverage profile on exit.
check_diagnostic 91 53 'requires additional EOS composition data'
check_diagnostic 92 54 'invalid EOS composition data or reaction inputs'
check_diagnostic 93 55 'Invalid NRPyLeakage pair coefficients'
check_diagnostic 94 56 'pair number source is outside binary64 range'
