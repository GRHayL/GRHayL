#!/usr/bin/env bash
# Run from the configured GRHayL root with its library on the loader path.
set -euo pipefail

for key in {91..94}; do
  ./test/unit_test_code_error "$key"
done
