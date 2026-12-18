#!/bin/bash

set -Eeuxo pipefail

# Build and run the M1 suite. Forward all options to configure.
repo_root=$(pwd)
./configure -r "$@"
configured_build_dir=$(awk '
  /^BUILDDIR[[:space:]]*=/ {
    sub(/^BUILDDIR[[:space:]]*=[[:space:]]*/, "")
    print
    exit
  }
' Makefile)
if [[ -z "$configured_build_dir" ]]; then
  echo "Configured build directory is missing or empty in Makefile" >&2
  exit 1
fi
make tests
if ! configured_lib_dir=$(cd "$repo_root" && cd -- "$configured_build_dir/lib" && pwd -P); then
  echo "Configured library directory is unavailable: $configured_build_dir/lib" >&2
  exit 1
fi
LD_LIBRARY_PATH="$configured_lib_dir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export LD_LIBRARY_PATH
DYLD_LIBRARY_PATH="$configured_lib_dir${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
export DYLD_LIBRARY_PATH

run_m1_tests() {
  source .github/prepare_m1_fixtures.sh
  local m1_fixture_dir="${M1_FIXTURE_DIR:-}" member ref
  if [[ -z "$m1_fixture_dir" ]]; then
    ref=$(<.github/radiation-testdata-ref)
    [[ "$ref" =~ ^[0-9a-f]{40}$ ]] || { echo "Invalid Radiation TestData revision" >&2; exit 1; }
    tmp_dir=$(mktemp -d)
    m1_fixture_dir="$tmp_dir"
    for member in "${m1_fixture_members[@]}" transported_r2_reference.bin; do
      curl -fL --retry 5 -o "$tmp_dir/$member" \
        "https://raw.githubusercontent.com/GRHayL/TestData/$ref/radiation/$member"
    done
  else
    for member in "${m1_fixture_members[@]}"; do
      if [[ ! -f "$m1_fixture_dir/$member" ]]; then
        tmp_dir=$(mktemp -d)
        prepare_m1_fixtures "$m1_fixture_dir" "$tmp_dir"
        m1_fixture_dir="$tmp_dir"
        break
      fi
    done
  fi

  ./test/unit_test_m1_accuracy_operations
  ./test/unit_test_m1_charged_current_coefficients
  ./test/unit_test_m1_closure_fallback
  ./test/unit_test_m1_collision_rhs
  ./test/unit_test_m1_interaction_boundaries
  ./test/unit_test_m1_material_rates
  ./test/unit_test_m1_heavy_inelastic
  ./test/unit_test_m1_diffusion_flux --fixture \
    "$m1_fixture_dir/jthick_thcm1.bin"
  ./test/unit_test_m1_error_handling
  ./test/unit_test_m1_fd_jacobian
  ./test/unit_test_m1_neutrino_rusanov_flux --fixture-dir \
    "$m1_fixture_dir"
  ./test/unit_test_m1_neutrino_seeded_invariants --fixture-dir \
    "$m1_fixture_dir"
  ./test/unit_test_m1_neutrino_source_update
  ./test/unit_test_m1_provider_snapshot_isolation
  ./test/unit_test_m1_rate_provider --generated-fixture
  ./test/unit_test_m1_rate_provider --alpha-regression
  ./test/unit_test_m1_spectral_numerical
  local reference="${M1_FIXTURE_DIR:-$m1_fixture_dir}/transported_r2_reference.bin"
  if [[ ! -f "$reference" && -n "${NEUTRINO_FIXTURE_DIR:-}" ]]; then
    reference="$NEUTRINO_FIXTURE_DIR/transported_r2_reference.bin"
  fi
  if [[ -z "${M1_FIXTURE_DIR:-}" || -f "$reference" || -n "${NEUTRINO_FIXTURE_DIR:-}" ]]; then
    ./test/unit_test_m1_spectral_opacity "$reference"
  else
    ./test/unit_test_m1_spectral_opacity
  fi
  ./test/unit_test_m1_spectral_residual
  ./test/unit_test_m1_spectral_solve
  ./test/unit_test_m1_time_integrator
  ./test/unit_test_m1_transport_solver_limits
  ./test/unit_test_m1_thcm1_blended_rusanov --fixture-dir \
    "$m1_fixture_dir"
  ./test/unit_test_rusanov_flux --fixture-dir \
    "$m1_fixture_dir"
}

tmp_dir=''
trap 'if [[ -n "$tmp_dir" ]]; then rm -rf -- "$tmp_dir"; fi' EXIT
run_m1_tests
