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

echo $LD_LIBRARY_PATH

created_paths=()
created_directories=()
cleanup_created_paths() {
  if [[ ${created_paths[*]-} ]]; then
    rm -f -- "${created_paths[@]}"
  fi
  if [[ ${created_directories[*]-} ]]; then
    rm -rf -- "${created_directories[@]}"
  fi
}
trap cleanup_created_paths EXIT

download_file() {
  url="$1"
  filename="${url##*/}"

  if [[ "$filename" == *.bz2 ]]; then
    uncompressed="${filename%.bz2}"

    if [ -f "$filename" ] || [ -f "$uncompressed" ]; then
      echo "File \"$filename\" or \"$uncompressed\" already exists; skipping it"
      return
    fi
  else
    if [ -f "$filename" ]; then
      echo "File \"$filename\" already exists; skipping it"
      return
    fi
  fi

  created_paths+=("$filename")
  curl -fL --retry 5 -O "$url"
}

download_test_data() {
  filepath="$1"
  url="${test_data_base_url}/${filepath}"
  download_file "$url"
}

run_m1_tests() {
  # Retained fixtures come from pinned TestData downloads unless the caller
  # supplies a raw or gzip directory. Both downloaded and decompressed data
  # are runner-owned temporary directories; caller inputs remain untouched.
  source .github/prepare_m1_fixtures.sh

  m1_fixture_source="${M1_FIXTURE_DIR:-}"
  m1_fixture_dir=""
  if [[ -z "$m1_fixture_source" ]]; then
    local radiation_testdata_ref
    radiation_testdata_ref=$(cat .github/radiation-testdata-ref)
    if [[ ! "$radiation_testdata_ref" =~ ^[0-9a-f]{40}$ ]]; then
      echo "Radiation TestData revision must be a published full commit SHA" >&2
      exit 1
    fi
    local test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${radiation_testdata_ref}"
    m1_fixture_source=$(mktemp -d "${TMPDIR:-/tmp}/grhayl_m1_downloads.XXXXXXXX")
    created_directories+=("$m1_fixture_source")
    for m1_fixture_member in "${m1_fixture_members[@]}" transported_r2_reference.bin; do
      # The parent EXIT trap owns the whole download directory, including any
      # partial curl output; no subshell-created path needs separate cleanup.
      (cd "$m1_fixture_source" && download_test_data "radiation/$m1_fixture_member")
    done
  fi
  if [[ -n "$m1_fixture_source" ]]; then
    if [[ ! -d "$m1_fixture_source" ]]; then
      echo "M1_FIXTURE_DIR is not a directory: $m1_fixture_source" >&2
      exit 1
    fi

    m1_fixture_is_raw=1
    for m1_fixture_member in "${m1_fixture_members[@]}"; do
      if [[ ! -f "$m1_fixture_source/$m1_fixture_member" ]]; then
        m1_fixture_is_raw=0
        break
      fi
    done

    if (( m1_fixture_is_raw )); then
      # Complete raw input is replayed directly from the supplied directory,
      # which stays caller-owned and untouched; any .gz counterparts are
      # redundant because raw members take precedence.
      m1_fixture_dir="$m1_fixture_source"
    else
      # Register the temporary destination with the existing EXIT cleanup
      # before preparation, and assign m1_fixture_dir only after complete
      # preparation so no partial directory can be replayed.
      m1_prepared_fixture_dir=$(mktemp -d "${TMPDIR:-/tmp}/grhayl_m1_fixtures.XXXXXXXX")
      created_directories+=("$m1_prepared_fixture_dir")
      prepare_m1_fixtures "$m1_fixture_source" "$m1_prepared_fixture_dir"
      m1_fixture_dir="$m1_prepared_fixture_dir"
    fi
  fi

  run_m1_fixture_test() {
    local test_executable="$1"
    local fixture_option="$2"
    local fixture_path="$3"
    "$test_executable" "$fixture_option" "$fixture_path"
  }

  ./test/unit_test_m1_accuracy_operations
  ./test/unit_test_m1_charged_current_coefficients
  ./test/unit_test_m1_closure_fallback
  ./test/unit_test_m1_collision_rhs
  ./test/unit_test_m1_interaction_boundaries
  ./test/unit_test_m1_material_rates
  ./test/unit_test_m1_heavy_inelastic
  run_m1_fixture_test ./test/unit_test_m1_diffusion_flux --fixture \
    "$m1_fixture_dir/jthick_thcm1.bin"
  ./test/unit_test_m1_error_handling
  ./test/unit_test_m1_fd_jacobian
  run_m1_fixture_test ./test/unit_test_m1_neutrino_rusanov_flux --fixture-dir \
    "$m1_fixture_dir"
  run_m1_fixture_test ./test/unit_test_m1_neutrino_seeded_invariants --fixture-dir \
    "$m1_fixture_dir"
  ./test/unit_test_m1_neutrino_source_update
  ./test/unit_test_m1_provider_snapshot_isolation
  ./test/unit_test_m1_rate_provider --generated-fixture
  ./test/unit_test_m1_rate_provider --alpha-regression
  ./test/unit_test_m1_spectral_boundaries
  ./test/unit_test_m1_spectral_numerical
  local reference="$m1_fixture_source/transported_r2_reference.bin"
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
  run_m1_fixture_test ./test/unit_test_m1_thcm1_blended_rusanov --fixture-dir \
    "$m1_fixture_dir"
  run_m1_fixture_test ./test/unit_test_rusanov_flux --fixture-dir \
    "$m1_fixture_dir"
}

run_m1_tests
