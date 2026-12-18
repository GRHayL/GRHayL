#!/bin/bash

set -Eeuxo pipefail

mode=${1:-}
if [[ $mode != --macos-ci ]]; then
  ./configure -r
  make tests datagen
fi

LD_LIBRARY_PATH="$(pwd)/build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export LD_LIBRARY_PATH
repo_root=$(pwd)

echo "$LD_LIBRARY_PATH"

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

decompress_bz2() {
  archive="$1"
  uncompressed="${archive%.bz2}"
  if [ ! -f "$uncompressed" ]; then
    created_paths+=("$uncompressed")
    bunzip2 -k "$archive"
  fi
}

et_legacy_testdata_ref=$(cat .github/et-legacy-testdata-ref)
general_testdata_ref=$et_legacy_testdata_ref
if [[ $mode == --macos-ci ]]; then
  # Use the same TestData revisions as the macOS jobs.
  general_testdata_ref=main
fi
test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${general_testdata_ref}"
download_test_data() {
  filepath="$1"
  url="${test_data_base_url}/${filepath}"
  download_file "$url"
}


et_legacy() {
  local test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${et_legacy_testdata_ref}"
  download_test_data ET_Legacy/ET_Legacy_conservs_input.bin
  download_test_data ET_Legacy/ET_Legacy_conservs_output.bin
  download_test_data ET_Legacy/ET_Legacy_conservs_output_pert.bin

  download_test_data ET_Legacy/ET_Legacy_primitives_input.bin
  download_test_data ET_Legacy/ET_Legacy_primitives_output.bin
  download_test_data ET_Legacy/ET_Legacy_primitives_output_pert.bin

  download_test_data ET_Legacy/ET_Legacy_induction_gauge_rhs_input.bin
  download_test_data ET_Legacy/ET_Legacy_induction_gauge_rhs_output.bin
  download_test_data ET_Legacy/ET_Legacy_induction_gauge_rhs_output_pert.bin

  download_test_data ET_Legacy/ET_Legacy_HLL_flux_input.bin
  download_test_data ET_Legacy/ET_Legacy_HLL_flux_output.bin
  download_test_data ET_Legacy/ET_Legacy_HLL_flux_output_pert.bin

  download_test_data ET_Legacy/ET_Legacy_reconstruction_input.bin
  download_test_data ET_Legacy/ET_Legacy_reconstruction_output.bin
  download_test_data ET_Legacy/ET_Legacy_reconstruction_output_pert.bin

  download_test_data ET_Legacy/ET_Legacy_flux_source_input.bin
  download_test_data ET_Legacy/ET_Legacy_flux_source_output.bin
  download_test_data ET_Legacy/ET_Legacy_flux_source_output_pert.bin

  ./test/unit_test_ET_Legacy_conservs
  ./test/unit_test_ET_Legacy_primitives
  ./test/unit_test_ET_Legacy_induction_gauge_rhs
  ./test/unit_test_ET_Legacy_HLL_flux
  ./test/unit_test_ET_Legacy_reconstruction
  ./test/unit_test_ET_Legacy_flux_source
}

con2prim() {
  # Use the same files for local and CI comparisons with the generated data.
  con2prim_testdata_ref=$(cat .github/con2prim-testdata-ref)
  local test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${con2prim_testdata_ref}"
  download_test_data con2prim/metric_Bfield_initial_data.bin

  download_test_data con2prim/apply_conservative_limits_input.bin
  download_test_data con2prim/apply_conservative_limits_output.bin
  download_test_data con2prim/apply_conservative_limits_output_pert.bin

  download_test_data con2prim/con2prim_multi_method_hybrid_input.bin
  download_test_data con2prim/con2prim_multi_method_hybrid_output.bin
  download_test_data con2prim/con2prim_multi_method_hybrid_output_pert.bin

  download_test_data con2prim/enforce_primitive_limits_and_compute_u0_input.bin
  download_test_data con2prim/enforce_primitive_limits_and_compute_u0_output.bin
  download_test_data con2prim/enforce_primitive_limits_and_compute_u0_output_pert.bin

  download_test_data con2prim/compute_conservs_and_Tmunu_input.bin
  download_test_data con2prim/compute_conservs_and_Tmunu_output.bin
  download_test_data con2prim/compute_conservs_and_Tmunu_output_pert.bin
  ./test/unit_test_apply_conservative_limits
  ./test/unit_test_con2prim_multi_method_hybrid
  ./test/unit_test_enforce_primitive_limits_and_compute_u0
  ./test/unit_test_compute_conservs_and_Tmunu
}

con2prim_failure() {
  ./test/unit_test_hybrid_failure
  ./test/unit_test_c2p_nn_guess
}

tabulated_eos() {
  download_test_data EOS/simple_table.h5
  ./test/unit_test_tabulated_eos simple_table.h5
}

piecewise_polytrope() {
  ./test/unit_test_piecewise_polytrope
}

grhayl_core() {
  download_test_data grhayl_core/grhayl_core_test_suite_input.bin
  ./test/unit_test_grhayl_core_test_suite
}

flux() {
  download_file https://stellarcollapse.org/EOS/LS220_234r_136t_50y_analmu_20091212_SVNr26.h5.bz2
  decompress_bz2 LS220_234r_136t_50y_analmu_20091212_SVNr26.h5.bz2

  local test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${et_legacy_testdata_ref}"
  download_test_data flux_source/hybrid_flux_input.bin
  download_test_data flux_source/hybrid_flux_output.bin
  download_test_data flux_source/hybrid_flux_output_pert.bin

  download_test_data flux_source/tabulated_flux_input.bin
  download_test_data flux_source/tabulated_flux_output.bin
  download_test_data flux_source/tabulated_flux_output_pert.bin

  ./test/unit_test_hybrid_flux
  ./test/unit_test_tabulated_flux
}

reconstruction() {
  download_test_data reconstruction/PLM_reconstruction_input.bin
  download_test_data reconstruction/PLM_reconstruction_output.bin
  download_test_data reconstruction/PLM_reconstruction_output_pert.bin

  ./test/unit_test_PLM_reconstruction

  if [[ $mode == --macos-ci ]]; then
    download_test_data reconstruction/WENOZ_reconstruction_input.bin
    download_test_data reconstruction/WENOZ_reconstruction_output.bin
    download_test_data reconstruction/WENOZ_reconstruction_output_pert.bin
    ./test/unit_test_WENOZ_reconstruction
  fi
}

neutrino_rates() {
  ./test/unit_test_nrpyleakage_physics
  ./test/unit_test_nrpyleakage_classifier_fallback
  ./test/unit_test_nrpyleakage_interactions
}

neutrino_replays() {
  download_test_data Neutrinos/nrpyleakage_optically_thin_gas_unperturbed.bin
  download_test_data Neutrinos/nrpyleakage_optically_thin_gas_perturbed.bin

  download_test_data Neutrinos/nrpyleakage_constant_density_sphere_unperturbed.bin
  download_test_data Neutrinos/nrpyleakage_constant_density_sphere_perturbed.bin

  # The luminosity pair depends on the leakage scattering implementation.
  local test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/$(cat .github/nrpyleakage-luminosities-testdata-ref)"
  download_test_data Neutrinos/nrpyleakage_luminosities_unperturbed.bin
  download_test_data Neutrinos/nrpyleakage_luminosities_perturbed.bin

  if [[ $mode != --macos-ci ]]; then
    bash .github/run_nrpyleakage_tests.sh enabled enabled
  fi
  ./test/unit_test_nrpyleakage_optically_thin_gas SLy4_3335_rho391_temp163_ye66.h5 1
  ./test/unit_test_nrpyleakage_constant_density_sphere SLy4_3335_rho391_temp163_ye66.h5 1
  ./test/unit_test_nrpyleakage_luminosities SLy4_3335_rho391_temp163_ye66.h5 1
}

code_failure() {
  code_error_workdir=$repo_root
  if [[ $mode != --macos-ci ]]; then
    code_error_workdir=$(mktemp -d)
    created_directories+=("$code_error_workdir")
    ln -s "$repo_root/SLy4_3335_rho391_temp163_ye66.h5" \
      "$code_error_workdir/SLy4_3335_rho391_temp163_ye66.h5"
  fi
  for i in {0..90}; do
    if (cd "$code_error_workdir" && "$repo_root/test/unit_test_code_error" "$i"); then
      echo "Failed to fail!"
      exit 1
    else
      echo "Failed successfully!"
    fi
  done
  bash .github/run_nrpyleakage_error_tests.sh
}

download_tabulated_con2prim() {
  con2prim_testdata_ref=$(cat .github/con2prim-testdata-ref)
  local test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${con2prim_testdata_ref}"
  download_test_data con2prim/con2prim_tabulated_Palenzuela1D_rho_vs_T_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Palenzuela1D_Pmag_vs_Wm1_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Palenzuela1D_rho_vs_T_perturbed.bin
  download_test_data con2prim/con2prim_tabulated_Palenzuela1D_Pmag_vs_Wm1_perturbed.bin

  download_test_data con2prim/con2prim_tabulated_Palenzuela1D_entropy_rho_vs_T_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Palenzuela1D_entropy_Pmag_vs_Wm1_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Palenzuela1D_entropy_rho_vs_T_perturbed.bin
  download_test_data con2prim/con2prim_tabulated_Palenzuela1D_entropy_Pmag_vs_Wm1_perturbed.bin

  download_test_data con2prim/con2prim_tabulated_Newman1D_rho_vs_T_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Newman1D_Pmag_vs_Wm1_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Newman1D_rho_vs_T_perturbed.bin
  download_test_data con2prim/con2prim_tabulated_Newman1D_Pmag_vs_Wm1_perturbed.bin

  download_test_data con2prim/con2prim_tabulated_Newman1D_entropy_rho_vs_T_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Newman1D_entropy_Pmag_vs_Wm1_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Newman1D_entropy_rho_vs_T_perturbed.bin
  download_test_data con2prim/con2prim_tabulated_Newman1D_entropy_Pmag_vs_Wm1_perturbed.bin

  download_test_data con2prim/con2prim_tabulated_Noble2D_rho_vs_T_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Noble2D_Pmag_vs_Wm1_unperturbed.bin
  download_test_data con2prim/con2prim_tabulated_Noble2D_rho_vs_T_perturbed.bin
  download_test_data con2prim/con2prim_tabulated_Noble2D_Pmag_vs_Wm1_perturbed.bin
}

tabulated_con2prim() {
  if [[ $mode == --macos-ci ]]; then
    python3 -m pip install pyghl==0.4.0
    download_tabulated_con2prim
  fi
  pyghl append SLy4_3335_rho391_temp163_ye66.h5
  ./test/unit_test_con2prim_tabulated SLy4_3335_rho391_temp163_ye66.h5 1
}

induction_interpolation() {
  download_test_data induction/induction_interpolation_input.bin

  download_test_data induction/induction_interpolation_ADM_input.bin
  download_test_data induction/induction_interpolation_BSSN_input.bin

  download_test_data induction/induction_interpolation_ccc_ADM_output.bin
  download_test_data induction/induction_interpolation_ccc_ADM_output_pert.bin

  download_test_data induction/induction_interpolation_vvv_ADM_output.bin
  download_test_data induction/induction_interpolation_vvv_ADM_output_pert.bin

  download_test_data induction/induction_interpolation_ccc_BSSN_output.bin
  download_test_data induction/induction_interpolation_ccc_BSSN_output_pert.bin

  ./test/unit_test_induction_ccc_ADM
  ./test/unit_test_induction_vvv_ADM
  ./test/unit_test_induction_ccc_BSSN
}

induction_flux() {
  download_test_data induction/HLL_flux_input.bin
  download_test_data induction/HLL_flux_with_B_output.bin
  download_test_data induction/HLL_flux_with_B_output_pert.bin
  download_test_data induction/HLL_flux_with_Btilde_output.bin
  download_test_data induction/HLL_flux_with_Btilde_output_pert.bin

  ./test/unit_test_HLL_flux
}

failed_groups=()
run_group() {
  local group=$1 status
  if [[ $mode != --macos-ci ]]; then
    "$group"
    return
  fi

  echo "::group::$group"
  # A conditional around the subshell would disable errexit inside the group.
  set +e
  (
    set -e
    created_paths=()
    created_directories=()
    trap cleanup_created_paths EXIT
    "$group"
  )
  status=$?
  set -e
  echo "::endgroup::"
  if (( status != 0 )); then
    echo "::error title=$group::$group failed with exit status $status"
    failed_groups+=("$group")
  fi
}

run_group et_legacy
run_group con2prim
run_group con2prim_failure
run_group tabulated_eos
run_group piecewise_polytrope
run_group grhayl_core
run_group flux
run_group reconstruction

# Keep one SLy4 table for all three groups. Only the last group modifies it.
prepare_sly4() {
  download_file https://stellarcollapse.org/EOS/SLy4_3335_rho391_temp163_ye66.h5.bz2 &&
    decompress_bz2 SLy4_3335_rho391_temp163_ye66.h5.bz2
}

if [[ $mode == --macos-ci ]]; then
  run_group neutrino_rates
  if prepare_sly4; then
    run_group neutrino_replays
    run_group code_failure
    run_group tabulated_con2prim
  else
    echo "::error::SLy4 preparation failed. Skipping neutrino_replays, code_failure and tabulated_con2prim."
    failed_groups+=(SLy4)
  fi
else
  prepare_sly4
  neutrino_replays
  download_tabulated_con2prim
  code_failure
  tabulated_con2prim
fi

run_group induction_interpolation
run_group induction_flux

if [[ ${failed_groups[*]-} ]]; then
  echo "Failed groups: ${failed_groups[*]}" >&2
  exit 1
fi
