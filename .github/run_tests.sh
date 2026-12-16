#!/bin/bash

set -Eeuxo pipefail

if [[ ${1:-} != --macos-ci ]]; then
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
if [[ ${1:-} == --macos-ci ]]; then
  # Preserve the refs used by the macOS workflows for the unpinned fixtures.
  general_testdata_ref=main
fi
test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${et_legacy_testdata_ref}"
download_test_data() {
  filepath="$1"
  url="${test_data_base_url}/${filepath}"
  download_file "$url"
}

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

# These coupled fixtures must match the generator replay and CI consumers.
con2prim_testdata_ref=$(cat .github/con2prim-testdata-ref)
test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${con2prim_testdata_ref}"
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
test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${general_testdata_ref}"
./test/unit_test_apply_conservative_limits
./test/unit_test_con2prim_multi_method_hybrid
./test/unit_test_enforce_primitive_limits_and_compute_u0
./test/unit_test_compute_conservs_and_Tmunu

./test/unit_test_hybrid_failure
./test/unit_test_c2p_nn_guess

download_test_data EOS/simple_table.h5
./test/unit_test_tabulated_eos simple_table.h5

./test/unit_test_piecewise_polytrope

download_test_data grhayl_core/grhayl_core_test_suite_input.bin
./test/unit_test_grhayl_core_test_suite

download_file https://stellarcollapse.org/EOS/LS220_234r_136t_50y_analmu_20091212_SVNr26.h5.bz2
decompress_bz2 LS220_234r_136t_50y_analmu_20091212_SVNr26.h5.bz2

test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${et_legacy_testdata_ref}"
download_test_data flux_source/hybrid_flux_input.bin
download_test_data flux_source/hybrid_flux_output.bin
download_test_data flux_source/hybrid_flux_output_pert.bin

download_test_data flux_source/tabulated_flux_input.bin
download_test_data flux_source/tabulated_flux_output.bin
download_test_data flux_source/tabulated_flux_output_pert.bin

./test/unit_test_hybrid_flux
./test/unit_test_tabulated_flux

test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${general_testdata_ref}"
download_test_data reconstruction/PLM_reconstruction_input.bin
download_test_data reconstruction/PLM_reconstruction_output.bin
download_test_data reconstruction/PLM_reconstruction_output_pert.bin

./test/unit_test_PLM_reconstruction

if [[ ${1:-} == --macos-ci ]]; then
  download_test_data reconstruction/WENOZ_reconstruction_input.bin
  download_test_data reconstruction/WENOZ_reconstruction_output.bin
  download_test_data reconstruction/WENOZ_reconstruction_output_pert.bin
  ./test/unit_test_WENOZ_reconstruction
fi

download_file https://stellarcollapse.org/EOS/SLy4_3335_rho391_temp163_ye66.h5.bz2
decompress_bz2 SLy4_3335_rho391_temp163_ye66.h5.bz2

download_test_data Neutrinos/nrpyleakage_optically_thin_gas_unperturbed.bin
download_test_data Neutrinos/nrpyleakage_optically_thin_gas_perturbed.bin

download_test_data Neutrinos/nrpyleakage_constant_density_sphere_unperturbed.bin
download_test_data Neutrinos/nrpyleakage_constant_density_sphere_perturbed.bin

download_test_data Neutrinos/nrpyleakage_luminosities_unperturbed.bin
download_test_data Neutrinos/nrpyleakage_luminosities_perturbed.bin

if [[ ${1:-} == --macos-ci ]]; then
  ./test/unit_test_nrpyleakage_physics
  ./test/unit_test_nrpyleakage_classifier_fallback
  ./test/unit_test_nrpyleakage_interactions
else
  bash .github/run_nrpyleakage_tests.sh enabled enabled
fi
./test/unit_test_nrpyleakage_optically_thin_gas SLy4_3335_rho391_temp163_ye66.h5 1
./test/unit_test_nrpyleakage_constant_density_sphere SLy4_3335_rho391_temp163_ye66.h5 1
./test/unit_test_nrpyleakage_luminosities SLy4_3335_rho391_temp163_ye66.h5 1

test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${con2prim_testdata_ref}"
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

# The malformed-table cases create and remove test.h5 in the current directory.
code_error_workdir=$(mktemp -d)
created_directories+=("$code_error_workdir")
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

pyghl append SLy4_3335_rho391_temp163_ye66.h5
./test/unit_test_con2prim_tabulated SLy4_3335_rho391_temp163_ye66.h5 1

test_data_base_url="https://raw.githubusercontent.com/GRHayL/TestData/${general_testdata_ref}"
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

download_test_data induction/HLL_flux_input.bin
download_test_data induction/HLL_flux_with_B_output.bin
download_test_data induction/HLL_flux_with_B_output_pert.bin
download_test_data induction/HLL_flux_with_Btilde_output.bin
download_test_data induction/HLL_flux_with_Btilde_output_pert.bin

./test/unit_test_HLL_flux
