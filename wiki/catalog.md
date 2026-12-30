# Global Catalog

> Keyword and scope index for normal leaves across `wiki/`. · Status: confirmed

Search this table with `rg -n -i -F '<term>' wiki/catalog.md` when router titles do not resolve a topic; never read the full table.

| Page | Scope | Query terms |
| --- | --- | --- |
| [Build And Configure](architecture/build-and-configure.md) | Configure flags, make.code.defn, HDF5 filter, style. | configure, make.code.defn, GHL_DISABLE_HDF5, parser, clang-format |
| [CI Workflows](architecture/ci-workflows.md) | GitHub Actions matrix, actions, coverage, codecov. | github-actions, compile_GRHayL, codecov.yml, run_tests.sh, paths-ignore |
| [Public API Map](architecture/public-api-map.md) | Public headers, install lists, conditional symbols. | ghl.h, ghl_con2prim.h, ghl_eos_functions.h, ghl_radiation.h, IHDS |
| [Generated Boundaries](architecture/generated-boundaries.md) | Doxygen outputs, Flux_Source, NRPyLeakage, Makefile. | Doxyfile, DoxygenLayout.xml, generate_flux_source.py, generate_makefile.sh |
| [Change Impact](architecture/change-impact.md) | Subsystem dependency map for code, header, doc edits. | change impact, header edit, EOS change, GRHayLib, TestData |
| [Variables And Conventions](physics/variables-and-conventions.md) | GRMHD primitives, conservatives, Btilde, 3+1 signs. | derivation.md, prims, cons, BU, Btilde, vU, ADM, Valencia |
| [Evolution Equation Map](physics/evolution-equation-map.md) | Flux-conservative RHSs, induction, leakage closure. | flux, source terms, induction, Lorenz gauge, phitilde, leakage |
| [Shared Parameters And Enums](core/shared-parameters-and-enums.md) | Core manifest, structs, enums, non-Core ghl.h audit. | ghl_parameters, ghl_eos_parameters, ghl_error_codes_t, GRHayL_Core |
| [Struct Pack And Unpack](core/struct-pack-unpack.md) | Pack/unpack helpers for primitives, conservatives, K_ij, params. | ghl_initialize_primitives, ghl_initialize_extrinsic_curvature, ghl_return_primitives |
| [Metric And ADM Helpers](core/metric-adm.md) | 3-metric, inverse, detgamma, ADM 4-metric auxiliaries, inline helpers. | ghl_initialize_metric, ghl_ADM_aux_quantities, detgamma |
| [Velocity u0](core/velocity-u0.md) | Four-velocity u0, Lorentz factor, speed limiting. | ghl_limit_v_and_compute_u0, W_max, vU, speed_limited |
| [Stress-Energy And Smallb](core/stress-energy-smallb.md) | Fluid-frame b^mu, b^2, T^{\mu\nu}, T_{\mu\nu}. | ghl_compute_smallb_and_b2, ghl_compute_TDNmunu, ghl_compute_TUPmunu, smallb, b2 |
| [EOS Dispatch](core/eos-dispatch.md) | Core EOS initialization and function-pointer dispatch. | ghl_initialize_eos_functions, ghl_eos_t, eos_type, initialize_eos.c |
| [Errors, IO, And Debug Utilities](core/errors-io-debug-utilities.md) | Error codes, abort macros, debug prints, info output. | ghl_error, ghl_abort_if_error, ghl_info, ghl_error_codes_t |
| [Core Tests And Reference Data](core/tests-and-reference-data.md) | Unit tests covering Core metric, u0, Tmunu, errors. | unit_test_grhayl_core_test_suite, unit_test_compute_conservs_and_Tmunu, unit_test_code_error |
| [Atmosphere](gems/atmosphere.md) | Density/pressure/velocity atmosphere reset and falloff. | ghl_set_prims_to_constant_atm, rho_atm, radial_falloff |
| [Con2Prim Solver Matrix](gems/con2prim/solver-matrix.md) | Solver methods, EOS compatibility, backup chains. | Noble2D, Noble1D, Palenzuela1D, Newman1D, Font1D, CerdaDuran |
| [Con2Prim Recovery Flow](gems/con2prim/recovery-flow.md) | Primary/backup dispatch, diagnostics, entropy fallback. | ghl_con2prim_multi_method, ghl_con2prim_diagnostics, backup_routine |
| [Con2Prim Limits And Conversions](gems/con2prim/limits-and-conversions.md) | Prim2Con, undensitize, S/tau bounds, atm check. | ghl_compute_conservs, ghl_undensitize_conservatives, ghl_enforce_primitive_limits_and_compute_u0 |
| [Neural-Network Primitive Guess](gems/con2prim/neural-network-primitive-guess.md) | Optional C NN initial guess ABI and fallback path. | GHL_NN_C2P_API_VERSION, grhayl_nn_c2p, neural network |
| [Con2Prim Internal Numerics](gems/con2prim/internal-numerics-and-root-finding.md) | Newton-Raphson, Brent, Noble/Palenzuela/Newman math. | con2prim_CerdaDuran3D.cc, Noble, Palenzuela, Newman, Font1D |
| [Con2Prim Tests And Reference Data](gems/con2prim/tests-and-reference-data.md) | Con2Prim C unit tests, generators, Newman history. | unit_test_con2prim_multi_method_hybrid, unit_test_con2prim_tabulated, con2prim-testdata-ref |
| [EOS Initialization And Dispatch](gems/eos/initialization-and-dispatch.md) | Simple, hybrid, tabulated EOS setup, bounds, tau_atm. | ghl_initialize_hybrid_eos, ghl_initialize_tabulated_eos, eos_type |
| [Hybrid Piecewise Polytrope](gems/eos/hybrid-piecewise-polytrope.md) | Piecewise-polytropic cold + thermal Gamma_th EOS. | neos, rho_ppoly, Gamma_ppoly, K_ppoly, Gamma_th, P_min, P_max |
| [Tabulated Table Layout](gems/eos/tabulated-table-layout.md) | Tabulated EOS structs, HDF5 guards, memory cleanup. | ghl_tabulated_free_memory, GHL_DISABLE_HDF5, energy_shift |
| [StellarCollapse Table Adapter](gems/eos/stellarcollapse-table-adapter.md) | 19-field HDF5 reader, cgs-to-code, energy conventions. | NRPyEOS_stellarcollapse_read_table, CGS_TO_CODE_DENSITY, SLy4, SRO-141 |
| [Tabulated Interpolation And Bounds](gems/eos/tabulated-interpolation-and-bounds.md) | Trilinear log-grid lookup, T-inversion, domain errors. | NRPyEOS_get_interp_spots, T_from_eps, T_from_P, T_from_S, bounds |
| [Tabulated Interpolator Catalog](gems/eos/tabulated-interpolator-catalog.md) | Complete map of NRPyEOS tabulated interpolator calls. | NRPyEOS_P_and_eps_from_rho_Ye_T, muhat, cs2, entropy, interpolators |
| [EOS Tests And Reference Data](gems/eos/tests-and-reference-data.md) | Hybrid, Simple, Tabulated, CompOSE EOS unit tests. | unit_test_piecewise_polytrope, unit_test_tabulated_eos, unit_test_tabulated_eos_compose |
| [Characteristic Speeds](gems/flux-source/characteristic-speeds.md) | Fast magnetosonic speeds cmin/cmax and dispersion. | ghl_calculate_characteristic_speed_dirn0, cmin, cmax, fast magnetosonic |
| [HLLE Flux Variant Matrix](gems/flux-source/hlle-flux-variant-matrix.md) | HLLE flux entry points for hybrid, tabulated, entropy. | ghl_calculate_HLLE_fluxes_dirn0_hybrid, entropy flux, Ye flux, dirn |
| [Source Terms](gems/flux-source/source-terms.md) | Valencia GRMHD geometric source terms for S_i and tau. | ghl_calculate_source_terms, ghl_calculate_source_terms_checked, metric derivs |
| [Generated NRPy Flux/Source Boundary](gems/flux-source/generated-nrpy-boundary.md) | Flux_Source Python NRPy 2 generator vs checked-in C. | generate_flux_source.py, calculate_HLLE_fluxes, NRPy 2 |
| [Flux_Source Tests And Reference Data](gems/flux-source/tests-and-reference-data.md) | HLLE flux, speed, and source-term unit tests. | unit_test_hybrid_flux, unit_test_tabulated_flux, unit_test_ET_Legacy_flux_source |
| [Induction HLL Flux](gems/induction/hll-flux.md) | Vector-potential HLL electric-field fluxes and Btilde. | ghl_HLL_flux_with_B, ghl_HLL_flux_with_Btilde, ghl_HLL_vars, electric field |
| [Induction Interpolation And Staggering](gems/induction/interpolation-and-staggering.md) | Staggered A_i, phitilde, ADM/BSSN gauge interpolation. | stagger, A_x, A_y, A_z, phitilde, ADM/BSSN interpolation |
| [Induction Gauge RHS](gems/induction/gauge-rhs.md) | Generalized Lorenz gauge phitilde RHS and damping. | ghl_calculate_phitilde_rhs, phitilde, Lorenz_damping_factor, Lorenz gauge |
| [Induction Tests And Reference Data](gems/induction/tests-and-reference-data.md) | Induction HLL, interpolation, and gauge unit tests. | unit_test_HLL_flux, unit_test_induction_ccc_ADM, phitilde_rhs |
| [Induction Verification Workflows](gems/induction/verification-workflows.md) | Focused build and verification steps for Induction. | Induction verification, make tests, disable-hdf5 |
| [Neutrinos API And Data](gems/neutrinos/api-and-data.md) | Radiation structs, NRPyLeakage calls, errors, HDF5. | ghl_radiation.h, ghl_nrpyleakage.h, robust_isfinite, NRPYLEAKAGE_FD_OR_RETURN |
| [Neutrinos Physics Model And Sources](gems/neutrinos/physics-model-and-sources.md) | Grey leakage rates, [0]/[1] slots, Valencia closure. | R_source, Q_source, nue, anue, nux, 6.0/NRPyLeakage_c_light |
| [Optional Interaction Physics](gems/neutrinos/optional-interaction-physics.md) | Coherent scattering, recoil, capture, and pairs | nuclear targets, weak magnetism, grey pair exchange |
| [Neutrinos EOS Inputs And Chemical Potentials](gems/neutrinos/eos-inputs-and-chemical-potentials.md) | Six-output EOS callback, mu_e/muhat, munu, underflow. | muhat, mu_e, munu, NRPyLeakage_Q_npmass, gradual underflow |
| [Nucleon Blocking And EOS Conventions](gems/neutrinos/nucleon-blocking-and-eos-conventions.md) | Density-derived blocking, expm1 overlaps, DD2 tests. | NRPyLeakage_nucleon_blocking.h, BNS_NURATES, DD2, ILEAS, FDINT |
| [Neutrinos Implementation Flow](gems/neutrinos/implementation-flow.md) | NRPyLeakage build list, link sets, per-file C flows. | NRPyLeakage_rate_helpers.h, EnsureFinite, PathOfLeastResistance |
| [Neutrinos Generator Provenance](gems/neutrinos/generator-provenance.md) | Ancestral NRPy+ notebooks, tmp_* CSE, C corrections. | Tabulated_EOS_IllinoisGRMHD, tmp_0, NRPyLeakage_ZL_Q_npmass, Fukushima |
| [CompOSE EOS Conversion And Regularization](gems/neutrinos/compose-eos-conversion-and-regularization.md) | Offline SRO-141 converter, preflight, CompOSE decode. | compose_to_grhayl.py, sro-sly4-sna-141-regularized-v1, eoscompose.h5, Q3 |
| [CompOSE EOS Leakage Callback](gems/neutrinos/compose-eos-leakage-callback.md) | Runtime (rho,Ye,T)->(T,nb,Yq) map, 6 outputs, checks. | m_ref, Y_q, index_thermo, index_yi, EOSmaker, mu_n, mu_p |
| [Neutrinos Tests And Reference Data](gems/neutrinos/tests-and-reference-data.md) | nrpyleakage_main.h, SLy4 replays, table-free physics. | unit_test_nrpyleakage_physics, optically_thin_gas, constant_density_sphere |
| [M1 radiation](gems/radiation-m1.md) | Grey neutrino moment evolution and host workflow. | Radiation, M1, ghl_m1.h |
| [M1 headers and build](gems/radiation-m1/api-build-boundary.md) | Installed headers and private implementation files. | ghl_radiation.h, Radiation/Neutrinos |
| [M1 comparisons](gems/radiation-m1/compatibility-evidence.md) | Discrete comparisons and reference exceptions. | THC_M1, pressure covariance |
| [M1 host responsibilities](gems/radiation-m1/host-integration-and-downstream.md) | Mesh operations, source inputs and feedback. | finite volume, source stage |
| [M1 equations](gems/radiation-m1/m1-3plus1-radiation-equations.md) | Eulerian moments, coordinate fluxes and stress-energy. | ADM, Pij, ghl_m1_stress_energy.h |
| [Comoving radiation](gems/radiation-m1/m1-comoving-moments-and-source-projection.md) | Fluid-frame moments and force projection. | Hn, HU, W |
| [M1 diagnostics](gems/radiation-m1/m1-diagnostics-and-verification.md) | Source paths, repairs and solver diagnostics. | ghl_m1_neutrino_diagnostics |
| [M1 exchange](gems/radiation-m1/m1-exchange-equations.md) | Physical increments and matter normalization. | n_b_cons, dL_rad_cc |
| [Radiation fluxes](gems/radiation-m1/m1-finite-volume-and-face-flux.md) | Physical and numerical flux assembly. | ghl_calculate_Rusanov_flux |
| [Minerbo closure](gems/radiation-m1/m1-four-dimensional-minerbo-closure.md) | Fluid-frame pressure and admissibility. | comoving_minerbo, xi, chi, Brent, Eulerian fallback |
| [Blended Rusanov](gems/radiation-m1/m1-four-point-blended-rusanov.md) | Limiter, opacity suppression and conservative correction. | minmod_theta, mindiss |
| [M1 face geometry](gems/radiation-m1/m1-geometry-and-wave-speed-policy.md) | Propagation speeds and proper distances. | metric light cone, thin limit |
| [M1 host stages](gems/radiation-m1/m1-host-stage-and-volume-weighted-integration.md) | Prepared face inputs and species scheduling. | IMEX, V_cell, V_face |
| [M1 Newton solve](gems/radiation-m1/m1-implicit-newton-and-failure-policy.md) | Frozen E/F and coupled E/F/N residuals. | Jacobian, line search, substeps |
| [M1 neutrino sources](gems/radiation-m1/m1-neutrino-source-equations.md) | Interaction and densitized geometry terms. | Gamma_N, explicit RHS |
| [Neutrino number current](gems/radiation-m1/m1-number-current-and-transport.md) | Comoving number and flux normalization. | n_com, number flux |
| [M1 public functions](gems/radiation-m1/m1-public-api-quick-reference.md) | Initialization, closure reuse and dense linear solves. | ghl_m1_initialize, LU |
| [Realizability](gems/radiation-m1/m1-realizability-repair.md) | Energy admission, flux rescale and number floor. | epsilon_c, E_floor, N_floor |
| [M1 source updates](gems/radiation-m1/m1-source-update-branches-and-rollback.md) | Policy dispatch, acceptance and rollback. | thermalized_number_threshold |
| [Optional diffusion](gems/radiation-m1/m1-thick-limit-and-optional-diffusion.md) | Thick moment and Fick flux. | Jthick, harmonic coefficient |
| [Grey model limits](gems/radiation-m1/neutrino-approximation-limits-and-use-cases.md) | Approximations and applicable observables. | nonthermal spectra |
| [M1 equilibrium](gems/radiation-m1/neutrino-equilibrium-and-rate-semantics.md) | Weak equilibrium and projected moments. | dilute_lte, log_lte, J_eq |
| [Grey neutrino physics](gems/radiation-m1/neutrino-grey-physics-scope.md) | Species, corrections and model limits. | one group, lepton weight |
| [M1 reactions](gems/radiation-m1/neutrino-interaction-channels.md) | Initializer defaults, family and flavor controls. | channel_mask, pair_inverse |
| [M1 collision terms](gems/radiation-m1/neutrino-interaction-closures.md) | Trial-dependent opacity, scattering and derivatives. | NEPS, transported_spectrum, ROS2-W |
| [Electron lepton number](gems/radiation-m1/neutrino-lepton-and-matter-exchange.md) | Signed number and charged-current exchange. | dYe_matter, eta_N_cc |
| [M1 host interface](gems/radiation-m1/neutrino-m1-contract.md) | Inputs, ordering, source bases and failures. | state_transport, state_input |
| [Electron-flavor pairs](gems/radiation-m1/neutrino-pair-source-model.md) | Pair blocking, shared number and grey bremsstrahlung. | inverse_number, log_annihilation |
| [M1 kernel ownership](gems/radiation-m1/neutrino-reuse-strategy.md) | Shared transport and species-specific physics. | Radiation, Neutrinos |
| [Neutrino state](gems/radiation-m1/neutrino-species-state-and-scope.md) | Evolved variables and heavy grouping. | nue, anue, nux |
| [M1 rate provider](gems/radiation-m1/rate-provider-contract.md) | Material assembly, EOS adapter and cache recovery. | eos_generation, last_recovery |
| [M1 tests and fixtures](gems/radiation-m1/tests-and-fixtures.md) | Transport and interaction reference data. | M1_FIXTURE_DIR, NEUTRINO_FIXTURE_DIR, NEPS_FLAVOR |
| [Face And Stencil Conventions](gems/reconstruction/face-and-stencil-conventions.md) | Left-face vs centered two-face stencils, read-only dox. | Reconstruction.dox, Ur, Ul, var_datar, var_datal, stencil |
| [PLM Limiters](gems/reconstruction/plm-limiters.md) | Minmod, MC, and superbee piecewise-linear limiters. | ghl_minmod, ghl_mc_reconstruction, ghl_superbee_reconstruction, PLM |
| [PPM Flow](gems/reconstruction/ppm-flow.md) | Colella-Woodward PPM steepening, flattening, pressure. | ghl_ppm_reconstruction, steepen, flatten, ghl_compute_ftilde, ftilde, PPM |
| [WENO-z Method](gems/reconstruction/wenoz-method.md) | Fifth-order WENO-z smoothness indicators and weights. | ghl_wenoz_reconstruction, WENO-z, smoothness indicator |
| [Reconstruction Tests And Reference Data](gems/reconstruction/tests-and-reference-data.md) | PLM/PPM/WENO-z unit tests and ET_Legacy binaries. | unit_test_PLM_reconstruction, unit_test_WENOZ_reconstruction |
| [GRHayLib Cactus Build](implementations/grhaylib-cactus-build.md) | GRHayLib thorn symlinks, CCL build, CarpetX note. | implementations/GRHayLib, interface.ccl, make.code.defn, CarpetX |
| [GRHayLib Runtime Parameters](implementations/grhaylib-runtime-parameters.md) | GRHayLib param.ccl, schedule.ccl, global EOS/params. | param.ccl, schedule.ccl, GRHayLib_initialize, GRHayLET |
| [GRHayLib Verification](implementations/grhaylib-verification.md) | Static parity limits vs Cactus build/runtime proof. | GRHayLib verification, Cactus build |
| [Unit Test Catalog](tests/unit-test-catalog.md) | Index of C unit tests and Python CompOSE tests. | unit_test_, Unit_Tests/compose |
| [Data Generators And Helpers](tests/data-generators-and-helpers.md) | Data generators, shared test helpers, sample table. | Unit_Tests/data_gen, ghl_test_helpers, ghl_pert_test_fail, randomize |
| [Runner And Build Outputs](tests/runner-and-build-outputs.md) | .github/run_tests.sh, TestData fetches, EXIT cleanup. | run_tests.sh, TestData, EXIT trap |
| [Reference Data And Test Drivers](tests/reference-data-and-test-drivers.md) | Perturbation tolerances, binary replay, driver rules. | ghl_pert_test_fail, TestData |
| [HDF5 Sample Tables](tests/hdf5-sample-tables.md) | Tracked Hempel SFHo, generated simple_table.h5, SLy4/LS220. | simple_table.h5, SLy4, LS220, HDF5 table |
| [ET Legacy Comparison](tests/et-legacy-comparison.md) | ET_Legacy regression drivers and pinned TestData ref. | et-legacy-testdata-ref, ET_Legacy |
| [Expected Failure And Error Keys](tests/expected-failure-and-error-keys.md) | unit_test_code_error.c keys 0..90 and error paths. | unit_test_code_error, error keys, ghl_error_codes_t |
| [Unit Test Coverage And Gap Matrix](tests/unit-test-coverage-and-gap-matrix.md) | Module-by-module test coverage and unverified gaps. | coverage matrix, test gaps, untested paths, no-HDF5 |
