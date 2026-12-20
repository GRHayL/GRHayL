# StellarCollapse Table Adapter

> HDF5 dataset reading and conversion for `ghl_eos_table_stellarcollapse`, producer chemical-potential energy references, the offline CompOSE regularized-table interface, and the offline StellarCollapse table cleaner. · Status: confirmed
> Up: [Equation Of State (EOS)](index.md)

## Summary

`GRHayL/EOS/Tabulated/stellarcollapse/` implements the sole native tabulated EOS reader (`ghl_eos_table_stellarcollapse`), reading HDF5 datasets via `NRPyEOS_hdf5_helpers.*` into a temporary adapter struct and mapping them into `ghl_eos_parameters`. Reading a StellarCollapse HDF5 file does **not** establish the producer's nucleon chemical-potential energy reference (`SLy4` legacy SNA/NSE, CompOSE SRO-141, and EOSmaker SFHo differ). Offline `tools/compose/compose_to_grhayl.py` emits this same HDF5 format without changing C runtime dispatch, and offline `tools/stellarcollapse/adjust_and_clean_table.py` rewrites a producer's StellarCollapse table in the same format, with energy and entropy strictly increasing in temperature and causal `cs2`.

## Detail

### HDF5 Helper Layer And Temporary Adapter Conversion

- **Generic HDF5 helpers (`NRPyEOS_hdf5_helpers.c`, `.h`):** open named datasets on an open HDF5 handle, verify scalar or vector sizes and ordered field extents, allocate buffers, read integer or double arrays, and close handles without knowing StellarCollapse semantics.
- **Reader & cleanup (`stellarcollapse/NRPyEOS_stellarcollapse.c`, `.h`):** defines the dataset-name list, initializes output to `NULL`, frees partial reads on error, reads scalar dims, `energy_shift`, optional 1-element `have_rel_cs2`, uniform increasing grid axes, and table quantities into a temporary struct freed by `NRPyEOS_stellarcollapse_free_table`.
- **Conversion (`stellarcollapse/NRPyEOS_stellarcollapse_to_ghl.c`):** rechecks dimension/count representability, allocates the six GRHayL arrays (freeing and nulling all six on allocation failure), converts density-grid and `energy_shift` units, and maps StellarCollapse slots into `NRPyEOS_keys`. The derivative datasets `dedt`, `dpderho` and `dpdrhoe` supply the temperature derivative of specific energy, the pressure derivative at fixed density with respect to specific energy, and the pressure derivative at fixed specific energy with respect to density, respectively. Remaining unit conversions, enthalpy tabulation, and sound-speed adjustment run in `NRPyEOS_read_table_set_EOS_params.c`. Excluded under `configure --disable-hdf5`.

Evidence (descriptive behavior): `NRPyEOS_stellarcollapse.c::NRPyEOS_stellarcollapse_read_table`; corroboration: `NRPyEOS_stellarcollapse_to_ghl.c` and `NRPyEOS_hdf5_helpers.c`.

### Producer Chemical-Potential Energy References

| Table / component | Nucleon chemical-potential reference | Rest-energy details & consequence |
| --- | --- | --- |
| Legacy `SLy4_3335_rho391_temp163_ye66.h5` (SNA) | Both `mu_n`, `mu_p` referenced to free-neutron rest energy; proton mean field includes negative `n - p` rest gap plus interactions. | Embedded `SNA-skyrme.in` / `read_skyrme_coefficients.f90` / `Skyrme_bulk.f90` set `m_n = 939.56540`, `m_p = 938.27204 MeV` (`Q = 1.29336 MeV`). |
| Legacy `SLy4_3335_rho391_temp163_ye66.h5` (NSE, blended with SNA) | `write_to_table.F90` subtracts one neutron reference (`939.5654133 MeV`) from both full potentials. | Proton mass `938.2720813 - 0.00006 = 938.2720213 MeV` (`Q = 1.293392 MeV`); blended file has no single exact component-independent gap. |
| CompOSE SRO SLy4 table 141 (`sro-sly4-sna-141-regularized-v1`) | Both use common reference `939.5654 MeV`; `muhat = -mu_q` keeps full difference; `mu_e` includes `m_e`. | Header masses `939.5654, 938.2754 MeV` (`1.2900 MeV` gap), while dilute effective mass approaches `938.27204 MeV` (`-0.00336 MeV` residual in mean field). |

In `tools/compose/compose_to_grhayl.py`, `raw["mu_b"]` is already rest-shifted by CompOSE (`manual_v3.00.pdf` Secs. 3.5, 4.2.2): the converter adds `profile.m_n_mev`, subtracts `profile.m_ref_mu_mev`, and writes `mu_p = mu_n - muhat`. Neither raw CompOSE microscopic IDs (`10040/11040` effective-mass ratios, `10050/11050` mean fields) nor legacy HDF5 effective-mass datasets are exposed by NRPyLeakage's six-output callback. Storage energy shifts (`20 MeV/baryon`, `~1.91312955e19 erg/g` in legacy SLy4; `30.051798127348633 MeV/baryon` in regularized SRO-141) are unrelated to chemical-potential references, and EOSmaker's SFHo atomic-mass reference confirms no universal neutron reference exists. For leakage blocking consequences, see [EOS Inputs And Chemical Potentials](../neutrinos/eos-inputs-and-chemical-potentials.md) and [Nucleon Blocking And EOS Conventions](../neutrinos/nucleon-blocking-and-eos-conventions.md).

### Offline CompOSE Regularized-Table Interface

`tools/compose/compose_to_grhayl.py` produces the fixed surrogate profile `sro-sly4-sna-141-regularized-v1` in StellarCollapse HDF5 layout (`have_rel_cs2 = 1`, requiring `clean_sound_speed = false`) with no C runtime dispatch changes; GRHayL's reader loads the standard axes, scalars, and 19 fields while ignoring `grhayl_compose/manifest_json`. Mass/charge closure holds at grid nodes, whereas off-grid trilinear interpolation of `Abar`, `Zbar`, and `Xh` cannot preserve the nonlinear heavy-charge product; NRPyLeakage instead uses the six-output `(muhat, mu_e, mu_p, mu_n, Xn, Xp)` callback and density-derived blocking. See [CompOSE EOS Conversion And Regularization](../neutrinos/compose-eos-conversion-and-regularization.md) and [CompOSE EOS Leakage Callback](../neutrinos/compose-eos-leakage-callback.md).

Evidence (descriptive behavior): `compose_to_grhayl.py`; corroboration: `unit_test_tabulated_eos_compose.c`.

### Offline StellarCollapse Table Cleaner

`tools/stellarcollapse/adjust_and_clean_table.py` writes a new StellarCollapse HDF5 file from a producer's table (EOSmaker/Hempel, SRO, or LS220), which the reader above loads with no C-side changes. GRHayL interpolates `logpress`, `logenergy`, and `entropy` separately and trilinearly. The cleaner measures deviations from the first law and Maxwell relations and repairs the following fields at table nodes.

- **Temperature order** — Stepped isotonic regression (pool-adjacent-violators) on `v - c` makes `entropy` and `logenergy` strictly increasing along each temperature ray. The steps of `c` start at `64 eps_mach max(1, |v_j|, |v_(j+1)|)`. If pooling reduces the spacing below the fitted margin beyond rounding, the cleaner raises the affected steps and refits once. Contiguous multi-node pools form blocks even where a fitted midpoint equals its input. For energy violations with two anchors, the cleaner distributes the excess log-energy change in proportion to `T Delta s`. It limits this fill toward the regression values when doing so restores positive first-law compression stiffness at an adjacent cell center while preserving positive slopes at neighboring centers, resolved energy intervals and positive enthalpy increments. At an edge with one anchor it integrates `Delta E = kappa T Delta s` from that anchor (`kappa = MeV/m_ref`).

Evidence (descriptive behavior): `adjust_and_clean_table.py::_repair_energy`; corroboration: `adjust_and_clean_table.py::_limit_energy_fill`.

- **Branch switches** — In a one-anchor block the cleaner removes raw jumps in linear pressure `P` (stored as `logpress`), `mu_e`, `mu_n`, `mu_p`, and `muhat` across switches and copies `Abar`, `Zbar`, `Xa`, `Xh`, `Xn`, and `Xp` from the adjacent source node `i`. A run moves only if its switches are nonadjacent, every continued pressure is positive, `|ln P - ln P_i|` drops at every moved node, and the maximum absolute deviation of the Euler residual from its median at nodes with unchanged energy on that ray drops. Continuation itself preserves repaired entropy and leaves `dedt` and `dpderho` subject to derivative repair and rest-mass rescaling.

Evidence (descriptive behavior): `adjust_and_clean_table.py::_continue_branches`; corroboration: `adjust_and_clean_table.py::_branch_runs`.

- **Pressure order** — After continuation, `--repair-pressure` fits `logpress` with a minimum step set by the loaded pressure scale and GRHayL's default inverse tolerance. Where the fit erases or reverses a positive density increment, the cleaner raises the pressure at the higher density for that temperature. The raise propagates to higher temperatures only as needed for spacing. If a cell center loses positive fixed-entropy stiffness, the same pressure bound can extend to the next colder node on that branch where the density increment is nonpositive. The cleaner rejects any remaining loss at an affected cell center. Loaded `ln P` increases strictly. Loaded `ln h` can have ties because `1 + eps + P/rho` can round to the same value at adjacent temperatures. G12 reports ties that can make Noble2D's T-from-h inversion depend on its initial guess.

Evidence (descriptive behavior): `adjust_and_clean_table.py::_repair_pressure`; corroboration: `adjust_and_clean_table.py::_pressure_step`.

- **Derivatives** — The cleaner replaces `dedt` where it is nonpositive or any derivative is nonfinite. It recomputes `dpderho` and `dpdrhoe` together for nonfinite derivatives, for the EOSmaker top-row defect, and with `--repair-pressure` in pressure-violation blocks, at nodes raised by the density constraint and at their temperature neighbors. Accepted switches split the pressure ray for violation detection, neighbor selection and slope evaluation. A required replacement without a same-branch pressure secant stops cleaning. At moved nodes the branch correction recomputes `dpdrhoe` using the resulting `dpderho`.

Evidence (descriptive behavior): `adjust_and_clean_table.py::_derivatives`.

- **`munu`:** replaced by `mu_e - muhat` where the two differ by more than the producers' rounding (the LS220 shift, and at branch-switch nodes).
- **Rest-mass reference:** with `--energy-reference remove-shift` (default), `k = 1 - energy_shift/c^2`, `rho' = k rho`, `E' = E/k`, `dedt` and `dpdrhoe` divided by `k`, `dpderho` multiplied by `k`, and `energy_shift = 0`, so `eps' > 0` and `h' > 1`; `keep-shift` uses `k = 1`. The baryon mass `m_ref` (`m_u` or `m_n`) is detected from the Euler relation with the `Y_e m_e c^2` term and written as `mass_factor = k m_ref`. An optional input `mass_factor` must be a hard-linked local numeric dataset with finite values and at least one entry. An unavailable least-squares slope gives JSON null and a reason. Selection still uses the median Euler spreads.

Evidence (descriptive behavior): `adjust_and_clean_table.py::_baryon_mass`; corroboration: `adjust_and_clean_table.py::_read_input`.
- **Sound speed:** `cs2 = B_p/rho'` and `gamma = B_p/P`, with bulk modulus `B = rho' dpdrhoe + (P/rho') dpderho` clipped to `[1e-14 w, (1 - 1e-12) w]` for enthalpy density `w`. The output is always Newtonian, `have_rel_cs2 = 0`, unlike the `have_rel_cs2 = 1` tables of the CompOSE converter.

Evidence (descriptive behavior): `adjust_and_clean_table.py::clean`; corroboration: `tools/stellarcollapse/README.md`.

### StellarCollapse Validation, `manifest_json` And Copied Fields

The cleaner reopens its temporary output and publishes it only if checks G1-G11 pass. The JSON record `/grhayl_stellarcollapse/manifest_json` counts changed entropy and energy nodes, pressure changes from the optional fit, branch moves, `munu` replacements and nodes in each derivative defect set. It gives the largest changes in `entropy`, `ln E`, `ln P`, `munu` and each field moved at branch switches, the locations of the largest entropy and energy changes, the changed energy nodes per temperature row and the input and output residuals. The cleaner recomputes `cs2` and `gamma` everywhere. The `projection` entry gives the lower and upper clamp counts and the maximum relativistic squared sound speed in units of `c^2` before projection. `--check` runs the table checks on a producer's file without writing.

Evidence (descriptive behavior): `adjust_and_clean_table.py::clean`; corroboration: `adjust_and_clean_table.py::check_table`.

Root objects other than the axes, fields, and scalars it writes are copied bitwise, except the `grhayl_nn_c2p` group, whose model was trained on the raw table's variables; without it, `ghl_initialize_tabulated_eos` fails on the cleaned table when `enable_neural_net_c2p` is set (see [Neural-Network Primitive Guess](../con2prim/neural-network-primitive-guess.md)).

Evidence (descriptive behavior): `adjust_and_clean_table.py::_plan_copies`; corroboration: `initialize_eos.c::ghl_initialize_tabulated_eos`.

The NRPyLeakage nucleon densities `N_A rho X_N` of [Nucleon Blocking And EOS Conventions](../neutrinos/nucleon-blocking-and-eos-conventions.md) assume `m_u` per baryon, so on a cleaned table they carry the factor `k m_ref / m_u`. The cleaner records this factor and a second, table-independent factor from NRPyLeakage's density unit constant, and corrects neither. Repairs at extrapolated low-temperature nodes and the inversion limit near zero targets are described in `tools/stellarcollapse/README.md`.

Evidence (descriptive behavior): `adjust_and_clean_table.py::clean`; corroboration: `ghl_nrpyleakage.h::NRPyLeakage_N_A`.

## Sources

- [GRHayL/EOS/Tabulated/NRPyEOS_hdf5_helpers.c](../../../GRHayL/EOS/Tabulated/NRPyEOS_hdf5_helpers.c) - generic HDF5 dataset readers
- [GRHayL/EOS/Tabulated/stellarcollapse/NRPyEOS_stellarcollapse.c](../../../GRHayL/EOS/Tabulated/stellarcollapse/NRPyEOS_stellarcollapse.c) - StellarCollapse reader and dataset names
- [GRHayL/EOS/Tabulated/stellarcollapse/NRPyEOS_stellarcollapse_to_ghl.c](../../../GRHayL/EOS/Tabulated/stellarcollapse/NRPyEOS_stellarcollapse_to_ghl.c) - conversion into `ghl_eos_parameters`
- [GRHayL/EOS/Tabulated/stellarcollapse/make.code.defn](../../../GRHayL/EOS/Tabulated/stellarcollapse/make.code.defn) - adapter manifest
- [tools/compose/compose_to_grhayl.py](../../../tools/compose/compose_to_grhayl.py) - offline SRO-141 regularized converter
- [tools/compose/README.md](../../../tools/compose/README.md) - converter controls and distortion disclosures
- [Unit_Tests/unit_test_tabulated_eos_compose.c](../../../Unit_Tests/unit_test_tabulated_eos_compose.c) - C integration test for converted tables
- [tools/stellarcollapse/adjust_and_clean_table.py](../../../tools/stellarcollapse/adjust_and_clean_table.py) - offline StellarCollapse table cleaner
- [tools/stellarcollapse/README.md](../../../tools/stellarcollapse/README.md) - cleaner equations, options, record, and checks
- [GRHayL/GRHayL_Core/initialize_eos.c](../../../GRHayL/GRHayL_Core/initialize_eos.c) - `ghl_initialize_tabulated_eos` and the optional embedded NN load
- [GRHayL/include/ghl_nrpyleakage.h](../../../GRHayL/include/ghl_nrpyleakage.h) - `NRPyLeakage_N_A` and the `rho_b = m_u*n_b` convention
- [SRO EOS distribution](https://stellarcollapse.org/SROEOS.html) - legacy SNA, NSE, and merged products
- [CompOSE SRO SLy4 table 141](https://compose.obspm.fr/eos/141) - CompOSE table 141 catalog entry
- [CompOSE table 141 raw archive](https://zenodo.org/records/14811397) - published raw table archive
- [CompOSE SRO SLy4 datasheet](https://compose.obspm.fr/download/3D/SRO/SLy4/eos.pdf) - table 141 masses and bounds
- [CompOSE Manual Version 3.01](https://compose.obspm.fr/download/pdf/manual_v3.00.pdf) - Secs. 3.5 and 4.2.2 chemical-potential conventions

## See Also

- Depends on: [Tabulated Table Layout](tabulated-table-layout.md)
- See also: [CompOSE EOS Conversion And Regularization](../neutrinos/compose-eos-conversion-and-regularization.md)
- See also: [EOS Inputs And Chemical Potentials](../neutrinos/eos-inputs-and-chemical-potentials.md)
- See also: [Nucleon Blocking And EOS Conventions](../neutrinos/nucleon-blocking-and-eos-conventions.md)
