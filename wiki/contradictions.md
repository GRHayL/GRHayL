# Contradictions

> Register of active contested and stale GRHayL KB claims. · Status: confirmed

Active source discrepancies and unreconciled drift are tracked below. Recording an entry documents current code versus documentation or workflow behavior without implying a source patch.

## Rules

- Follow [KB Rules](SCHEMA.md#contradiction-rules): keep only `contested` and `stale` claims in `## Register`, paired with `### CONTR-XXXX` subsections and literal inline markers (`Claim status: contested; contradiction: CONTR-0009.` or `stale`) on every affected leaf.
- Look up one entry with `rg -n -F '| CONTR-0011 |' wiki/contradictions.md` and read its `### CONTR-XXXX` subsection.
- Retire resolved entries in the resolving commit once affected leaves are reconciled and all `#contr-*` links are removed. Retired IDs: CONTR-0001, CONTR-0002, CONTR-0003, CONTR-0004, CONTR-0005, CONTR-0006, CONTR-0007, CONTR-0008, CONTR-0009, CONTR-0010.

## Register

| ID | Claim status | Affected pages | Summary |
| --- | --- | --- | --- |
| CONTR-0011 | contested | [Metric ADM](core/metric-adm.md) | Invalid ADM data leave no usable inverse. The void entry points cannot require host recovery. |
| CONTR-0012 | contested | [Recon](gems/reconstruction/tests-and-reference-data.md); [ET](tests/et-legacy-comparison.md) | ET_Legacy reconstruction generator writes perturbed input unused by replay; outputs external. |

### CONTR-0011

- Competing sources & authority: Physical ADM callers need a positive-definite spatial metric. The void initializers preserve supplied components and mark invalid derived data with `NAN`. Only the conformal wrapper warns. The host must distinguish derivative data from physical geometry and repair or reject invalid geometry before use.
- Recheck trigger: edits to `GRHayL/GRHayL_Core/initialize_metric.c`, `enforce_detgij_and_initialize_ADM_metric.c`, or `Unit_Tests/unit_test_grhayl_core_test_suite.c`.
- Resolution check: inspect both metric initializers and verify either checked error returns on nonpositive determinants or an explicit documented and tested recovery rule.

Evidence (descriptive behavior): `initialize_metric.c::ghl_initialize_metric`; corroboration: `enforce_detgij_and_initialize_ADM_metric.c::ghl_enforce_detgtij_and_initialize_ADM_metric`.

### CONTR-0012

- Competing sources & authority: `Unit_Tests/data_gen/unit_test_data_ET_Legacy_reconstruction.c` writing perturbed input data versus `Unit_Tests/unit_test_ET_Legacy_reconstruction.c` never reading that perturbed input while relying on externally supplied trusted and perturbed outputs. Test C files decide actual replay behavior; [ET Legacy Comparison](tests/et-legacy-comparison.md) is `contested` while [Reconstruction Tests And Reference Data](gems/reconstruction/tests-and-reference-data.md) stays `confirmed`.
- Recheck trigger: edits to `Unit_Tests/data_gen/unit_test_data_ET_Legacy_reconstruction.c` or `Unit_Tests/unit_test_ET_Legacy_reconstruction.c`.
- Resolution check: inspect both files and verify either that replay consumes the generated perturbed input or that unused generation code is removed and output provenance is documented.

Evidence (descriptive behavior): `unit_test_ET_Legacy_reconstruction.c`; corroboration: `unit_test_data_ET_Legacy_reconstruction.c`.
