# Metric And ADM Helpers

> Core ADM 3-metric initialization, determinant enforcement, 4-metric auxiliary construction, and inline `ghl_metric_helpers.h` vector operations. · Status: contested
> Up: [GRHayL Core](index.md)

## Summary

Core provides `ghl_initialize_metric`, `ghl_compute_ADM_auxiliaries`, `ghl_enforce_detgtij_and_initialize_ADM_metric`, and header-only 3D/4D vector raise/lower and inner-product helpers in `ghl_metric_helpers.h`. `ghl_compute_vec2_from_vec3D` and `ghl_compute_vec2_from_vec4D` return the `double` contraction; the others return `void`. The initializers require physical ADM data for a usable inverse. Callers must check geometry before use.

## Detail

### Metric Initialization, ADM Auxiliaries, And Determinant Enforcement

Claim status: contested; contradiction: CONTR-0011. See [CONTR-0011](../contradictions.md#contr-0011).

- **`ghl_initialize_metric`** copies the supplied lapse, shift and symmetric spatial metric. It checks finite components, a positive lapse with representable inverse square, positive principal minors and a positive signed determinant resolved against the diagonal product. It divides cofactors by the signed determinant and checks the inverse. On failure the raw inputs remain available and `sqrt_detgamma`, `lapseinv`, `lapseinv2` and `gammaUU` become `NAN`. The determinant remains signed when computable.
- **`ghl_compute_ADM_auxiliaries`** assumes a valid ADM metric and constructs the covariant and contravariant spacetime metric.
- **`ghl_enforce_detgtij_and_initialize_ADM_metric`** warns and skips rescaling for invalid ADM inputs. For valid input it rescales the conformal metric by the reciprocal cube root of its positive determinant. A failed conformal determinant or rescaled metric check warns and leaves the original valid ADM metric in place. Both initializers return `void`. Refill invalid geometry before evolution. Assign lapse and metric derivatives directly, since they need no physical inverse.

Evidence (descriptive behavior): `initialize_metric.c::ghl_initialize_metric`; corroboration: `enforce_detgij_and_initialize_ADM_metric.c::ghl_enforce_detgtij_and_initialize_ADM_metric`.

### Header-Only Inline Vector Helpers And Test Coverage

`GRHayL/include/ghl_metric_helpers.h` defines inline routines assuming symmetric metric arrays (reading only the diagonal plus one triangle) with no null, symmetry, or finiteness checks:
- `ghl_raise_lower_vector_4D` and `ghl_raise_lower_vector_3D`: output arrays must **not** alias input vectors because output writes occur while later components still read the input.
- `ghl_compute_vec2_from_vec4D` and `ghl_compute_vec2_from_vec3D`: compute squared vector norms.

`Unit_Tests/unit_test_grhayl_core_test_suite.c` (using `grhayl_core_test_suite_input.bin` from `unit_test_data_grhayl_core_test_suite.c`) directly tests `ghl_compute_vec2_from_vec4D`, `ghl_raise_lower_vector_4D`, and `ghl_enforce_detgtij_and_initialize_ADM_metric` (including inverse products and the invalid volume marker for negative determinant). Direct initialization checks include singular and indefinite metrics, invalid lapse and nonfinite inputs. `ghl_compute_ADM_auxiliaries` is numerically checked indirectly via `unit_test_compute_conservs_and_Tmunu.c`, and no standalone fixed-array check for `ghl_compute_vec2_from_vec3D` exists in the Core suite.

Evidence (descriptive behavior): `ghl_metric_helpers.h::ghl_raise_lower_vector_4D`; corroboration: `unit_test_grhayl_core_test_suite.c`.

## Sources

- [GRHayL/include/ghl.h](../../GRHayL/include/ghl.h) - `ghl_metric_quantities`, `ghl_ADM_aux_quantities`
- [GRHayL/include/ghl_metric_helpers.h](../../GRHayL/include/ghl_metric_helpers.h) - 3D/4D raise/lower and vector-square inline helpers
- [GRHayL/GRHayL_Core/initialize_metric.c](../../GRHayL/GRHayL_Core/initialize_metric.c) - `ghl_initialize_metric`
- [GRHayL/GRHayL_Core/compute_ADM_auxiliaries.c](../../GRHayL/GRHayL_Core/compute_ADM_auxiliaries.c) - `ghl_compute_ADM_auxiliaries`
- [GRHayL/GRHayL_Core/enforce_detgij_and_initialize_ADM_metric.c](../../GRHayL/GRHayL_Core/enforce_detgij_and_initialize_ADM_metric.c) - `ghl_enforce_detgtij_and_initialize_ADM_metric`
- [Unit_Tests/unit_test_grhayl_core_test_suite.c](../../Unit_Tests/unit_test_grhayl_core_test_suite.c) - direct 4D helper and determinant-enforced tests
- [Unit_Tests/data_gen/unit_test_data_grhayl_core_test_suite.c](../../Unit_Tests/data_gen/unit_test_data_grhayl_core_test_suite.c) - Core metric reference generator
- [Unit_Tests/unit_test_compute_conservs_and_Tmunu.c](../../Unit_Tests/unit_test_compute_conservs_and_Tmunu.c) - indirect ADM-auxiliary numerical checks

## See Also

- Depends on: [Shared Parameters And Enums](shared-parameters-and-enums.md)
- Validated by: [Core Tests And Reference Data](tests-and-reference-data.md)
- See also: [Contradictions](../contradictions.md#contr-0011)
- See also: [Variables And Conventions](../physics/variables-and-conventions.md)
