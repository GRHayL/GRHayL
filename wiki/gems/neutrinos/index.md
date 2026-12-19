# Neutrinos

> Router for NRPyLeakage neutrino opacities, source terms, luminosities, optical depths, local material rates, optional interactions, CompOSE EOS adaptation, and reference tests.

| Page | Go here when... |
| --- | --- |
| [Neutrinos API And Data](api-and-data.md) | You need radiation structures, interaction selection, material-rate v1, units, errors, or the EOS call boundary. |
| [Physics Model And Sources](physics-model-and-sources.md) | You need default leakage, why each interaction matters in mergers, the model limits, or Valencia projections. |
| [Optional Interaction Physics](optional-interaction-physics.md) | You need coherent scattering, recoil, shifted capture, nucleon decay, or local pair exchange. |
| [EOS Inputs And Chemical Potentials](eos-inputs-and-chemical-potentials.md) | You need the six-output tabulated EOS callback mapping, `mu_e`/`muhat` MeV conventions, `munu` vs. `mu_e-muhat`, or gradual-underflow requirements. |
| [Nucleon Blocking And EOS Conventions](nucleon-blocking-and-eos-conventions.md) | You need `NRPyLeakage_nucleon_blocking.h`, density-derived kinetic degeneracies, `expm1` overlap algebra, Kirchhoff reaction pairing, or the dense-matter limitations. |
| [Implementation Flow](implementation-flow.md) | You need the `GRHayL/Neutrinos/NRPyLeakage/` build list, installed headers, or legacy channel masks, recoil factor ordering, or pair number conversion and errors. |
| [Generator Provenance](generator-provenance.md) | You need the ancestral NRPy+ notebooks, `tmp_*` common-subexpression origin, hand-applied C corrections, FDINT/ILEAS attribution, or scattering table provenance. |
| [CompOSE EOS Conversion And Regularization](compose-eos-conversion-and-regularization.md) | You need offline StellarCollapse HDF5 conversion, the `sro-sly4-sna-141-regularized-v1` profile, table preflight checks, or raw vs. generated CompOSE decoding. |
| [CompOSE EOS Leakage Callback](compose-eos-leakage-callback.md) | You need runtime `(rho, Y_e, T)` to `(T, n_b, Y_q)` mapping, chemical-potential zero points, safe six-output callback rules, or CompOSE validation steps. |
| [Neutrinos Tests And Reference Data](tests-and-reference-data.md) | You need SLy4 replays, standalone test commands, reference files, or coverage checks by build configuration. |

Back to [GRHayL Gems](../index.md).
