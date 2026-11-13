# NRPyLeakage Generator Provenance

## Purpose

This page routes questions about where NRPyLeakage's generated C came from,
why its formula blocks contain `tmp_*` variables, and how ancestral generator
evidence relates to current GRHayL. For callable behavior, use the current
[implementation flow](implementation-flow.md), public headers, build manifest,
and tests. The external tutorial repository is provenance and derivation
evidence, not current GRHayL source authority.

External claims below describe the tutorial repository and its saved notebook
contents. The linked `master` branch can move. The durable physics and
generation facts needed by GRHayL readers are therefore summarized locally;
recheck upstream contents before attempting regeneration.

## Authority Boundary

The Python/NRPy+ generator is not present under
[`GRHayL/Neutrinos/`](../../../GRHayL/Neutrinos/). It lives in Leo Werneck's
`Tabulated_EOS_IllinoisGRMHD` repository, alongside generated standalone and
Einstein Toolkit implementations. That repository explains the symbolic
expressions and generation process behind GRHayL's code, but it does not define
GRHayL's present API, error handling, build inclusion, units header, or tests.

Use this authority order:

1. Current GRHayL C, headers, manifests, and tests are ground truth for code
   that builds and runs here.
2. The external implementation notebook is direct evidence for the symbolic
   construction and original generation flow.
3. The external formulation and validation notebooks are derivation and
   cross-check evidence. They do not prove current behavior.
4. The external checked-in C is ancestral comparison evidence. Do not replace
   current GRHayL files with it or assume rerunning the notebook reproduces
   current files byte-for-byte.

## Notebook Roles

### Formulation

`Tutorial-Neutrino_leakage-Formulation.ipynb` is the physics derivation. It
develops the leakage model from GRMHD source terms through:

- beta processes, electron-positron pair annihilation, transverse plasmon
  decay, and nucleon-nucleon bremsstrahlung;
- neutrino absorption and scattering opacities, optical depths, and diffusion
  times;
- free, diffusion-limited, and effective number/energy rates; and
- the final lepton-number source `R` and cooling source `Q`.

It also discusses neutrino pressure, which is broader than the current GRHayL
NRPyLeakage build boundary. Use it to recover the meaning and
derivation of expressions, not to infer an additional GRHayL API.

### Symbolic Implementation And C Generation

`Tutorial-Leakage_Scheme-Implementation.ipynb` is the generator source. It:

- imports the vendored `nrpy_core` modules, SymPy, and Astropy constants;
- declares interaction switches, physical constants, and unit conversions;
- builds Fermi-Dirac approximations of orders zero through five as symbolic
  expressions;
- constructs free emission/cooling rates for the four processes, neutrino
  number and energy densities, scattering and absorption opacities, diffusion
  times, effective rates, and `R_source`/`Q_source`;
- obtains C expressions through `outputC.outputC`, writes C functions through
  `outputC.outCfunction`, and uses `optical_depth_helpers` for the
  path-of-least-resistance update; and
- emits generated C and a header; in Einstein Toolkit mode it places
  `make.code.defn` beside them under `src/` and writes the CCL files at the
  thorn root.

The notebook's geometric-unit construction uses
`M = M_sun`, `L = G M / c^2`, `time = L / c`, `D = M / L^3`,
`R = D / time`, and `Q = c^2 D / time`, with `Q` converted to
`MeV / (cm^3 s)`. Current numeric constants and conversions remain owned by
[`ghl_nrpyleakage.h`](../../../GRHayL/include/ghl_nrpyleakage.h); do not copy
numbers from the notebook into current code without a source-level review.

### ZelmaniLeak Numerical Walkthrough

`Tutorial-Neutrino_leakage-Numerical_implementation.ipynb` is an annotated
walkthrough of the older `ZelmaniLeak` thorn. It describes its Fortran/C++
drivers, leakage and optical-depth routines, interpolation helpers,
deleptonization profile support, neutrino pressure, scheduling, and parameter
checks. It is useful comparative evidence for numerical choices, but it is not
the NRPy+ generator and is not a description of GRHayL's public interface.

### Optically Thin Semi-Analytic Check

`Tutorial-Neutrino_leakage-Optically_thin_semi_analytic_calculation.ipynb` is
an independent validation path. It interpolates a tabulated EOS, evaluates the
optically thin reaction rates, forms `R` and `Q`, and evolves the resulting
homogeneous-fluid electron fraction and energy/temperature system. It helps
interpret the intent of
[`unit_test_nrpyleakage_optically_thin_gas.c`](../../../Unit_Tests/unit_test_nrpyleakage_optically_thin_gas.c),
but it neither generates GRHayL C nor establishes current test pass/fail
behavior.

## Preserved Generation Flow

The generator notebook has a `generate_ET_thorn` switch. Its saved code derives
the module name and output directory from that switch:

- false: `standalone/NRPyLeakage/`;
- true: `standalone/NRPyLeakageET/src/` for generated C, its header, and
  `make.code.defn`; `param.ccl`, `schedule.ccl`, and `interface.ccl` are written
  one directory above `src/`.

At initialization, the notebook recursively removes and recreates its selected
`standalone/<module>` output directory. Run it only in a disposable clone and
review the selected mode before execution.

The notebook's final driver invokes generators in this order:

1. Fermi-Dirac integral function;
2. low-level combined source-term/opacity functions for NRPy and HARM constant
   sets;
3. the combined driver that selects a constant set;
4. a grid-level optical-depth function;
5. low-level opacity functions for both constant sets;
6. the opacity driver;
7. the generated header; and
8. in Einstein Toolkit mode, parameter, schedule, interface, and build files.

The tutorial repository contains these checked-in output
families:

- `standalone/NRPyLeakage/` contains the standalone header, Fermi function,
  combined source/opacity driver and NRPy/HARM kernels, opacity driver and
  NRPy/HARM kernels, and optical-depth routine.
- `NRPyLeakageET/src/` contains the integrated Einstein Toolkit thorn sources,
  including analogous generated kernels, path-of-least-resistance code, and
  luminosity code.

These checked-in directories matter because the notebook's saved
output path and checked-in outputs do not form a single turnkey regeneration
contract. The repository supplies no pinned Python environment or
lockfile for the notebooks. Regeneration can therefore vary with SymPy,
Astropy, NRPy+, and notebook state.

## Why Generated C Uses `tmp_*`

`nrpy_core/outputC.py` enables common-subexpression elimination by default,
uses the variable prefix `tmp`, and calls SymPy `cse` with numbered symbols
beginning at `tmp_0`. The implementation notebook passes the complete output
set for a kernel to `outputC.outputC`, so repeated algebra is hoisted into
ordered `const` temporaries before final assignments.

The external tutorial's `nrpy_core/outputC.py` remains the direct evidence for
these defaults. Flux_Source now uses NRPy 2 through its separate
[Python generator](../../../GRHayL/Flux_Source/generate_flux_source.py); its
temporary names do not establish NRPyLeakage's original generator settings.

The `tmp_*` names therefore have no physics meaning. They are compiler-style
common subexpressions. Their numbering and grouping depend on symbolic input,
output ordering, SymPy/NRPy+ processing, and generator version. Read the named
symbolic expressions in the implementation notebook or the named outputs at
the end of a current C block; do not document a stable meaning for an
individual `tmp_N`.

## Relationship To Current GRHayL

The current build manifest
[`GRHayL/Neutrinos/NRPyLeakage/make.code.defn`](../../../GRHayL/Neutrinos/NRPyLeakage/make.code.defn)
lists these adapted C files:

- [`NRPyLeakage_Fermi_Dirac_integrals.c`](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_Fermi_Dirac_integrals.c)
  retains the generated approximation expressions, but GRHayL returns
  `ghl_error_codes_t` and writes through an output pointer instead of exiting
  on an unsupported key.
- [`NRPyLeakage_compute_neutrino_opacities.c`](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities.c)
  and
  [`NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c`](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c)
  preserve recognizable `tmp_*` sequences from the external standalone NRPy
  constant kernels, around a GRHayL EOS/API/error-handling adaptation.
- [`NRPyLeakage_compute_neutrino_luminosities.c`](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_compute_neutrino_luminosities.c)
  preserves a generated formula block visible in the external
  `NRPyLeakageET_compute_neutrino_luminosities_nrpy_constants.c`. No
  corresponding luminosity generator appears among the notebooks, so that
  external C file is the surviving ancestral evidence for this block.
- [`NRPyLeakage_optical_depths_PathOfLeastResistance.c`](../../../GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_optical_depths_PathOfLeastResistance.c)
  extracts the pointwise face-average, neighbor-candidate, and minimum-path
  calculation seen in the external Einstein Toolkit routine into a
  GRHayL struct-based call.
- [`ghl_nrpyleakage_nucleon_blocking.h`](../../../GRHayL/include/ghl_nrpyleakage_nucleon_blocking.h)
  is hand-maintained GRHayL code, not output recovered from the ancestral
  notebooks. Every EOS-dependent routine includes it by `#include`; the
  NRPyLeakage manifest lists only `SRCS` and has no `#! INCS` entry.
- [`ghl_nrpyleakage_rate_helpers.h`](../../../GRHayL/include/ghl_nrpyleakage_rate_helpers.h)
  is also hand-maintained. It centralizes corrected bremsstrahlung, diffusion,
  and heavy-lepton source identities so production and the independent
  analytic checks use the same production helpers.

GRHayL adaptations include different public types and argument shapes,
tabulated-EOS dispatch, HDF5-disabled returns, propagated Fermi/EOS errors,
struct writeback, and finite-value handling. Current constants have one
active NRPy family in
[`ghl_nrpyleakage.h`](../../../GRHayL/include/ghl_nrpyleakage.h). The same
header also retains dormant `NRPyLeakage_ZL_*` macros, but current leakage C
does not reference them. By contrast, the upstream standalone output
contains paired NRPy/HARM kernel families and a runtime selector. GRHayL has no
current runtime NRPy/HARM selector. Review exact source before assuming an
ancestral formula or failure mode survived unchanged.

## Regeneration Rule

No current repo-local command regenerates the complete GRHayL file set. If a formula
must change:

1. edit or reconstruct the named symbolic expression using the external
   implementation notebook and vendored `nrpy_core` as provenance;
2. generate into a disposable directory;
3. compare formulas against the current GRHayL kernel;
4. reapply current GRHayL API, EOS, error, unit, finite-handling, and
   [runtime interaction selection](runtime-interactions.md) contracts;
   and
5. verify the built sources and tests routed by
   [Implementation Flow](implementation-flow.md) and
   [Tests And Fixtures](tests-and-fixtures.md).

Do not treat generated C replacement as a mechanical copy operation.

### Hand-Applied Corrections To The Adapted C

Some formula corrections were applied directly to the checked-in C because no
maintained repo-local producer exists. The ancestral symbolic sources were not
re-run and are not synchronized with these edits:

- the shared diffusion prefactor is `6.0/NRPyLeakage_c_light`, keeping the
  suppression ratio in cgs;
- nucleon-nucleon bremsstrahlung carries `rho_cgs*rho_cgs`;
- each emission routine computes one heavy-lepton free energy rate, the local
  `Q_free_nux`, and uses it in both the `nux` numerator and its own inverse
  loss time;
- the order-zero Fermi-Dirac integral uses the stable `log1p` form;
- nucleon blocking derives common-mass kinetic degeneracies from `rho`, `T`,
  `X_n`, and `X_p`, then evaluates bounded same-energy transition populations
  with an algebraic overlap identity; and
- charged-current emission and ordinary-absorption moments use the common
  reaction shift `q = muhat - T*(eta_n-eta_p)`, opposite particle-threshold
  orientations, and algebraic shifted moments from a single spectral parent.
  The paired construction enforces its Kirchhoff relation while retaining the
  existing grey representative-energy treatment of final-state lepton
  blocking.

Treat the current C as authority for these expressions. Regenerating from an
ancestral notebook would reintroduce the uncorrected forms, so any future
regeneration must reapply them and compare against
[the physics and EOS contract](physics-and-eos-contract.md).

The optional [weak-magnetism/recoil correction hooks](../../../GRHayL/Neutrinos/NRPyLeakage/WEAK_MAGNETISM.md)
are also hand-applied to the adapted C. Their shared implementation remains
inside NRPyLeakage and must be retained when regenerating ancestral formulas.

### Nucleon-Blocking Sources And Adaptation Boundary

The blocking helper follows the density-derived free-nucleon construction in
A. Ardevol-Pulpillo et al., *MNRAS* 485 (2019), 4754--4787,
[doi:10.1093/mnras/stz613](https://doi.org/10.1093/mnras/stz613), Appendix B,
Eqs. (69)--(71). Appendix C, Eqs. (100)--(109), supplies the cited precedent
for thresholded shifted reaction pairs and the distinction between ordinary
and stimulated absorption used in Kirchhoff pairing. Current GRHayL implements
an algebraic grey reduction of that structure. It does not implement a full
energy-dependent spectral kernel with finite charged-lepton mass, EOS
effective masses, or mean-field single-particle energies.

The helper ports scalar `fdm1h` and `ifd1h` rational fits from Scott Maddox's
[FDINT implementation](https://github.com/scott-maddox/fdint/blob/master/fdint/_fdint.pyx).
FDINT attributes those fits to T. Fukushima's minimax approximations
([half-odd Fermi integrals](https://doi.org/10.1016/j.amc.2015.03.009) and
[inverse Fermi integrals](https://doi.org/10.1016/j.amc.2015.03.015)). The
source header retains FDINT's full BSD-3 notice because coefficients and fit
code were ported.

GRHayL's common density normalization, fraction-ordering, `expm1` overlap, and
equal-population limit are local adaptations. Do not attribute that complete
evaluator to FDINT or ILEAS. The nearby-positive-number subtraction relies on
the exact-subtraction condition described by P. H. Sterbenz,
*Floating-Point Computation*, Prentice-Hall, 1974, Sec. 4.3. These techniques
were chosen to remove the old reference dependence and quotient pole without
adding quadrature, iterative roots, or tables to a leakage hot path.

## Ground Truth References

- Original tutorial and implementation repository:
  https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD
- Physics formulation notebook:
  https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD/blob/master/Tutorial-Neutrino_leakage-Formulation.ipynb
- Symbolic implementation and C-generation notebook:
  https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD/blob/master/Tutorial-Leakage_Scheme-Implementation.ipynb
- ZelmaniLeak numerical implementation walkthrough:
  https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD/blob/master/Tutorial-Neutrino_leakage-Numerical_implementation.ipynb
- Optically thin semi-analytic notebook:
  https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD/blob/master/Tutorial-Neutrino_leakage-Optically_thin_semi_analytic_calculation.ipynb
- Checked-in standalone generated outputs:
  https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD/tree/master/standalone/NRPyLeakage
- Checked-in Einstein Toolkit implementation and generated kernels:
  https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD/tree/master/NRPyLeakageET/src
- NRPy+ support used by the generator, including `outputC.py` and
  `optical_depth_helpers.py`:
  https://github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD/tree/master/nrpy_core
