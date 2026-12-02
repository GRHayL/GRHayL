# Test-only vendored nuX NEPS reference headers

These headers are byte-unmodified copies from the pinned, immutable nuX
upstream tree, retained for the test-only independent reference in this
directory. They are not production code, are not linked into libghl, and no
GRHayL production source or build includes them.

Upstream immutable citations (commit-pinned URLs; no stored hashes per
AGENTS.md policy):

- Tree root: <https://github.com/jaykalinani/nuX/tree/80dbfa9a819a21bd217c6c1ab250346947e921d6/nuX_NuRates/src>
- `bns_nurates.hpp`, `constants.hpp`, `functions.hpp`, `kernel_nes.hpp` are
  files under that tree.
- Upstream license: GNU Lesser General Public License v3, verbatim copy in
  `LICENSE.nuX.md` from the same pinned tree
  (<https://github.com/jaykalinani/nuX/blob/80dbfa9a819a21bd217c6c1ab250346947e921d6/LICENSE>).
- Physics derivation reference: Chiesa et al. 2025,
  <https://arxiv.org/html/2412.04570v2>.

Only the massless-electron, isotropic-kernel (l=0) NEPS in/out kernels and
their Fermi-Dirac integral and constant support are used, through
`../neps_reference_kernel.cpp`.
