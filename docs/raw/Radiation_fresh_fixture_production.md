# Fresh THC_M1 fixture production record

This page records the scoped fresh-THC_M1 production campaign behind the
Radiation M1 retained fixtures and its evidence limits. The removed
historical package had no verifiable producer-to-payload binding.
The accepted replacement was produced from fresh THC_M1 executions for all
six operation groups: pointwise, instantaneous source, covariant stress-energy,
Rusanov, four-point transport, and the standalone Jthick scalar. The current replay reads thirteen raw `radiation/*.bin`
members from `GRHayL/TestData`. The original campaign included an additional
file of identical-input controls for varying-volume transport. The runner downloads those members at the full commit selected by
`.github/radiation-testdata-ref` and prepares them by default; the `run_m1`
action forwards its optional `fixture-dir` input to the runner as
`M1_FIXTURE_DIR` and performs no acquisition of its own. A nonempty
`fixture-dir` (or
`M1_FIXTURE_DIR` for the ordinary runner) instead replays a supplied raw or
gzip directory and skips downloads entirely.
The external producer-evidence archive's `fixture/README.md` maps every payload
to the captured producer records and exporter. Its manifest covers 14 payloads
and includes Jthick.
The published fixture families, producer, regeneration route, and binary layout
are described by `docs/radiation/PROVENANCE.md` in `GRHayL/TestData` at the revision
pinned in `.github/radiation-testdata-ref`.

## Scoped execution

The builds compiled Radiation and its required Core/Rusanov support, the
specific THC_M1 fragments, and the five fixture-consuming unit executables.
No Einstein Toolkit or whole-toolkit build was run. The pointwise, source, and
Jthick campaigns used the offline verifier executables captured in the
evidence archive's base snapshot. CL-04 stress-energy used the compiled
`assemble_rT` direct route. Rusanov used
the THC_M1 closure/face-flux fragments and recorded offline producer inputs.
Transport used the frozen `run_transport.py` captured in the evidence archive
because the current script adds a profile and changes the historical input
inventory. The fresh transport receipt records 63,504 constant-volume
agreements, 21,384 varying-volume agreements, and 42,120 varying-volume
differences. Those counts are the campaign audit's own outcomes: the exporter
retained every unique input pair, removing only exact duplicates (6,120 constant,
1,512 varying), so the stored varying-volume corpus includes pairs the audit
counted as differences.

The standalone producer evidence archive contains each campaign's completed
receipt, executable command, consumed input stream, raw THC_M1 output, source
snapshot, and exporter. The Rusanov receipts capture both the legacy and
current API runs; the Jthick command receipt captures a rerun of the THC_M1
helper. The package auditor reads each payload in full and verifies its
grammar, operation, policy, record count, and payload-only digest. Source files
are identified by their captured snapshots, not by stored source hashes.

## Regeneration

A regeneration package rebuilds the standalone producers from the frozen source
snapshots, re-executes the recorded inputs, and compares every newly exported
payload byte for byte with the original decompressed payloads; all 14 were
identical in the verification run. Exact agreement is platform-specific
evidence, and the package has not yet been uploaded to a public release. See `docs/radiation/PROVENANCE.md` in TestData for the files used by the current runner.

## Replay and limits

The package auditor passed for 14 payloads and 123,702 records. The original publication stored their binary streams in gzip files.
The current replay reads the selected streams directly as raw binary files. The GRHayL fixture
reader accepts the binary files while retaining text support for parser
checks.

The CI action runs the ordinary pinned download route by default: no
`fixture-dir` input is required. A nonempty `fixture-dir` instead selects the
supplied raw or gzip package and skips downloads. The runner supplies raw
members to the test executables on both routes, and external acquisition fails
rather than silently omitting replay if the pinned revision is unavailable.
The `.github/run_tests.sh m1` route refreshes all named `.bin` members from
raw.githubusercontent.com at the revision in `.github/radiation-testdata-ref`
on every run and prepares them in a private `${TMPDIR:-/tmp}` directory
removed by its EXIT cleanup. Supplying `M1_FIXTURE_DIR` bypasses downloads and
replays the supplied raw or gzip package, preserving caller inputs.
Local preparation and replay do not establish a remote CI pass.
These fixtures establish the named discrete operations, not Cactus host
evolution or continuum validation.
