#!/usr/bin/env bash
# Independent build+run for the NEPS reference replay harness.
# Builds in /tmp and replays the production coefficient API.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
BUILD="${NEPS_BUILD:-$(mktemp -d "${TMPDIR:-/tmp}/grhayl-neps-reference.XXXXXX")}"
FLAVOR="${NEPS_FLAVOR:-nux}"
RESULTS="${NEPS_RESULTS:-$BUILD/reference-results-$FLAVOR.json}"
ghl_lib="${NEPS_GHL_LIB:-$REPO/build/lib}"
mkdir -p "$BUILD"

case "$FLAVOR" in
    nue) species=0 ;;
    anue) species=1 ;;
    nux) species=2 ;;
    *) printf 'Unknown NEPS flavor: %s\n' "$FLAVOR" >&2; exit 2 ;;
esac
fixture_dir="${NEPS_FIXTURE_DIR:-$REPO/../TestData/radiation}"
fixture="neps_${FLAVOR}_independent.bin"
generator_metrics=""
if [[ ${NEPS_REGENERATE:-0} == 1 ]]; then
    g++ -O3 -std=c++17 -shared -fPIC "$HERE/neps_reference_kernel.cpp" \
        -o "$BUILD/neps_reference_kernel.so"
    OPENBLAS_NUM_THREADS=1 python3 "$HERE/generate_reference.py" "$BUILD"
    fixture_dir="$BUILD"
    generator_metrics="$BUILD/generator_metrics.json"
fi

if [[ -n ${NEPS_GHL_DSO:-} ]]; then
    link=("$NEPS_GHL_DSO")
else
    link=(-L"$ghl_lib" -Wl,-rpath,"$ghl_lib" -lghl)
fi
gcc -O2 -std=c99 -Wall -Wextra -DNEPS_REFERENCE_SPECIES="$species" \
    -I"$ghl_lib/../include/ghl" \
    -I"$REPO/GRHayL/include" -I"$REPO/GRHayL/Radiation/Neutrinos" \
    "$HERE/unit_test_neps_reference.c" \
    "${link[@]}" -lm -o "$BUILD/unit_test_neps_reference"
"$BUILD/unit_test_neps_reference" "$fixture_dir/$fixture" "$BUILD/replay_metrics.json"

python3 - "$BUILD" "$RESULTS" "$FLAVOR" "$generator_metrics" <<'PY'
import json, sys, platform, subprocess
build, results, flavor, generator_metrics = sys.argv[1:]
gen = json.load(open(generator_metrics)) if generator_metrics else None
rep = json.load(open(f"{build}/replay_metrics.json"))
out = {
  "purpose": "Independent NEPS reference replay: production map data "
             "vs pinned vendor kernel with independent triangular integration.",
  "flavor": flavor,
  "policy": {
    "accuracy": "measured values reported; no accuracy gate has requester/project/reference authority",
    "structural": "signs, number conservation, realizability-after-safeguard, domain failure, disabled fallback are contract booleans",
    "no_hashes_or_source_manifests": True,
    "immutable_citations": [
      "https://github.com/jaykalinani/nuX/tree/80dbfa9a819a21bd217c6c1ab250346947e921d6/nuX_NuRates/src",
      "https://arxiv.org/html/2412.04570v2"
    ]
  },
  "environment": {"python": platform.python_version(), "platform": platform.platform(),
                  "gcc": subprocess.run(["gcc", "-dumpfullversion"], capture_output=True, text=True).stdout.strip()},
  "generator": gen,
  "replay": rep,
}
json.dump(out, open(results, "w"), indent=2)
print("wrote", results)
PY
