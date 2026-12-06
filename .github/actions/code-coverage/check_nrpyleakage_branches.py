"""Check changed NRPyLeakage branch outcomes across the Clang CI configurations."""

from collections import defaultdict
import json
from pathlib import Path
import re
import subprocess
import sys

from qualify_nrpyleakage import RECOIL, coverage_rules


CONFIGURATIONS = ("enabled", "no-recoil", "disabled")
FOLDED_RECOIL_COMPARISONS = {
    "NRPyLeakage_WM_ga != 1.25",
    "NRPyLeakage_WM_sinthw2 != 0.23",
    "NRPyLeakage_WM_mass_MeV != 939.0",
}
# NRPyLeakage defines its header-local functions with static linkage.
# Exclude prototypes, macros, and data initializers.
HEADER_FUNCTION = re.compile(r"^static[ \t]+[^;{}=]+?\([^;{}]*\)\s*\{", re.MULTILINE)


def in_scope(path):
    return path.startswith((
        "GRHayL/Neutrinos/NRPyLeakage/",
        "GRHayL/include/ghl_nrpyleakage",
        "GRHayL/include/ghl_pair_",
    )) or path in (
        "GRHayL/include/ghl_scaled_positive.h",
        "GRHayL/GRHayL_Core/abort_if_error.c",
    )


def changed_source(base):
    patch = subprocess.check_output(
        ["git", "diff", "--no-ext-diff", "--no-color", "--no-renames", "-U0", base, "--", "GRHayL"],
        text=True,
    )
    path = ""
    changed = defaultdict(set)
    for line in patch.splitlines():
        if line.startswith("+++ "):
            path = line[6:] if line.startswith("+++ b/") else ""
        elif line.startswith("@@ ") and in_scope(path):
            first, count = re.search(r"\+(\d+)(?:,(\d+))? @@", line).groups()
            changed[path].update(range(int(first), int(first) + int(count or 1)))
    # Support running the same check on unstaged standalone changes locally.
    untracked = subprocess.check_output(
        ["git", "ls-files", "--others", "--exclude-standard", "-z", "--", "GRHayL"],
        text=True,
    )
    for path in untracked.split("\0"):
        if in_scope(path) and Path(path).suffix in (".c", ".h"):
            changed[path].update(range(1, len(Path(path).read_text().splitlines()) + 1))
    return changed


def source_path(filename):
    # Paths in the export refer to the runner that compiled the library.
    if "/build/include/ghl/" in filename:
        return "GRHayL/include/" + Path(filename).name
    if filename.startswith("GRHayL/"):
        return filename
    if "/GRHayL/" in filename:
        return "GRHayL/" + filename.rsplit("/GRHayL/", 1)[1]
    return filename


def expects_coverage(path):
    source = Path(path)
    return source.suffix == ".c" or (
        source.suffix == ".h" and HEADER_FUNCTION.search(source.read_text()) is not None
    )


def collect(filename, outcomes):
    report = json.loads(filename.read_text())
    if report["type"] != "llvm.coverage.json.export":
        raise ValueError(f"{filename} is not an LLVM coverage report")
    files = set()
    decisions = 0

    def add(path, location, expansion, branch):
        nonlocal decisions
        decisions += 1
        for side, count in enumerate(branch[4:6]):
            key = path, location, expansion, side
            outcomes[key] = max(outcomes.get(key, 0), count)

    for object_report in report["data"]:
        for source in object_report["files"]:
            path = source_path(source["filename"])
            files.add(path)
            if in_scope(path):
                for branch in source["branches"]:
                    add(path, tuple(branch[:4]), (), branch)
            for expansion in source["expansions"]:
                names = expansion["filenames"]
                location = expansion["source_region"]
                if source_path(names[location[5]]) != path:
                    continue
                for branch in expansion["branches"]:
                    identity = (source_path(names[branch[6]]), *branch[:4])
                    if in_scope(path) or in_scope(identity[0]):
                        add(path, tuple(location[:4]), identity, branch)
    if str(RECOIL) not in files:
        raise ValueError(f"{filename} is missing the recoil translation unit")
    if decisions == 0:
        raise ValueError(f"{filename} contains no NRPyLeakage branch decisions")
    return files


def qualified_exceptions(outcomes):
    exceptions = set()
    for source, rule in coverage_rules().items():
        path = str(source.relative_to(Path.cwd()))
        guard = sorted(
            key for key in outcomes if key[0] == path and key[1][0] == rule.guard and not key[2]
        )
        # LLVM reports true/false for each of the two short-circuit operands.
        if len(guard) == 4 and all(outcomes[guard[index]] == 0 for index in rule.unreachable):
            exceptions.update(guard[index] for index in rule.unreachable)

    # LLVM JSON retains zero-count regions for constant predicates that LCOV
    # omits. Match only the three named build-constant checks, and only when
    # both outcomes are zero. A runtime outcome with hits keeps both sides.
    recoil_lines = RECOIL.read_text().splitlines()
    for key, hits in outcomes.items():
        path, (line, col, end_line, end_col), expansion, side = key
        if (path == str(RECOIL) and not expansion and line == end_line and hits == 0
                and recoil_lines[line - 1][col - 1:end_col - 1] in FOLDED_RECOIL_COMPARISONS
                and outcomes.get((path, key[1], expansion, 1 - side)) == 0):
            exceptions.add(key)
    return exceptions


def changed_branch(key, changed):
    path, location, expansion, _ = key
    # The caller and the macro definition both own the expanded condition.
    regions = [(path, *location)]
    if expansion:
        regions.append(expansion)
    return any(
        line in changed.get(source, ())
        for source, start, _, end, _ in regions
        for line in range(start, end + 1)
    )


def main():
    base, directory = sys.argv[1:]
    changed = changed_source(base)
    outcomes = {}
    files = set()
    for configuration in CONFIGURATIONS:
        files.update(collect(Path(directory) / f"nrpyleakage-{configuration}.json", outcomes))
    for path in sorted(changed):
        if changed[path] and path not in files and expects_coverage(path):
            raise ValueError(f"Changed production source is missing from coverage: {path}")

    exceptions = qualified_exceptions(outcomes)
    measured = {
        key: hits for key, hits in outcomes.items()
        if key not in exceptions and changed_branch(key, changed)
    }
    missing = sorted(key for key, hits in measured.items() if hits == 0)
    for path, location, expansion, side in missing:
        line, column = location[:2]
        origin = f" (expansion at {expansion[0]}:{expansion[1]}:{expansion[2]})" if expansion else ""
        print(f"{path}:{line}:{column}: uncovered {('true', 'false')[side]} outcome{origin}")
    print(f"NRPyLeakage branch outcomes: {len(measured) - len(missing)}/{len(measured)} covered")
    return bool(missing)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        sys.exit(f"NRPyLeakage coverage check failed: {error}")
