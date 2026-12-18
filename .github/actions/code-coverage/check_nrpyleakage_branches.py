"""Check changed GRHayL lines and branch outcomes using LLVM coverage exports."""

from collections import Counter, defaultdict
from itertools import groupby
import json
from pathlib import Path
import re
import subprocess
import sys

CONFIGURATIONS = ("enabled", "no-recoil", "disabled", "errors")
CORE_ERRORS = "GRHayL/GRHayL_Core/abort_if_error.c"
SOURCE_HEADER = re.compile(r"^([^|\s].+\.[ch]):$")
MAPPED_LINE = re.compile(r"^\s*(\d+)\|\s*(\S+)\|")
FOLDED_BRANCH = re.compile(r"^  \|  Branch \((\d+):(\d+)\): \[Folded - Ignored\]$")
C_TOKEN = re.compile(
    r"""/\*[\s\S]*?\*/|//[^\n]*|"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'"""
)
# NRPyLeakage defines its header-local functions with static linkage.
# Exclude prototypes, macros, and data initializers.
HEADER_FUNCTION = re.compile(r"^static[ \t]+[^;{}=]+?\([^;{}]*\)\s*\{", re.MULTILINE)


def in_scope(path):
    return path == CORE_ERRORS or path.startswith((
        "GRHayL/Neutrinos/NRPyLeakage/",
        "GRHayL/include/ghl_nrpyleakage",
        "GRHayL/include/ghl_pair_",
        "GRHayL/include/ghl_scaled_positive.h",
    ))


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
    if filename.startswith("build/include/ghl/") or "/build/include/ghl/" in filename:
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


def read_display(filename):
    hits = {}
    folded = set()
    path = ""
    for text in filename.read_text().splitlines():
        if header := SOURCE_HEADER.fullmatch(text):
            path = source_path(header[1])
        elif in_scope(path):
            if line := MAPPED_LINE.match(text):
                hits[path, int(line[1])] = line[2] != "0"
            elif branch := FOLDED_BRANCH.fullmatch(text):
                folded.add((path, int(branch[1]), int(branch[2])))
    return hits, folded


def read_llvm_export(filename):
    report = json.loads(filename.read_text())
    if report["type"] != "llvm.coverage.json.export":
        raise ValueError(f"{filename} is not an LLVM coverage report")
    return report["data"]


def mapped_lines(segments):
    # Use LLVM's line mapping rules. A counted segment can span lines
    # until the next segment, while a skipped region can interrupt it.
    # Segment fields are line, column, count, has count, region entry, gap.
    previous_line = 0
    wrapped_count = None
    for line, group in groupby(segments, key=lambda segment: segment[0]):
        if wrapped_count is not None:
            for number in range(previous_line + 1, line):
                yield number, wrapped_count
        current = list(group)
        starts_skipped = not current[0][3] and current[0][4]
        entries = [segment for segment in current if segment[3] and segment[4]]
        if entries or (wrapped_count is not None and not starts_skipped):
            entry_counts = [segment[2] for segment in entries if not segment[5]]
            yield line, max(wrapped_count or 0, max(entry_counts, default=0))
        previous_line = line
        wrapped_count = current[-1][2] if current[-1][3] else None


def llvm_line_counts(report):
    hits = {}
    for object_report in report:
        for source in object_report["files"]:
            path = source_path(source["filename"])
            if in_scope(path):
                for line, count in mapped_lines(source["segments"]):
                    key = path, line
                    hits[key] = max(hits.get(key, 0), count)
    return hits


def collect_branches(filename, report, folded, outcomes):
    files = set()
    records = Counter()

    def add(path, location, expansion, branch):
        if not expansion and (path, *location[:2]) in folded:
            if any(branch[4:6]):
                raise ValueError(f"{filename}: executed outcome reported as folded at {path}:{location[0]}")
            return
        for side, count in enumerate(branch[4:6]):
            records[path, location[0], count] += 1
            key = path, location, expansion, side
            outcomes[key] = max(outcomes.get(key, 0), count)

    for object_report in report:
        for source in object_report["files"]:
            path = source_path(source["filename"])
            if in_scope(path):
                if source["summary"]["lines"]["count"]:
                    files.add(path)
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
    if not records:
        raise ValueError(f"{filename} contains no NRPyLeakage branch decisions")
    return files, records


def read_lcov(filename):
    path = ""
    hits = {}
    branches = Counter()
    for row in filename.read_text().splitlines():
        if row.startswith("SF:"):
            path = source_path(row[3:])
        elif row == "end_of_record":
            path = ""
        elif row.startswith("DA:") and in_scope(path):
            number, count, *_ = row[3:].split(",")
            key = path, int(number)
            hits[key] = max(hits.get(key, 0), int(count))
        elif row.startswith("BRDA:"):
            number, _, _, count = row[5:].split(",")
            branches[path, int(number), 0 if count == "-" else int(count)] += 1
    return hits, branches


def check_records(filename, kind, expected, actual):
    # Compare multiplicities when several branch outcomes share a source line.
    if expected != actual:
        differences = sorted((expected - actual) or (actual - expected))
        path, line, *_ = differences[0]
        raise ValueError(f"{filename}: inconsistent {kind} records at {path}:{line}")


def check_lines(filename, lcov, display, report, hits):
    # Compare against the JSON segments even if the text and LCOV exports
    # omit the same line.
    expected = llvm_line_counts(report)
    check_records(filename, "LLVM line",
                  {(*key, count) for key, count in expected.items()},
                  {(*key, count) for key, count in lcov.items()})
    # The text display rounds large counts. Mapping presence and zero/nonzero
    # are sufficient for the line coverage check.
    check_records(filename, "line", {(key[0], key[1], hit) for key, hit in display.items()},
                  {(key[0], key[1], count > 0) for key, count in lcov.items()})
    for key, count in lcov.items():
        hits[key] = max(hits.get(key, 0), count)


def source_code_lines(path):
    # LLVM can extend a zero-count region over comments, directives, or
    # diagnostic string continuations and closing delimiters. Count lines
    # containing C code that LLVM also reports as instrumented.
    code = C_TOKEN.sub(
        lambda match: "\n" * match[0].count("\n")
        if match[0].startswith(("/", '"')) else match[0],
        Path(path).read_text(),
    )
    return {line for line, text in enumerate(code.splitlines(), 1)
            if text.strip(" \t),;") and not text.lstrip().startswith("#")}


def changed_branch(key, changed):
    path, location, expansion, _ = key
    # Count the expanded condition at both the call site and the macro definition.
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
    outcomes, hits = {}, {}
    files = set()
    for configuration in CONFIGURATIONS:
        report = Path(directory) / f"nrpyleakage-{configuration}"
        display, folded = read_display(report.with_suffix(".txt"))
        lcov_path = report.with_suffix(".lcov")
        lines, branches = read_lcov(lcov_path)
        json_path = report.with_suffix(".json")
        coverage = read_llvm_export(json_path)
        check_lines(lcov_path, lines, display, coverage, hits)
        instrumented, expected = collect_branches(json_path, coverage, folded, outcomes)
        # LCOV projects macro outcomes onto their expansion line. For files
        # outside the check, require only the expansions of in-scope macros.
        actual = Counter({key: count for key, count in branches.items() if in_scope(key[0])})
        expected_in_scope = Counter({key: count for key, count in expected.items()
                                     if in_scope(key[0])})
        check_records(lcov_path, "branch", expected_in_scope, actual)
        if missing := expected - branches:
            path, line, _ = min(missing)
            raise ValueError(f"{lcov_path}: missing branch records at {path}:{line}")
        if missing := instrumented - {path for path, _ in lines}:
            raise ValueError(f"{lcov_path} is missing line data for {', '.join(sorted(missing))}")
        library_path = Path(f"{report}-library")
        library_lines, _ = read_lcov(library_path.with_suffix(".lcov"))
        library_display, _ = read_display(library_path.with_suffix(".txt"))
        library_coverage = read_llvm_export(library_path.with_suffix(".json"))
        check_lines(library_path.with_suffix(".lcov"), library_lines, library_display,
                    library_coverage, hits)
        files.update(instrumented)
    for path in sorted(changed):
        if changed[path] and path not in files and expects_coverage(path):
            raise ValueError(f"Changed production source is missing from coverage: {path}")

    executable = {path: source_code_lines(path) for path in changed if path in files}
    measured_lines = {(path, line): hits[path, line] for path, line in hits
                      if line in changed.get(path, ()) and line in executable.get(path, ())}
    missing_lines = sorted(key for key, count in measured_lines.items() if count == 0)
    for path, line in missing_lines:
        print(f"{path}:{line}: uncovered line")
    measured = {key: count for key, count in outcomes.items() if changed_branch(key, changed)}
    missing = sorted(key for key, count in measured.items() if count == 0)
    for path, location, expansion, side in missing:
        line, column = location[:2]
        origin = f" (expansion at {expansion[0]}:{expansion[1]}:{expansion[2]})" if expansion else ""
        print(f"{path}:{line}:{column}: uncovered {('true', 'false')[side]} outcome{origin}")
    print(f"Patch lines: {len(measured_lines) - len(missing_lines)}/{len(measured_lines)} covered")
    print(f"Patch branch outcomes: {len(measured) - len(missing)}/{len(measured)} covered")
    return bool(missing_lines or missing)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        sys.exit(f"NRPyLeakage coverage check failed: {error}")
