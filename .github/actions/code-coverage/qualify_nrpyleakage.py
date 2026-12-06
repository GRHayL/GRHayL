"""Apply demonstrated NRPyLeakage exceptions to the Codecov report copy."""

from dataclasses import dataclass
import hashlib
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET


RECOIL = Path("GRHayL/Neutrinos/NRPyLeakage/NRPyLeakage_nc_recoil.c")
TABLES = {
    "cold": "a1ef1e8a2d9a114e514ef61dcdff0fb976fa7d8aef7be532c6b7a5a3c3eebc9a",
    "form_factors": "fed87cf39b66d4db8faf937ee6566d5ccc733e28ec4b22c62d1c607f2108b597",
}
SOURCES = RECOIL.with_name("NRPyLeakage_compute_neutrino_opacities_and_GRMHD_source_terms.c")

CORE_ERRORS = Path("GRHayL/GRHayL_Core/abort_if_error.c")
COHERENT_SCATTERING = RECOIL.with_name("NRPyLeakage_coherent_scattering.h")
MAPPING_SOURCES = {
    SOURCES,
    RECOIL,
    RECOIL.with_name("NRPyLeakage_interactions.h"),
    RECOIL.with_name("NRPyLeakage_material_rates_private.h"),
    Path("GRHayL/include/ghl_nrpyleakage.h"),
}


@dataclass(frozen=True)
class ExceptionRule:
    guard: int
    unreachable: tuple[int, ...]
    unreachable_line_offsets: tuple[int, ...]


def coverage_rules():
    # Four-point Lagrange weights have at most 0.376 negative mass in one
    # dimension. The tensor-product bound is ((1 + 2*0.376)^2 - 1)/2.
    # The stencil minimum minus that mass times its range gives lower
    # bounds of 0.938515770 (cold) and 0.000422651 (warm).
    recoil_inputs = {
        RECOIL: "6416c07ee958f2500f8c65979d19d74f40aae5371360a47e22704631f0ccf5a4",
        RECOIL.with_name("NRPyLeakage_rate_helpers.h"): "3ab2e8d3a9da61a24c8b2c46fafd975958d63727c8e4d7dd51c37a3f1b2009db",
        **{RECOIL.with_name(f"NRPyLeakage_nc_recoil_{name}_table.h"): digest
           for name, digest in TABLES.items()},
    }
    # With an active target, a nonfinite elastic sum enters the logarithmic
    # calculation, which returns a finite sum or an error. With both targets
    # absent the sum is zero. Keep coverage for the negative-sum check.
    elastic_inputs = {
        SOURCES: "c60b587785c854f6c420335bdbd82590a99f9c27230c2c7d014acef8591e58e3",
        RECOIL.with_name("NRPyLeakage_material_rates_private.h"): "1731bdd2d18ff2e30be7c554ccdb4f6e0373185d057977f493c84916147cd11a",
    }
    checks = (
        (RECOIL, recoil_inputs,
         "if(!(result[s][target][k] > 0.0) || !robust_isfinite(result[s][target][k])) {",
         (0, 2), (1, 2)),
        (SOURCES, elastic_inputs,
         "if(!robust_isfinite(elastic[m]) || elastic[m] < 0.0) {",
         (0,), ()),
    )
    rules = {}
    for source, inputs, condition, unreachable, unreachable_line_offsets in checks:
        if any(hashlib.sha256(p.read_bytes()).hexdigest() != digest
               for p, digest in inputs.items()):
            print(f"Coverage exception disabled for {source.name} because its inputs changed.")
            continue
        line = [text.strip() for text in source.read_text().splitlines()].index(condition) + 1
        rules[source.resolve()] = ExceptionRule(line, unreachable, unreachable_line_offsets)
    return rules


def mapping_only_lines(source, hits):
    # LCOV may attach an executable span to blank lines, comments and
    # directives. A quoted diagnostic continuation belongs to the case
    # invocation on the preceding line, whose execution is tracked.
    zero_hits = {line for line, count in hits.items() if count == 0}
    if source == COHERENT_SCATTERING.resolve():
        # GCC can emit an uncalled out-of-line copy of this inline helper.
        # Discard its zero-count signature row. Keep the return and its branch.
        return {
            line for line, text in enumerate(source.read_text().splitlines(), 1)
            if line in zero_hits and text == "static inline double nrpyl_moment_ratio("
        }
    if source == CORE_ERRORS.resolve():
        text = source.read_text()
        cases = re.finditer(
            r"(?m)^[ \t]*GHL_CASE_ERROR\(\s*ghl_error_nrpyleakage_"
            r"(?:medium_unavailable|medium_invalid|pair_invalid|pair_number_range)\s*,\s*"
            r'(?:"(?:\\.|[^"\\\n])*"\s*)+\);',
            text,
        )
        continuations = set()
        for case in cases:
            first = text.count("\n", 0, case.start()) + 1
            if hits.get(first, 0) > 0:
                continuations.update(range(first + 1, first + case.group().count("\n") + 1))
        return zero_hits & continuations
    if source not in MAPPING_PATHS:
        return set()

    # Preserve line numbers and quoted strings while removing C comments.
    tokens = re.compile(r"""\/\*[\s\S]*?\*\/|//[^\n]*|"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'""")
    code = tokens.sub(
        lambda match: "\n" * match[0].count("\n") if match[0].startswith("/") else match[0],
        source.read_text(),
    ).splitlines()
    return {
        line for line in zero_hits if 0 < line <= len(code)
        and (not code[line - 1].strip() or re.fullmatch(
            r"\s*#\s*(?:else|endif|define\s+(?:NRPyLeakage_WM_sinthw2|"
            r"NRPyLeakage_WM_mass_MeV|NRPyLeakage_units_cgs_to_geom_T)\s+[^\n]+)\s*",
            code[line - 1],
        ))
    }


MAPPING_PATHS = {path.resolve() for path in MAPPING_SOURCES}


def qualify_lcov(text, rules):
    output = []
    for record in text.split("end_of_record\n"):
        lines = record.splitlines(keepends=True)
        if not lines or not lines[0].startswith("SF:"):
            output.append(record)
            continue
        source = Path(lines[0][3:].strip()).resolve()
        rule = rules.get(source)
        if rule is None and source not in MAPPING_PATHS and source != CORE_ERRORS.resolve():
            output.append(record)
            continue
        hits = {}
        for line in lines:
            if line.startswith("DA:"):
                number, count, *_ = line[3:].split(",")
                number = int(number)
                hits[number] = max(hits.get(number, 0), int(count))
        line_rows = mapping_only_lines(source, hits)
        omitted = set()
        if rule is not None:
            guard = rule.guard
            branches = [line.strip().split(",")[1:] for line in lines
                        if line.startswith(f"BRDA:{guard},")]
            if [(block, branch) for block, branch, _ in branches] == [
                ("0", "0"), ("0", "1"), ("1", "2"), ("1", "3")
            ] and all(branches[i][2] in ("-", "0") for i in rule.unreachable):
                omitted.update(f"BRDA:{guard},{','.join(branches[i])}\n" for i in rule.unreachable)
                line_rows.update(guard + offset for offset in rule.unreachable_line_offsets
                                 if hits.get(guard + offset) == 0)
        branch_count = len(omitted)
        for line in lines:
            if line.startswith("DA:"):
                number, count, *_ = line[3:].split(",")
                if int(number) in line_rows and int(count) == 0:
                    omitted.add(line)
        line_count = len(omitted) - branch_count
        output.append("".join(
            f"BRF:{int(line[4:]) - branch_count}\n" if line.startswith("BRF:") else
            f"LF:{int(line[3:]) - line_count}\n" if line.startswith("LF:") else line
            for line in lines if line not in omitted
        ))
    return "end_of_record\n".join(output)


def branch_counts(lines):
    hits = total = 0
    for line in lines:
        if (coverage := line.get("condition-coverage")):
            match = re.search(r"\((\d+)/(\d+)\)", coverage)
            hits += int(match[1])
            total += int(match[2])
    return hits, total


def update_rates(element, lines):
    hits, total = branch_counts(lines)
    element.set("branch-rate", str(hits / total if total else 0))
    line_hits = sum(int(line.get("hits")) > 0 for line in lines)
    element.set("line-rate", str(line_hits / len(lines) if lines else 0))


def qualify_cobertura(text, rules):
    root = ET.fromstring(text)
    changed = False
    for package in root.findall("./packages/package"):
        package_changed = False
        classes = package.findall("./classes/class")
        for cls in classes:
            source = Path(cls.attrib["filename"]).resolve()
            rule = rules.get(source)
            if source in (CORE_ERRORS.resolve(), COHERENT_SCATTERING.resolve()):
                for region in [cls, *cls.findall("./methods/method")]:
                    lines = region.find("lines")
                    if lines is None:
                        continue
                    hits = {int(line.get("number")): int(line.get("hits")) for line in lines}
                    mapped = mapping_only_lines(source, hits)
                    for line in list(lines):
                        if int(line.get("number")) in mapped and line.get("branch") == "false":
                            lines.remove(line)
                            package_changed = True
                    update_rates(region, region.findall("./lines/line"))
            if rule is None:
                continue
            remaining = 4 - len(rule.unreachable)
            for region in [cls, *cls.findall("./methods/method")]:
                for line in region.findall("./lines/line"):
                    if line.get("number") != str(rule.guard):
                        continue
                    match = re.fullmatch(r"\d+% \(([0-4])/4\)", line.get("condition-coverage", ""))
                    conditions = line.findall("./conditions/condition")
                    if match is None or len(conditions) != 1:
                        continue
                    hits = int(match[1])
                    if hits > remaining:
                        continue
                    percent = hits * 100 // remaining
                    line.set("condition-coverage", f"{percent}% ({hits}/{remaining})")
                    conditions[0].set("coverage", f"{percent}%")
                    update_rates(region, region.findall("./lines/line"))
                    package_changed = True
        if package_changed:
            update_rates(package, package.findall("./classes/class/lines/line"))
            changed = True
    if not changed:
        return text
    lines = root.findall("./packages/package/classes/class/lines/line")
    update_rates(root, lines)
    hits, total = branch_counts(lines)
    root.set("branches-covered", str(hits))
    root.set("branches-valid", str(total))
    root.set("lines-covered", str(sum(int(line.get("hits")) > 0 for line in lines)))
    root.set("lines-valid", str(len(lines)))
    return text[:text.index("<coverage ")] + ET.tostring(root, encoding="unicode") + "\n"


def main():
    source, target = map(Path, sys.argv[1:])
    text = source.read_text()
    qualify = qualify_lcov if source.suffix == ".lcov" else qualify_cobertura
    qualified = qualify(text, coverage_rules())
    target.write_text(qualified)
    if qualified != text:
        print(f"Applied NRPyLeakage coverage exceptions. Raw report preserved at {source}.")


if __name__ == "__main__":
    main()
