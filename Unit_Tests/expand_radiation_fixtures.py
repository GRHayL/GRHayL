#!/usr/bin/env python3
"""Restore the original flat TSV layout for archived radiation replay."""

import argparse
from hashlib import sha256
from pathlib import Path
from shutil import copyfile, rmtree

CAPTURES = {
    "pointwise_fixtures_thc_captures.tsv": (
        "pointwise_fixtures_thc_reference.tsv",
        "pointwise_fixtures_mapped_xi_thc_reference.tsv",
        "pointwise_extended_fixtures_thc_reference.tsv",
    ),
    "source_update_fixtures_thc_captures.tsv": (
        "source_update_fixtures_thc_reference.tsv",
        "source_update_fixtures_roundoff_thc_reference.tsv",
    ),
}
REFINEMENT = "time_refinement_fixtures_thc_endpoints.tsv"
SUBSTEPS = (1, 2, 4, 8, 16, 32, 64, 128)
INVENTORY_HEADING = "## Archived TSV checksums"


def capture_rows(path, members):
    with path.open("rb") as stream:
        columns = stream.readline().split(b"\t", len(members))
        if columns[:-1] != [name.encode() for name in members]:
            raise ValueError(f"{path.name}: unexpected capture columns")
        header = columns[-1]
        rows = {name: [] for name in members}
        for line in stream:
            *positions, row = line.split(b"\t", len(members))
            if len(positions) != len(members) or not any(positions):
                raise ValueError(f"{path.name}: row is missing capture positions")
            for name, position in zip(members, positions):
                if position:
                    rows[name].append((int(position), row))

    for name, records in rows.items():
        records.sort()
        if any(position != index for index, (position, _) in enumerate(records, 1)):
            raise ValueError(f"{name}: missing or repeated row number")
        yield name, header + b"".join(row for _, row in records)


def refinement_rows(path):
    rows = {str(level).encode(): [] for level in SUBSTEPS}
    with path.open("rb") as stream:
        header = stream.readline()
        column = header.rstrip(b"\n").split(b"\t").index(b"substeps")
        for line in stream:
            level = line.split(b"\t")[column]
            if level not in rows:
                raise ValueError(f"{path.name}: unexpected substeps value {level!r}")
            rows[level].append(line)
    for level, records in rows.items():
        yield f"time_refinement_fixtures_thc_{level.decode()}.tsv", header + b"".join(records)


def expand(source, destination):
    readme, archived = (source / "README.md").read_text().split(INVENTORY_HEADING, 1)
    expected = {}
    for line in archived.splitlines():
        if line.startswith("> | `"):
            row = line[2:]
            _, member, _, _, size, digest, _ = row.split("|")
            expected[member.strip().strip("`")] = (int(size), digest.strip().strip("`"), row)

    restored = dict(refinement_rows(source / REFINEMENT))
    for bundle, members in CAPTURES.items():
        restored.update(capture_rows(source / bundle, members))
    if restored.keys() != expected.keys():
        raise ValueError("restored TSV names differ from the archived inventory")
    for name, data in restored.items():
        size, digest, _ = expected[name]
        if len(data) != size or sha256(data).hexdigest() != digest:
            raise ValueError(f"{name}: restored data differs from the archived inventory")

    packed = {*CAPTURES, REFINEMENT}
    with_legacy_rows = []
    for line in readme.splitlines():
        name = line.split("|", 2)[1].strip().strip("`") if line.startswith("| `") else ""
        if name in CAPTURES:
            with_legacy_rows.extend(expected[member][2] for member in CAPTURES[name])
        elif name == REFINEMENT:
            with_legacy_rows.extend(expected[member][2] for member in sorted(restored)
                                    if member.startswith("time_refinement_"))
        else:
            with_legacy_rows.append(line)

    destination.mkdir()
    try:
        for path in source.iterdir():
            if path.name not in packed | {"README.md"}:
                copyfile(path, destination / path.name)
        for name, data in restored.items():
            (destination / name).write_bytes(data)
        (destination / "README.md").write_text("\n".join(with_legacy_rows).rstrip() + "\n")
    except (OSError, ValueError):
        rmtree(destination)
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="TestData/radiation directory")
    parser.add_argument("destination", type=Path, help="new directory for archived replay")
    args = parser.parse_args()
    try:
        expand(args.source, args.destination)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")
