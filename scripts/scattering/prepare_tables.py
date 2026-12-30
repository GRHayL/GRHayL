#!/usr/bin/env python3
"""Verify v1 scattering grids and prepare private C headers for GRHayL."""

import argparse
import hashlib
import json
import lzma
import math
import os
from pathlib import Path
import struct
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
GEMS = HERE.parents[1] / "GRHayL"
NEPS_DATA = GEMS / "Radiation/Neutrinos/neps"
NRPYL_MANIFEST = GEMS / "Neutrinos/NRPyLeakage/scattering.json"
NRPYL_DATA = Path(os.environ.get("GHL_NRPYLEAKAGE_TABLES", HERE / "nrpyleakage"))


def load_manifest(family):
    path = NEPS_DATA / "manifest.json" if family == "neps" else NRPYL_MANIFEST
    manifest = json.loads(path.read_text())
    if manifest["version"] != 1:
        raise ValueError(f"Unsupported {family} table version")
    if family == "neps":
        # Preserve the v1 grid digest independently of the manifest layout.
        grid = manifest["grid"]
        axes = json.dumps(grid, indent=2) + "\n"
        if hashlib.sha256(axes.encode("ascii")).hexdigest() != manifest["grid_sha256"]:
            raise ValueError("NEPS grid does not match the v1 SHA-256 digest")
        if (
            grid["eta_e"][-1] != grid["heavy_eta_e_tail"][0]
            or grid["cold_log_theta"][-1] != grid["log_theta"][0]
        ):
            raise ValueError("Inconsistent NEPS grid endpoints")
    return manifest


def _size(name, table):
    width = {"u16": 2, "f32": 4, "f64": 8}[name.split(".")[-2]]
    return math.prod(table["shape"]) * width


def validate_table(name, table, raw):
    if len(raw) != _size(name, table):
        raise ValueError(f"Incorrect dimensions for {name}")
    if hashlib.sha256(raw).hexdigest() != table["sha256"]:
        raise ValueError(f"{name} does not match the v1 SHA-256 digest")


def write_grid(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        output = Path(tmp) / path.name
        output.write_bytes(data)
        output.replace(path)


def _read_table(path, table, shape=None):
    if shape is not None and list(shape) != table["shape"]:
        raise ValueError(f"Inconsistent dimensions for {path.name}")
    size = _size(path.name, table)
    decoder = lzma.LZMADecompressor(format=lzma.FORMAT_XZ, memlimit=64 << 20)
    try:
        raw = decoder.decompress(path.read_bytes(), max_length=size + 1)
    except lzma.LZMAError as error:
        raise ValueError(f"Invalid XZ stream in {path}: {error}") from error
    if not decoder.eof or decoder.unused_data:
        raise ValueError(f"Invalid or incomplete XZ stream in {path}")
    validate_table(path.name, table, raw)
    return raw


def _write_nrpyleakage(out, table, raw):
    dims = table["shape"]
    lines = ["/* Generated from verified NRPyLeakage scattering coefficients. */"]
    for key, value in table["defines"].items():
        lines.append(f"#define {key} {value}")
    indices = "".join(f"[{n}]" for n in dims)
    lines.append(f"static const float {table['symbol']}{indices} = {{")
    values = (value.hex() + "f" for value, in struct.iter_unpack("<f", raw))

    # Break at each degeneracy node, including the large warm material grid.
    def row(shape):
        if len(shape) == 1:
            return "{" + ",".join(next(values) for _ in range(shape[0])) + "}"
        sep = ",\n" if len(shape) > 3 else ","
        return "{" + sep.join(row(shape[1:]) for _ in range(shape[0])) + "}"

    lines.extend(row(dims[1:]) + "," for _ in range(dims[0]))
    lines.append("};\n")
    out.write("\n".join(lines))


def _write_maps(out, read_array):
    # Quintics for the equilibrium inverse, transported inverse and its cold
    # continuation, followed by the exp(k/128) table for the quantized rates.
    shapes = (
        ("direct_equilibrium", 1024, 2, -12.0, 7.0),
        ("direct_transport", 1024, 1, -6.0, 2.5),
        ("tail_transport", 256, 1, -10.0, -6.0),
    )
    count = 2048 + sum(n * fields * 6 for _, n, fields, _, _ in shapes)
    values = iter(struct.unpack(f"<{count}d", read_array("maps.f64.xz", (count,))))
    for name, n, fields, lo, hi in shapes:
        prefix = name.upper()
        if name != "direct_transport":
            out.write(f"#define GHL_NEPS_{prefix.split('_')[0]}_COUNT {n}\n")
        out.write(f"#define GHL_NEPS_{prefix}_LOW {lo}\n#define GHL_NEPS_{prefix}_HIGH {hi}\n")
        out.write(f"static const double neps_{name}[{n}][{fields}][6] = {{\n")
        for _ in range(n):
            row = [",".join(next(values).hex() for _ in range(6)) for _ in range(fields)]
            out.write("{{" + "},{".join(row) + "}},\n")
        out.write("};\n")
    out.write("static const double neps_exp_grid[2048] = {\n")
    for value in values:
        out.write(value.hex() + ",\n")
    out.write("};\n")


def _write_electron(out, read_array, ne, nn, nt):
    # A row contains two little-endian uint16 codes per temperature.
    stride = 4 * nt
    raw = read_array("electron.u16.xz", (2, ne, nn, nt, 2))
    escape = [
        chr(b) if 32 <= b <= 126 and b not in (34, 63, 92) else f"\\{b:03o}" for b in range(256)
    ]
    out.write(f"static const unsigned char neps_projected_rates[2][{ne}][{nn}][{stride}] = {{\n")
    offset = 0
    for _ in range(2):
        out.write("{\n")
        for _ in range(ne):
            out.write("{\n")
            for _ in range(nn):
                row = raw[offset : offset + stride]
                out.write('"' + "".join(map(escape.__getitem__, row)) + '",\n')
                offset += stride
            out.write("},\n")
        out.write("},\n")
    out.write("};\n")


def _write_neps(out, directory):
    manifest = load_manifest("neps")

    def read_array(name, shape):
        return _read_table(directory / name, manifest["tables"][name], shape)

    grid = manifest["grid"]
    ne, nn, nt, cold, tail = (
        len(grid[key])
        for key in ("eta_e", "eta_eq", "log_theta", "cold_log_theta", "heavy_eta_e_tail")
    )
    if (ne, nn, nt, cold, tail) != (71, 49, 49, 25, 19):
        raise ValueError("Incompatible NEPS grid dimensions")
    # Preserve the original v1 banner for byte-identical prepared headers.
    out.write("/* Generated from tools/neps/v1 by emit_tables.py. */\n")
    for name, value in (("ELECTRON", ne), ("NUMBER", nn), ("THETA", nt), ("COLD", cold)):
        out.write(f"#define GHL_NEPS_{name}_COUNT {value}\n")
    for name, value in grid.items():
        if isinstance(value, list):
            out.write(f"static const double ghl_neps_{name}[] = {{")
            out.write(",".join(v.hex() for v in value) + "};\n")
        else:
            out.write(f"#define GHL_NEPS_{name} {value.hex()}\n")
    raw = read_array("heavy.f32.xz", (ne + tail - 1, nn, nt, 2))
    out.write("static const float ghl_neps_log_rates[][2] = {\n")
    for energy, drag in struct.iter_unpack("<ff", raw):
        out.write(f"{{{energy.hex()}f,{drag.hex()}f}},\n")
    out.write("};\n#ifdef GHL_NEPS_INCLUDE_PROJECTED\n")
    _write_maps(out, read_array)
    _write_electron(out, read_array, 4 * (ne - 1) + 1, 2 * (nn - 1) + 1, 2 * (nt + cold - 2) + 1)
    out.write("#endif\n")


def _bundle_members():
    for name in load_manifest("nrpyleakage")["tables"]:
        yield "nrpyleakage", name + ".f32.xz"
    for name in load_manifest("neps")["tables"]:
        yield "neps", name


def _read_bundle(bundle, work):
    # Only copy the nine expected regular files. Never extract archive-supplied paths.
    with tarfile.open(bundle, "r:") as archive:
        for family, name in _bundle_members():
            entry = archive.getmember(f"{family}/{name}")
            if not entry.isfile() or entry.size > 16 << 20:
                raise ValueError(f"Invalid scattering table {name}")
            directory = work / family
            directory.mkdir(exist_ok=True)
            (directory / name).write_bytes(archive.extractfile(entry).read())


def _prepare(args, work):
    inputs = {"nrpyleakage": args.data, "neps": NEPS_DATA}
    if args.bundle:
        _read_bundle(args.bundle, work)
        inputs = {family: work / family for family in inputs}

    tables = {} if args.table == "neps" else load_manifest("nrpyleakage")["tables"]
    if args.table and args.table != "neps" and args.table not in tables:
        raise ValueError(f"Unknown scattering table {args.table}")
    digests = {}
    for line in (HERE / "headers.sha256").read_text().splitlines():
        digest, name = line.split()
        digests[name] = digest

    headers = []
    names = [args.table] if args.table else [*tables, "neps"]
    for name in names:
        if name == "neps":
            path = work / "ghl_m1_neutrino_inelastic_table.h"
        else:
            path = work / f"ghl_nrpyl_{name}.h"
        with path.open("w", encoding="ascii", newline="\n") as out:
            if name == "neps":
                _write_neps(out, inputs["neps"])
            else:
                table = tables[name]
                raw = _read_table(inputs["nrpyleakage"] / (name + ".f32.xz"), table)
                _write_nrpyleakage(out, table, raw)
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            while chunk := stream.read(1 << 20):
                digest.update(chunk)
        if digest.hexdigest() != digests[path.name]:
            raise ValueError(f"Incorrect v1 header digest for {path.name}")
        headers.append(path)

    if args.pack:
        # Keep the v1 bundle independent of the local file times and owner.
        with tarfile.open(args.pack, "x:", format=tarfile.USTAR_FORMAT) as archive:
            for family, name in sorted(_bundle_members()):
                path = inputs[family] / name
                entry = tarfile.TarInfo(f"{family}/{name}")
                entry.size = path.stat().st_size
                with path.open("rb") as stream:
                    archive.addfile(entry, stream)

    # Validate the complete request before replacing any previous header.
    for path in headers:
        path.replace(args.output / path.name)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--bundle", type=Path, help="read all nine compressed grids from a local tar"
    )
    group.add_argument("--pack", type=Path, help="create a v1 tar from verified local grids")
    group.add_argument("--table", help="prepare only the named NRPyLeakage grid or neps")
    parser.add_argument("--data", type=Path, default=NRPYL_DATA, help="NRPyLeakage grid directory")
    parser.add_argument(
        "--output", type=Path, default=HERE / "headers", help="private include directory"
    )
    args = parser.parse_args(argv)
    try:
        args.output.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=args.output) as tmp:
            _prepare(args, Path(tmp))
    except (OSError, KeyError, ValueError, tarfile.TarError) as error:
        print(f"prepare_tables: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
