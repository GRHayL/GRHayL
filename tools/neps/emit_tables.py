"""Expand the versioned NEPS coefficients into a private, read-only C table."""

import argparse
import json
import lzma
from pathlib import Path
import struct
import tempfile

DATA = Path(__file__).resolve().parent / "v1"


def read_array(name, size):
    raw = lzma.decompress((DATA / name).read_bytes())
    if len(raw) != size:
        raise ValueError(f"{name} has {len(raw)} bytes, expected {size}")
    return raw


def write_maps(out):
    # Quintics for the equilibrium inverse, transported inverse and its cold
    # continuation, followed by the exp(k/128) table for the quantized rates.
    shapes = (("direct_equilibrium", 1024, 2, -12., 7.),
              ("direct_transport", 1024, 1, -6., 2.5),
              ("tail_transport", 256, 1, -10., -6.))
    count = 2048 + sum(n * fields * 6 for _, n, fields, _, _ in shapes)
    values = iter(struct.unpack(f"<{count}d", read_array("maps.f64.xz", count * 8)))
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


def write_electron(out, ne, nn, nt):
    # A row contains two little-endian uint16 codes per temperature.
    stride = 4 * nt
    raw = read_array("electron.u16.xz", 2 * ne * nn * stride)
    escape = [chr(b) if 32 <= b <= 126 and b not in (34, 63, 92)
              else f"\\{b:03o}" for b in range(256)]
    out.write(f"static const unsigned char neps_projected_rates[2][{ne}][{nn}][{stride}] = {{\n")
    offset = 0
    for _ in range(2):
        out.write("{\n")
        for _ in range(ne):
            out.write("{\n")
            for _ in range(nn):
                row = raw[offset:offset + stride]
                out.write('"' + "".join(map(escape.__getitem__, row)) + '",\n')
                offset += stride
            out.write("},\n")
        out.write("},\n")
    out.write("};\n")


def write_tables(out):
    grid = json.loads((DATA / "grid.json").read_text(encoding="ascii"))
    ne, nn, nt, cold, tail = (len(grid[key]) for key in
                              ("eta_e", "eta_eq", "log_theta", "cold_log_theta", "heavy_eta_e_tail"))
    if (ne, nn, nt, cold, tail) != (71, 49, 49, 25, 19):
        raise ValueError("Incompatible NEPS grid dimensions")
    if grid["eta_e"][-1] != grid["heavy_eta_e_tail"][0] or grid["cold_log_theta"][-1] != grid["log_theta"][0]:
        raise ValueError("Inconsistent NEPS grid endpoints")
    out.write("/* Generated from tools/neps/v1 by emit_tables.py. */\n")
    for name, value in (("ELECTRON", ne), ("NUMBER", nn), ("THETA", nt), ("COLD", cold)):
        out.write(f"#define GHL_NEPS_{name}_COUNT {value}\n")
    for name, value in grid.items():
        if isinstance(value, list):
            out.write(f"static const double ghl_neps_{name}[] = {{")
            out.write(",".join(v.hex() for v in value) + "};\n")
        else:
            out.write(f"#define GHL_NEPS_{name} {value.hex()}\n")
    raw = read_array("heavy.f32.xz", (ne + tail - 1) * nn * nt * 8)
    out.write("static const float ghl_neps_log_rates[][2] = {\n")
    for energy, drag in struct.iter_unpack("<ff", raw):
        out.write(f"{{{energy.hex()}f,{drag.hex()}f}},\n")
    out.write("};\n#ifdef GHL_NEPS_INCLUDE_PROJECTED\n")
    write_maps(out)
    write_electron(out, 4 * (ne - 1) + 1, 2 * (nn - 1) + 1, 2 * (nt + cold - 2) + 1)
    out.write("#endif\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    target = parser.parse_args().output
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        path = Path(temp) / target.name
        with path.open("w", encoding="ascii", newline="\n") as stream:
            write_tables(stream)
        path.replace(target)
