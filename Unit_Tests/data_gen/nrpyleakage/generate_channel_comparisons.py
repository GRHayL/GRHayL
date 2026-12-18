"""Pack material and thermal channel comparisons in native order."""

import argparse
from ast import literal_eval
import csv
import math
from pathlib import Path
import struct


# Each column is (channel, reference, observable, optional population fraction).
def columns(channel, reference, names, fraction=None):
    return [(channel, reference, name, fraction) for name in names.split()]


def thermal_columns():
    for reference in (
        "WeakRates",
        "NuLib native",
        "NuLib matched",
        "FD",
        "WeakRates reassigned and rescaled",
        "damping",
    ):
        yield from columns(2, reference, "nue anue nux")
    for channel in (3, 4, 5):
        for reference, names in (
            ("WeakRates", "N E"),
            ("WeakRates slopes", "kn ke"),
            ("emission", "N E"),
            ("FD", "kn ke"),
            ("RHS", "N E F"),
            ("relaxation", "N E F"),
        ):
            yield from columns(channel, reference, names)
    for fraction in (0.25, 0.75, 1.0):
        yield from columns(6, "FD", "N0 N1 E0 E1", fraction)
    yield from columns(6, "WeakRates", "N E0 E1", 1.0)
    for channel in (7, 8):
        for fraction in (0.25, 0.75, 1.25):
            for reference in ("forward", "net", "inverse"):
                yield from columns(channel, reference, "N E", fraction)


PANELS = {
    "material_ls220_output": (
        168,
        "7d",
        columns(1, "LS220 FD", "nue2 nue3 anue2 anue3")
        + columns(2, "LS220 FD", "nue anue nux")
        + columns(2, "LS220 NuLib native", "nue anue nux")
        + columns(2, "LS220 NuLib matched", "nue anue nux"),
    ),
    "thermal_channels_output": (144, "4d", list(thermal_columns())),
}


def pack(source, directory):
    panels = {name: {} for name in PANELS}
    with source.open(newline="") as stream:
        for row in csv.DictReader(stream):
            inputs = literal_eval(row["inputs"])
            channel = int(row["channel"])
            reference = row["reference"]
            fraction = None
            if reference.startswith("LS220"):
                name = "material_ls220_output"
            elif channel in (1, 9):
                # The paired capture and spectral tests have separate reference files.
                continue
            else:
                name = "thermal_channels_output"
                if channel >= 6:
                    inputs, fraction = inputs[:4], inputs[4]
            key = channel, reference, row["quantity"], fraction
            state = panels[name].setdefault(inputs, {})
            if key in state:
                raise ValueError((name, inputs, key))
            actual, target = float(row["actual"]), float(row["reference_value"])
            if not all(map(math.isfinite, (*inputs, actual, target))) or target == 0.0:
                raise ValueError((name, inputs, key))
            state[key] = actual, target

    for name, (count, fmt, fields) in PANELS.items():
        if len(panels[name]) != count:
            raise ValueError(f"Unexpected state count for {name}")
        data = bytearray(struct.pack("@i", count))
        for inputs, state in panels[name].items():
            if state.keys() != set(fields):
                raise ValueError((name, inputs))
            data.extend(struct.pack("@" + fmt, *inputs))
            for field in fields:
                data.extend(struct.pack("@2d", *state[field]))
        with (directory / (name + ".bin")).open("xb") as stream:
            stream.write(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="channel comparisons in CSV format")
    parser.add_argument("directory", type=Path, help="output directory")
    args = parser.parse_args()
    pack(args.source, args.directory)
