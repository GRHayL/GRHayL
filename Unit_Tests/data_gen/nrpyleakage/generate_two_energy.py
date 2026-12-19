"""Pack synthetic pair gain and inverse bremsstrahlung comparisons."""

import argparse
import csv
import itertools
import math
from pathlib import Path
import struct


def read_panel(path, channels):
    panel = {}
    with path.open(newline="") as stream:
        for name, code, temp, eta, *data in csv.reader(stream):
            if name not in channels:
                continue
            amplitude, *values = map(float, data)
            key = name, int(code), float(temp), float(eta), amplitude
            if key in panel or not all(math.isfinite(x) and x > 0 for x in values):
                raise ValueError(f"Invalid or duplicate row {key}")
            panel[key] = values
    return panel


def generate(reference, standalone, output):
    ref = read_panel(reference, {"pair", "brt"})
    grey = read_panel(standalone, {"forward", "standalone_inverse"})
    if len(ref) != 150 or len(grey) != 90:
        raise ValueError("Incomplete two-energy comparison panel")
    payload = bytearray(struct.pack("@i", 15))
    peaks = {}
    for temp, eta in itertools.product((2, 5, 10), (0, 1, 3, 5, 8)):
        payload.extend(struct.pack("@2d", temp, eta))
        for name, process, channel in (
            ("pair", 0, "forward"),
            ("brt", 2, "standalone_inverse"),
        ):
            for amplitude in ((0.0, 0.5, 1.0) if process == 0 else (0.5, 1.0)):
                coarse, fine = (ref[name, order, temp, eta, amplitude] for order in (64, 96))
                if len(coarse) != len(fine) or len(fine) != (3 if process == 0 else 2):
                    raise ValueError("Wrong quadrature record length")
                key = name + " refinement"
                peaks[key] = max(
                    peaks.get(key, 0.0), *(abs(a / b - 1) for a, b in zip(fine, coarse))
                )
                # The unity annihilation amplitude is a convergence control only.
                if process == 0 and amplitude == 1.0:
                    continue
                actual = grey[channel, process, temp, eta, amplitude]
                if len(actual) != len(fine):
                    raise ValueError("Wrong grey record length")
                for i, (value, expected) in enumerate(zip(actual, fine)):
                    key = f"{name} moment {i}"
                    peaks[key] = max(peaks.get(key, 0.0), abs(value / expected - 1))
                    payload.extend(struct.pack("@2d", value, expected))
    for name, peak in peaks.items():
        print(name, f"{peak:.12g}")
    with output.open("xb") as stream:
        stream.write(payload)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("standalone", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(args.reference, args.standalone, args.output)
