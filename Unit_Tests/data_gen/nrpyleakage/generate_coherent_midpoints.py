"""Integrate coherent-scattering FD ratios halfway between table knots."""

import argparse
from pathlib import Path
import struct

from scipy.integrate import quad
from scipy.special import expit


def moment(order, eta):
    value, error = quad(lambda x: x**order * expit(eta - x), 0., float("inf"),
                        epsabs=0., epsrel=1.e-13)
    if not 0. <= error <= 1.e-12 * value:
        raise ArithmeticError((order, eta, value, error))
    return value


def generate(directory):
    records = bytearray(struct.pack("@i", 2048))
    for index in range(2048):
        eta = -20. + (index + 0.5) / 64.
        f2, f3, f4, f5 = (moment(k, eta) for k in range(2, 6))
        records.extend(struct.pack("@3d", eta, f4 / f2, f5 / f3))
    with (directory / "coherent_fd_midpoints_output.bin").open("xb") as output:
        output.write(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    generate(parser.parse_args().directory)
