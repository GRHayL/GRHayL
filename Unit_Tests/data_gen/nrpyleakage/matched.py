"""Recompute matched comparisons from state variables, without historical logs."""
import argparse
import ctypes as ct
from itertools import product
from math import exp, isfinite, pi, sqrt
from pathlib import Path
import struct

import mpmath as mp
from scipy.integrate import quad
from scipy.special import expit

from panels import ENDPOINTS, read_rows
from scattering import fd


def thermal_reference(T, eta, process):
    # WeakRates conventions at zero neutrino degeneracy. Convert single-flavor
    # emissivities to Kirchhoff slopes using the same fitted LTE densities.
    hc, c = 1.23984172e-10, 2.99792458e10
    if process == 0:
        gamma = .05565 * sqrt(pi**2 / 3 + eta**2)
        mean = 1 + gamma**2 / (2 * (1 + gamma))
        number = (pi**3 * 1.76e-44 * c * T**8 * gamma**6 * exp(-gamma)
                  * (1 + gamma) * .96**2 * 137.036 /
                  (3 * .510998910**2 * hc**6 * (1 + exp(-mean))**2))
        energy = number * T * mean
    else:
        # Burrows et al. (2006) with the WeakRates one-pion-exchange correction.
        weight = .9**2 + .1**2 + 28 / 3 * .9 * .1
        energy = .25 * 207.78 * weight * 1.e24 * T**5.5 / 1.60217733e-6
        number = energy / (2.182 * T)
    phase = c * 4 * pi * (T / hc)**3
    return number / (phase * (2 / 1.1092)), energy / (phase * T * (6 / 1.0559))


def thermal(lib):
    out = (ct.c_double * 2)()
    for T, eta, process, fraction in product((2., 5., 10.), (0., 1., 3., 5., 8.), (0, 1), (1., .5)):
        if lib.pair_observables(T, eta, process, fraction, out):
            raise ArithmeticError("GRHayL pair source evaluation failed")
        for moment, slope in enumerate(thermal_reference(T, eta, process)):
            target = fraction * slope
            yield process, moment, T, eta, fraction, out[moment], target, abs(out[moment] / target - 1)


def integral(k, eta):
    # Factor out the common fugacity in dilute matter and resolve the Fermi
    # surface explicitly in degenerate matter. Use the original
    # quadrature settings, independently of the polylogarithm calculation.
    if eta < 0:
        return quad(lambda x: x**k * exp(-x) * expit(x - eta), 0., 100.,
                    epsabs=1.e-12, epsrel=2.e-13)[0]
    return quad(lambda x: x**k * expit(eta - x), 0., eta + 100., points=[eta],
                epsabs=1.e-12, epsrel=2.e-13)[0]


def nuclear(lib, directory):
    # Read only the state variables from each pair of rows. Evaluate the
    # neutron-only WeakRates coefficient with common constants, correct its
    # weak charge and angular weight, and integrate the FD moments separately.
    endpoints = [read_rows(directory / f"heavy_nucleus_weakrates_{s}.bin", 11) for s in ENDPOINTS]
    for index, pair in enumerate(zip(*endpoints, strict=True), 1):
        for endpoint, row in enumerate(pair):
            moment, rho, T, X, A, Z, eta = row[:7]
            actual = lib.nuclear_opacity(rho, T, X, A, Z, eta, int(moment))
            matched = quadrature = 0.
            if X > 0:
                N = A - Z
                charge = N - (1 - 4 * .23) * Z
                density = rho * X / (A * 1.6605390666e-24)
                scale = density * 1.76e-44 * (T / .5109989499961642)**2
                k = 2 + int(moment)
                ratio = float(fd(k + 2, eta) / fd(k, eta))
                matched = scale * N**2 / 16 * (2 / 3) * (charge / N)**2 * ratio
                quadrature = scale * charge**2 / 24 * integral(k + 2, eta) / integral(k, eta)
            yield index, endpoint, *row[:7], actual, matched, quadrature


def write(path, rows, count, width):
    data = bytearray(struct.pack("@i", count))
    for row in rows:
        if not all(map(isfinite, row)):
            raise ValueError(f"Nonfinite comparison in {path}")
        data.extend(struct.pack(f"@{width}d", *row))
    if len(data) != struct.calcsize("@i") + count * width * 8:
        raise ValueError(f"Unexpected row count in {path}")
    with path.open("xb") as stream:
        stream.write(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    lib = ct.CDLL(str(args.library.resolve()))
    D, I = ct.c_double, ct.c_int
    lib.nuclear_opacity.argtypes = [D] * 6 + [I]
    lib.nuclear_opacity.restype = D
    lib.pair_observables.argtypes = [D, D, I, D, ct.POINTER(D)]
    lib.pair_observables.restype = I
    write(args.directory / "thermal_pair_weakrates_output.bin", thermal(lib), 120, 8)
    with mp.workdps(85):
        write(args.directory / "heavy_nucleus_weakrates_matched_output.bin",
              nuclear(lib, args.directory), 2400, 12)
