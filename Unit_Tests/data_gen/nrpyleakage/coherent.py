"""Reconstruct the coherent-scattering campaign from the original LS220 nodes."""
import argparse
import ctypes as ct
from itertools import product
from pathlib import Path

import h5py
import mpmath as mp
import numpy as np
from scipy.integrate import quad

from campaign import scaled
from panels import write_pairs
from scattering import fd

MU = 1.6605390666e-24
ME = .5109989499961642
SIGMA = 1.76e-44


def states(eos):
    axes = (("logrho", [11, 12, 13, 14, 14.5, 15, 15.5]),
            ("logtemp", np.log10([.1, 1, 5, 10, 20, 50])),
            ("ye", [.05, .1, .2, .3, .4, .5]))
    indices = [[np.argmin(abs(eos[key][:] - x)) for x in grid] for key, grid in axes]
    for r, t, y in product(*indices):
        rho = float(10.**eos["logrho"][r])
        T = float(10.**eos["logtemp"][t])
        X, A, Z, e, n, p = (float(eos[key][y, t, r]) for key in
                             ("Xh", "Abar", "Zbar", "mu_e", "mu_n", "mu_p"))
        yield rho, T, X, A, Z, (e - n + p) / T


def angular(rho, X, A, Z):
    amplitude = Z * (.5 - 2 * .23) - (A - Z) * .5
    density = (rho / MU) * X / A
    for E in (1., 5., 10., 30., 100.):
        scale = density * SIGMA / (8 * ME**2) * amplitude**2 * E**2
        transport = quad(lambda u: (1 - u) * (scale * (1 + u)), -1, 1,
                         epsabs=1.e-100, epsrel=2.e-13)[0]
        yield scaled((rho, X, A, Z, E, transport), (1, 0, 0, 0, 0, 1))


def grey(legacy, rho, T, X, A, Z, eta):
    # Takahashi FD fit in the historical leakage library. The original
    # WeakRates convention uses a neutron-only charge and total cross section.
    N = A - Z
    Q = N - (1 - 4 * .23) * Z
    native_mass = 8.187108692567103e-7 / 1.60217733e-6
    density = rho / MU * X / A
    total = density * SIGMA * N**2 / (16 * native_mass**2)
    transport = density * SIGMA * Q**2 / (24 * ME**2)
    correction = (2 / 3) * (Q / N)**2 * (native_mass / ME)**2
    integrals = []
    for k in range(2, 6):
        value = ct.c_double()
        if legacy.NRPyLeakage_Fermi_Dirac_integrals(k, ct.c_double(eta), ct.byref(value)):
            raise ArithmeticError("Invalid FD moment")
        integrals.append(value.value)
    for moment in (0, 1):
        k = 2 + moment
        ratio = float(fd(k + 2, eta) / fd(k, eta))
        fit = (integrals[moment + 2] / integrals[moment] if integrals[moment]
               else (k + 1) * (k + 2))
        native = total * T**2 * fit
        yield (moment, rho, T, X, A, Z, eta, transport * T**2 * ratio,
               native, native * correction, transport * T**2 * fit)


def generate(eos, legacy, output):
    angles, unique = [], {}
    for rho, T, X, A, Z, eta in states(eos):
        if X:
            angles.extend(angular(rho, X, A, Z))
        for z in (eta, -eta, 0.):
            for row in grey(legacy, rho, T, X, A, Z, z):
                unique[row] = scaled(row, (0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 1))
    if len(angles) != 315 or len(unique) != 1200:
        raise ValueError("Unexpected LS220 campaign grid")
    write_pairs(output, "heavy_nucleus_angular", 6, angles)
    write_pairs(output, "heavy_nucleus_weakrates", 11, unique.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("eos", type=Path)
    parser.add_argument("legacy_build", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    legacy = ct.CDLL(str(args.legacy_build.resolve() / "lib/libghl.so"))
    with h5py.File(args.eos, "r") as eos, mp.workdps(85):
        generate(eos, legacy, args.output)
