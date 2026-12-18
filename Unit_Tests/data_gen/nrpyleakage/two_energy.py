"""Generate two-energy panels directly from the GRHayL and NuRates kernels."""
import argparse
import ctypes as ct
from itertools import product
from pathlib import Path

import numpy as np

from matched import write


def rows(ghl, reference):
    D = ct.c_double
    ptr = ct.POINTER(D)
    ghl.pair_observables.argtypes = [D, D, ct.c_int, D, ptr]
    reference.two_energy.argtypes = [D, D, ct.c_int, ptr, ptr, ptr]
    reference.two_energy.restype = None
    grids = {}
    for order in (64, 96):
        x, w = np.polynomial.legendre.leggauss(order)
        grids[order] = (30 * (x + 1), 30 * w)  # E/T in [0, 60]
    peak = 0.
    for T, eta in product((2., 5., 10.), (0., 1., 3., 5., 8.)):
        results = []
        for order, (x, w) in grids.items():
            values = (D * 10)()
            reference.two_energy(T, eta, order, x.ctypes.data_as(ptr), w.ctypes.data_as(ptr), values)
            results.append(np.array(values))
        coarse, fine = results
        if not np.all(np.isfinite(results)) or not np.all(np.array(results) > 0):
            raise ArithmeticError("Invalid NuRates integral")
        peak = max(peak, np.max(abs(coarse / fine - 1)))
        grey = []
        for fraction in (0., .5):
            gains = (D * 3)()
            if ghl.pair_observables(T, eta, 2, fraction, gains):
                raise ArithmeticError("Invalid GRHayL gain")
            grey.extend(gains)
        for fraction in (.5, 1.):
            opacities = (D * 2)()
            if ghl.pair_observables(T, eta, 1, fraction, opacities):
                raise ArithmeticError("Invalid GRHayL inverse opacity")
            grey.extend(opacities)
        yield T, eta, *(v for pair in zip(grey, fine, strict=True) for v in pair)
    print("Maximum relative change between 64 and 96 nodes", peak)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    write(args.directory / "two_energy_output.bin",
          rows(ct.CDLL(str(args.library.resolve())), ct.CDLL(str(args.reference.resolve()))), 15, 22)
