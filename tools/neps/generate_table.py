#!/usr/bin/env python3
"""Integrate the supplied nuX NEPS kernel and emit the compressed heavy-flavor rates."""

import argparse
import hashlib
import json
import ctypes
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.special import expit

if __package__:
    from .generate_neps_projected_table import projection_operator, write_rates
else:
    from generate_neps_projected_table import projection_operator, write_rates

ptr = ctypes.POINTER(ctypes.c_double)

# Heavy-only mu_e/T tail above the common grid. The first coordinate shares
# the last plane of the common grid; only the higher coordinates add planes.
HEAVY_ETA_E_TAIL = np.array(
    [30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 42, 44, 46, 48, 52, 56, 60, 64],
    dtype=float,
)


def open_kernel(path):
    path = path.resolve(strict=True)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    library = ctypes.CDLL(str(path))
    print(f"Kernel DSO {path} SHA-256 {digest}", flush=True)
    library.neps_ref_fdi.argtypes = [ctypes.c_int, ctypes.c_double]
    library.neps_ref_fdi.restype = ctypes.c_double
    library.neps_ref_A.restype = ctypes.c_double
    library.neps_ref_K.restype = ctypes.c_double
    library.neps_ref_kernels.argtypes = [
        ctypes.c_int,
        ptr,
        ptr,
        ctypes.c_double,
        ptr,
        ptr,
    ]
    library.neps_ref_kernels.restype = None
    return library


def current_eta(eta_eq, theta, fdi):
    if theta == 1:
        return eta_eq
    target = fdi(2, eta_eq) / theta**3
    return brentq(lambda x: fdi(2, x) - target, -100, 200, xtol=1e-13)


def denominator(eta_eq, eta, theta, fdi):
    """(J_eq-J)/[A*T^4*(1-theta)], continuous at theta=1."""
    if abs(theta - 1) < 1e-6:
        return 4 * fdi(3, eta) - 4.5 * fdi(2, eta) ** 2 / fdi(1, eta)
    return (fdi(3, eta_eq) - theta**4 * fdi(3, eta)) / (1 - theta)


class KernelQuadrature:
    def __init__(self, library, n=48, split=8.728):
        self.library = library
        self.fdi = library.neps_ref_fdi
        x, w = leggauss(n)
        x = (x + 1) / 2
        w = w / 2
        u = np.r_[split * x, split / x]
        uw = np.r_[split * w, split * w / x**2]
        U, V = np.meshgrid(u, x, indexing="ij")
        UW, VW = np.meshgrid(uw, w, indexing="ij")
        self.lo = np.ascontiguousarray((U * (1 - V) / 2).ravel())
        self.hi = np.ascontiguousarray((U * (1 + V) / 2).ravel())
        self.d = self.hi - self.lo
        self.w0 = (UW * VW * U / 2).ravel() * self.lo**2 * self.hi**2
        self.w = self.w0 * self.d
        self.n = n
        self.split = split
        self.eta_e = None

    def set_e(self, eta_e):
        if self.eta_e == eta_e:
            return
        down = np.empty((len(self.lo), 4))
        up = np.empty_like(down)
        self.library.neps_ref_kernels(
            len(self.lo),
            self.lo.ctypes.data_as(ptr),
            self.hi.ctypes.data_as(ptr),
            eta_e,
            down.ctypes.data_as(ptr),
            up.ctypes.data_as(ptr),
        )
        self.down = down
        self.up = up
        self.eta_e = eta_e
        if not np.all(np.isfinite(down)):
            raise ValueError("nonfinite reference kernel")

    def value(self, eta_e, eta_eq, theta):
        eta = current_eta(eta_eq, theta, self.fdi)
        self.set_e(float(eta_e))
        flo = expit(eta - self.lo / theta)
        blockhi = expit(self.hi / theta - eta)
        if abs(theta - 1) < 1e-12:
            b = self.d * np.exp(-self.d)
        elif theta < 1:
            b = np.exp(-self.d) * (-np.expm1(-self.d * (1 / theta - 1))) / (1 - theta)
        else:
            b = (
                np.exp(-self.d / theta)
                * np.expm1(-self.d * (1 - 1 / theta))
                / (1 - theta)
            )
        q = (self.w * flo * blockhi * b) @ self.down
        four = q / denominator(eta_eq, eta, theta, self.fdi)
        fhi = expit(eta - self.hi / theta)
        blocklo = expit(self.lo / theta - eta)
        downwt = self.lo * flo * fhi + self.hi * fhi * blocklo
        upwt = self.lo * flo * blockhi + self.hi * fhi * flo
        drag = ((self.w0 * downwt) @ self.down + (self.w0 * upwt) @ self.up) / (
            theta**4 * self.fdi(3, eta)
        )
        return np.array(
            [
                four[0],
                four[1],
                (four[2] + four[3]) / 2,
                drag[0],
                drag[1],
                (drag[2] + drag[3]) / 2,
            ]
        )


def project_heavy_log_rates(values, number, log_theta):
    """Reduce interpolation error on the existing heavy-flavor grid."""
    # Start from the float32 nodal table. Project along the two axes where
    # the runtime uses linear interpolation, leaving the quadratic axis alone.
    nodal = np.log(values).astype(np.float32)
    projected = nodal.astype(np.float64)
    for axis, grid in ((1, number), (2, log_theta)):
        operator = projection_operator(grid, 1)
        projected = np.moveaxis(np.tensordot(operator, projected, axes=(1, axis)), 0, axis)

    # Taper the correction to zero at thermal equilibrium. Only update
    # interior nodes so all six exterior faces keep their quadrature values.
    interior = np.s_[1:-1, 1:-1, 1:-1, :]
    weight = np.minimum(1.0, np.abs(log_theta[1:-1]))[:, None]
    original = nodal[interior].astype(np.float64)
    fitted = projected[interior].astype(np.float32)
    nodal[interior] = original + weight * (fitted - original)
    return nodal


def generate_table(library, output):
    electron = np.r_[
        np.arange(-10, -5, 1.0), np.arange(-5, 5.001, 0.25), np.arange(6, 30.001, 1.0)
    ]
    number = np.linspace(-12, 12, 49)
    log_theta = np.linspace(np.log(0.25), np.log(4), 49)
    reference = KernelQuadrature(library)
    temperatures = np.exp(log_theta)
    if electron[-1] != HEAVY_ETA_E_TAIL[0]:
        raise ValueError("common grid does not end at the shared tail plane")
    grid = json.loads((Path(__file__).parent / "v1/grid.json").read_text())
    for key, axis in (("eta_e", electron), ("eta_eq", number), ("log_theta", log_theta),
                      ("heavy_eta_e_tail", HEAVY_ETA_E_TAIL)):
        np.testing.assert_allclose(grid[key], axis, rtol=1e-14, atol=1e-15)
    a, kernel_scale = library.neps_ref_A(), library.neps_ref_K()
    np.testing.assert_allclose(
        [grid["A_NM"], grid["K_NM"], grid["AK_S"]],
        [a, kernel_scale, a * kernel_scale], rtol=1e-14, atol=0.0,
    )
    print("Integrating nuX kernel for grid v1")
    planes = np.concatenate((electron, HEAVY_ETA_E_TAIL[1:]))
    values = np.empty((len(planes), len(number), len(log_theta), 2))
    for i, eta_e in enumerate(planes):
        for j, eta_eq in enumerate(number):
            for k, theta in enumerate(temperatures):
                rates = reference.value(eta_e, eta_eq, theta)
                values[i, j, k] = (rates[2], rates[5])
        print(f"Integrated electron plane {i + 1}/{len(planes)}", flush=True)
    if not np.isfinite(values).all() or (values <= 0).any():
        raise ValueError("NEPS table contains nonfinite or nonpositive rates")

    log_rates = project_heavy_log_rates(values, number, log_theta)
    write_rates(output, log_rates.astype("<f4"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernel", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    generate_table(open_kernel(args.kernel), args.output)


if __name__ == "__main__":
    main()
