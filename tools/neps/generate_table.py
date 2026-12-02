#!/usr/bin/env python3
"""Integrate the pinned nuX NEPS kernel and emit the heavy-flavor C table."""

import argparse
import ctypes
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.special import expit

ptr = ctypes.POINTER(ctypes.c_double)
PIN = "80dbfa9a819a21bd217c6c1ab250346947e921d6"

# Heavy-only mu_e/T tail above the common grid. The first coordinate shares
# the last plane of the common grid; only the higher coordinates add planes.
HEAVY_ETA_E_TAIL = np.array(
    [30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 42, 44, 46, 48, 52, 56, 60, 64],
    dtype=float,
)


def open_kernel(path):
    library = ctypes.CDLL(str(path.resolve()))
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


def float_token(value):
    text = format(value, ".9g")
    if "." not in text and "e" not in text:
        text += ".0"
    return text + "f"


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

    a = library.neps_ref_A()
    kernel_scale = library.neps_ref_K()
    with output.open("w", encoding="ascii", newline="\n") as stream:
        print(
            "/* Heavy-flavor NEPS table generated by tools/neps/generate_table.py.",
            file=stream,
        )
        print(f" * Pinned nuX kernel {PIN}. */", file=stream)
        print("#ifndef GHL_M1_NEUTRINO_INELASTIC_TABLE_H", file=stream)
        print("#define GHL_M1_NEUTRINO_INELASTIC_TABLE_H", file=stream)
        for name, count in (
            ("ELECTRON", len(electron)),
            ("NUMBER", len(number)),
            ("THETA", len(log_theta)),
        ):
            print(f"#define GHL_NEPS_{name}_COUNT {count}", file=stream)
        print(f"#define GHL_NEPS_A_NM {a:.17g}", file=stream)
        print(f"#define GHL_NEPS_K_NM {kernel_scale:.17g}", file=stream)
        print(f"#define GHL_NEPS_AK_S {a * kernel_scale:.17g}", file=stream)
        for name, axis in (
            ("eta_e", electron),
            ("eta_eq", number),
            ("log_theta", log_theta),
        ):
            data = ",".join(format(value, ".17g") for value in axis)
            print(f"static const double ghl_neps_{name}[] = {{{data}}};", file=stream)
        print(
            "/* Additional heavy-only planes. The first coordinate shares the last",
            file=stream,
        )
        print(
            " * plane of the original grid. The projected electron tables keep that grid. */",
            file=stream,
        )
        data = ",".join(format(value, ".17g") for value in HEAVY_ETA_E_TAIL)
        print("static const double ghl_neps_heavy_eta_e_tail[] = {", file=stream)
        print(f"  {data}", file=stream)
        print("};", file=stream)
        print(
            "/* Order per node: log energy relaxation, log momentum relaxation. */",
            file=stream,
        )
        print("static const float ghl_neps_log_rates[][2] = {", file=stream)
        pairs = np.log(values).astype(np.float32).reshape(-1, 2)
        for offset in range(0, len(pairs), 4):
            line = ",".join(
                "{" + ",".join(map(float_token, pair)) + "}"
                for pair in pairs[offset : offset + 4]
            )
            print(line + ",", file=stream)
        print("};\n#endif", file=stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernel", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    generate_table(open_kernel(args.kernel), args.output)


if __name__ == "__main__":
    main()
