#!/usr/bin/env python3
"""Generate independent NEPS reference cases for each neutrino species.

Integrate the external nuX kernel with triangular Gauss quadrature in (u,v).
Compare orders 72 and 96 to estimate quadrature error. The fixture stores
comoving N and J, relaxation and drag rates, fixed-number equilibrium energy
and energy source in code units. The conversion uses the nuX constants A
and K and the public unit constants in GRHayL/include/ghl_nrpyleakage.h.

For equal heavy spectra, average the rates in slots 2 and 3 and apply the
multiplicity of four once in the number normalization. Electron flavors
use their individual NuRates slots and unit multiplicity.
"""

import ctypes
import json
import os
import pathlib
import struct
import sys

import numpy as np
from scipy.special import expit
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss

HERE = pathlib.Path(__file__).resolve().parent
BUILD = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
flavor = os.environ.get("NEPS_FLAVOR", "nux")
species = {"nue": 0, "anue": 1, "nux": 2}[flavor]
theta_min = 0.25 if flavor == "nux" else 0.0625
lib = ctypes.CDLL(str(BUILD / "neps_reference_kernel.so"))
ptr = ctypes.POINTER(ctypes.c_double)
lib.neps_ref_fdi.argtypes = [ctypes.c_int, ctypes.c_double]
lib.neps_ref_fdi.restype = ctypes.c_double
lib.neps_ref_A.restype = ctypes.c_double
lib.neps_ref_K.restype = ctypes.c_double
lib.neps_ref_kernels.argtypes = [ctypes.c_int, ptr, ptr, ctypes.c_double, ptr, ptr]
A = lib.neps_ref_A()
K = lib.neps_ref_K()

# CGS unit conversions from GRHayL/include/ghl_nrpyleakage.h.
C_LIGHT = 2.997924580000000e10
CGS_M = 1.988409870698051e33
CGS_L = 1.476625038050125e05
CGS_T = 4.925490947641267e-06
LENGTH_NM = CGS_L * 1.0e7
E0_ERG = CGS_M * C_LIGHT * C_LIGHT
MEV_ERG = 1.602176634e-6


def fdi(k, eta):
    return lib.neps_ref_fdi(k, float(eta))


def eta_current(eta_eq, theta):
    if theta == 1.0:
        return eta_eq
    return brentq(
        lambda x: fdi(2, x) - fdi(2, eta_eq) / theta**3, -100, 200, xtol=1e-13
    )


class Triangular:
    """Independent triangular (u=E+E', v=(E'-E)/(E+E')) Gaussian integration."""

    def __init__(self, n, split=8.728):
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
        self.eta_e = None

    def set_e(self, eta_e):
        if self.eta_e == eta_e:
            return
        down = np.empty((len(self.lo), 4))
        up = np.empty_like(down)
        lib.neps_ref_kernels(
            len(self.lo),
            self.lo.ctypes.data_as(ptr),
            self.hi.ctypes.data_as(ptr),
            eta_e,
            down.ctypes.data_as(ptr),
            up.ctypes.data_as(ptr),
        )
        # Swapped orientation of the same pairs for number cancellation:
        # em(hi,lo)/abs(hi,lo) complete forward+reverse contributions.
        down_s = np.empty_like(down)
        up_s = np.empty_like(up)
        lib.neps_ref_kernels(
            len(self.lo),
            self.hi.ctypes.data_as(ptr),
            self.lo.ctypes.data_as(ptr),
            eta_e,
            down_s.ctypes.data_as(ptr),
            up_s.ctypes.data_as(ptr),
        )
        if not np.all(np.isfinite(down)) or not np.all(np.isfinite(up)):
            raise ValueError("nonfinite vendor kernel value")
        self.down, self.up, self.down_s, self.up_s, self.eta_e = (
            down,
            up,
            down_s,
            up_s,
            eta_e,
        )

    def value(self, eta_e, eta_eq, theta):
        self.set_e(float(eta_e))
        eta = eta_current(eta_eq, theta)
        flo = expit(eta - self.lo / theta)
        bhi = expit(self.hi / theta - eta)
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
        q = (self.w * flo * bhi * b) @ self.down
        if abs(theta - 1) < 1e-6:
            denom = 4 * fdi(3, eta) - 4.5 * fdi(2, eta) ** 2 / fdi(1, eta)
        else:
            denom = (fdi(3, eta_eq) - theta**4 * fdi(3, eta)) / (1 - theta)
        lam = q / denom
        fhi = expit(eta - self.hi / theta)
        blo = expit(self.lo / theta - eta)
        downwt = self.lo * flo * fhi + self.hi * fhi * blo
        upwt = self.lo * flo * bhi + self.hi * fhi * flo
        drag = ((self.w0 * downwt) @ self.down + (self.w0 * upwt) @ self.up) / (
            theta**4 * fdi(3, eta)
        )
        j_eq = fdi(3, eta_eq)
        j = theta**4 * fdi(3, eta)
        if flavor == "nux":
            return (0.5 * (lam[2] + lam[3]), 0.5 * (drag[2] + drag[3]), j_eq, j, eta)
        return lam[species], drag[species], j_eq, j, eta

    def number_cancellation(self, eta_e, eta_eq, theta):
        self.set_e(float(eta_e))
        eta = eta_current(eta_eq, theta)
        flo = expit(eta - self.lo / theta)
        fhi = expit(eta - self.hi / theta)
        blo = expit(self.lo / theta - eta)
        bhi = expit(self.hi / theta - eta)
        # Paired forward+reverse number contributions with the bare
        # quadrature weight w0 (the extra d=hi-lo factor belongs to energy
        # transfer only). gain lo + gain hi - loss lo - loss hi cancels
        # identically when em(hi,lo)==abs(lo,hi) and em(lo,hi)==abs(hi,lo),
        # i.e. the vendor kernel's own reversibility; no equilibrium needed.
        # Paired populations per unordered (lo,hi): gains and losses at each
        # endpoint with bare number weight w0. net_lo + net_hi vanishes
        # identically when em(lo,hi)==abs(hi,lo) and em(hi,lo)==abs(lo,hi),
        # i.e. vendor-kernel reversibility; it is total neutrino-number
        # balance, independent of equilibrium. NOT an off-LTE imbalance metric.
        flo4 = flo[:, None]
        fhi4 = fhi[:, None]
        blo4 = blo[:, None]
        bhi4 = bhi[:, None]
        net_lo = (
            self.w0[:, None] * (self.up * fhi4 * blo4 - self.down * flo4 * bhi4)
        ).sum(axis=0)
        net_hi = (
            self.w0[:, None] * (self.up_s * flo4 * bhi4 - self.down_s * fhi4 * blo4)
        ).sum(axis=0)
        gross = (
            self.w0[:, None]
            * (
                self.up * fhi4 * blo4
                + self.down * flo4 * bhi4
                + self.up_s * flo4 * bhi4
                + self.down_s * fhi4 * blo4
            )
        ).sum(axis=0)
        total = np.abs((net_lo + net_hi) / gross)
        return float(max(total[2], total[3]) if flavor == "nux" else total[species])


if __name__ == "__main__":
    # Draw the off-grid states from a reproducible sample.
    rng = np.random.default_rng(20261118)
    states = []  # (klass, eta_e, eta_eq, theta, T_MeV, expected_fail)
    n_off = 384
    for e, n, lt, lgT in zip(
        rng.uniform(-10, 30, n_off),
        rng.uniform(-12, 12, n_off),
        rng.uniform(np.log(theta_min), np.log(4), n_off),
        rng.uniform(np.log10(0.5), np.log10(60.0), n_off),
    ):
        states.append(("offgrid", e, n, float(np.exp(lt)), float(10**lgT), 0))
    for e in (-5.0, 0.0, 5.0, 15.0):
        for n in (-8.0, -2.0, 2.0, 8.0):
            for t in (0.7, 0.9, 0.9999, 1.0, 1.0001, 1.1, 1.3):
                states.append(("sign", e, n, t, 5.0, 0))
    # The heavy kernel has extra material-degeneracy planes from 30 through 64.
    # Keep the original off-grid panel and test the actual upper boundary here.
    eta_e_max = 64.0 if flavor == "nux" else 30.0
    for lo, hi, tag in [
        (-10.0, eta_e_max, "e"),
        (-12.0, 12.0, "n"),
        (theta_min, 4.0, "t"),
    ]:
        mid = {"e": 5.0, "n": 0.0, "t": 1.3}
        # Keep the original heavy-flavor roundoff checks. The electron cases
        # were generated with a one-ULP lower-boundary displacement.
        lower_roundoff = lo - 1e-14 if flavor == "nux" else np.nextafter(lo, -np.inf)
        for val, fail in [
            (lo - 1e-9, 1),
            (lower_roundoff, 0),
            (lo, 0),
            (hi, 0),
            (hi + 1e-14, 0),
            (hi + 1e-9, 1),
            (lo + 0.125 * (hi - lo), 0),
            (hi - 0.125 * (hi - lo), 0),
        ]:
            st = dict(mid)
            st[tag] = val
            states.append(("boundary", st["e"], st["n"], st["t"], 10.0, fail))

    r96, r72 = Triangular(96), Triangular(72)
    rows, conv96_72, numcx = [], [], []
    for i, (klass, e, n, t, T, fail) in enumerate(states):
        theta = t
        lam96, drag96, j_eq, j, eta = r96.value(e, n, t)
        lam72, drag72, _, _, _ = r72.value(e, n, t)
        # At fixed degeneracies and temperature ratio both material states have
        # the same dimensionless collision integral. Restore units at each T.
        for temperature in (T, T * 65 / 64):
            unitN = (
                (4.0 if flavor == "nux" else 1.0) * A * temperature**3 * LENGTH_NM**3
            )
            n_code = unitN * theta**3 * fdi(2, eta)
            J_code = unitN * temperature * j * MEV_ERG / E0_ERG
            lam_code = A * K * temperature**5 * lam96 * CGS_T
            drag_code = A * K * temperature**5 * drag96 * CGS_T
            jeq_code = unitN * temperature * j_eq * MEV_ERG / E0_ERG
            q_code = lam_code * (jeq_code - J_code)
            neq_code = unitN * fdi(2, n)
            rows.append(
                (
                    i,
                    klass,
                    e,
                    n,
                    t,
                    temperature,
                    fail,
                    n_code,
                    J_code,
                    lam_code,
                    drag_code,
                    jeq_code,
                    q_code,
                    neq_code,
                    lam96,
                    drag96,
                    j_eq,
                    j,
                    eta,
                )
            )
        conv96_72.append((abs(lam72 / lam96 - 1), abs(drag72 / drag96 - 1)))
        if not fail and n_code > 0:
            numcx.append(r96.number_cancellation(e, n, t))
        if i % 100 == 0:
            print("state", i, "/", len(states), flush=True)
    conv = np.array(conv96_72, dtype=float)
    assert all(
        r[7] > 0 and r[8] > 0 and r[9] > 0 and r[10] > 0 and r[11] > 0 and r[13] > 0
        for r in rows
    ), "nonpositive reference moment or rate"

    km = {"offgrid": 0, "sign": 1, "boundary": 2}
    with (BUILD / f"neps_{flavor}_independent.bin").open("wb") as fixture:
        fixture.write(struct.pack("<8sQQ", b"GHLNEPS2", len(states), species))
        for i, klass, e, n, t, T, fail, *values in rows:
            fixture.write(
                struct.pack("<3Q16d", i, km[klass], fail, e, n, t, T, *values)
            )

    metrics = {
        "flavor": flavor,
        "fresh_random_seed": 20261118,
        "pair_count": len(states),
        "state_count": len(rows),
        "class_counts": {k: sum(1 for r in rows if r[1] == k) for k in km},
        "T_MeV_range": [float(min(r[5] for r in rows)), float(max(r[5] for r in rows))],
        "quadrature": {
            "scheme": "independent triangular (u=E+E_prime, v=(E_prime-E)/(E+E_prime)) Gauss-Legendre, split map at 8.728/T",
            "main_order": 96,
            "companion_order": 72,
            "fresh_72_to_96_max_relative": {
                "lambda": float(conv[:, 0].max()),
                "drag": float(conv[:, 1].max()),
            },
        },
        "number_paired_net_over_gross_max": float(np.max(numcx)),
        "reference_constants": {
            "vendor_A_FourPi_hc3_MeV-3_nm-3": A,
            "vendor_K_NEPS": K,
            "NRPy_units_geom_to_cgs_T": CGS_T,
            "NRPy_units_geom_to_cgs_L": CGS_L,
            "NRPy_units_geom_to_cgs_M": CGS_M,
            "NRPy_c_light": C_LIGHT,
            "MeV_to_erg_SI_exact_2019": MEV_ERG,
        },
        "reference_positivity": "all lambda_code, drag_code, J_eq_code, n_code, J_code positive",
    }
    (BUILD / "generator_metrics.json").write_text(json.dumps(metrics, indent=2))
    print(json.dumps(metrics, indent=2))
