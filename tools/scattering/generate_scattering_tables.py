#!/usr/bin/env python3
"""Generate NRPyLeakage scattering grids or regenerate NEPS rates for comparison."""

import argparse
import ctypes
import hashlib
import lzma
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve
from scipy.optimize import brentq
from scipy.special import expit

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/scattering"))
import prepare_tables


# NRPyLeakage recoil follows Horowitz (2002), Eqs. 12–14 and Appendix B.
def _coherent():
    # Compute F_k(-|eta|) without the common fugacity. Restore it only for
    # the positive branch, where the integer reflection polynomials apply.
    x, weights = leggauss(160)
    x = (1 + x) * 35
    eta = np.linspace(-20, 12, 2049)
    kernel = (35 * weights * np.exp(-x)) / (1 + np.exp(-np.abs(eta[:, None]) - x))
    moments = [kernel @ x**k for k in range(2, 6)]
    positive = eta >= 0
    u = eta[positive]
    q = np.pi**2
    f2, f3, f4, f5 = [m[positive] * np.exp(-u) for m in moments]
    moments[0][positive] = f2 + (u**3 + q * u) / 3
    moments[1][positive] = u**4 / 4 + q * u**2 / 2 + 7 * q**2 / 60 - f3
    moments[2][positive] = f4 + u**5 / 5 + 2 * q * u**3 / 3 + 7 * q**2 * u / 15
    moments[3][positive] = u**6 / 6 + 5 * q * u**4 / 6 + 7 * q**2 * u**2 / 6 + 31 * q**3 / 126 - f5
    return np.column_stack((moments[2] / moments[0], moments[3] / moments[1]))


def _weak_form_factors(tau, target):
    """Neutral-current Dirac, axial and Pauli form factors, Appendix B."""
    dipole = (1.0 + 4.97 * tau) ** -2
    neutron_shape = 1.0 / (1.0 + 5.6 * tau)
    common = dipole / (1.0 + tau)
    p1 = (1.0 + 2.793 * tau) * common
    p2 = 1.793 * common
    n1 = -1.913 * tau * (1.0 - neutron_shape) * common
    n2 = -1.913 * (1.0 + tau * neutron_shape) * common
    axial = 0.625 / (1.0 + 3.53 * tau) ** 2
    weak = 0.5 - 2.0 * 0.23
    if target == 1:
        return weak * p1 - 0.5 * n1, axial, weak * p2 - 0.5 * n2
    return weak * n1 - 0.5 * p1, -axial, weak * n2 - 0.5 * p2


def _factors(temperature, eta, sign, target, rules, split):
    """Return the number and energy means for one target and neutrino sign."""
    (nodes, weights), (mu, angular_weights) = rules
    # Resolve the Fermi edge for highly degenerate material. The original
    # warm extension uses a single panel even above eta = 80.
    panels = [(0.0, max(0.0, eta) + 65.0)]
    if split and eta > 80.0:
        panels = [(0.0, eta - 40.0), (eta - 40.0, eta + 40.0), (eta + 40.0, eta + 65.0)]
    numerator = np.zeros(2)
    denominator = np.zeros(2)
    for lower, upper in panels:
        x = (nodes + 1.0) * (upper - lower) / 2.0 + lower
        w = weights * (upper - lower) / 2.0
        e = (temperature * x)[:, None] / 939.0
        r = 1.0 / (1.0 + e * (1.0 - mu))
        v0, a0, _ = _weak_form_factors(0.0, target)
        v, a, f = _weak_form_factors(0.5 * e * e * r * (1.0 - mu), target)
        kernel = v * v * (1.0 + r * r - r * (1.0 - mu))
        kernel += a * a * (1.0 + r * r + r * (1.0 - mu))
        kernel += sign * 2.0 * a * (v + f) * (1.0 - r * r)
        kernel += r * r * e * e / 2.0 * (1.0 - mu) * (f * f * (3.0 - mu) + 4.0 * v * f * (1.0 - mu))
        response = np.sum(angular_weights * (1.0 - mu) * r * r * kernel, axis=-1)
        response /= (4.0 / 3.0) * (v0 * v0 + 5.0 * a0 * a0)
        occupancy = expit(eta - x)
        for moment, power in enumerate((4, 5)):
            weight = w * x**power * occupancy
            denominator[moment] += np.sum(weight)
            numerator[moment] += np.sum(weight * response)
    return numerator / denominator


def _rounded_factor(value):
    # The original grid rounded both the log and the positive factor to
    # nine significant digits before conversion to binary32.
    log_value = float(format(np.log(value), ".9g"))
    return float(format(np.exp(log_value), ".9g"))


def _recoil(name):
    """Build the v1 axes in MeV and integrate into the final C array order."""
    temperatures = np.exp(np.linspace(np.log(0.1), np.log(50.0), 161))
    axis = np.linspace(-40.0, 40.0, 241)
    if name in ("cold", "cold_degenerate"):
        temperatures = np.linspace(0.01, 0.1, 4)
    if name == "cold":
        edge = 40.0 + np.arange(1, 23) / 3.0
        axis = np.concatenate((-edge[::-1], axis, edge))
    elif name == "cold_degenerate":
        # The material bound is 24.66 MeV. Include the next node and
        # two more nodes for the cubic interpolation stencil.
        axis = np.arange(int(np.ceil(24.66 * 3)) + 3) / 3.0
    elif name == "warm_extended":
        temperatures = temperatures[:24]
        axis = np.arange(228, 351) / 3.0
    elif name == "warm_material":
        # T * |eta| <= 74/3 MeV beyond |eta| = 40.
        stop = np.searchsorted(temperatures, (74 / 3) / 40, side="right") + 2
        temperatures = temperatures[:stop]
        axis = np.arange(119, 743) / 3.0
    elif name != "recoil":
        raise ValueError(f"Unknown recoil table {name}")

    warm = name in ("warm_extended", "warm_material")
    split = name in ("cold_degenerate", "warm_material")
    axes = (-axis, axis) if warm else (axis,)
    rules = leggauss(120), leggauss(32)
    values = np.empty((len(axes), len(temperatures), len(axis), 2, 2, 2), dtype="<f4")
    for plane, coordinates in zip(values, axes):
        for row, temperature in zip(plane, temperatures):
            for node, coordinate in zip(row, coordinates):
                eta = coordinate / temperature if name == "cold_degenerate" else coordinate
                for target in (1, 2):
                    for i, sign in enumerate((-1, 1)):
                        pair = _factors(temperature, eta, sign, target, rules, split)
                        if not all(np.isfinite(v) and v > 0.0 for v in pair):
                            raise ValueError(f"Invalid recoil correction at {temperature}, {eta}")
                        node[target - 1, i] = [_rounded_factor(v) for v in pair]
    return values if warm else values[0]


def _generate_nrpyleakage(output, coherent_only):
    for name, table in prepare_tables.load_manifest("nrpyleakage")["tables"].items():
        if coherent_only and name != "coherent":
            continue
        path = output / (name + ".f32.xz")
        print(f"Generating {path}", flush=True)
        array = _coherent() if name == "coherent" else _recoil(name)
        if list(array.shape) != table["shape"]:
            raise ValueError(f"Unexpected shape for {name}")
        raw = array.astype("<f4", copy=False).tobytes()
        prepare_tables.validate_table(path.name, table, raw)
        prepare_tables.write_grid(path, lzma.compress(raw))


# Neutrino–electron and positron scattering (NEPS).
SUBDIVISIONS = (4, 2, 2)
PROJECTION_FRACTION = 0.75
LOG_SCALE = 4096
DOUBLE_PTR = ctypes.POINTER(ctypes.c_double)


def _read_grid(path):
    with np.load(path, allow_pickle=False) as grid:
        axes = tuple(grid[name] for name in ("eta_e", "eta_eq", "log_theta"))
        data = grid["log_rates"]
    if data.shape != (2, *(len(axis) for axis in axes), 2):
        raise ValueError("Electron coefficient grid dimensions do not match its axes")
    return axes, data


def _cubic_matrix(grid, points):
    """Weights for four physical grid nodes, shifting the stencil at each edge."""
    cells = np.clip(np.searchsorted(grid, points, side="right") - 1, 0, len(grid) - 2)
    left = np.clip(cells - 1, 0, len(grid) - 4)
    stencil = [left + i for i in range(4)]
    matrix = np.zeros((len(points), len(grid)))
    rows = np.arange(len(points))
    for a, ia in enumerate(stencil):
        weight = np.ones_like(points)
        for b, ib in enumerate(stencil):
            if a != b:
                weight *= (points - grid[ib]) / (grid[ia] - grid[ib])
        matrix[rows, ia] = weight
    return matrix


def _projection_operator(grid, subdivisions):
    """Blend nodal interpolation with the L2 projection onto linear hat functions."""
    refined = np.r_[
        np.concatenate(
            [
                np.linspace(lo, hi, subdivisions, endpoint=False)
                for lo, hi in zip(grid[:-1], grid[1:])
            ]
        ),
        grid[-1],
    ]
    nodal = _cubic_matrix(grid, refined)

    # Four Gauss points per fine cell integrate the piecewise polynomial exactly.
    nodes, gauss_weights = leggauss(4)
    u = (nodes + 1) * 0.5
    widths = np.diff(refined)
    count = len(widths)
    cells = np.arange(count)
    points = (refined[:-1, None] + widths[:, None] * u).ravel()
    source = _cubic_matrix(grid, points).reshape(count, len(nodes), len(grid))
    weights = widths[:, None] * (gauss_weights * 0.5)[None, :]
    basis = (1 - u, u)
    rhs = np.zeros((count + 1, len(grid)))
    mass = np.zeros((count + 1, count + 1))
    for i in range(2):
        rhs[cells + i] += np.einsum("q,iqz,iq->iz", basis[i], source, weights, optimize=True)
        for j in range(2):
            mass[cells + i, cells + j] += np.einsum(
                "q,q,iq->i", basis[i], basis[j], weights, optimize=True
            )

    for edge in (0, count):
        rhs[edge] = nodal[edge]
        mass[edge, :] = 0
        mass[edge, edge] = 1
    projected = solve(mass, rhs)
    return nodal + PROJECTION_FRACTION * (projected - nodal)


def _generate_codes(input_path):
    axes, data = _read_grid(input_path)
    for axis, (grid, subdivisions) in enumerate(zip(axes, SUBDIVISIONS), start=1):
        operator = _projection_operator(grid, subdivisions)
        plane = np.moveaxis(data, axis, 0)
        shape = (len(operator),) + plane.shape[1:]
        projected = (operator @ plane.reshape(len(grid), -1)).reshape(shape)
        data = np.moveaxis(projected.astype(np.float32), 0, axis)
    codes = np.rint(data * LOG_SCALE)
    if not np.isfinite(codes).all() or codes.min() < 0 or codes.max() >= 65536:
        raise ValueError("Refined log coefficients exceed uint16 storage")
    return np.ascontiguousarray(codes, dtype="<u2")


def _write_rates(path, rates):
    """Delta encode successive pairs of energy and momentum coefficients."""
    filters = [
        {"id": lzma.FILTER_DELTA, "dist": 2 * rates.itemsize},
        {"id": lzma.FILTER_LZMA2, "preset": 4},
    ]
    prepare_tables.write_grid(path, lzma.compress(rates.tobytes(), filters=filters))


def _open_kernel(path):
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
        DOUBLE_PTR,
        DOUBLE_PTR,
        ctypes.c_double,
        DOUBLE_PTR,
        DOUBLE_PTR,
    ]
    library.neps_ref_kernels.restype = None
    return library


def _current_eta(eta_eq, theta, fdi):
    if theta == 1:
        return eta_eq
    target = fdi(2, eta_eq) / theta**3
    return brentq(lambda x: fdi(2, x) - target, -100, 200, xtol=1e-13)


def _denominator(eta_eq, eta, theta, fdi):
    """(J_eq-J)/[A*T^4*(1-theta)], continuous at theta=1."""
    if abs(theta - 1) < 1e-6:
        return 4 * fdi(3, eta) - 4.5 * fdi(2, eta) ** 2 / fdi(1, eta)
    return (fdi(3, eta_eq) - theta**4 * fdi(3, eta)) / (1 - theta)


class _KernelQuadrature:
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
        self.eta_e = None

    def set_e(self, eta_e):
        if self.eta_e == eta_e:
            return
        down = np.empty((len(self.lo), 4))
        up = np.empty_like(down)
        self.library.neps_ref_kernels(
            len(self.lo),
            self.lo.ctypes.data_as(DOUBLE_PTR),
            self.hi.ctypes.data_as(DOUBLE_PTR),
            eta_e,
            down.ctypes.data_as(DOUBLE_PTR),
            up.ctypes.data_as(DOUBLE_PTR),
        )
        # The nuX adapter returns electron flavors first, then the heavy pair.
        self.down = down[:, 2:].copy()
        self.up = up[:, 2:].copy()
        self.eta_e = eta_e
        if not np.all(np.isfinite(down)):
            raise ValueError("nonfinite reference kernel")

    def value(self, eta_e, eta_eq, theta):
        eta = _current_eta(eta_eq, theta, self.fdi)
        self.set_e(float(eta_e))
        flo = expit(eta - self.lo / theta)
        blockhi = expit(self.hi / theta - eta)
        if abs(theta - 1) < 1e-12:
            b = self.d * np.exp(-self.d)
        elif theta < 1:
            b = np.exp(-self.d) * (-np.expm1(-self.d * (1 / theta - 1))) / (1 - theta)
        else:
            b = np.exp(-self.d / theta) * np.expm1(-self.d * (1 - 1 / theta)) / (1 - theta)
        q = (self.w * flo * blockhi * b) @ self.down
        four = q / _denominator(eta_eq, eta, theta, self.fdi)
        fhi = expit(eta - self.hi / theta)
        blocklo = expit(self.lo / theta - eta)
        downwt = self.lo * flo * fhi + self.hi * fhi * blocklo
        upwt = self.lo * flo * blockhi + self.hi * fhi * flo
        drag = ((self.w0 * downwt) @ self.down + (self.w0 * upwt) @ self.up) / (
            theta**4 * self.fdi(3, eta)
        )
        return (four[0] + four[1]) / 2, (drag[0] + drag[1]) / 2


def _project_heavy_log_rates(values, number, log_theta):
    """Reduce interpolation error on the existing heavy-flavor grid."""
    # Start from the float32 nodal table. Project along the two axes where
    # the runtime uses linear interpolation, leaving the quadratic axis alone.
    nodal = np.log(values).astype(np.float32)
    projected = nodal.astype(np.float64)
    for axis, grid in ((1, number), (2, log_theta)):
        operator = _projection_operator(grid, 1)
        projected = np.moveaxis(np.tensordot(operator, projected, axes=(1, axis)), 0, axis)

    # Taper the correction to zero at thermal equilibrium. Only update
    # interior nodes so all six exterior faces keep their quadrature values.
    interior = np.s_[1:-1, 1:-1, 1:-1, :]
    weight = np.minimum(1.0, np.abs(log_theta[1:-1]))[:, None]
    original = nodal[interior].astype(np.float64)
    fitted = projected[interior].astype(np.float32)
    nodal[interior] = original + weight * (fitted - original)
    return nodal


def _heavy_rates(library):
    grid = prepare_tables.load_manifest("neps")["grid"]
    number = np.asarray(grid["eta_eq"])
    log_theta = np.asarray(grid["log_theta"])
    # The first heavy-only coordinate repeats the last common plane.
    planes = grid["eta_e"] + grid["heavy_eta_e_tail"][1:]
    reference = _KernelQuadrature(library)
    temperatures = np.exp(log_theta)
    a, kernel_scale = library.neps_ref_A(), library.neps_ref_K()
    np.testing.assert_allclose(
        [grid["A_NM"], grid["K_NM"], grid["AK_S"]],
        [a, kernel_scale, a * kernel_scale],
        rtol=1e-14,
        atol=0.0,
    )
    print("Integrating nuX kernel for grid v1")
    values = np.empty((len(planes), len(number), len(log_theta), 2))
    for i, eta_e in enumerate(planes):
        for j, eta_eq in enumerate(number):
            for k, theta in enumerate(temperatures):
                values[i, j, k] = reference.value(eta_e, eta_eq, theta)
        print(f"Integrated electron plane {i + 1}/{len(planes)}", flush=True)
    if not np.isfinite(values).all() or (values <= 0).any():
        raise ValueError("NEPS table contains nonfinite or nonpositive rates")

    log_rates = _project_heavy_log_rates(values, number, log_theta)
    return log_rates.astype("<f4")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--coherent-only", action="store_true", help="skip neutral-current recoil")
    source.add_argument("--kernel", type=Path, help="nuX shared library for heavy flavors")
    source.add_argument("--input", type=Path, help="electron projection input archive")
    parser.add_argument(
        "--output", "--output-dir", type=Path, help="directory for compressed grids"
    )
    args = parser.parse_args(argv)
    if (args.kernel or args.input) and not args.output:
        parser.error("NEPS regeneration requires an output directory")
    try:
        if args.kernel:
            _write_rates(args.output / "heavy.f32.xz", _heavy_rates(_open_kernel(args.kernel)))
        elif args.input:
            _write_rates(args.output / "electron.u16.xz", _generate_codes(args.input))
        else:
            _generate_nrpyleakage(args.output or prepare_tables.NRPYL_DATA, args.coherent_only)
    except (OSError, ValueError, KeyError, AttributeError, lzma.LZMAError) as error:
        print(f"generate_scattering_tables: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
