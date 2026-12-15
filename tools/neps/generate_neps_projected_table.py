#!/usr/bin/env python3
"""Project the archived nuX electron-flavor grid into compressed uint16 rates."""

import argparse
import lzma
from pathlib import Path

import numpy as np
from scipy.linalg import solve

SOURCE = Path(__file__).resolve().parent
SUBDIVISIONS = (4, 2, 2)
PROJECTION_FRACTION = 0.75
LOG_SCALE = 4096


def read_grid(path):
    with np.load(path, allow_pickle=False) as grid:
        axes = tuple(grid[name] for name in ("eta_e", "eta_eq", "log_theta"))
        data = grid["log_rates"]
    if data.shape != (2, *(len(axis) for axis in axes), 2):
        raise ValueError("Electron coefficient grid dimensions do not match its axes")
    return axes, data


def cubic_matrix(grid, points):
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


def projection_operator(grid, subdivisions):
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
    nodal = cubic_matrix(grid, refined)

    # Four Gauss points per fine cell integrate the piecewise polynomial exactly.
    nodes, gauss_weights = np.polynomial.legendre.leggauss(4)
    u = (nodes + 1) * 0.5
    widths = np.diff(refined)
    count = len(widths)
    cells = np.arange(count)
    points = (refined[:-1, None] + widths[:, None] * u).ravel()
    source = cubic_matrix(grid, points).reshape(count, len(nodes), len(grid))
    weights = widths[:, None] * (gauss_weights * 0.5)[None, :]
    basis = (1 - u, u)
    rhs = np.zeros((count + 1, len(grid)))
    mass = np.zeros((count + 1, count + 1))
    for i in range(2):
        rhs[cells + i] += np.einsum(
            "q,iqz,iq->iz", basis[i], source, weights, optimize=True
        )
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


def generate_codes(input_path):
    axes, data = read_grid(input_path)
    for axis, (grid, subdivisions) in enumerate(zip(axes, SUBDIVISIONS), start=1):
        operator = projection_operator(grid, subdivisions)
        plane = np.moveaxis(data, axis, 0)
        shape = (len(operator),) + plane.shape[1:]
        projected = (operator @ plane.reshape(len(grid), -1)).reshape(shape)
        data = np.moveaxis(projected.astype(np.float32), 0, axis)
    codes = np.rint(data * LOG_SCALE)
    if not np.isfinite(codes).all() or codes.min() < 0 or codes.max() >= 65536:
        raise ValueError("Refined log coefficients exceed uint16 storage")
    return np.ascontiguousarray(codes, dtype="<u2")


def write_rates(path, rates):
    """Delta encode successive pairs of energy and momentum coefficients."""
    filters = [
        {"id": lzma.FILTER_DELTA, "dist": 2 * rates.itemsize},
        {"id": lzma.FILTER_LZMA2, "preset": 4},
    ]
    path.write_bytes(lzma.compress(rates.tobytes(), filters=filters))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", type=Path, default=SOURCE / "electron_projection_input.npz"
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_rates(args.output_dir / "electron.u16.xz", generate_codes(args.input))


if __name__ == "__main__":
    main()
