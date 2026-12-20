#!/usr/bin/env python3
"""Clean a StellarCollapse-format EOS table for GRHayL.

The tool repairs the defects that break GRHayL's temperature inversions and
causality (log energy or entropy not increasing in temperature, dedt <= 0,
the EOSmaker top-temperature derivative bug, the LS220 munu offset), recomputes
cs2 and gamma from the sound-speed identity with a bulk-modulus projection,
optionally removes the energy shift by redefining the baryon rest mass, and
records every change and every relation it does not enforce.
"""

import argparse
import json
import math
import os
from pathlib import Path
import secrets
import sys

import h5py
import numpy as np


C_CGS = 29979245800.0
C_SQUARED = C_CGS * C_CGS
MEV_TO_ERG = 1.602176634e-6
M_U_MEV = 931.49410242
M_N_MEV = 939.56542052
M_E_MEV = 0.51099895000
EPS = float(np.finfo(np.float64).eps)
LN10 = math.log(10.0)
INT_MAX = 2_147_483_647
INT32_MIN = -2_147_483_648
NRPYEOS_NTABLEKEYS = 20
ROOT_PRECISION = 1.0e-10
AXIS_TOLERANCE = 1.0e-8
LOW_BULK_FRACTION = 1.0e-14
HIGH_BULK_FRACTION = 1.0 - 1.0e-12
STEP_ULPS = 64.0
MUNU_ULPS = 16.0
TOP_ROW_TIE_ULPS = 128.0
VALIDATION_ULPS = 64.0
TRANSFORM_ULPS = 4.0

# GRHayL loader constants (include/ghl_nrpyeos_tabulated.h).
CGS_TO_CODE_DENSITY = 1.61887093132742e-18
CGS_TO_CODE_PRESSURE = 1.80123683248503e-39
CGS_TO_CODE_ENERGY = 1.11265005605362e-21
# NRPyLeakage density constant (include/ghl_nrpyleakage.h).
NRPYLEAKAGE_GEOM_TO_CGS_D = 6.175828479261933e17

MANIFEST_GROUP = "grhayl_stellarcollapse"
NN_GROUP = "grhayl_nn_c2p"
POINT_NAMES = ("pointsrho", "pointstemp", "pointsye")
AXIS_NAMES = ("logrho", "logtemp", "ye")
FIELDS = (
    "Abar", "Xa", "Xh", "Xn", "Xp", "Zbar", "cs2", "dedt",
    "dpderho", "dpdrhoe", "entropy", "gamma", "logenergy",
    "logpress", "mu_e", "mu_n", "mu_p", "muhat", "munu",
)
FINITE_FIELDS = (
    "logpress", "logenergy", "entropy", "mu_e", "mu_n", "mu_p", "muhat",
    "munu", "Abar", "Xa", "Xh", "Xn", "Xp", "Zbar",
)
COMPOSITION_FRACTIONS = ("Xa", "Xh", "Xn", "Xp")
# Fields continued with P across a branch switch, and fields copied from the node a run continues from
# (README repair 1, "Branch switches").
BRANCH_POTENTIALS = ("mu_e", "mu_n", "mu_p", "muhat")
BRANCH_COMPOSITION = ("Abar", "Zbar", *COMPOSITION_FRACTIONS)
BRANCH_FIELDS = (*BRANCH_POTENTIALS, *BRANCH_COMPOSITION)
WRITTEN_NAMES = (*POINT_NAMES, *AXIS_NAMES, "energy_shift", *FIELDS, "have_rel_cs2", "mass_factor")


class CleaningError(Exception):
    """Raised when validation, repair, or input/output fails."""


def _remove_owned_file(path):
    try:
        os.unlink(path)
    except FileNotFoundError:
        pass


def _cleanup(actions, primary_error):
    failures = []
    for description, action in actions:
        try:
            action()
        except Exception as error:
            failures.append(f"{description} failed: {error}")
    if not failures:
        return
    previous = getattr(primary_error, "cleanup_failures", ())
    primary_error.cleanup_failures = (*previous, *failures)


# ---------------------------------------------------------------------------
# HDF5 input
# ---------------------------------------------------------------------------

def _require_hard_link(group, name):
    try:
        link = group.get(name, getlink=True)
    except Exception as error:
        raise CleaningError(f"HDF5 link {group.name.rstrip('/')}/{name} could not be inspected") from error
    if not isinstance(link, h5py.HardLink):
        raise CleaningError(f"HDF5 link {group.name.rstrip('/')}/{name} must be a hard link")


def _require_local_storage(dataset):
    if dataset.is_virtual:
        raise CleaningError(f"HDF5 dataset {dataset.name} uses virtual storage")
    if dataset.id.get_create_plist().get_external_count() != 0:
        raise CleaningError(f"HDF5 dataset {dataset.name} uses external storage")


def _validate_dataset(group, name, shapes, kinds):
    if name not in group:
        raise CleaningError(f"HDF5 dataset /{name} is missing")
    _require_hard_link(group, name)
    value = group[name]
    if not isinstance(value, h5py.Dataset):
        raise CleaningError(f"HDF5 object /{name} is not a dataset")
    _require_local_storage(value)
    if shapes is not None and value.shape not in shapes:
        raise CleaningError(f"HDF5 dataset /{name} has shape {value.shape}, expected one of {shapes}")
    if value.dtype.kind not in kinds:
        raise CleaningError(f"HDF5 dataset /{name} has unsupported type {value.dtype}")
    return value


def _read_integer_scalar(group, name):
    value = _validate_dataset(group, name, ((), (1,)), "iu")
    number = int(np.ravel(value[()])[0])
    if number < INT32_MIN or number > INT_MAX:
        raise CleaningError(f"HDF5 dataset /{name} is outside the int32 range")
    return number


def _loader_axis_ok(axis, scale, offset):
    """Mirror of check_axis in NRPyEOS_stellarcollapse.c."""
    transform_changes_values = scale != 1.0 or offset != 0.0
    x0 = float(axis[0])
    dx = float(axis[1]) - x0
    dxi = 1.0 / dx if dx != 0.0 else math.inf
    y0 = x0 * scale + offset
    dy = (float(axis[1]) * scale + offset) - y0
    dyi = 1.0 / dy if dy != 0.0 else math.inf
    values = (x0, dx, dxi, y0, dy, dyi)
    if not all(math.isfinite(v) for v in values) or min(dx, dxi, dy, dyi) <= 0.0:
        return False
    previous_x = x0
    previous_y = y0
    for index, x in enumerate(np.asarray(axis, dtype=np.float64).tolist()):
        y = x * scale + offset
        if not math.isfinite(x) or (index > 0 and x <= previous_x):
            return False
        if abs((x - x0) * dxi - index) > AXIS_TOLERANCE or not math.isfinite(y):
            return False
        if index > 0 and y <= previous_y:
            return False
        if transform_changes_values and abs((y - y0) * dyi - index) > AXIS_TOLERANCE:
            return False
        previous_x = x
        previous_y = y
    return True


def _axis_errors(logrho, logtemp, ye):
    errors = []
    for name, axis, scale, offset in (
        ("logrho", logrho, LN10, math.log(CGS_TO_CODE_DENSITY)),
        ("logtemp", logtemp, LN10, 0.0),
        ("ye", ye, 1.0, 0.0),
    ):
        if not np.all(np.isfinite(axis)) or not np.all(np.diff(axis) > 0.0):
            errors.append(f"{name} must be finite and strictly increasing")
        elif not _loader_axis_ok(axis, scale, offset):
            errors.append(f"{name} is not uniform within the GRHayL loader tolerance")
    return errors


def _read_input(h5):
    if MANIFEST_GROUP in h5:
        raise CleaningError(
            f"input already contains /{MANIFEST_GROUP}; give the producer's raw table"
        )
    points = [_read_integer_scalar(h5, name) for name in POINT_NAMES]
    axes = {}
    for name, count in zip(AXIS_NAMES, points):
        dataset = _validate_dataset(h5, name, ((count,),), "f")
        axes[name] = np.asarray(dataset[()], dtype=np.float64)
    n_rho, n_t, n_ye = points
    if n_rho < 5 or n_t < 5:
        raise CleaningError("the density and temperature axes need at least 5 points")
    if n_ye < 2:
        raise CleaningError("the electron-fraction axis needs at least 2 points")
    if n_rho * n_t * n_ye > INT_MAX // NRPYEOS_NTABLEKEYS:
        raise CleaningError("table has more nodes than the GRHayL loader accepts")
    errors = _axis_errors(axes["logrho"], axes["logtemp"], axes["ye"])
    if errors:
        raise CleaningError("; ".join(errors))

    shift_dataset = _validate_dataset(h5, "energy_shift", ((), (1,)), "iuf")
    energy_shift = float(np.ravel(shift_dataset[()])[0])
    if not (math.isfinite(energy_shift) and 0.0 <= energy_shift < C_SQUARED):
        raise CleaningError("energy_shift must be finite, >= 0 and below c^2")

    r_in = 0
    if "have_rel_cs2" in h5:
        r_in = _read_integer_scalar(h5, "have_rel_cs2")
        if r_in not in (0, 1):
            raise CleaningError("have_rel_cs2 must be 0 or 1")
    mass_factor_in = None
    if "mass_factor" in h5:
        mass = _validate_dataset(h5, "mass_factor", None, "iuf")
        if not mass.size:
            raise CleaningError("HDF5 dataset /mass_factor must be nonempty")
        with np.errstate(over="ignore", invalid="ignore"):
            values = np.asarray(mass[()], dtype=np.float64).ravel()
        if not np.all(np.isfinite(values)):
            raise CleaningError("HDF5 dataset /mass_factor must contain finite values")
        mass_factor_in = values.tolist()

    shape = (n_ye, n_t, n_rho)
    fields = {}
    for name in FIELDS:
        dataset = _validate_dataset(h5, name, (shape,), "f")
        fields[name] = np.asarray(dataset[()], dtype=np.float64)
    for name in FINITE_FIELDS:
        if not np.all(np.isfinite(fields[name])):
            raise CleaningError(f"field {name} has nonfinite values")
    return {
        "points": points,
        "energy_shift": energy_shift,
        "r_in": r_in,
        "mass_factor_in": mass_factor_in,
        **axes,
        "fields": fields,
    }


# ---------------------------------------------------------------------------
# Numerical helpers
# ---------------------------------------------------------------------------

def _steps(values):
    """Per-interval step 64*eps*max(1, |v_j|, |v_j+1|) along the last axis."""
    magnitude = np.abs(values)
    return STEP_ULPS * EPS * np.maximum(1.0, np.maximum(magnitude[..., :-1], magnitude[..., 1:]))


def _strict_isotonic_steps(values, steps):
    """Use the raw spacing unless pooling makes it too small at the fitted scale."""
    result, pooled = _pava(values, steps)
    target = _steps(result)
    # Allow for rounding both endpoints. A large entropy spike can move a
    # small pair into a pool where even one ulp exceeds its original step.
    ulp = np.spacing(np.maximum(np.abs(result[:-1]), np.abs(result[1:])))
    short = np.diff(result) < target - 2.0 * ulp
    if np.any(short):
        steps = steps.copy()
        steps[short] = np.maximum(steps[short], target[short] + 2.0 * ulp[short])
        result, pooled = _pava(values, steps)
    return result, pooled


def _pava(values, steps):
    """Fit v - offsets. Only singleton pools can anchor a first-law fill."""
    offsets = np.concatenate(([0.0], np.cumsum(steps)))
    means = []
    weights = []
    for value in (values - offsets).tolist():
        means.append(value)
        weights.append(1)
        while len(means) > 1 and means[-2] > means[-1]:
            weight = weights[-2] + weights[-1]
            means[-2:] = [(weights[-2] * means[-2] + weights[-1] * means[-1]) / weight]
            weights[-2:] = [weight]
    result = values.copy()
    pooled = np.zeros(values.size, dtype=bool)
    start = 0
    for mean, weight in zip(means, weights):
        if weight > 1:
            pooled[start:start + weight] = True
            result[start:start + weight] = mean + offsets[start:start + weight]
        start += weight
    return result, pooled


def _monotone_derivative(axis, values):
    intervals = np.diff(axis)
    secants = np.diff(values) / intervals
    if not np.all(np.isfinite(secants)) or not np.all(secants > 0.0):
        raise CleaningError("monotone derivative needs a strictly increasing ray")
    derivative = np.empty_like(values)
    derivative[0] = secants[0]
    derivative[-1] = secants[-1]
    left = intervals[:-1]
    right = intervals[1:]
    first_weight = 2.0 * right + left
    second_weight = right + 2.0 * left
    derivative[1:-1] = (first_weight + second_weight) / (
        first_weight / secants[:-1] + second_weight / secants[1:]
    )
    return derivative


def _second_order_derivative(values, spacing, axis):
    """Centered (f+ - f-)/(2D) inside, one-sided (-+3f0 +-4f1 -+f2)/(2D) at the edges."""
    moved = np.moveaxis(values, axis, -1)
    result = np.empty_like(moved)
    result[..., 1:-1] = (moved[..., 2:] - moved[..., :-2]) / (2.0 * spacing)
    result[..., 0] = (-3.0 * moved[..., 0] + 4.0 * moved[..., 1] - moved[..., 2]) / (2.0 * spacing)
    result[..., -1] = (3.0 * moved[..., -1] - 4.0 * moved[..., -2] + moved[..., -3]) / (2.0 * spacing)
    return np.moveaxis(result, -1, axis)


def _centered(values, spacing, axis, stride):
    """Centered difference with stencil stride*spacing; NaN where it does not fit."""
    moved = np.moveaxis(values, axis, -1)
    result = np.full_like(moved, np.nan)
    result[..., stride:-stride] = (moved[..., 2 * stride:] - moved[..., :-2 * stride]) / (2.0 * stride * spacing)
    return np.moveaxis(result, -1, axis)


def _spacing(axis):
    return (float(axis[-1]) - float(axis[0])) / (axis.size - 1) * LN10


def _loaded_log_energy(logenergy):
    return logenergy * LN10 + math.log(CGS_TO_CODE_ENERGY)


def _loaded_log_pressure(logpress):
    return logpress * LN10 + math.log(CGS_TO_CODE_PRESSURE)


def _pressure_step(rays):
    """CompOSE inverse margin per temperature ray in log10 cgs units."""
    scale = np.maximum(1.0, np.max(np.abs(_loaded_log_pressure(rays)), axis=-1))
    return 8.0 * ROOT_PRECISION * scale / LN10


def _loaded_log_enthalpy(logrho, loaded_e, energy_shift, loaded_p):
    rho = np.exp(logrho * LN10 + math.log(CGS_TO_CODE_DENSITY))[None, None, :]
    pressure = np.exp(loaded_p)
    eps = np.exp(loaded_e) - energy_shift * CGS_TO_CODE_ENERGY
    return np.log(1.0 + eps + pressure / rho)


def _percentiles(values, quantiles=(50, 90, 99)):
    values = np.asarray(values, dtype=np.float64)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return {f"p{q}": None for q in quantiles}
    return {f"p{q}": float(np.percentile(values, q)) for q in quantiles}


def _maximum(values):
    values = np.asarray(values, dtype=np.float64)
    return float(np.max(values)) if values.size else None


def _minimum(values):
    values = np.asarray(values, dtype=np.float64)
    return float(np.min(values)) if values.size else None


def _finite_maximum(values):
    values = np.asarray(values, dtype=np.float64)
    return _maximum(values[np.isfinite(values)])


def _finite_minimum(values):
    values = np.asarray(values, dtype=np.float64)
    return _minimum(values[np.isfinite(values)])


def _finite_median(values):
    values = np.asarray(values, dtype=np.float64)
    return _median(values[np.isfinite(values)])


def _median(values):
    values = np.asarray(values, dtype=np.float64)
    return float(np.median(values)) if values.size else None


def _location(table, index):
    iy, it, ir = (int(i) for i in index)
    return {"ye": float(table["ye"][iy]), "log10_T": float(table["logtemp"][it]), "log10_rho": float(table["logrho"][ir])}


def _argmax_location(table, values):
    if values.size == 0 or not np.any(values > 0.0):
        return None
    return _location(table, np.unravel_index(int(np.argmax(values)), values.shape))


# ---------------------------------------------------------------------------
# README repairs 1 and 2: ray repairs
# ---------------------------------------------------------------------------

def _blocks(changed, differences):
    """Maximal marked runs a..b with a violation if any touching raw step is nonpositive."""
    n_t = changed.size
    j = 0
    while j < n_t:
        if not changed[j]:
            j += 1
            continue
        a = j
        while j < n_t and changed[j]:
            j += 1
        b = j - 1
        yield a, b, bool(np.any(differences[max(a - 1, 0):min(b, n_t - 2) + 1] <= 0.0))


def _count_blocks(changed, raw):
    """Recount the violation and spacing-only nodes and the interior, edge and anchorless violation blocks of a change set."""
    violation = np.zeros(changed.shape, dtype=bool)
    interior = edge = anchorless = 0
    n_t = raw.shape[1]
    for iy, ir in zip(*np.nonzero(np.any(changed, axis=1))):
        for a, b, is_violation in _blocks(changed[iy, :, ir], np.diff(raw[iy, :, ir])):
            if is_violation:
                violation[iy, a:b + 1, ir] = True
                if a >= 1 and b <= n_t - 2:
                    interior += 1
                else:
                    edge += 1
                    if a == 0 and b == n_t - 1:
                        anchorless += 1
    counts = {
        "violation_nodes": int(np.count_nonzero(violation)),
        "spacing_only_nodes": int(np.count_nonzero(changed & ~violation)),
        "interior_violation_blocks": interior,
        "edge_violation_blocks": edge,
        "anchorless_violation_blocks": anchorless,
    }
    return counts, violation


def _pressure_segments(switch):
    """Temperature slices whose pressure secants do not cross a branch switch."""
    start = 0
    for end in np.flatnonzero(switch) + 1:
        yield slice(start, end)
        start = end
    yield slice(start, switch.size + 1)


def _temperature_neighbors(mask, switch):
    dilated = mask.copy()
    dilated[:, 1:, :] |= mask[:, :-1, :] & ~switch
    dilated[:, :-1, :] |= mask[:, 1:, :] & ~switch
    return dilated


def _regress_rays(field, switch=None):
    """Apply the stepped strict isotonic regression along T on every ray that needs it.

    Returns the regression result, the per-ray block list, and masks of the
    violation-block and spacing-only-block nodes.
    """
    rays = np.moveaxis(field, 1, -1)
    regressed = field.copy()
    out_rays = np.moveaxis(regressed, 1, -1)
    violation = np.zeros(field.shape, dtype=bool)
    spacing_only = np.zeros(field.shape, dtype=bool)
    steps = _steps(rays)
    if switch is not None:
        np.maximum(steps, _pressure_step(rays)[..., None], out=steps)
    needs = np.any(np.diff(rays, axis=-1) < steps, axis=-1)
    blocks = []
    for iy, ir in zip(*np.nonzero(needs)):
        values = rays[iy, ir]
        result, pooled = _strict_isotonic_steps(values, steps[iy, ir])
        out_rays[iy, ir] = result
        # Repair even the artificial pressure ties, but classify physical
        # violations on each side of a switch independently.
        segments = (slice(0, values.size),) if switch is None else _pressure_segments(switch[iy, :, ir])
        for segment in segments:
            for a, b, is_violation in _blocks(pooled[segment], np.diff(values[segment])):
                a += segment.start
                b += segment.start
                (violation if is_violation else spacing_only)[iy, a:b + 1, ir] = True
                blocks.append((int(iy), int(ir), a, b, is_violation))
    return regressed, blocks, violation, spacing_only


def _repair_entropy(entropy):
    repaired, _, _, _ = _regress_rays(entropy)
    return repaired


def _adjacent_cells(nodes):
    """Lower indices of all trilinear cells touching the marked nodes."""
    adjacent = nodes[1:] | nodes[:-1]
    adjacent = adjacent[:, 1:] | adjacent[:, :-1]
    return np.nonzero(adjacent[:, :, 1:] | adjacent[:, :, :-1])


def _cell_center(field, cells):
    """Trilinear value and slopes per grid interval in log rho and log T."""
    iy, it, ir = cells

    def face(t, r):
        return 0.5 * (field[iy, t, r] + field[iy + 1, t, r])

    a = face(it, ir)
    b = face(it, ir + 1)
    c = face(it + 1, ir)
    d = face(it + 1, ir + 1)
    return (a + b + c + d) * 0.25, ((b - a) + (d - c)) * 0.5, ((c - a) + (d - b)) * 0.5


def _repair_pressure(logpress, entropy, switch):
    fitted, _, violation, spacing = _regress_rays(logpress, switch)

    def lost_stiffness(cells):
        # At fixed entropy, dP/drho has the sign of this determinant
        # because ds/dlogT is positive.
        _, sr, st = _cell_center(entropy, cells)
        _, pr, pt = _cell_center(logpress, cells)
        stable = pr * st > pt * sr
        _, pr, pt = _cell_center(fitted, cells)
        return stable & (pr * st <= pt * sr)

    # Sweep in increasing density so each pair sees the corrected lower pressure.
    for ir in range(1, fitted.shape[2]):
        lower = fitted[:, :, ir - 1]
        upper = fitted[:, :, ir]
        reversed_order = (upper <= lower) & (logpress[:, :, ir] > logpress[:, :, ir - 1])
        if not np.any(reversed_order):
            continue

        # Reserve a full ray of minimum temperature steps at each reversal.
        original = upper.copy()
        bound = lower + (lower.shape[1] - 1) * _pressure_step(lower)[:, None]
        upper[reversed_order] = bound[reversed_order]
        for iy in np.flatnonzero(np.any(reversed_order, axis=1)):
            ray = upper[iy]
            for it in range(1, ray.size):
                prev = ray[it - 1]
                if prev > original[iy, it - 1]:
                    step = max(_steps(ray[it - 1:it + 1])[0], _pressure_step(prev))
                    ray[it] = max(ray[it], prev + step)

        # Raising the hot corner alone can make a cooling isentrope unstable.
        # Extend the same bound one interval down only in cells that lost
        # stiffness, on the same branch and where density order is nonpositive.
        cold = reversed_order[:, 1:] & (upper[:, :-1] <= lower[:, :-1]) & ~switch[:, :, ir]
        iy, it = np.nonzero(cold[:-1] | cold[1:])
        lost = lost_stiffness((iy, it, ir - 1))
        for y, t in zip(iy[lost], it[lost]):
            for j in (y, y + 1):
                if cold[j, t]:
                    upper[j, t] = bound[j, t]

        raised = upper > original
        violation[:, :, ir] |= raised
        spacing[:, :, ir] &= ~raised

    if np.any(lost_stiffness(_adjacent_cells(fitted != logpress))):
        raise CleaningError("pressure repair reverses positive isentropic stiffness at a cell center")
    return fitted, violation, spacing


def _branch_runs(logenergy, edge_blocks):
    """Off-branch runs of the energy edge blocks (README repair 1, "Branch switches").

    In an energy violation block with one anchor, a node is off the anchor's branch when its raw log E is above
    (anchor above) or below (anchor below) some raw value between it and the anchor. A run of such nodes
    continues from the on-branch node next to it on the anchor side; its switch intervals are the intervals from
    that node through the run where raw log E decreases with T. Returns the switch intervals, the run
    nodes, and for each node the T index of the node it continues from (its own index elsewhere on affected rays).
    """
    n_t = logenergy.shape[1]
    switch = np.zeros((logenergy.shape[0], n_t - 1, logenergy.shape[2]), dtype=bool)
    moved = np.zeros(logenergy.shape, dtype=bool)
    sources = {}
    for iy, ir, a, b, _ in edge_blocks:
        ray = logenergy[iy, :, ir]
        step, order, bound = (1, range(b, -1, -1), ray[b + 1]) if a == 0 else (-1, range(a, n_t), ray[a - 1])
        start = None
        for j in order:
            if (ray[j] > bound) if step == 1 else (ray[j] < bound):
                start = j + step if start is None else start
                moved[iy, j, ir] = True
                if (iy, ir) not in sources:
                    sources[iy, ir] = np.arange(n_t)
                sources[iy, ir][j] = start
                m = min(j, j + step)
                switch[iy, m, ir] |= ray[m + 1] < ray[m]
            else:
                start = None
                bound = ray[j]
    return switch, moved, sources


def _across_switches(values, switch, moved, source):
    """Add to each run node the field's raw jumps across the run's switch intervals (a nonfinite jump counts as
    zero), so the field continues from the on-branch node and keeps its raw T-steps elsewhere."""
    jumps = np.diff(values)
    jumps = np.where(switch & np.isfinite(jumps), jumps, 0.0)
    partial = np.concatenate(([0.0], np.cumsum(jumps)))
    return np.where(moved, values + partial[source] - partial, values)


def _continue_branches(table, logenergy, entropy, m_b_mev, edge_blocks):
    """README repair 1, "Branch switches": continue P (linearly) and the chemical potentials across the switch
    intervals of each off-branch run, and copy the composition of the node the run continues from. A run is
    continued only where no two of its switch intervals are adjacent, every continued P is positive, every run
    node's |ln P - ln P(source)| drops, and the run's largest |R - R_ray| of the Euler relation, with the filled
    energy, drops below its value with the raw fields; R_ray is the median of R with the raw fields over the ray's
    nodes the energy repair left unchanged. Returns the continued fields, moved nodes, accepted switches and counts."""
    fields = table["fields"]
    switch, moved, sources = _branch_runs(fields["logenergy"], edge_blocks)
    continued = {name: fields[name] for name in (*BRANCH_FIELDS, "logpress")}
    temperature = 10.0 ** table["logtemp"]
    rho = 10.0 ** table["logrho"]
    kept = dropped = 0
    for (iy, ir), source in sources.items():
        ray = (iy, slice(None), ir)
        nodes, edges = moved[ray], switch[ray]
        raw = {name: fields[name][ray] for name in continued}
        trial = {name: _across_switches(raw[name], edges, nodes, source) for name in BRANCH_POTENTIALS}
        pressure = _across_switches(10.0 ** raw["logpress"], edges, nodes, source)
        positive = pressure > 0.0
        trial["logpress"] = np.where(nodes & positive, np.log10(np.where(positive, pressure, 1.0)), raw["logpress"])
        args = (table["ye"][iy], rho[ir], temperature, 10.0 ** logenergy[ray], table["energy_shift"], entropy[ray])
        before = _euler_residual(_euler_terms(*args, 10.0 ** raw["logpress"], raw), m_b_mev)
        after = _euler_residual(_euler_terms(*args, 10.0 ** trial["logpress"], trial), m_b_mev)
        center = np.median(before[logenergy[ray] == fields["logenergy"][ray]])
        for start in np.unique(source[nodes]):
            run = np.flatnonzero(nodes & (source == start))
            switches = np.flatnonzero(edges[min(run[0], start):max(run[-1], start)])
            log_p = raw["logpress"][start]
            nearer = np.all(np.abs(trial["logpress"][run] - log_p) < np.abs(raw["logpress"][run] - log_p))
            euler = np.max(np.abs(after[run] - center)) < np.max(np.abs(before[run] - center))
            if not np.any(np.diff(switches) == 1) and np.all(positive[run]) and nearer and euler:
                kept += 1
                continue
            dropped += 1
            nodes[run] = False
            edges[run if start > run[-1] else run - 1] = False
        if np.any(nodes):
            for name in continued:
                if continued[name] is fields[name]:
                    continued[name] = fields[name].copy()
                continued[name][iy, nodes, ir] = trial[name][nodes] if name in trial else raw[name][source[nodes]]
    counts = {"runs_continued": kept, "runs_kept_raw": dropped, "switch_intervals": int(np.count_nonzero(switch)),
              "nodes_moved": int(np.count_nonzero(moved))}
    return continued, moved, switch, counts


def _first_law_edges(log_energy, entropy, temperature, kappa, blocks):
    """Symmetric first-law residual on the T edges touched by the given blocks."""
    residuals = []
    for iy, ir, a, b, _ in blocks:
        edges = np.arange(max(a - 1, 0), min(b, temperature.size - 2) + 1)
        energy = 10.0 ** log_energy[iy, :, ir]
        d_energy = energy[edges + 1] - energy[edges]
        t_log = (temperature[edges + 1] - temperature[edges]) / np.log(temperature[edges + 1] / temperature[edges])
        heat = kappa * t_log * (entropy[iy, edges + 1, ir] - entropy[iy, edges, ir])
        residuals.extend((np.abs(d_energy - heat) / (np.abs(d_energy) + np.abs(heat))).tolist())
    return _median(residuals)


def _narrow_energy_intervals(loaded):
    scale = np.maximum(np.abs(loaded[..., :-1]), np.abs(loaded[..., 1:]))
    return np.abs(np.diff(loaded, axis=-1)) < ROOT_PRECISION * scale


def _limit_energy_fill(logrho, logpress, regressed, filled, blocks, log_k):
    """Back off a two-anchor fill only if the adjacent cells improve."""
    n_ye, _, n_rho = filled.shape
    for iy, ir, a, b, _ in blocks:
        # Every cell with a corner in this block, including both anchors.
        cells = np.mgrid[max(0, iy - 1):min(iy + 1, n_ye - 1),
                         a - 1:b + 1, max(0, ir - 1):min(ir + 1, n_rho - 1)].reshape(3, -1)
        p, pr, pt = _cell_center(logpress, cells)
        left = logrho[cells[2]]
        right = logrho[cells[2] + 1]
        pressure_term = (right - left) * 10.0 ** (p - 0.5 * (left + right))

        def stable():
            # Gamma times the positive log-density and log-energy increments.
            e, er, et = _cell_center(filled, cells)
            return pr * et + pt * (pressure_term / 10.0 ** e - er) > 0.0

        index = iy, slice(a, b + 1), ir
        original = filled[index].copy()
        before = stable()
        fitted = regressed[index]
        filled[index] = fitted
        lost = stable() & ~before
        filled[index] = original
        if not np.any(lost):
            continue

        # One weight for the whole block preserves the two anchors and
        # strict order. Keep each previously resolved interval resolvable.
        span = iy, slice(a - 1, b + 2), ir
        ray = filled[span]
        narrow = _narrow_energy_intervals(_loaded_log_energy(ray - log_k))
        # At fixed density, rho dh = rho dE + dP. A smaller energy
        # increment can expose a pressure drop in the producer table.
        dp_over_rho = np.diff(10.0 ** (logpress[span] - logrho[ir]))
        rising_h = np.diff(10.0 ** ray) + dp_over_rho > 0.0
        weight = 0.5
        while weight > EPS:
            filled[index] = fitted + weight * (original - fitted)
            after = stable()
            unresolved = _narrow_energy_intervals(_loaded_log_energy(ray - log_k))
            falling_h = np.diff(10.0 ** ray) + dp_over_rho <= 0.0
            if np.any(before & ~after) or np.any(unresolved & ~narrow) or np.any(falling_h & rising_h):
                filled[index] = original
                break
            if np.any(lost & after):
                break
            weight *= 0.5
        else:
            filled[index] = original


def _repair_energy(table, entropy, temperature, kappa, log_k):
    """README repair 1: regression, then the first-law fill of violation blocks (interior and edge)."""
    logenergy = table["fields"]["logenergy"]
    regressed, blocks, _, _ = _regress_rays(logenergy)
    filled = regressed.copy()
    n_t = temperature.size
    t_log = (temperature[1:] - temperature[:-1]) / np.log(temperature[1:] / temperature[:-1])
    interior_blocks = []
    edge_blocks = []
    for iy, ir, a, b, is_violation in blocks:
        left = a - 1
        right = b + 1
        if not is_violation or (left < 0 and right > n_t - 1):
            continue
        values = logenergy[iy, :, ir]
        if left >= 0 and right <= n_t - 1:
            steps = _steps(values[left:right + 1])
            weights = t_log[left:right] * np.diff(entropy[iy, left:right + 1, ir])
            excess = max(values[right] - values[left] - float(np.sum(steps)), 0.0)
            increments = steps + excess * weights / np.sum(weights)
            filled[iy, a:b + 1, ir] = values[left] + np.cumsum(increments)[:b - a + 1]
            interior_blocks.append((iy, ir, a, b, True))
            continue
        steps = _steps(values)
        heat = kappa * t_log * np.diff(entropy[iy, :, ir])
        new = values.copy()
        if left < 0:
            for j in range(b, a - 1, -1):
                energy = 10.0 ** new[j + 1] - heat[j]
                if not energy > 0.0:
                    raise CleaningError(f"first-law fill below T index {right} reached E <= 0 at "
                                        f"(iy, iT, irho) = ({iy}, {j}, {ir})")
                new[j] = min(math.log10(energy), new[j + 1] - steps[j])
        else:
            for j in range(a, b + 1):
                new[j] = max(math.log10(10.0 ** new[j - 1] + heat[j - 1]), new[j - 1] + steps[j - 1])
        filled[iy, a:b + 1, ir] = new[a:b + 1]
        edge_blocks.append((iy, ir, a, b, True))
    _limit_energy_fill(table["logrho"], table["fields"]["logpress"], regressed, filled, interior_blocks, log_k)
    return {"regressed": regressed, "filled": filled, "interior_blocks": interior_blocks, "edge_blocks": edge_blocks}


# ---------------------------------------------------------------------------
# README repair 3: derivative fields
# ---------------------------------------------------------------------------

def _top_row_hypotheses(logpress, logtemp, dedt):
    slope = (logpress[:, -1, :] - logpress[:, -2, :]) / (logtemp[-1] - logtemp[-2])
    bug = slope / 10.0 ** logtemp[0] * 10.0 ** logpress[:, 0, :] / dedt[:, -1, :]
    ok = slope / 10.0 ** logtemp[-1] * 10.0 ** logpress[:, -1, :] / dedt[:, -1, :]
    return bug, ok


def _relative_gap(a, b):
    numerator = np.abs(a - b)
    denominator = np.maximum(np.abs(a), np.abs(b))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(numerator == 0.0, 0.0, numerator / denominator)


def _top_row_test(logpress, logtemp, dedt, dpderho):
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        bug, ok = _top_row_hypotheses(logpress, logtemp, dedt)
    stored = dpderho[:, -1, :]
    finite = np.isfinite(dedt[:, -1, :]) & np.isfinite(stored) & np.isfinite(bug) & np.isfinite(ok)
    result = {"tested_nodes": int(np.count_nonzero(finite)), "median_bug": None, "median_ok": None,
              "tie_statistic": None, "result": "no bug"}
    if not np.any(finite):
        return False, result
    median_bug = float(np.median(_relative_gap(stored, bug)[finite]))
    median_ok = float(np.median(_relative_gap(stored, ok)[finite]))
    tie = float(np.median(_relative_gap(bug, ok)[finite]))
    result.update(median_bug=median_bug, median_ok=median_ok, tie_statistic=tie)
    if tie <= TOP_ROW_TIE_ULPS * EPS:
        result["result"] = "tie (no bug)"
        return False, result
    is_bug = median_bug < median_ok
    result["result"] = "bug" if is_bug else "no bug"
    return is_bug, result


def _derivatives(table, logenergy, logpress, pressure_violation, dedt_in, dpderho_in, dpdrhoe_in, branch, switch):
    """README repair 3, items 1-4. Returns the new fields, the change sets, and diagnostics."""
    logtemp = table["logtemp"]
    temperature = 10.0 ** logtemp
    ln_t = logtemp * LN10
    rho = (10.0 ** table["logrho"])[None, None, :]
    t3 = temperature[None, :, None]
    ln_e = logenergy * LN10
    energy = 10.0 ** logenergy
    ln_p = logpress * LN10
    pressure = 10.0 ** logpress
    d_t = _spacing(logtemp)
    d_rho = _spacing(table["logrho"])
    slope_t = _second_order_derivative(ln_p, d_t, 1)
    for iy, ir in zip(*np.nonzero(np.any(switch, axis=1))):
        for segment in _pressure_segments(switch[iy, :, ir]):
            values = ln_p[iy, segment, ir]
            if values.size == 1:
                slope = np.nan
            elif values.size == 2:
                slope = (values[1] - values[0]) / d_t
            else:
                slope = _second_order_derivative(values, d_t, 0)
            slope_t[iy, segment, ir] = slope
    dpdt_stencil = pressure / t3 * slope_t
    del slope_t
    dpdrho = pressure / rho * _second_order_derivative(ln_p, d_rho, 2)
    dedrho = energy / rho * _second_order_derivative(ln_e, d_rho, 2)

    dedt = dedt_in.copy()
    dpderho = dpderho_in.copy()
    dpdrhoe = dpdrhoe_in.copy()
    nonfinite = ~np.isfinite(dedt_in) | ~np.isfinite(dpderho_in) | ~np.isfinite(dpdrhoe_in)
    item1 = ~(dedt_in > 0.0) | nonfinite
    for iy, ir in zip(*np.nonzero(np.any(item1, axis=1))):
        rows = item1[iy, :, ir]
        slope = _monotone_derivative(ln_t, ln_e[iy, :, ir])
        dedt[iy, rows, ir] = (energy[iy, :, ir] / temperature * slope)[rows]

    def split(index, dpdt):
        dpderho[index] = dpdt / dedt[index]
        dpdrhoe[index] = dpdrho[index] - dpdt * dedrho[index] / dedt[index]

    if np.any(nonfinite & np.isnan(dpdt_stencil)):
        raise CleaningError("cannot replace a nonfinite derivative without a pressure secant on its branch")
    split(nonfinite, dpdt_stencil[nonfinite])

    is_bug, top_record = _top_row_test(table["fields"]["logpress"], logtemp, dedt_in, dpderho_in)
    top = np.zeros(dedt.shape, dtype=bool)
    if is_bug:
        if np.any(switch[:, -1, :]):
            raise CleaningError("cannot correct the EOSmaker top row without a pressure secant on its branch")
        top[:, -1, :] = True
        dpdt_top = (
            (logpress[:, -1, :] - logpress[:, -2, :]) / (logtemp[-1] - logtemp[-2])
            * pressure[:, -1, :] / temperature[-1]
        )
        split(np.s_[:, -1, :], dpdt_top)

    item3 = np.zeros(dedt.shape, dtype=bool)
    if pressure_violation is not None:
        item3 = _temperature_neighbors(pressure_violation, switch)
        for iy, ir in zip(*np.nonzero(np.any(item3, axis=1))):
            for segment in _pressure_segments(switch[iy, :, ir]):
                rows = item3[iy, segment, ir]
                if np.any(rows):
                    if rows.size == 1:
                        raise CleaningError("cannot differentiate repaired pressure on a one-node branch")
                    slope = _monotone_derivative(ln_t[segment], ln_p[iy, segment, ir])
                    dpdt = pressure[iy, segment, ir] / temperature[segment] * slope
                    split((iy, segment.start + np.flatnonzero(rows), ir), dpdt[rows])

    dpdrhoe[branch] = dpdrho[branch] - dpderho[branch] * dedrho[branch]
    return {
        "dedt": dedt,
        "dpderho": dpderho,
        "dpdrhoe": dpdrhoe,
        "item1": item1,
        "nonfinite": nonfinite,
        "top": top,
        "item3": item3,
        "top_record": top_record,
        "item1_dpdt": dpdt_stencil[item1],
    }


# ---------------------------------------------------------------------------
# README repairs 4 and 5: chemical potentials and the baryon mass
# ---------------------------------------------------------------------------

def _munu_bound(fields, munu):
    return MUNU_ULPS * EPS * (np.abs(fields["mu_e"]) + np.abs(fields["mu_n"]) + np.abs(fields["mu_p"]) + np.abs(munu))


def _euler_terms(ye, rho, temperature, energy, energy_shift, entropy, pressure, fields):
    eps_over_c2 = (energy - energy_shift) / C_SQUARED
    p_over_rhoc2 = pressure / (rho * C_SQUARED)
    chemical = (1.0 - ye) * fields["mu_n"] + ye * (fields["mu_p"] + fields["mu_e"])
    return eps_over_c2, p_over_rhoc2, temperature * entropy, chemical, ye


def _euler_residual(terms, m_b_mev):
    """Euler relation per baryon in MeV with the Y_e m_e c^2 term (README "Baryon-mass reference")."""
    eps_over_c2, p_over_rhoc2, ts, chemical, ye = terms
    return m_b_mev * (1.0 + eps_over_c2) + m_b_mev * p_over_rhoc2 - ts - chemical + ye * M_E_MEV


def _baryon_mass(table):
    fields = table["fields"]
    terms = _euler_terms(table["ye"][:, None, None], (10.0 ** table["logrho"])[None, None, :],
                         (10.0 ** table["logtemp"])[None, :, None], 10.0 ** fields["logenergy"],
                         table["energy_shift"], fields["entropy"], 10.0 ** fields["logpress"], fields)
    eps_over_c2, p_over_rhoc2, ts, chemical, ye = terms
    spreads = {}
    for name, mass in (("m_u", M_U_MEV), ("m_n", M_N_MEV)):
        residual = _euler_residual(terms, mass)
        scale = mass * np.abs(eps_over_c2) + mass * p_over_rhoc2 + np.abs(ts) + np.abs(chemical) + ye * M_E_MEV
        if not np.all(np.isfinite(scale) & (scale > 0.0)) or not np.all(np.isfinite(residual)):
            raise CleaningError(f"Cannot determine baryon mass from the Euler residual for {name}")
        spreads[name] = float(np.median(np.abs(residual - np.median(residual)) / scale))
        if not math.isfinite(spreads[name]):
            raise CleaningError(f"Euler spread for {name} is undefined")
    detected = "m_u" if spreads["m_u"] <= spreads["m_n"] else "m_n"
    x = np.broadcast_to(eps_over_c2 + p_over_rhoc2, ts.shape).ravel()
    # A rounded mean can differ from every copy of a constant value.
    if np.min(x) == np.max(x):
        return detected, spreads, None, "constant Euler predictor"
    with np.errstate(over="ignore", invalid="ignore", divide="ignore", under="ignore"):
        xc = x - np.mean(x)
        norm = np.dot(xc, xc)
        if not np.isfinite(norm) or norm <= 0.0:
            return detected, spreads, None, "invalid centered sum of squares"
        y = np.broadcast_to(ts + chemical - ye * M_E_MEV, ts.shape).ravel()
        least_squares = float(np.dot(xc, y - np.mean(y)) / norm)
    if not math.isfinite(least_squares):
        return detected, spreads, None, "nonfinite least-squares slope"
    return detected, spreads, least_squares, None


# ---------------------------------------------------------------------------
# Relation residuals and recorded-only diagnostics
# ---------------------------------------------------------------------------

def _relation_residuals(table, logrho, logenergy, energy_shift, logpress, entropy, m_b_mev):
    temperature = (10.0 ** table["logtemp"])[None, :, None]
    rho = (10.0 ** logrho)[None, None, :]
    energy = 10.0 ** logenergy
    pressure = 10.0 ** logpress
    d_t = _spacing(table["logtemp"])
    d_rho = _spacing(logrho)
    kappa = MEV_TO_ERG / (m_b_mev * MEV_TO_ERG / C_SQUARED)
    record = {}
    inner = (slice(None), slice(1, -1), slice(1, -1))
    common = (slice(None), slice(2, -2), slice(2, -2))

    def residuals(stride):
        de_drho = _centered(energy, d_rho, 2, stride)
        dp_dt = _centered(pressure, d_t, 1, stride)
        rhs = (pressure - dp_dt) / rho
        energy_pressure = np.abs(de_drho - rhs) / (np.abs(de_drho) + np.abs(pressure / rho) + np.abs(dp_dt / rho))
        del de_drho, rhs
        de_dt = _centered(energy, d_t, 1, stride)
        heat = kappa * temperature * _centered(entropy, d_t, 1, stride)
        first_law = np.abs(de_dt - heat) / np.maximum(np.abs(de_dt), np.abs(heat))
        del de_dt, heat
        if stride == 1:
            record["maxwell_energy_pressure"] = _percentiles(energy_pressure[inner])
            record["first_law_T"] = _percentiles(first_law[inner])
            ds_drho = _centered(entropy, d_rho, 2, stride)
            rhs3 = -(dp_dt / (rho * temperature)) / kappa
            entropy_pressure = np.abs(ds_drho - rhs3) / (np.abs(ds_drho) + np.abs(rhs3))
            record["maxwell_entropy_pressure"] = _percentiles(entropy_pressure[inner])
        return energy_pressure[common], first_law[common]

    with np.errstate(divide="ignore", invalid="ignore"):
        for name, fine, coarse in zip(("maxwell_energy_pressure", "first_law_T"), residuals(1), residuals(2)):
            ok = np.isfinite(fine) & np.isfinite(coarse) & (fine > 0.0)
            record[f"{name}_ratio_2D_over_D"] = _percentiles(coarse[ok] / fine[ok], (10, 50))
    del fine, coarse
    terms = _euler_terms(table["ye"][:, None, None], rho, temperature, energy, energy_shift, entropy,
                         pressure, table["fields"])
    residual = _euler_residual(terms, m_b_mev)
    record["euler_abs_residual_mev"] = _percentiles(np.abs(residual - np.median(residual)))
    return record


def _ray_counts(mask_intervals):
    return {"intervals": int(np.count_nonzero(mask_intervals)), "rays": int(np.count_nonzero(np.any(mask_intervals, axis=1)))}


def _sign_change_rays(values):
    return int(np.count_nonzero(np.any(values <= 0.0, axis=1) & np.any(values > 0.0, axis=1)))


def _table_diagnostics(table, logrho, logenergy, energy_shift, logpress, entropy, dpderho, munu, keep_shift,
                       require_pressure_gaps=False):
    """Compute the diagnostics and check inverse spacing on reopened pressure fits."""
    fields = table["fields"]
    rho = (10.0 ** logrho)[None, None, :]
    loaded_e = _loaded_log_energy(logenergy)
    gaps = _narrow_energy_intervals(np.moveaxis(loaded_e, 1, -1))
    loaded_p = _loaded_log_pressure(logpress)
    p_steps = np.diff(loaded_p, axis=1)
    if require_pressure_gaps:
        scale = np.maximum(np.abs(loaded_p[:, :-1]), np.abs(loaded_p[:, 1:]))
        if np.any(p_steps <= ROOT_PRECISION * scale):
            raise CleaningError("reopened pressure intervals do not resolve the GRHayL inverse tolerance")
        del scale
    with np.errstate(divide="ignore", invalid="ignore"):
        loaded_h = _loaded_log_enthalpy(logrho, loaded_e, energy_shift, loaded_p)
    h_steps = np.diff(loaded_h, axis=1)
    record = {
        "loaded_energy_gaps_below_tolerance": int(np.count_nonzero(gaps)),
        "loaded_energy_sign_change_rays": _sign_change_rays(loaded_e),
        "entropy_sign_change_rays": _sign_change_rays(entropy),
        "loaded_pressure_non_increasing": _ray_counts(p_steps <= 0.0),
        "loaded_enthalpy_decreasing": _ray_counts(h_steps < 0.0),
        "loaded_enthalpy_tied_intervals": int(np.count_nonzero(h_steps == 0.0)),
    }
    del loaded_e, loaded_p, gaps, p_steps, h_steps
    dpdrho_t = _centered(logpress, _spacing(logrho), 2, 1)[:, 1:-1, 1:-1]
    pole = 1.0 + dpderho / rho
    record.update({
        "dPdrho_T_negative_interior_nodes": int(np.count_nonzero(dpdrho_t < 0.0)),
        "noble2d_pole_nodes": int(np.count_nonzero(pole <= 0.0)),
        "noble2d_pole_minimum": _finite_minimum(pole[pole <= 0.0]),
        "negative_entropy_nodes": int(np.count_nonzero(entropy < 0.0)),
        "entropy_minimum": float(np.min(entropy)),
    })
    del pole, dpdrho_t
    eps = 10.0 ** logenergy - energy_shift
    record.update({
        "pressure_above_energy_density_nodes": int(np.count_nonzero(10.0 ** logpress > rho * (C_SQUARED + eps))),
        "munu_identity_max_mev": float(np.max(np.abs(munu - (fields["mu_e"] - fields["muhat"])))),
    })
    if keep_shift:
        record["loaded_log_enthalpy_sign_change_rays"] = _sign_change_rays(loaded_h)
    return record


def _composition_record(table):
    fields = table["fields"]
    record = {}
    for name in COMPOSITION_FRACTIONS:
        values = fields[name]
        record[name] = {
            "below_0": int(np.count_nonzero(values < 0.0)),
            "above_1": int(np.count_nonzero(values > 1.0)),
            "minimum": float(np.min(values)),
            "maximum": float(np.max(values)),
        }
    record["Abar_nonpositive"] = int(np.count_nonzero(fields["Abar"] <= 0.0))
    record["Zbar_negative"] = int(np.count_nonzero(fields["Zbar"] < 0.0))
    record["Zbar_above_Abar"] = int(np.count_nonzero(fields["Zbar"] > fields["Abar"]))
    muhat_deviation = np.abs(fields["muhat"] - (fields["mu_n"] - fields["mu_p"]))
    record["muhat_identity_max_mev"] = float(np.max(muhat_deviation))
    record["muhat_identity_max_location"] = _argmax_location(table, muhat_deviation)
    return record


# ---------------------------------------------------------------------------
# README repair 6: sound speed and adiabatic index
# ---------------------------------------------------------------------------

def _bulk_terms(logrho, logenergy, energy_shift, logpress, dpdrhoe, dpderho):
    rho = (10.0 ** logrho)[None, None, :]
    eps = 10.0 ** logenergy - energy_shift
    pressure = 10.0 ** logpress
    first = rho * dpdrhoe
    second = (pressure / rho) * dpderho
    enthalpy_density = rho * (C_SQUARED + eps) + pressure
    return rho, pressure, first, second, enthalpy_density


def _project(logrho, logenergy, energy_shift, logpress, dpdrhoe, dpderho):
    rho, pressure, first, second, enthalpy_density = _bulk_terms(
        logrho, logenergy, energy_shift, logpress, dpdrhoe, dpderho
    )
    bulk = first + second
    lower = LOW_BULK_FRACTION * enthalpy_density
    upper = HIGH_BULK_FRACTION * enthalpy_density
    projected = np.clip(bulk, lower, upper)
    return {
        "cs2": projected / rho,
        "gamma": projected / pressure,
        "low": int(np.count_nonzero(bulk < lower)),
        "high": int(np.count_nonzero(bulk > upper)),
        "max_cs_rel2": float(np.max(bulk / enthalpy_density)),
        "first": first,
        "second": second,
        "enthalpy_density": enthalpy_density,
    }


# ---------------------------------------------------------------------------
# README "Validation": checks G1-G12
# ---------------------------------------------------------------------------

def _checks(view, reference=None, diagnostics=None):
    """Checks G1-G12 using either the output reference or the input diagnostics.

    view holds logrho, logtemp, ye, energy_shift, points, r (cs2 convention) and the 19 fields.
    reference (output mode only) holds the input table, the pre-transform values, k, change
    sets, and the record, for G2, G8, G9 and G11.
    """
    fields = view["fields"]
    logrho = view["logrho"]
    shift = view["energy_shift"]
    results = {}
    failures = []

    def report(name, ok, detail):
        results[name] = {"pass": bool(ok), **detail}
        if not ok:
            failures.append(name)

    computed = [logrho, view["logtemp"], view["ye"], np.asarray([shift]), *fields.values()]
    if reference is not None:
        computed += [np.asarray([view["have_rel_cs2"]], dtype=np.float64), np.asarray(view["mass_factor"])]
    nonfinite = int(sum(np.count_nonzero(~np.isfinite(a)) for a in computed))
    report("G1_finite", nonfinite == 0, {"nonfinite_values": nonfinite})

    axis_errors = _axis_errors(logrho, view["logtemp"], view["ye"])
    point_ok = list(view["points"]) == [logrho.size, view["logtemp"].size, view["ye"].size]
    detail = {"axis_errors": axis_errors, "point_counts_match": point_ok}
    ok = not axis_errors and point_ok
    if reference is not None:
        source = reference["input"]
        same_axes = np.array_equal(view["logtemp"], source["logtemp"]) and np.array_equal(view["ye"], source["ye"])
        log_k = reference["log10_k"]
        tolerance = EPS * (np.abs(source["logrho"]) + abs(log_k))
        rho_ok = bool(np.all(np.abs(logrho - (source["logrho"] + log_k)) <= tolerance))
        detail.update(logtemp_ye_bitwise=same_axes, logrho_transform=rho_ok)
        ok = ok and same_axes and rho_ok
    report("G2_axes", ok, detail)

    loaded_e = _loaded_log_energy(fields["logenergy"])
    bad = int(np.count_nonzero(np.diff(loaded_e, axis=1) <= 0.0))
    del loaded_e
    report("G3_energy_order", bad == 0, {"non_increasing_intervals": bad})
    bad = int(np.count_nonzero(np.diff(fields["entropy"], axis=1) <= 0.0))
    report("G4_entropy_order", bad == 0, {"non_increasing_intervals": bad})
    bad = int(np.count_nonzero(~(fields["dedt"] > 0.0)))
    report("G5_cv", bad == 0, {"dedt_not_positive": bad})

    rho, pressure, first, second, w = _bulk_terms(
        logrho, fields["logenergy"], shift, fields["logpress"], fields["dpdrhoe"], fields["dpderho"]
    )
    cs2 = fields["cs2"]
    with np.errstate(invalid="ignore", over="ignore"):
        if view["r"] == 1:
            x = cs2 / C_SQUARED
            bulk_cs2 = cs2 * w / C_SQUARED
        else:
            x = cs2 * rho / w
            bulk_cs2 = cs2 * rho
    low_bound = LOW_BULK_FRACTION * (1.0 - VALIDATION_ULPS * EPS)
    high_bound = HIGH_BULK_FRACTION * (1.0 + VALIDATION_ULPS * EPS)
    finite = np.isfinite(x)
    below = int(np.count_nonzero(finite & (x < low_bound)))
    above = int(np.count_nonzero(finite & (x > high_bound)))
    nonfinite = int(np.count_nonzero(~finite))
    report("G6_sound_speed", below + above + nonfinite == 0,
           {"below": below, "above": above, "nonfinite": nonfinite, "x_max": _finite_maximum(x)})

    del x, finite
    bulk = first + second
    lower = LOW_BULK_FRACTION * w
    upper = HIGH_BULK_FRACTION * w
    clamp_counts = int(np.count_nonzero(bulk < lower)), int(np.count_nonzero(bulk > upper))
    unclamped = (bulk >= lower) & (bulk <= upper)
    tol = VALIDATION_ULPS * EPS
    with np.errstate(invalid="ignore", over="ignore"):
        identity = np.abs(bulk - bulk_cs2) <= tol * (np.abs(first) + np.abs(second) + np.abs(bulk_cs2))
        del first, second, w
        nearer = np.where(bulk < lower, lower, upper)
        del lower, upper, bulk
        clamp_ok = np.abs(bulk_cs2 - nearer) <= tol * np.abs(nearer)
        gamma_p = fields["gamma"] * pressure
        gamma_ok = np.abs(gamma_p - bulk_cs2) <= tol * (np.abs(gamma_p) + np.abs(bulk_cs2))
    del nearer, gamma_p, bulk_cs2
    munu_ok = np.abs(fields["munu"] - (fields["mu_e"] - fields["muhat"])) <= _munu_bound(fields, fields["munu"])
    g7 = {
        "unclamped_identity_failures": int(np.count_nonzero(unclamped & ~identity)),
        "clamped_bound_failures": int(np.count_nonzero(~unclamped & ~clamp_ok)),
        "gamma_failures": int(np.count_nonzero(~gamma_ok)),
        "munu_failures": int(np.count_nonzero(~munu_ok)),
    }
    report("G7_identities", not any(g7.values()), g7)

    del unclamped, identity, clamp_ok, gamma_ok, munu_ok
    with np.errstate(invalid="ignore"):
        h = (C_SQUARED + (10.0 ** fields["logenergy"] - shift) + pressure / rho) / C_SQUARED
    floor = 1.0 if (reference is not None and not reference["keep_shift"]) else 0.0
    bad = int(np.count_nonzero(~(h > floor)))
    report("G10_enthalpy", bad == 0, {"h_floor": floor, "failures": bad, "h_min": _finite_minimum(h)})

    del h, pressure
    if reference is not None:
        diagnostics = _reference_checks(view, reference, report, clamp_counts)
    results["G12_pressure_flag"] = {
        "loaded_pressure_non_increasing_intervals": diagnostics["loaded_pressure_non_increasing"]["intervals"],
        "loaded_enthalpy_decreasing_intervals": diagnostics["loaded_enthalpy_decreasing"]["intervals"],
        "loaded_enthalpy_tied_intervals": diagnostics["loaded_enthalpy_tied_intervals"],
    }
    return results, failures


def _reference_checks(view, reference, report, clamp_counts):
    fields = view["fields"]
    source = reference["input"]
    raw = source["fields"]
    pre = reference["pre_transform"]
    k = reference["k"]
    log_k = reference["log10_k"]

    worst = 0.0
    closed = {
        "logenergy": pre["logenergy"] - log_k,
        "dedt": pre["dedt"] / k,
        "dpdrhoe": pre["dpdrhoe"] / k,
        "dpderho": k * pre["dpderho"],
    }
    for name, expected in closed.items():
        with np.errstate(divide="ignore", invalid="ignore"):
            error = np.abs(fields[name] - expected) / np.abs(expected)
        error = np.where(fields[name] == expected, 0.0, error)
        worst = max(worst, float(np.max(error)))
    del closed, expected, error
    shift_ok = view["energy_shift"] == reference["energy_shift_out"]
    report("G8_transform", worst <= TRANSFORM_ULPS * EPS and shift_ok,
           {"max_relative_error_eps": worst / EPS, "energy_shift_ok": bool(shift_ok)})

    sets = reference["change_sets"]
    expected = {
        "logenergy": (raw["logenergy"] - log_k, sets["logenergy"]),
        "entropy": (raw["entropy"], sets["entropy"]),
        "logpress": (raw["logpress"], sets["logpress"]),
        "dedt": (raw["dedt"] / k, sets["dedt"]),
        "dpderho": (k * raw["dpderho"], sets["dpderho"]),
        "dpdrhoe": (raw["dpdrhoe"] / k, sets["dpdrhoe"]),
        "munu": (raw["munu"], sets["munu"]),
    }
    changed_outside = {}
    for name in FIELDS:
        if name in ("cs2", "gamma"):
            continue
        value, change_set = expected.get(name, (raw[name], sets.get(name)))
        differs = fields[name].view(np.uint64) != value.view(np.uint64)
        if change_set is not None:
            differs &= ~change_set
        changed_outside[name] = int(np.count_nonzero(differs))
    del expected, value, differs
    copied_mismatch = reference["copied_mismatch"]
    report("G9_non_change", not any(changed_outside.values()) and not copied_mismatch,
           {"changed_outside_sets": {k_: v for k_, v in changed_outside.items() if v},
            "copied_objects_differing": copied_mismatch})

    record = reference["record"]
    low, high = clamp_counts
    energy_changed = fields["logenergy"] != raw["logenergy"] - log_k
    energy_counts, energy_violation = _count_blocks(energy_changed, raw["logenergy"])
    continued, branch, switch, branch_counts = _continue_branches(
        source, pre["logenergy"], fields["entropy"], reference["m_ref"], reference["edge_blocks"]
    )
    branch_differences = sum(int(np.count_nonzero(fields[name] != continued[name])) for name in BRANCH_FIELDS)
    continued_pressure = continued["logpress"]
    del continued
    pressure_changed = fields["logpress"] != continued_pressure
    if record["pressure_repair"]:
        regressed, pressure_violation, pressure_spacing = _repair_pressure(continued_pressure, fields["entropy"], switch)
        pressure_differences = int(np.count_nonzero(regressed != fields["logpress"]))
        del regressed
    del continued_pressure
    nonfinite = ~np.isfinite(raw["dedt"]) | ~np.isfinite(raw["dpderho"]) | ~np.isfinite(raw["dpdrhoe"])
    item1 = ~(raw["dedt"] > 0.0) | nonfinite
    item3 = _temperature_neighbors(pressure_violation, switch) if record["pressure_repair"] else np.zeros_like(item1)
    is_bug, top_record = _top_row_test(raw["logpress"], source["logtemp"], raw["dedt"], raw["dpderho"])
    top = np.zeros_like(item1)
    top[:, -1, :] = is_bug
    recomputed = nonfinite | top | item3
    dedt_changed = fields["dedt"].view(np.uint64) != (raw["dedt"] / k).view(np.uint64)
    dpderho_changed = fields["dpderho"].view(np.uint64) != (k * raw["dpderho"]).view(np.uint64)
    dpdrhoe_changed = fields["dpdrhoe"].view(np.uint64) != (raw["dpdrhoe"] / k).view(np.uint64)
    energy = record["energy_repair"]
    derivatives = record["derivatives"]
    pairs = {
        "entropy nodes changed": (record["entropy_repair"]["nodes_changed"],
                                  int(np.count_nonzero(fields["entropy"] != raw["entropy"]))),
        "energy nodes per T row": (energy["nodes_changed_per_T_row"],
                                   np.count_nonzero(energy_changed, axis=(0, 2)).astype(int).tolist()),
        "item1 nodes": (derivatives["item1_nodes"], int(np.count_nonzero(item1))),
        "dedt changed outside item 1": (0, int(np.count_nonzero(dedt_changed & ~item1))),
        "nonfinite nodes": (derivatives["nonfinite_nodes"], int(np.count_nonzero(nonfinite))),
        "top-row test": (derivatives["top_row_test"], top_record),
        "top-row nodes": (derivatives["top_row_nodes"], int(np.count_nonzero(top))),
        "pressure-repair nodes": (derivatives["pressure_repair_nodes"], int(np.count_nonzero(item3))),
        "item1 also pressure repair": (derivatives["item1_nodes_also_pressure_repair"],
                                       int(np.count_nonzero(item1 & item3))),
        "item1 inside energy violation blocks": (derivatives["item1_inside_energy_violation_blocks"],
                                                 int(np.count_nonzero(item1 & energy_violation))),
        "dpderho changed outside items 1-3": (0, int(np.count_nonzero(dpderho_changed & ~recomputed))),
        "dpdrhoe changed outside items 1-4": (0, int(np.count_nonzero(dpdrhoe_changed & ~recomputed & ~branch))),
        "branch switches": ({key: record["branch_switches"][key] for key in branch_counts}, branch_counts),
        "branch fields differing from continuation": (0, branch_differences),
        "munu nodes replaced": (record["munu"]["nodes_replaced"], int(np.count_nonzero(fields["munu"] != raw["munu"]))),
        "projection low": (record["projection"]["low_clamps"], low),
        "projection high": (record["projection"]["high_clamps"], high),
    }
    for key, value in energy_counts.items():
        pairs[f"energy {key}"] = (energy[key], value)
    if record["pressure_repair"]:
        pairs["pressure nodes changed"] = (record["pressure_repair"]["nodes_changed"],
                                           int(np.count_nonzero(pressure_changed)))
        pairs["pressure differing from regression"] = (0, pressure_differences)
        for key, mask in (("violation_nodes", pressure_violation), ("spacing_only_nodes", pressure_spacing)):
            pairs[f"pressure {key}"] = (record["pressure_repair"][key], int(np.count_nonzero(pressure_changed & mask)))
    elif np.any(pressure_changed):
        pairs["pressure nodes changed"] = (0, int(np.count_nonzero(pressure_changed)))
    mismatches = {key: list(pair) for key, pair in pairs.items() if pair[0] != pair[1]}
    if _table_diagnostics(source, source["logrho"], raw["logenergy"], source["energy_shift"], raw["logpress"],
                          raw["entropy"], raw["dpderho"], raw["munu"], reference["keep_shift"]) \
            != record["recorded_only"]["input"]:
        mismatches["recorded_only_input"] = "differs from the input table"
    if _composition_record(source) != record["composition"]:
        mismatches["composition"] = "differs from the input table"
    if _composition_record(view) != record["composition_output"]:
        mismatches["composition_output"] = "differs from the written table"
    diagnostics = _table_diagnostics(
        view, view["logrho"], fields["logenergy"], view["energy_shift"], fields["logpress"],
        fields["entropy"], fields["dpderho"], fields["munu"], reference["keep_shift"],
        require_pressure_gaps=bool(record["pressure_repair"]),
    )
    if diagnostics != record["recorded_only"]["output"]:
        mismatches["recorded_only_output"] = "differs from the written table"
    if record["mass_factor_input"] != source["mass_factor_in"]:
        mismatches["mass_factor_input"] = "differs from the input table"
    if record["baryon_mass"] != reference["baryon_mass"]:
        mismatches["baryon_mass"] = "differs from the input Euler analysis"
    mass_ok = abs(view["mass_factor"][0] - k * reference["m_ref"]) <= 2.0 * EPS * k * reference["m_ref"]
    if not mass_ok:
        mismatches["mass_factor"] = [float(view["mass_factor"][0]), k * reference["m_ref"]]
    if sorted(reference["copied_names"]) != sorted(record["copied_objects"]):
        mismatches["copied_objects"] = "list differs from the written table"
    report("G11_record", not mismatches, {"mismatches": mismatches})
    return diagnostics


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def _walk_copy_tree(group, name, visited, path):
    _require_hard_link(group, name)
    obj = group[name]
    address = h5py.h5o.get_info(obj.id).addr
    if address in visited:
        raise CleaningError(f"HDF5 hard-link aliases {visited[address]} and {path} are unsupported")
    visited[address] = path
    if isinstance(obj, h5py.Dataset):
        _require_local_storage(obj)
    elif isinstance(obj, h5py.Group):
        for member in obj:
            _walk_copy_tree(obj, member, visited, f"{path}/{member}")


def _plan_copies(h5):
    visited = {}
    copied = []
    dropped = []
    for name in h5:
        if name != NN_GROUP:
            _walk_copy_tree(h5, name, visited, f"/{name}")
    for name in h5:
        if name in WRITTEN_NAMES:
            continue
        if name == NN_GROUP:
            dropped.append(name)
            continue
        copied.append(name)
    return copied, dropped


def _objects_equal(a, b):
    if isinstance(a, h5py.Group):
        if not isinstance(b, h5py.Group) or sorted(a) != sorted(b):
            return False
        return all(_objects_equal(a[m], b[m]) for m in a) and _attrs_equal(a, b)
    if isinstance(a, h5py.Dataset):
        if not isinstance(b, h5py.Dataset) or a.shape != b.shape or a.dtype != b.dtype:
            return False
        return _values_equal(a[()], b[()]) and _attrs_equal(a, b)
    if isinstance(a, h5py.Datatype):
        return isinstance(b, h5py.Datatype) and a.dtype == b.dtype and _attrs_equal(a, b)
    return type(a) is type(b)


def _attrs_equal(a, b):
    return sorted(a.attrs) == sorted(b.attrs) and all(_values_equal(a.attrs[k], b.attrs[k]) for k in a.attrs)


def _values_equal(x, y):
    """Bitwise equality of two values read by h5py (null dataspace, fixed-size, compound or variable-length)."""
    if isinstance(x, h5py.Empty) or isinstance(y, h5py.Empty):
        return isinstance(x, h5py.Empty) and isinstance(y, h5py.Empty) and x.dtype == y.dtype
    x, y = np.asarray(x), np.asarray(y)
    if x.dtype != y.dtype or x.shape != y.shape:
        return False
    if not x.dtype.hasobject:
        return x.tobytes() == y.tobytes()
    if x.dtype.names:
        return all(_values_equal(x[name], y[name]) for name in x.dtype.names)
    return all(_values_equal(u, v) if isinstance(u, (np.ndarray, bytes, str)) else type(u) is type(v) and u == v
               for u, v in zip(x.ravel(), y.ravel()))


def _create_exclusive_output(output):
    for _ in range(128):
        candidate = output.parent / f".{output.name}.{secrets.token_hex(12)}.tmp"
        try:
            return candidate, h5py.File(candidate, "x")
        except (FileExistsError, OSError) as error:
            if isinstance(error, FileExistsError) or getattr(error, "errno", None) == 17:
                continue
            raise
    raise CleaningError("could not allocate an exclusive temporary output file")


def _read_view(h5):
    view = {
        "points": [int(np.ravel(h5[name][()])[0]) for name in POINT_NAMES],
        "logrho": np.asarray(h5["logrho"][()], dtype=np.float64),
        "logtemp": np.asarray(h5["logtemp"][()], dtype=np.float64),
        "ye": np.asarray(h5["ye"][()], dtype=np.float64),
        "energy_shift": float(np.ravel(h5["energy_shift"][()])[0]),
        "have_rel_cs2": int(np.ravel(h5["have_rel_cs2"][()])[0]),
        "mass_factor": np.asarray(h5["mass_factor"][()], dtype=np.float64).ravel(),
        "fields": {name: np.asarray(h5[name][()], dtype=np.float64) for name in FIELDS},
    }
    view["r"] = view["have_rel_cs2"]
    return view


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def _input_view(table):
    return {
        "points": table["points"],
        "logrho": table["logrho"],
        "logtemp": table["logtemp"],
        "ye": table["ye"],
        "energy_shift": table["energy_shift"],
        "r": table["r_in"],
        "fields": table["fields"],
    }


def _input_record(table, m_ref_override, energy_reference):
    fields = table["fields"]
    detected, spreads, least_squares, reason = _baryon_mass(table)
    detected_mev = M_U_MEV if detected == "m_u" else M_N_MEV
    m_ref = detected_mev if m_ref_override is None else m_ref_override
    keep_shift = energy_reference == "keep-shift"
    record = {
        "energy_reference": energy_reference,
        "energy_shift_input": table["energy_shift"],
        "have_rel_cs2_input": table["r_in"],
        "mass_factor_input": table["mass_factor_in"],
        "baryon_mass": {
            "detected": detected,
            "detected_mev": detected_mev,
            "used_mev": m_ref,
            "euler_spread_m_u": spreads["m_u"],
            "euler_spread_m_n": spreads["m_n"],
            "least_squares_mev": least_squares,
            "least_squares_unavailable_reason": reason,
        },
        "relations_input": _relation_residuals(
            table, table["logrho"], fields["logenergy"], table["energy_shift"],
            fields["logpress"], fields["entropy"], m_ref,
        ),
        "recorded_only_input": _table_diagnostics(
            table, table["logrho"], fields["logenergy"], table["energy_shift"], fields["logpress"],
            fields["entropy"], fields["dpderho"], fields["munu"], keep_shift,
        ),
        "composition": _composition_record(table),
    }
    return record, m_ref


def check_table(path):
    """--check: validate a producer's table and return the input half of the record."""
    try:
        with h5py.File(Path(path), "r") as h5:
            table = _read_input(h5)
        return _check_record(table)
    except CleaningError:
        raise
    except Exception as error:
        raise CleaningError(str(error)) from error


def _check_record(table):
    record, _ = _input_record(table, None, "remove-shift")
    del record["energy_reference"]
    fields = table["fields"]
    checks, failures = _checks(_input_view(table), diagnostics=record["recorded_only_input"])
    record["defects"] = {
        "dedt_not_positive_or_nonfinite": int(np.count_nonzero(
            ~(fields["dedt"] > 0.0) | ~np.isfinite(fields["dedt"])
            | ~np.isfinite(fields["dpderho"]) | ~np.isfinite(fields["dpdrhoe"]))),
        "top_row": _top_row_test(fields["logpress"], table["logtemp"], fields["dedt"], fields["dpderho"])[1],
        "munu_nodes_violating": checks["G7_identities"]["munu_failures"],
    }
    record["checks"] = checks
    record["failed_checks"] = failures
    return record


def clean(input_path, output_path=None, energy_reference="remove-shift", baryon_mass_mev=None,
          repair_pressure=False):
    input_path = Path(input_path)
    output = Path(output_path) if output_path is not None else input_path.with_name(input_path.stem + "_adjusted.h5")
    if output.exists() or output.is_symlink():
        raise CleaningError(f"output {output} already exists")
    if not output.parent.is_dir():
        raise CleaningError("output parent directory does not exist")
    if baryon_mass_mev is not None and not (math.isfinite(baryon_mass_mev) and baryon_mass_mev > 0.0):
        raise CleaningError("--baryon-mass-mev must be finite and positive")
    if energy_reference not in ("remove-shift", "keep-shift"):
        raise CleaningError("--energy-reference must be remove-shift or keep-shift")

    input_h5 = None
    output_h5 = None
    temporary = None
    try:
        input_h5 = h5py.File(input_path, "r")
        table = _read_input(input_h5)
        copied, dropped = _plan_copies(input_h5)
        fields = table["fields"]
        shift = table["energy_shift"]
        keep_shift = energy_reference == "keep-shift"
        k = 1.0 if keep_shift else 1.0 - shift / C_SQUARED
        log_k = 0.0 if keep_shift else math.log10(k)
        record, m_ref = _input_record(table, baryon_mass_mev, energy_reference)
        logtemp = table["logtemp"]
        temperature = 10.0 ** logtemp
        kappa = MEV_TO_ERG / (m_ref * MEV_TO_ERG / C_SQUARED)

        # Repair 1: entropy, then energy
        entropy = _repair_entropy(fields["entropy"])
        entropy_changed = entropy != fields["entropy"]
        delta_s = np.abs(entropy - fields["entropy"])
        energy = _repair_energy(table, entropy, temperature, kappa, log_k)
        logenergy = energy["filled"]
        energy_changed = logenergy - log_k != fields["logenergy"] - log_k
        energy_counts, energy_violation = _count_blocks(energy_changed, fields["logenergy"])
        delta_ln_e = np.abs(logenergy - fields["logenergy"]) * LN10
        ratios = []
        for iy, ir in zip(*np.nonzero(np.any(energy_changed, axis=1))):
            rows = energy_changed[iy, :, ir] & (fields["dedt"][iy, :, ir] > 0.0)
            ln_e = logenergy[iy, :, ir] * LN10
            estimate = 10.0 ** logenergy[iy, :, ir] / temperature * _monotone_derivative(logtemp * LN10, ln_e)
            ratios.extend((fields["dedt"][iy, rows, ir] / estimate[rows]).tolist())
        loaded = _loaded_log_energy(logenergy)
        if not np.all(np.diff(loaded, axis=1) > 0.0) or not np.all(np.diff(entropy, axis=1) > 0.0):
            raise CleaningError("energy or entropy repair did not give a strictly increasing loaded ray")
        record["entropy_repair"] = {
            "nodes_changed": int(np.count_nonzero(entropy_changed)),
            "max_abs_delta_s": _maximum(delta_s[entropy_changed]),
            "max_location": _argmax_location(table, delta_s),
        }
        del delta_s, loaded
        interior = energy["interior_blocks"]
        edge = energy["edge_blocks"]
        record["energy_repair"] = {
            **energy_counts,
            "max_abs_delta_ln_E": _maximum(delta_ln_e[energy_changed]),
            "max_location": _argmax_location(table, np.where(energy_changed, delta_ln_e, 0.0)),
            "nodes_changed_per_T_row": np.count_nonzero(energy_changed, axis=(0, 2)).astype(int).tolist(),
            "interior_block_first_law_median": {
                "raw": _first_law_edges(fields["logenergy"], entropy, temperature, kappa, interior),
                "regression": _first_law_edges(energy["regressed"], entropy, temperature, kappa, interior),
                "filled": _first_law_edges(logenergy, entropy, temperature, kappa, interior),
            },
            "edge_block_first_law_median": {
                "raw": _first_law_edges(fields["logenergy"], entropy, temperature, kappa, edge),
                "regression": _first_law_edges(energy["regressed"], entropy, temperature, kappa, edge),
                "filled": _first_law_edges(logenergy, entropy, temperature, kappa, edge),
            },
            "stored_dedt_over_repaired_secant": {"median": _finite_median(ratios), "maximum": _finite_maximum(ratios)},
        }
        del energy, delta_ln_e, ratios
        continued, branch, switch, branch_counts = _continue_branches(table, logenergy, entropy, m_ref, edge)
        record["branch_switches"] = {
            **branch_counts,
            "max_abs_delta_ln_P": _maximum(np.abs(continued["logpress"][branch] - fields["logpress"][branch]) * LN10),
            "max_abs_delta": {name: _maximum(np.abs(continued[name][branch] - fields[name][branch])) for name in BRANCH_FIELDS},
        }

        # Repair 2: optional pressure repair
        logpress = continued["logpress"]
        pressure_violation = None
        record["pressure_repair"] = None
        if repair_pressure:
            logpress, pressure_violation, pressure_spacing = _repair_pressure(continued["logpress"], entropy, switch)
            pressure_changed = logpress != continued["logpress"]
            record["pressure_repair"] = {
                "nodes_changed": int(np.count_nonzero(pressure_changed)),
                "violation_nodes": int(np.count_nonzero(pressure_changed & pressure_violation)),
                "spacing_only_nodes": int(np.count_nonzero(pressure_changed & pressure_spacing)),
                "max_abs_delta_ln_P": _maximum(np.abs(logpress - continued["logpress"])[pressure_changed] * LN10),
            }
            del pressure_changed, pressure_spacing

        # Repair 3: derivative fields
        deriv = _derivatives(table, logenergy, logpress, pressure_violation,
                             fields["dedt"], fields["dpderho"], fields["dpdrhoe"], branch, switch)
        del switch, pressure_violation

        # Repair 4: munu
        canonical = continued["mu_e"] - continued["muhat"]
        munu_set = np.abs(fields["munu"] - canonical) > _munu_bound({**fields, **continued}, fields["munu"])
        munu = np.where(munu_set, canonical, fields["munu"])
        record["munu"] = {
            "nodes_replaced": int(np.count_nonzero(munu_set)),
            "max_abs_delta_mev": _maximum(np.abs(fields["munu"] - canonical)[munu_set]),
        }
        del canonical

        # Repair 5: energy reference and baryon mass
        shift_out = shift if keep_shift else 0.0
        out = {**fields, **continued}
        out.update(
            entropy=entropy,
            logenergy=logenergy - log_k,
            logpress=logpress,
            dedt=deriv["dedt"] / k,
            dpdrhoe=deriv["dpdrhoe"] / k,
            dpderho=k * deriv["dpderho"],
            munu=munu,
        )
        del continued
        logrho_out = table["logrho"] + log_k
        mass_factor = k * m_ref

        # Repair 6: cs2 and gamma from the written values
        projection = _project(logrho_out, out["logenergy"], shift_out, logpress, out["dpdrhoe"], out["dpderho"])
        out["cs2"] = projection["cs2"]
        out["gamma"] = projection["gamma"]
        record["projection"] = {
            "low_clamps": projection["low"],
            "high_clamps": projection["high"],
            "max_pre_projection_cs_rel2": projection["max_cs_rel2"],
        }

        item1 = deriv["item1"]
        with np.errstate(divide="ignore", invalid="ignore"):
            dpdt = deriv.pop("item1_dpdt")
            mismatch = np.abs(deriv["dpderho"][item1] * deriv["dedt"][item1] / dpdt - 1.0)
        rho_out = (10.0 ** logrho_out)[None, None, :]
        rho_item1 = np.broadcast_to(rho_out, item1.shape)[item1]
        terms = ((np.abs(projection["first"][item1]) + np.abs(projection["second"][item1]))
                 / projection["enthalpy_density"][item1])
        del projection
        record["derivatives"] = {
            "item1_nodes": int(np.count_nonzero(item1)),
            "nonfinite_nodes": int(np.count_nonzero(deriv["nonfinite"])),
            "top_row_nodes": int(np.count_nonzero(deriv["top"])),
            "pressure_repair_nodes": int(np.count_nonzero(deriv["item3"])),
            "item1_nodes_also_pressure_repair": int(np.count_nonzero(item1 & deriv["item3"])),
            "top_row_test": deriv["top_record"],
            "item1_inside_energy_violation_blocks": int(np.count_nonzero(item1 & energy_violation)),
            "item1_max_abs_dpderho_over_rho": _maximum(np.abs(out["dpderho"][item1] / rho_item1)),
            "item1_max_bulk_terms_over_w": _maximum(terms),
            "item1_max_abs_dpderho_dedt_over_dPdT_minus_1": _finite_maximum(mismatch),
        }
        del dpdt, mismatch, terms, rho_item1
        record["energy_reference_transform"] = {
            "k": k,
            "log10_k": log_k,
            "energy_shift_output": shift_out,
            "mass_factor_mev": mass_factor,
            "nrpyleakage_nb_bias_factor": mass_factor / M_U_MEV,
            "nrpyleakage_density_constant_factor": NRPYLEAKAGE_GEOM_TO_CGS_D * CGS_TO_CODE_DENSITY,
        }
        out_table = {**table, "logrho": logrho_out, "fields": out}
        record["relations_output"] = _relation_residuals(
            out_table, logrho_out, out["logenergy"], shift_out, logpress, entropy, mass_factor,
        )
        record["recorded_only"] = {
            "input": record.pop("recorded_only_input"),
            "output": _table_diagnostics(out_table, logrho_out, out["logenergy"], shift_out, logpress, entropy,
                                         out["dpderho"], munu, keep_shift),
        }
        record["composition_output"] = _composition_record(out_table)
        record["copied_objects"] = copied
        record["dropped_groups"] = dropped
        if dropped:
            print(
                "adjust_and_clean_table: warning: dropped /grhayl_nn_c2p; its model maps the raw table's "
                "variables. GRHayLib aborts at initialization on this table when "
                "enable_backup_nn_primitive_guess = \"yes\" until a model is trained on the cleaned table.",
                file=sys.stderr,
            )
        manifest = json.dumps(record, allow_nan=False)

        temporary, output_h5 = _create_exclusive_output(output)
        n_rho, n_t, n_ye = table["points"]
        for name, count in zip(POINT_NAMES, (n_rho, n_t, n_ye)):
            output_h5.create_dataset(name, data=np.asarray([count], dtype=np.int32))
        output_h5.create_dataset("logrho", data=logrho_out)
        output_h5.create_dataset("logtemp", data=table["logtemp"])
        output_h5.create_dataset("ye", data=table["ye"])
        output_h5.create_dataset("energy_shift", data=np.asarray([shift_out], dtype=np.float64))
        for name in FIELDS:
            output_h5.create_dataset(name, data=np.ascontiguousarray(out[name], dtype=np.float64))
        output_h5.create_dataset("have_rel_cs2", data=np.asarray([0], dtype=np.int32))
        output_h5.create_dataset("mass_factor", data=np.asarray([mass_factor], dtype=np.float64))
        for name in copied:
            input_h5.copy(input_h5[name], output_h5, name=name)
        group = output_h5.create_group(MANIFEST_GROUP)
        group.create_dataset("manifest_json", data=manifest, dtype=h5py.string_dtype("utf-8"))
        output_h5.flush()
        output_h5.close()
        output_h5 = None

        pressure_set = logpress != fields["logpress"]
        del out_table, out, entropy, logpress, munu
        with h5py.File(temporary, "r") as written:
            view = _read_view(written)
            copied_mismatch = [name for name in copied if not _objects_equal(input_h5[name], written[name])]
            copied_names = [name for name in written if name not in WRITTEN_NAMES and name != MANIFEST_GROUP]
            stored_manifest = json.loads(written[MANIFEST_GROUP]["manifest_json"][()].decode("utf-8"))
        reference = {
            "input": table,
            "edge_blocks": edge,
            "pre_transform": {"logenergy": logenergy, "dedt": deriv["dedt"], "dpdrhoe": deriv["dpdrhoe"],
                              "dpderho": deriv["dpderho"]},
            "k": k,
            "log10_k": log_k,
            "energy_shift_out": shift_out,
            "m_ref": m_ref,
            "keep_shift": keep_shift,
            "change_sets": {
                "logenergy": energy_changed,
                "entropy": entropy_changed,
                "logpress": pressure_set,
                "dedt": item1,
                "dpderho": deriv["nonfinite"] | deriv["top"] | deriv["item3"],
                "dpdrhoe": deriv["nonfinite"] | deriv["top"] | deriv["item3"] | branch,
                "munu": munu_set,
                **{name: branch for name in BRANCH_FIELDS},
            },
            "record": stored_manifest,
            "baryon_mass": record["baryon_mass"],
            "copied_mismatch": copied_mismatch,
            "copied_names": copied_names,
        }
        checks, failures = _checks(view, reference=reference)
        if failures:
            raise CleaningError(
                "output failed validation: " + json.dumps({name: checks[name] for name in failures})
            )
        input_h5.close()
        input_h5 = None
        try:
            os.link(temporary, output)
        except FileExistsError as error:
            raise CleaningError(f"output {output} already exists") from error
        except OSError as error:
            raise CleaningError(f"atomic publication failed: {error}") from error
        os.unlink(temporary)
        temporary = None
        record["checks"] = checks
        return record
    except BaseException as error:
        actions = []
        if output_h5 is not None:
            actions.append(("temporary output close", output_h5.close))
        if input_h5 is not None:
            actions.append(("input HDF5 close", input_h5.close))
        if temporary is not None:
            actions.append(("temporary output removal", lambda: _remove_owned_file(temporary)))
        _cleanup(actions, error)
        if isinstance(error, CleaningError) or not isinstance(error, Exception):
            raise
        converted = CleaningError(str(error))
        converted.cleanup_failures = getattr(error, "cleanup_failures", ())
        raise converted from error


class _ArgumentParser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def _parse_arguments(argv):
    parser = _ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("input")
    parser.add_argument("--output")
    parser.add_argument("--energy-reference", choices=("remove-shift", "keep-shift"), default="remove-shift")
    parser.add_argument("--baryon-mass-mev", type=float)
    parser.add_argument("--repair-pressure", action="store_true")
    parser.add_argument("--check", action="store_true")
    try:
        arguments = parser.parse_args(argv)
    except ValueError as error:
        print(f"adjust_and_clean_table: CLI error: {error}", file=sys.stderr)
        return None
    mass = arguments.baryon_mass_mev
    if mass is not None and not (math.isfinite(mass) and mass > 0.0):
        print("adjust_and_clean_table: CLI error: --baryon-mass-mev must be finite and positive", file=sys.stderr)
        return None
    return arguments


def main(argv=None):
    arguments = _parse_arguments(argv)
    if arguments is None:
        return 2
    try:
        if arguments.check:
            report = check_table(arguments.input)
        else:
            report = clean(arguments.input, arguments.output, arguments.energy_reference,
                           arguments.baryon_mass_mev, arguments.repair_pressure)
        text = json.dumps(report, allow_nan=False, indent=1)
    except CleaningError as error:
        print(f"adjust_and_clean_table: {error}", file=sys.stderr)
        for failure in getattr(error, "cleanup_failures", ()):
            print(f"adjust_and_clean_table: cleanup: {failure}", file=sys.stderr)
        return 1
    except (OSError, ValueError) as error:
        print(f"adjust_and_clean_table: {error}", file=sys.stderr)
        return 1
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
