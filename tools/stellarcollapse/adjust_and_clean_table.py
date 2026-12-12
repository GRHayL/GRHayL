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


def _cleanup(actions, primary_error=None):
    failures = []
    for description, action in actions:
        try:
            action()
        except Exception as error:
            failures.append(f"{description} failed: {error}")
    if not failures:
        return
    if primary_error is None:
        raise CleaningError("; ".join(failures))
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
    if value.shape not in shapes:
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
        _require_hard_link(h5, "mass_factor")
        if isinstance(h5["mass_factor"], h5py.Dataset) and h5["mass_factor"].dtype.kind in "iuf":
            mass_factor_in = np.asarray(h5["mass_factor"][()], dtype=np.float64).ravel().tolist()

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
        "shape": shape,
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
    """Least-squares change with v_{j+1} - v_j >= steps_j; one-node pools keep v_j bitwise."""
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
    start = 0
    for mean, weight in zip(means, weights):
        if weight > 1:
            result[start:start + weight] = mean + offsets[start:start + weight]
        start += weight
    return result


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


def _loaded_log_enthalpy(logrho, logenergy, energy_shift, logpress):
    rho = np.exp(logrho * LN10 + math.log(CGS_TO_CODE_DENSITY))[None, None, :]
    pressure = np.exp(logpress * LN10 + math.log(CGS_TO_CODE_PRESSURE))
    eps = np.exp(_loaded_log_energy(logenergy)) - energy_shift * CGS_TO_CODE_ENERGY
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
    """Maximal runs a..b of changed nodes on one ray, with is_violation when a raw
    interval in [max(a-1, 0), min(b, N-2)] is <= 0."""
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
    differences = np.diff(raw, axis=1)
    for iy, ir in zip(*np.nonzero(np.any(changed, axis=1))):
        for a, b, is_violation in _blocks(changed[iy, :, ir], differences[iy, :, ir]):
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


def _temperature_neighbors(mask):
    dilated = mask.copy()
    dilated[:, 1:, :] |= mask[:, :-1, :]
    dilated[:, :-1, :] |= mask[:, 1:, :]
    return dilated


def _regress_rays(field):
    """Apply the stepped strict isotonic regression along T on every ray that needs it.

    Returns the regression result, the per-ray block list, and masks of the
    violation-block and spacing-only-block nodes.
    """
    rays = np.moveaxis(field, 1, -1)
    regressed = field.copy()
    out_rays = np.moveaxis(regressed, 1, -1)
    violation = np.zeros(field.shape, dtype=bool)
    spacing_only = np.zeros(field.shape, dtype=bool)
    violation_rays = np.moveaxis(violation, 1, -1)
    spacing_rays = np.moveaxis(spacing_only, 1, -1)
    steps = _steps(rays)
    needs = np.any(np.diff(rays, axis=-1) < steps, axis=-1)
    blocks = []
    for iy, ir in zip(*np.nonzero(needs)):
        values = rays[iy, ir]
        result = _strict_isotonic_steps(values, steps[iy, ir])
        out_rays[iy, ir] = result
        for a, b, is_violation in _blocks(result != values, np.diff(values)):
            (violation_rays if is_violation else spacing_rays)[iy, ir, a:b + 1] = True
            blocks.append((int(iy), int(ir), a, b, is_violation))
    return regressed, blocks, violation, spacing_only


def _repair_entropy(entropy):
    repaired, _, _, _ = _regress_rays(entropy)
    return repaired


def _branch_runs(logenergy):
    """Off-branch runs of the energy edge blocks (README repair 1, "Branch switches").

    In an energy violation block with one anchor, a node is off the anchor's branch when its raw log E is above
    (anchor above) or below (anchor below) some raw value between it and the anchor. A run of such nodes
    continues from the on-branch node next to it on the anchor side; its switch intervals are the intervals from
    that node through the run where raw log E decreases with T. Returns the switch intervals, the run
    nodes, and for each node the T index of the node it continues from (its own index elsewhere).
    """
    _, blocks, _, _ = _regress_rays(logenergy)
    n_t = logenergy.shape[1]
    switch = np.zeros((logenergy.shape[0], n_t - 1, logenergy.shape[2]), dtype=bool)
    moved = np.zeros(logenergy.shape, dtype=bool)
    source = np.broadcast_to(np.arange(n_t)[None, :, None], logenergy.shape).copy()
    for iy, ir, a, b, is_violation in blocks:
        if not is_violation or (a == 0) == (b == n_t - 1):
            continue
        ray = logenergy[iy, :, ir]
        step, order, bound = (1, range(b, -1, -1), ray[b + 1]) if a == 0 else (-1, range(a, n_t), ray[a - 1])
        start = None
        for j in order:
            if (ray[j] > bound) if step == 1 else (ray[j] < bound):
                start = j + step if start is None else start
                moved[iy, j, ir] = True
                source[iy, j, ir] = start
                m = min(j, j + step)
                switch[iy, m, ir] |= ray[m + 1] < ray[m]
            else:
                start = None
                bound = ray[j]
    return switch, moved, source


def _across_switches(values, switch, moved, source):
    """Add to each run node the field's raw jumps across the run's switch intervals (a nonfinite jump counts as
    zero), so the field continues from the on-branch node and keeps its raw T-steps elsewhere."""
    jumps = np.diff(values, axis=1)
    jumps = np.where(switch & np.isfinite(jumps), jumps, 0.0)
    partial = np.concatenate((np.zeros_like(values[:, :1, :]), np.cumsum(jumps, axis=1)), axis=1)
    return np.where(moved, values + np.take_along_axis(partial, source, axis=1) - partial, values)


def _continue_branches(table, logenergy, entropy, m_b_mev):
    """README repair 1, "Branch switches": continue P (linearly) and the chemical potentials across the switch
    intervals of each off-branch run, and copy the composition of the node the run continues from. A run is
    continued only where no two of its switch intervals are adjacent, every continued P is positive, every run
    node's |ln P - ln P(source)| drops, and the run's largest |R - R_ray| of the Euler relation, with the filled
    energy, drops below its value with the raw fields; R_ray is the median of R with the raw fields over the ray's
    nodes the energy repair left unchanged. Returns the written fields, the continued run nodes, and the record
    counts."""
    fields = table["fields"]
    switch, moved, source = _branch_runs(fields["logenergy"])
    trial = {name: _across_switches(fields[name], switch, moved, source) for name in BRANCH_POTENTIALS}
    trial.update({name: np.take_along_axis(fields[name], source, axis=1) for name in BRANCH_COMPOSITION})
    pressure = _across_switches(10.0 ** fields["logpress"], switch, moved, source)
    positive = pressure > 0.0
    trial["logpress"] = np.where(moved & positive, np.log10(np.where(positive, pressure, 1.0)), fields["logpress"])
    args = (table["logrho"], logenergy, table["energy_shift"])
    before = _euler_residual(table, *args, fields["logpress"], entropy, m_b_mev)[0]
    after = _euler_residual({**table, "fields": {**fields, **trial}}, *args, trial["logpress"], entropy, m_b_mev)[0]
    unchanged = logenergy == fields["logenergy"]
    kept = dropped = 0
    for iy, ir in zip(*np.nonzero(np.any(moved, axis=1))):
        center = np.median(before[iy, unchanged[iy, :, ir], ir])
        for start in sorted(set(source[iy, moved[iy, :, ir], ir].tolist())):
            run = np.nonzero(moved[iy, :, ir] & (source[iy, :, ir] == start))[0]
            switches = np.nonzero(switch[iy, min(run[0], start):max(run[-1], start), ir])[0]
            log_p = fields["logpress"][iy, start, ir]
            nearer = np.all(np.abs(trial["logpress"][iy, run, ir] - log_p)
                            < np.abs(fields["logpress"][iy, run, ir] - log_p))
            euler = (np.max(np.abs(after[iy, run, ir] - center))
                     < np.max(np.abs(before[iy, run, ir] - center)))
            if not np.any(np.diff(switches) == 1) and np.all(positive[iy, run, ir]) and nearer and euler:
                kept += 1
                continue
            dropped += 1
            moved[iy, run, ir] = False
            switch[iy, run if start > run[-1] else run - 1, ir] = False
    continued = {name: np.where(moved, trial[name], fields[name]) for name in (*BRANCH_FIELDS, "logpress")}
    counts = {"runs_continued": kept, "runs_kept_raw": dropped, "switch_intervals": int(np.count_nonzero(switch)),
              "nodes_moved": int(np.count_nonzero(moved))}
    return continued, moved, counts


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


def _repair_energy(logenergy, entropy, temperature, kappa):
    """README repair 1: regression, then the first-law fill of violation blocks (interior and edge)."""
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


def _derivatives(table, logenergy, logpress, pressure_violation, dedt_in, dpderho_in, dpdrhoe_in, branch):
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
    dpdt_stencil = pressure / t3 * _second_order_derivative(ln_p, d_t, 1)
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

    def split(mask, dpdt):
        dpderho[mask] = dpdt[mask] / dedt[mask]
        dpdrhoe[mask] = dpdrho[mask] - dpdt[mask] * dedrho[mask] / dedt[mask]

    split(nonfinite, dpdt_stencil)

    is_bug, top_record = _top_row_test(table["fields"]["logpress"], logtemp, dedt_in, dpderho_in)
    top = np.zeros(dedt.shape, dtype=bool)
    if is_bug:
        top[:, -1, :] = True
        dpdt_top = np.zeros(dedt.shape)
        dpdt_top[:, -1, :] = (
            (logpress[:, -1, :] - logpress[:, -2, :]) / (logtemp[-1] - logtemp[-2])
            * pressure[:, -1, :] / temperature[-1]
        )
        split(top, dpdt_top)

    item3 = np.zeros(dedt.shape, dtype=bool)
    if pressure_violation is not None:
        item3 = _temperature_neighbors(pressure_violation)
        dpdt_monotone = np.zeros(dedt.shape)
        for iy, ir in zip(*np.nonzero(np.any(item3, axis=1))):
            dpdt_monotone[iy, :, ir] = pressure[iy, :, ir] / temperature * _monotone_derivative(ln_t, ln_p[iy, :, ir])
        split(item3, dpdt_monotone)

    dpdrhoe[branch] = (dpdrho - dpderho * dedrho)[branch]
    return {
        "dedt": dedt,
        "dpderho": dpderho,
        "dpdrhoe": dpdrhoe,
        "item1": item1,
        "nonfinite": nonfinite,
        "top": top,
        "item3": item3,
        "top_record": top_record,
        "dpdt_stencil": dpdt_stencil,
    }


# ---------------------------------------------------------------------------
# README repairs 4 and 5: chemical potentials and the baryon mass
# ---------------------------------------------------------------------------

def _munu_bound(fields, munu):
    return MUNU_ULPS * EPS * (np.abs(fields["mu_e"]) + np.abs(fields["mu_n"]) + np.abs(fields["mu_p"]) + np.abs(munu))


def _euler_residual(table, logrho, logenergy, energy_shift, logpress, entropy, m_b_mev):
    """Euler relation per baryon in MeV with the Y_e m_e c^2 term (README "Baryon-mass reference")."""
    fields = table["fields"]
    ye = table["ye"][:, None, None]
    rho = (10.0 ** logrho)[None, None, :]
    eps_over_c2 = (10.0 ** logenergy - energy_shift) / C_SQUARED
    p_over_rhoc2 = 10.0 ** logpress / (rho * C_SQUARED)
    chemical = (1.0 - ye) * fields["mu_n"] + ye * (fields["mu_p"] + fields["mu_e"])
    ts = (10.0 ** table["logtemp"])[None, :, None] * entropy
    residual = m_b_mev * (1.0 + eps_over_c2) + m_b_mev * p_over_rhoc2 - ts - chemical + ye * M_E_MEV
    return residual, eps_over_c2, p_over_rhoc2, ts, chemical, ye


def _baryon_mass(table):
    fields = table["fields"]
    args = (table, table["logrho"], fields["logenergy"], table["energy_shift"], fields["logpress"], fields["entropy"])
    spreads = {}
    for name, mass in (("m_u", M_U_MEV), ("m_n", M_N_MEV)):
        residual, eps_over_c2, p_over_rhoc2, ts, chemical, ye = _euler_residual(*args, mass)
        scale = mass * np.abs(eps_over_c2) + mass * p_over_rhoc2 + np.abs(ts) + np.abs(chemical) + ye * M_E_MEV
        spreads[name] = float(np.median(np.abs(residual - np.median(residual)) / scale))
    detected = "m_u" if spreads["m_u"] <= spreads["m_n"] else "m_n"
    _, eps_over_c2, p_over_rhoc2, ts, chemical, ye = _euler_residual(*args, M_U_MEV)
    x = np.broadcast_to(eps_over_c2 + p_over_rhoc2, ts.shape).ravel()
    y = np.broadcast_to(ts + chemical - ye * M_E_MEV, ts.shape).ravel()
    xc = x - np.mean(x)
    least_squares = float(np.dot(xc, y - np.mean(y)) / np.dot(xc, xc))
    return detected, spreads, least_squares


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
    per_stride = {}
    with np.errstate(divide="ignore", invalid="ignore"):
        for stride in (1, 2):
            de_drho = _centered(energy, d_rho, 2, stride)
            dp_dt = _centered(pressure, d_t, 1, stride)
            de_dt = _centered(energy, d_t, 1, stride)
            ds_dt = _centered(entropy, d_t, 1, stride)
            ds_drho = _centered(entropy, d_rho, 2, stride)
            rhs = (pressure - dp_dt) / rho
            energy_pressure = np.abs(de_drho - rhs) / (np.abs(de_drho) + np.abs(pressure / rho) + np.abs(dp_dt / rho))
            heat = kappa * temperature * ds_dt
            first_law = np.abs(de_dt - heat) / np.maximum(np.abs(de_dt), np.abs(heat))
            rhs3 = -(dp_dt / (rho * temperature)) / kappa
            entropy_pressure = np.abs(ds_drho - rhs3) / (np.abs(ds_drho) + np.abs(rhs3))
            per_stride[stride] = (energy_pressure, first_law, entropy_pressure)
        record = {}
        inner = (slice(None), slice(1, -1), slice(1, -1))
        for index, name in enumerate(("maxwell_energy_pressure", "first_law_T", "maxwell_entropy_pressure")):
            record[name] = _percentiles(per_stride[1][index][inner])
        common = (slice(None), slice(2, -2), slice(2, -2))
        for index, name in ((0, "maxwell_energy_pressure"), (1, "first_law_T")):
            fine = per_stride[1][index][common]
            coarse = per_stride[2][index][common]
            ok = np.isfinite(fine) & np.isfinite(coarse) & (fine > 0.0)
            record[f"{name}_ratio_2D_over_D"] = _percentiles(coarse[ok] / fine[ok], (10, 50))
    residual = _euler_residual(table, logrho, logenergy, energy_shift, logpress, entropy, m_b_mev)[0]
    record["euler_abs_residual_mev"] = _percentiles(np.abs(residual - np.median(residual)))
    return record


def _ray_counts(mask_intervals):
    return {"intervals": int(np.count_nonzero(mask_intervals)), "rays": int(np.count_nonzero(np.any(mask_intervals, axis=1)))}


def _sign_change_rays(values):
    return int(np.count_nonzero(np.any(values <= 0.0, axis=1) & np.any(values > 0.0, axis=1)))


def _table_diagnostics(table, logrho, logenergy, energy_shift, logpress, entropy, dpderho, munu, keep_shift):
    """Recorded-only quantities of one table (README "Record"), input or output."""
    fields = table["fields"]
    rho = (10.0 ** logrho)[None, None, :]
    pressure = 10.0 ** logpress
    eps = 10.0 ** logenergy - energy_shift
    loaded_e = _loaded_log_energy(logenergy)
    gaps = np.diff(loaded_e, axis=1) < ROOT_PRECISION * np.maximum(np.abs(loaded_e[:, :-1]), np.abs(loaded_e[:, 1:]))
    loaded_p = logpress * LN10 + math.log(CGS_TO_CODE_PRESSURE)
    with np.errstate(divide="ignore", invalid="ignore"):
        loaded_h = _loaded_log_enthalpy(logrho, logenergy, energy_shift, logpress)
    h_steps = np.diff(loaded_h, axis=1)
    dpdrho_t = _centered(logpress, _spacing(logrho), 2, 1)[:, 1:-1, 1:-1]
    pole = 1.0 + dpderho / rho
    record = {
        "loaded_energy_gaps_below_tolerance": int(np.count_nonzero(gaps)),
        "loaded_energy_sign_change_rays": _sign_change_rays(loaded_e),
        "entropy_sign_change_rays": _sign_change_rays(entropy),
        "loaded_pressure_non_increasing": _ray_counts(np.diff(loaded_p, axis=1) <= 0.0),
        "loaded_enthalpy_decreasing": _ray_counts(h_steps < 0.0),
        "loaded_enthalpy_tied_intervals": int(np.count_nonzero(h_steps == 0.0)),
        "dPdrho_T_negative_interior_nodes": int(np.count_nonzero(dpdrho_t < 0.0)),
        "noble2d_pole_nodes": int(np.count_nonzero(pole <= 0.0)),
        "noble2d_pole_minimum": _finite_minimum(pole[pole <= 0.0]),
        "negative_entropy_nodes": int(np.count_nonzero(entropy < 0.0)),
        "entropy_minimum": float(np.min(entropy)),
        "pressure_above_energy_density_nodes": int(np.count_nonzero(pressure > rho * (C_SQUARED + eps))),
        "munu_identity_max_mev": float(np.max(np.abs(munu - (fields["mu_e"] - fields["muhat"])))),
    }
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

def _checks(view, mode, reference=None):
    """Checks G1-G12 on a table view. mode is "output" or "check" (a producer's input).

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
    if mode == "output":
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
    below = int(np.count_nonzero(~(x >= low_bound)))
    above = int(np.count_nonzero(~(x <= high_bound)))
    report("G6_sound_speed", below == 0 and above == 0, {"below": below, "above": above, "x_max": _finite_maximum(x)})

    bulk = first + second
    lower = LOW_BULK_FRACTION * w
    upper = HIGH_BULK_FRACTION * w
    unclamped = (bulk >= lower) & (bulk <= upper)
    tol = VALIDATION_ULPS * EPS
    with np.errstate(invalid="ignore", over="ignore"):
        identity = np.abs(bulk - bulk_cs2) <= tol * (np.abs(first) + np.abs(second) + np.abs(bulk_cs2))
        nearer = np.where(bulk < lower, lower, upper)
        clamp_ok = np.abs(bulk_cs2 - nearer) <= tol * np.abs(nearer)
        gamma_p = fields["gamma"] * pressure
        gamma_ok = np.abs(gamma_p - bulk_cs2) <= tol * (np.abs(gamma_p) + np.abs(bulk_cs2))
    munu_ok = np.abs(fields["munu"] - (fields["mu_e"] - fields["muhat"])) <= _munu_bound(fields, fields["munu"])
    g7 = {
        "unclamped_identity_failures": int(np.count_nonzero(unclamped & ~identity)),
        "clamped_bound_failures": int(np.count_nonzero(~unclamped & ~clamp_ok)),
        "gamma_failures": int(np.count_nonzero(~gamma_ok)),
        "munu_failures": int(np.count_nonzero(~munu_ok)),
    }
    report("G7_identities", not any(g7.values()), g7)

    with np.errstate(invalid="ignore"):
        h = (C_SQUARED + (10.0 ** fields["logenergy"] - shift) + pressure / rho) / C_SQUARED
    floor = 1.0 if (reference is not None and not reference["keep_shift"]) else 0.0
    bad = int(np.count_nonzero(~(h > floor)))
    report("G10_enthalpy", bad == 0, {"h_floor": floor, "failures": bad, "h_min": _finite_minimum(h)})

    loaded_p = fields["logpress"] * LN10 + math.log(CGS_TO_CODE_PRESSURE)
    with np.errstate(divide="ignore", invalid="ignore"):
        loaded_h = _loaded_log_enthalpy(logrho, fields["logenergy"], shift, fields["logpress"])
    h_steps = np.diff(loaded_h, axis=1)
    results["G12_pressure_flag"] = {
        "loaded_pressure_non_increasing_intervals": int(np.count_nonzero(np.diff(loaded_p, axis=1) <= 0.0)),
        "loaded_enthalpy_decreasing_intervals": int(np.count_nonzero(h_steps < 0.0)),
        "loaded_enthalpy_tied_intervals": int(np.count_nonzero(h_steps == 0.0)),
    }

    if reference is not None:
        _reference_checks(view, reference, report, (first, second, w))
    return results, failures


def _reference_checks(view, reference, report, bulk_terms):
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
    copied_mismatch = reference["copied_mismatch"]
    report("G9_non_change", not any(changed_outside.values()) and not copied_mismatch,
           {"changed_outside_sets": {k_: v for k_, v in changed_outside.items() if v},
            "copied_objects_differing": copied_mismatch})

    record = reference["record"]
    first, second, w = bulk_terms
    bulk = first + second
    energy_changed = fields["logenergy"] != raw["logenergy"] - log_k
    energy_counts, energy_violation = _count_blocks(energy_changed, raw["logenergy"])
    continued, branch, branch_counts = _continue_branches(source, pre["logenergy"], fields["entropy"],
                                                          reference["m_ref"])
    pressure_changed = fields["logpress"] != continued["logpress"]
    pressure_counts, pressure_violation = _count_blocks(pressure_changed, continued["logpress"])
    nonfinite = ~np.isfinite(raw["dedt"]) | ~np.isfinite(raw["dpderho"]) | ~np.isfinite(raw["dpdrhoe"])
    item1 = ~(raw["dedt"] > 0.0) | nonfinite
    item3 = _temperature_neighbors(pressure_violation) if record["pressure_repair"] else np.zeros_like(item1)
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
        "branch fields differing from continuation": (0, sum(
            int(np.count_nonzero(fields[name] != continued[name])) for name in BRANCH_FIELDS)),
        "munu nodes replaced": (record["munu"]["nodes_replaced"], int(np.count_nonzero(fields["munu"] != raw["munu"]))),
        "projection low": (record["projection"]["low_clamps"], int(np.count_nonzero(bulk < LOW_BULK_FRACTION * w))),
        "projection high": (record["projection"]["high_clamps"], int(np.count_nonzero(bulk > HIGH_BULK_FRACTION * w))),
    }
    for key, value in energy_counts.items():
        pairs[f"energy {key}"] = (energy[key], value)
    if record["pressure_repair"]:
        pairs["pressure nodes changed"] = (record["pressure_repair"]["nodes_changed"],
                                           int(np.count_nonzero(pressure_changed)))
        for key in ("violation_nodes", "spacing_only_nodes"):
            pairs[f"pressure {key}"] = (record["pressure_repair"][key], pressure_counts[key])
    elif np.any(pressure_changed):
        pairs["pressure nodes changed"] = (0, int(np.count_nonzero(pressure_changed)))
    mismatches = {key: list(pair) for key, pair in pairs.items() if pair[0] != pair[1]}
    if _table_diagnostics(source, source["logrho"], raw["logenergy"], source["energy_shift"], raw["logpress"],
                          raw["entropy"], raw["dpderho"], raw["munu"], reference["keep_shift"]) \
            != record["recorded_only"]["input"]:
        mismatches["recorded_only_input"] = "differs from the input table"
    if _composition_record(source) != record["composition"]:
        mismatches["composition"] = "differs from the input table"
    if _composition_record({**source, "fields": fields}) != record["composition_output"]:
        mismatches["composition_output"] = "differs from the written table"
    diagnostics = _table_diagnostics(
        {**source, "fields": fields}, view["logrho"], fields["logenergy"], view["energy_shift"], fields["logpress"],
        fields["entropy"], fields["dpderho"], fields["munu"], reference["keep_shift"],
    )
    if diagnostics != record["recorded_only"]["output"]:
        mismatches["recorded_only_output"] = "differs from the written table"
    mass_ok = abs(view["mass_factor"][0] - k * reference["m_ref"]) <= 2.0 * EPS * k * reference["m_ref"]
    if not mass_ok:
        mismatches["mass_factor"] = [float(view["mass_factor"][0]), k * reference["m_ref"]]
    if sorted(reference["copied_names"]) != sorted(record["copied_objects"]):
        mismatches["copied_objects"] = "list differs from the written table"
    report("G11_record", not mismatches, {"mismatches": mismatches})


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
    detected, spreads, least_squares = _baryon_mass(table)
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
    record["defects"] = {
        "dedt_not_positive_or_nonfinite": int(np.count_nonzero(
            ~(fields["dedt"] > 0.0) | ~np.isfinite(fields["dpderho"]) | ~np.isfinite(fields["dpdrhoe"]))),
        "top_row": _top_row_test(fields["logpress"], table["logtemp"], fields["dedt"], fields["dpderho"])[1],
        "munu_nodes_violating": int(np.count_nonzero(
            np.abs(fields["munu"] - (fields["mu_e"] - fields["muhat"])) > _munu_bound(fields, fields["munu"]))),
    }
    checks, failures = _checks(_input_view(table), "check")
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
        energy = _repair_energy(fields["logenergy"], entropy, temperature, kappa)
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
        continued, branch, branch_counts = _continue_branches(table, logenergy, entropy, m_ref)
        record["branch_switches"] = {
            **branch_counts,
            "max_abs_delta_ln_P": _maximum(np.abs(continued["logpress"] - fields["logpress"])[branch] * LN10),
            "max_abs_delta": {name: _maximum(np.abs(continued[name] - fields[name])[branch]) for name in BRANCH_FIELDS},
        }

        # Repair 2: optional pressure repair
        logpress = continued["logpress"]
        pressure_violation = None
        record["pressure_repair"] = None
        if repair_pressure:
            regressed, _, pressure_violation, pressure_spacing = _regress_rays(continued["logpress"])
            logpress = regressed
            pressure_changed = logpress != continued["logpress"]
            if not np.all(np.diff(logpress * LN10 + math.log(CGS_TO_CODE_PRESSURE), axis=1) > 0.0):
                raise CleaningError("pressure repair did not give a strictly increasing loaded ray")
            record["pressure_repair"] = {
                "nodes_changed": int(np.count_nonzero(pressure_changed)),
                "violation_nodes": int(np.count_nonzero(pressure_changed & pressure_violation)),
                "spacing_only_nodes": int(np.count_nonzero(pressure_changed & pressure_spacing)),
                "max_abs_delta_ln_P": _maximum(np.abs(logpress - continued["logpress"])[pressure_changed] * LN10),
            }

        # Repair 3: derivative fields
        deriv = _derivatives(table, logenergy, logpress, pressure_violation,
                             fields["dedt"], fields["dpderho"], fields["dpdrhoe"], branch)

        # Repair 4: munu
        canonical = continued["mu_e"] - continued["muhat"]
        munu_set = np.abs(fields["munu"] - canonical) > _munu_bound({**fields, **continued}, fields["munu"])
        munu = np.where(munu_set, canonical, fields["munu"])
        record["munu"] = {
            "nodes_replaced": int(np.count_nonzero(munu_set)),
            "max_abs_delta_mev": _maximum(np.abs(fields["munu"] - canonical)[munu_set]),
        }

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
            dpdt = deriv["dpdt_stencil"]
            mismatch = np.abs(deriv["dpderho"] * deriv["dedt"] / dpdt - 1.0)
        rho_out = (10.0 ** logrho_out)[None, None, :]
        terms = (np.abs(projection["first"]) + np.abs(projection["second"])) / projection["enthalpy_density"]
        record["derivatives"] = {
            "item1_nodes": int(np.count_nonzero(item1)),
            "nonfinite_nodes": int(np.count_nonzero(deriv["nonfinite"])),
            "top_row_nodes": int(np.count_nonzero(deriv["top"])),
            "pressure_repair_nodes": int(np.count_nonzero(deriv["item3"])),
            "item1_nodes_also_pressure_repair": int(np.count_nonzero(item1 & deriv["item3"])),
            "top_row_test": deriv["top_record"],
            "item1_inside_energy_violation_blocks": int(np.count_nonzero(item1 & energy_violation)),
            "item1_max_abs_dpderho_over_rho": _maximum(np.abs(out["dpderho"] / rho_out)[item1]),
            "item1_max_bulk_terms_over_w": _maximum(terms[item1]),
            "item1_max_abs_dpderho_dedt_over_dPdT_minus_1": _finite_maximum(mismatch[item1]),
        }
        record["energy_reference_transform"] = {
            "k": k,
            "log10_k": log_k,
            "energy_shift_output": shift_out,
            "mass_factor_mev": mass_factor,
            "nrpyleakage_nb_bias_factor": mass_factor / M_U_MEV,
            "nrpyleakage_density_constant_factor": NRPYLEAKAGE_GEOM_TO_CGS_D * CGS_TO_CODE_DENSITY,
        }
        out_table = {**table, "fields": out}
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

        with h5py.File(temporary, "r") as written:
            view = _read_view(written)
            copied_mismatch = [name for name in copied if not _objects_equal(input_h5[name], written[name])]
            copied_names = [name for name in written if name not in WRITTEN_NAMES and name != MANIFEST_GROUP]
            stored_manifest = json.loads(written[MANIFEST_GROUP]["manifest_json"][()].decode("utf-8"))
        reference = {
            "input": table,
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
                "logpress": (logpress != fields["logpress"]),
                "dedt": item1,
                "dpderho": deriv["nonfinite"] | deriv["top"] | deriv["item3"],
                "dpdrhoe": deriv["nonfinite"] | deriv["top"] | deriv["item3"] | branch,
                "munu": munu_set,
                **{name: branch for name in BRANCH_FIELDS},
            },
            "record": stored_manifest,
            "copied_mismatch": copied_mismatch,
            "copied_names": copied_names,
        }
        checks, failures = _checks(view, "output", reference)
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
    except CleaningError:
        raise
    except Exception as error:
        converted = CleaningError(str(error))
        converted.cleanup_failures = getattr(error, "cleanup_failures", ())
        raise converted from error
    finally:
        actions = []
        if output_h5 is not None:
            actions.append(("temporary output close", output_h5.close))
        if input_h5 is not None:
            actions.append(("input HDF5 close", input_h5.close))
        if temporary is not None:
            actions.append(("temporary output removal", lambda: _remove_owned_file(temporary)))
        _cleanup(actions, sys.exc_info()[1])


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
