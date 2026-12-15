#!/usr/bin/env python3
"""Regenerate direct NC factors offline (NumPy/SciPy required).

Horowitz (2002), Eqs. 12–14 and Appendix B.
"""
import argparse
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expit


def weak_form_factors(tau, target):
    """Neutral-current Dirac, axial and Pauli form factors, Appendix B."""
    dipole = (1.0 + 4.97*tau)**-2
    neutron_shape = 1.0 / (1.0 + 5.6*tau)
    common = dipole / (1.0 + tau)
    p1 = (1.0 + 2.793*tau)*common
    p2 = 1.793*common
    n1 = -1.913*tau*(1.0-neutron_shape)*common
    n2 = -1.913*(1.0+tau*neutron_shape)*common
    axial = 0.625 / (1.0 + 3.53*tau)**2
    weak = 0.5 - 2.0*0.23
    if target == 1:
        return weak*p1 - 0.5*n1, axial, weak*p2 - 0.5*n2
    return weak*n1 - 0.5*p1, -axial, weak*n2 - 0.5*p2


def factors(T, eta, sign, target, energy_nodes, angle_nodes):
    """Independent angular transport integral and FD number/energy means."""
    x, weights = energy_nodes
    xmax = max(0.0, eta) + 65.0
    x = (x + 1.0) * xmax / 2.0
    weights = weights * xmax / 2.0
    mu, angular_weights = angle_nodes
    e = (T * x)[:, None] / 939.0
    r = 1.0 / (1.0 + e * (1.0 - mu))
    # Eq. (14) uses the scattering angle and outgoing energy.
    v0, a0, _ = weak_form_factors(0.0, target)
    v, a, f = weak_form_factors(0.5*e*e*r*(1.0-mu), target)
    kernel = v*v*(1.0 + r*r - r*(1.0-mu))
    kernel += a*a*(1.0 + r*r + r*(1.0-mu))
    kernel += sign*2.0*a*(v+f)*(1.0-r*r)
    kernel += r*r*e*e/2.0*(1.0-mu)*(f*f*(3.0-mu) + 4.0*v*f*(1.0-mu))
    response = np.sum(angular_weights*(1.0-mu)*r*r*kernel, axis=-1)
    response /= (4.0/3.0)*(v0*v0 + 5.0*a0*a0)
    occupancy = expit(eta-x)
    return [np.sum(weights*x**k*occupancy*response)
            / np.sum(weights*x**k*occupancy) for k in (4, 5)]


def cold_degenerate_factors(T, eta, sign, target, energy_nodes, angle_nodes):
    """Evaluate a positive, highly degenerate state with a resolved FD edge."""
    if eta <= 80.0:
        return factors(T, eta, sign, target, energy_nodes, angle_nodes)
    base_x, base_weights = energy_nodes
    mu, angular_weights = angle_nodes
    numerator = np.zeros(2)
    denominator = np.zeros(2)
    # The long occupied interval is smooth.  Separate it from the O(1)-wide
    # Fermi edge so the fixed offline quadrature does not underresolve either.
    for lower, upper in ((0.0, eta-40.0), (eta-40.0, eta+40.0),
                         (eta+40.0, eta+65.0)):
        x = (base_x + 1.0) * (upper-lower) / 2.0 + lower
        weights = base_weights * (upper-lower) / 2.0
        e = (T * x)[:, None] / 939.0
        r = 1.0 / (1.0 + e * (1.0 - mu))
        v0, a0, _ = weak_form_factors(0.0, target)
        v, a, f = weak_form_factors(0.5*e*e*r*(1.0-mu), target)
        kernel = v*v*(1.0 + r*r - r*(1.0-mu))
        kernel += a*a*(1.0 + r*r + r*(1.0-mu))
        kernel += sign*2.0*a*(v+f)*(1.0-r*r)
        kernel += r*r*e*e/2.0*(1.0-mu)*(f*f*(3.0-mu)
                                                   + 4.0*v*f*(1.0-mu))
        response = np.sum(angular_weights*(1.0-mu)*r*r*kernel, axis=-1)
        response /= (4.0/3.0)*(v0*v0 + 5.0*a0*a0)
        occupancy = expit(eta-x)
        for moment, power in enumerate((4, 5)):
            weight = weights*x**power*occupancy
            denominator[moment] += np.sum(weight)
            numerator[moment] += np.sum(weight*response)
    return numerator / denominator


def literal(value):
    # Retain the accepted prototype's nine-digit log-node quantization before
    # conversion to positive factors. This is offline provenance, not a
    # runtime logarithmic interpolation or an extra physical approximation.
    value = np.exp(float(format(float(np.log(value)), '.9g')))
    text = format(float(value), '.9g')
    if '.' not in text and 'e' not in text:
        text += '.0'
    return text + 'f'


def warm_header(extended):
    # For |eta| > 40 the material envelope T*|eta| <= 74/3 MeV
    # needs temperatures up to (74/3)/40 and |eta| up to (74/3)/0.1.
    # Retain the base table's log-temperature and eta spacing and include
    # both upper stencil nodes beyond the last bin containing an input.
    grid = np.exp(np.linspace(np.log(0.1), np.log(50.0), 161))
    if extended:
        # The original signed extension reaches the 21st temperature
        # interval and includes the two upper interpolation nodes.
        name = "warm_extended"
        maximum_T = grid[21]
        grid = grid[:24]
        first_eta, last_eta, stop_eta = 228, 348, 351
    else:
        name = "warm_material"
        maximum_T = (74/3) / 40
        last_temperature = np.searchsorted(grid, maximum_T, side="right") - 1
        grid = grid[:last_temperature+3]
        first_eta, last_eta, stop_eta = 119, 740, 743
    eta_indices = range(first_eta, stop_eta)
    rules = leggauss(120), leggauss(32)
    # Preserve the original extension quadrature. The wider material strip
    # splits the energy integral near the Fermi surface at high eta.
    evaluator = factors if extended else cold_degenerate_factors
    prefix = "NRPYL_NC_RECOIL_" + name.upper()
    option = name.replace("_", "-")
    lines = [
        f"/* Generated by tools/generate_nc_recoil_table.py --{option}.",
        " * Horowitz (2002) Eqs. 12-14 and Appendix B. */",
        f"#define {prefix}_T_MAX {maximum_T:.17g}",
        f"#define {prefix}_ETA_MAX {last_eta/3:.17g}",
        f"#define {prefix}_ETA_FIRST {first_eta}",
        f"#define {prefix}_ETA_COUNT {len(eta_indices)}",
        f"static const float nrpyl_nc_factor_{name}[2][{len(grid)}][{len(eta_indices)}][2][2][2] = {{",
    ]
    for eta_sign in (-1, 1):
        lines.append(" {")
        for temperature in grid:
            nodes = []
            for index in eta_indices:
                eta = eta_sign * index / 3
                targets = []
                for target in (1, 2):
                    signs = []
                    for sign in (-1, 1):
                        values = evaluator(temperature, eta, sign, target, *rules)
                        if not all(np.isfinite(value) and value > 0.0 for value in values):
                            raise ValueError(f"Invalid recoil correction at {temperature}, {eta}")
                        signs.append("{" + ",".join(map(literal, values)) + "}")
                    targets.append("{" + ",".join(signs) + "}")
                nodes.append("{" + ",".join(targets) + "},")
            lines.append("  {" + "".join(nodes) + "},")
        lines.append(" },")
    return "\n".join(lines + ["};", ""])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True,
                        help='output header; use a scratch path to compare first')
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--cold', action='store_true',
                       help='generate the linear-temperature material table from 0.01 to 0.1 MeV')
    modes.add_argument('--cold-degenerate', action='store_true',
                       help='generate the private positive-degeneracy table in T*eta coordinates')
    modes.add_argument('--warm-extended', action='store_true',
                       help='generate the signed warm extension through |eta| = 116')
    modes.add_argument('--warm-material', action='store_true',
                       help='generate private warm recoil coverage through the material degeneracy bound')
    parser.add_argument('--cold-degenerate-max-mu', type=float,
                        help='largest admitted T*eta in MeV; two upper cubic-stencil nodes are added')
    args = parser.parse_args()
    if args.warm_material or args.warm_extended:
        args.output.write_text(warm_header(args.warm_extended))
        return
    temperature_count, eta_count = 161, 241
    eta_grid = np.linspace(-40.0, 40.0, eta_count)
    declaration = f'static const float nrpyl_nc_factor[{temperature_count}][{eta_count}][2][2][2] = {{'
    prefix = ('/*\n * Recoil factors computed by offline angular and energy quadrature.\n'
              ' * Horowitz (2002) Eqs. 12–14 and Appendix B.\n */\n'
              f'#define NRPYL_NC_RECOIL_T_COUNT {temperature_count}\n'
              f'#define NRPYL_NC_RECOIL_INV_LOG_T_STEP {(temperature_count-1)/np.log(500):.17g}\n'
              f'#define NRPYL_NC_RECOIL_ETA_COUNT {eta_count}\n'
              f'#define NRPYL_NC_RECOIL_INV_ETA_STEP {(eta_count-1)/80:g}\n')
    grid = np.linspace(np.log(0.1), np.log(50.0), temperature_count)
    if args.cold:
        temperature_count = 4
        grid = np.linspace(0.01, 0.1, temperature_count)
        # Retain the one-third spacing through the first node covering
        # the sampled cold DD2 material states.
        edge = 40.0 + np.arange(1, 23) / 3.0
        eta_grid = np.concatenate((-edge[::-1], eta_grid, edge))
        prefix = ('/*\n * Cold-grid recoil factors computed by offline angular and energy quadrature.\n'
                  ' * Horowitz (2002) Eqs. 12–14 and Appendix B.\n */\n'
                  f'#define NRPYL_NC_RECOIL_COLD_T_COUNT {temperature_count}\n'
                  f'#define NRPYL_NC_RECOIL_COLD_T_MIN {grid[0]:g}\n'
                  f'#define NRPYL_NC_RECOIL_COLD_ETA_MAX {edge[-1]:.17g}\n'
                  f'#define NRPYL_NC_RECOIL_COLD_ETA_PAD {len(edge)}\n'
                  f'#define NRPYL_NC_RECOIL_COLD_ETA_COUNT {len(eta_grid)}\n'
                  f'#define NRPYL_NC_RECOIL_COLD_INV_T_STEP {(temperature_count-1)/(grid[-1]-grid[0]):.17g}\n')
        declaration = (f'static const float nrpyl_nc_factor_cold[{temperature_count}]'
                       '[NRPYL_NC_RECOIL_COLD_ETA_COUNT][2][2][2] = {')
    elif args.cold_degenerate:
        if (args.cold_degenerate_max_mu is None
                or not np.isfinite(args.cold_degenerate_max_mu)
                or args.cold_degenerate_max_mu <= 0.0):
            parser.error('--cold-degenerate requires a positive finite '
                         '--cold-degenerate-max-mu')
        temperature_count = 4
        grid = np.linspace(0.01, 0.1, temperature_count)
        inverse_mu_step = 3.0
        admitted = np.ceil(args.cold_degenerate_max_mu*inverse_mu_step)
        mu_grid = np.arange(int(admitted)+3) / inverse_mu_step
        eta_grid = mu_grid
        prefix = ('/* Generated by tools/generate_nc_recoil_table.py '
                  '--cold-degenerate.\n'
                  ' * Horowitz (2002) Eqs. 12-14 and Appendix B. */\n'
                  f'#define NRPYL_NC_RECOIL_COLD_DEGENERATE_T_COUNT {temperature_count}\n'
                  f'#define NRPYL_NC_RECOIL_COLD_DEGENERATE_MU_MAX '
                  f'{admitted/inverse_mu_step:.17g}\n'
                  f'#define NRPYL_NC_RECOIL_COLD_DEGENERATE_MU_COUNT {len(mu_grid)}\n'
                  f'#define NRPYL_NC_RECOIL_COLD_DEGENERATE_INV_MU_STEP '
                  f'{inverse_mu_step:.17g}\n')
        declaration = ('static const float nrpyl_nc_factor_cold_degenerate'
                       f'[{temperature_count}]'
                       '[NRPYL_NC_RECOIL_COLD_DEGENERATE_MU_COUNT][2][2][2] = {')
    lines = [prefix + declaration + '\n']
    energy_nodes, angle_nodes = leggauss(120), leggauss(32)
    for node in grid:
        temperature = node if (args.cold or args.cold_degenerate) else np.exp(node)
        entries = []
        for eta_coordinate in eta_grid:
            eta = eta_coordinate / temperature if args.cold_degenerate else eta_coordinate
            targets = []
            for target in (1, 2):
                signs = []
                for sign in (-1, 1):
                    evaluator = cold_degenerate_factors if args.cold_degenerate else factors
                    values = evaluator(temperature, eta, sign, target,
                                       energy_nodes, angle_nodes)
                    if not all(np.isfinite(v) and v > 0.0 for v in values):
                        raise ValueError('invalid reference correction')
                    signs.append('{' + ','.join(literal(v) for v in values) + '}')
                targets.append('{' + ','.join(signs) + '}')
            entries.append('{' + ','.join(targets) + '},')
        if args.cold_degenerate:
            lines.append(' {' + ''.join(entries) + '},\n')
        else:
            lines.append('  {\n    ' + '\n    '.join(entries) + '\n  },\n')
    lines.append('};\n')
    args.output.write_text(''.join(lines))


if __name__ == '__main__':
    main()
