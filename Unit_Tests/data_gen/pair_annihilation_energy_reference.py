"""Generate independent number and energy references for two isotropic spectra.

The stored rates use cm^-3 s^-1 for number and MeV cm^-3 s^-1 for energy.
The replay README describes the records, the LS220 table and the nuX headers.
"""
import argparse
from math import exp, log, pi
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory

import h5py
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import interpn
from scipy.special import expit, roots_laguerre, roots_legendre, zeta

PHASE = 4 * pi / 1.905895198207216e-30
BETA = 2.99792458e10 * 1.76e-44 / 0.5109989499961642**2
COUPLING = (1 + 2 * 0.23)**2 + (2 * 0.23)**2
RHO, YE = 1.e13, 0.04
T_NU, FD_DILUTION = 10., 5.e-4
SHELL_LOW, SHELL_HIGH, SHELL_PEAK = 60., 80., 1.e-4


def chemistry(filename, temperature):
    # The leakage call and the stellar-collapse reader use slightly different
    # cgs/geometric density conversions. Reproduce their common code density.
    table_rho = RHO / (6.175828479261933e17 * 1.61887093132742e-18)
    with h5py.File(filename, 'r') as table:
        axes = tuple(table[k][:] for k in ('ye', 'logtemp', 'logrho'))
        point = [YE, np.log10(temperature), np.log10(table_rho)]
        return [interpn(axes, table[k][:], point).item() for k in ('muhat', 'mu_e')]


def spectrum(shell, order, amplitude):
    if shell:
        u, w = roots_legendre(order)
        lo, hi = SHELL_LOW, SHELL_HIGH
        E = (lo + hi) / 2 + (hi - lo) * u / 2
        moments = [amplitude * SHELL_PEAK * (hi**(k + 1) - lo**(k + 1)) / (k + 1)
                   for k in (2, 3, 4)]
        weights = (hi - lo) / 2 * w * E**3 * (amplitude * SHELL_PEAK) / moments[1]
        return E, weights, moments, amplitude * SHELL_PEAK
    x, w = roots_laguerre(order)
    # Integral of x^k/(exp(x)+1) at zero neutrino chemical potential.
    fd = [1.5 * zeta(3.), 7 * pi**4 / 120, 22.5 * zeta(5.)]
    moments = [amplitude * FD_DILUTION * T_NU**(k + 1) * value for k, value in zip((2, 3, 4), fd)]
    return T_NU * x, w * x**3 * expit(x) / fd[1], moments, amplitude * FD_DILUTION / 2


def inverse_rates(shell, temperature, mu, order, amplitude):
    """Integrate the massless two-body differential rate with lepton blocking."""
    energies, ew, moments, _ = spectrum(shell, order, amplitude)
    angle, w = roots_legendre(order)
    c = angle[:, None]
    angular_weight = w * (3 / 8) * (1 - angle)**2
    z_nodes, z_weights = roots_legendre(18)
    number = energy_sum = 0.
    ep = energies[None, :]
    for e, p in zip(energies, ew):
        total = e + ep
        momentum = np.sqrt((e - ep)**2 + 2 * e * ep * (1 + c))
        beam_cos2 = ((e - ep) / momentum)**2
        # Split the outgoing polar angle at the electron Fermi surface.
        edges = [-np.ones_like(momentum)]
        for b in (-32., -12., 0., 12., 32.):
            edges.append(np.clip((2 * (mu + temperature * b) - total) / momentum, -1., 1.))
        edges.append(np.ones_like(momentum))
        block = np.zeros_like(momentum)
        for left, right in zip(edges, edges[1:]):
            half = (right - left) / 2
            z = (left + half)[:, :, None] + half[:, :, None] * z_nodes
            em = (total[:, :, None] + momentum[:, :, None] * z) / 2
            ep_out = total[:, :, None] - em
            # The parity-odd term cancels for identical incident spectra.
            cos2 = beam_cos2[:, :, None] * z**2 + (1 - beam_cos2[:, :, None]) * (1 - z**2) / 2
            integrand = ((3 / 8) * (1 + cos2) * expit((em - mu) / temperature)
                         * expit((ep_out + mu) / temperature))
            block += half * np.sum(z_weights * integrand, axis=-1)
        number += p * np.dot(angular_weight, block @ ew)
        energy_sum += p * np.dot(angular_weight, (block * total) @ ew)
    free = BETA * COUPLING * (PHASE * moments[1])**2 / 9
    return free, free * number, free * energy_sum


def forward_upper_bounds(temperature, mu):
    """Thermal emission into vacant neutrino states bounds the forward gains."""
    eta = abs(mu) / temperature
    positive, negative_scaled = {}, {}
    for k in (3, 4):
        # Split at the Fermi surface and factor exp(-eta) from the dilute leg.
        pref = dict(epsabs=0., epsrel=5.e-12)
        filled = quad(lambda u: u**k * expit(eta - u), 0., eta, **pref)[0]
        tail = quad(lambda v: (eta + v)**k * expit(-v), 0., np.inf, **pref)[0]
        positive[k] = filled + tail
        negative_scaled[k] = quad(lambda u: u**k * exp(-u) * expit(u + eta),
                                  0., np.inf, **pref)[0]
    common = log(BETA * COUPLING * PHASE**2 / 9) + 8 * log(temperature) - eta
    number = exp(common + log(positive[3] * negative_scaled[3]))
    energy = exp(common + log(temperature * (positive[3] * negative_scaled[4]
                                            + positive[4] * negative_scaled[3])))
    return number, energy


def nurates(executable, shell, temperature, mu, order, amplitude):
    nodes, weights = roots_legendre(order)
    edges = [0., .01, .1, 1., 5., 15., 25., 35., 50., 70., 120., 200., 350., 500.]
    if shell:
        edges = sorted(edges + [SHELL_LOW, SHELL_HIGH])
    rows = [f'{temperature:.17g} {mu:.17g}']
    for lo, hi in zip(edges, edges[1:]):
        half = (hi - lo) / 2
        for u, w in zip(nodes, weights):
            energy = (lo + hi) / 2 + half * u
            if shell:
                occupation = amplitude * SHELL_PEAK if SHELL_LOW < energy < SHELL_HIGH else 0.
            else:
                occupation = amplitude * FD_DILUTION * expit(-energy / T_NU)
            rows.append(f'{energy:.17g} {half * w:.17g} {occupation:.17g}')
    result = subprocess.run([executable], input='\n'.join(rows), text=True,
                            stdout=subprocess.PIPE, check=True)
    return [float(v) for v in result.stdout.split()]


def record(eos_path, executable, shell, amplitude):
    temperature = .05 if shell else 2.
    muhat, mu = chemistry(eos_path, temperature)
    order = 72 if shell else 112
    _, _, (m2, m3, m4), peak = spectrum(shell, order, amplitude)
    free, loss_n, loss_e = inverse_rates(shell, temperature, mu, order, amplitude)
    check = 40 if shell else 72
    np.testing.assert_allclose(inverse_rates(shell, temperature, mu, check, amplitude)[1:],
                               [loss_n, loss_e], rtol=2.e-5 if shell else 1.e-4,
                               atol=0., equal_nan=False)
    external_net = nurates(executable, shell, temperature, mu, 64, amplitude)
    np.testing.assert_allclose(nurates(executable, shell, temperature, mu, 32, amplitude),
                               external_net, rtol=2.e-8, atol=0., equal_nan=False)
    fields = [RHO, YE, temperature, muhat, mu, PHASE * m2, PHASE * m3, peak,
              m2 * m4 / m3**2, free, loss_n, loss_e, *forward_upper_bounds(temperature, mu),
              *external_net]
    if not np.isfinite(fields).all():
        raise ValueError(f'Nonfinite reference for matter at {temperature} MeV')
    return fields


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--eos', type=Path, required=True)
    parser.add_argument('--nurates-include', type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        executable = Path(tmp) / 'pair_rates'
        driver = Path(__file__).with_name('pair_annihilation_nurates_reference.cpp')
        subprocess.run(['c++', '-std=c++17', '-O2', '-I', args.nurates_include,
                        driver, '-o', executable], check=True)
        records = [record(args.eos, executable, shell, amplitude)
                   for shell in (False, True) for amplitude in (1., 65 / 64)]
    with args.output.open('wb') as out:
        out.write(struct.pack('<8sQ', b'GHLPEA02', len(records) // 2))
        for fields in records:
            out.write(struct.pack('<16d', *fields))
