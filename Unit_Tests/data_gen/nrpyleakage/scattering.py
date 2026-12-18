"""Generate exact-FD alpha means and a resolved NC recoil boundary panel."""
import argparse
from functools import lru_cache
from pathlib import Path
from panels import write_pairs

import mpmath as mp
import numpy as np
from scipy.special import expit, roots_legendre


@lru_cache(maxsize=None)
def nodes(order):
    return roots_legendre(order)


def recoil(temperature, degeneracy, angle_order, energy_order, tail):
    """Invariant Sachs A/B/C cross section normalized to the static limit."""
    t, w = nodes(energy_order)
    z, angle_weight = nodes(angle_order)
    z = z + 1  # 1 - cos(theta)
    edge = max(0., degeneracy)
    edges = sorted({0., max(0., edge - 8), edge, edge + 8, edge + tail})
    segments = [((hi + lo + t * (hi - lo)) / 2, w * (hi - lo) / 2)
                for lo, hi in zip(edges, edges[1:])]
    x, energy_weight = (np.concatenate(values) for values in zip(*segments))
    energy = (temperature * x / 939)[:, None]
    ratio = 1 / (1 + energy * z)
    tau = energy**2 * ratio * z / 2
    dipole = (1 + 4.97 * tau)**-2
    gep, gmp = dipole, 2.793 * dipole
    gen, gmn = 1.913 * tau * dipole / (1 + 5.6 * tau), -1.913 * dipole
    p1, n1 = (gep + tau * gmp) / (1 + tau), (gen + tau * gmn) / (1 + tau)
    p2, n2 = (gmp - gep) / (1 + tau), (gmn - gen) / (1 + tau)
    axial = .625 / (1 + 3.53 * tau)**2
    y = 4 * (energy - tau)
    measure = energy_weight * expit(degeneracy - x)
    moments = np.stack([measure * x**4, measure * x**5])
    moments /= moments.sum(axis=1)[:, None]
    targets = ((.04, .04*p1 - .5*n1, .04*p2 - .5*n2, axial),
               (-.5, .04*n1 - .5*p1, .04*n2 - .5*p2, -axial))
    factors = np.empty((2, 2, 2))  # sign, number/energy, proton/neutron
    for target, (v0, v, f, a) in enumerate(targets):
        A = 4*tau*((1+tau)*a**2 - (1-tau)*v**2 + tau*(1-tau)*f**2 + 4*tau*v*f)
        B = 4*tau*a*(v+f)
        C = (a**2 + v**2 + tau*f**2)/4
        static = (4/3) * (v0**2 + 5*.625**2)
        angular = angle_weight * z * ratio**2 / (2 * energy**2 * static)
        for index, sign in enumerate((1, -1)):
            factors[index, :, target] = moments @ np.sum(
                angular * (A + sign*B*y + C*y**2), axis=1)
    return factors


def recoil_record(state):
    temperature, nue, anue = state

    def factors(angles, energies, tail):
        settings = (angles, energies, tail)
        return np.stack((recoil(temperature, nue, *settings)[0],
                         recoil(temperature, anue, *settings)[1],
                         recoil(temperature, 0., *settings).mean(axis=0)))

    coarse = factors(80, 96, 75)
    refined = factors(144, 192, 110)
    np.testing.assert_allclose(coarse, refined, rtol=3.e-12, atol=0.)
    return (*state, *refined.ravel())


def fd(order, eta):
    return -mp.factorial(order) * mp.re(mp.polylog(order + 1, -mp.exp(eta)))


def alpha_record(state):
    rho, fraction, temperature, eta = map(mp.mpf, state)
    weak_mixing = mp.mpf(".23")
    mass = mp.mpf(".5109989499961642")
    abundance = rho * fraction / (4 * mp.mpf("1.6605390666e-24"))
    coefficient = abundance * mp.mpf("1.76e-44") * (8 * weak_mixing / mass)**2 / 24
    values = [coefficient * temperature**2 * fd(k + 2, eta) / fd(k, eta) for k in (2, 3)]
    return tuple(map(float, (rho, fraction, temperature, eta, *values)))


def write_panel(directory, family, width, pairs, calculate):
    rows = [[calculate(state) for state in pair] for pair in pairs]
    write_pairs(directory, family, width, rows)


def generate(output):
    recoil_pairs = (
        ((.01, -47.31711077087367, 44.25), (.01015625, -47.31711077087367, 44.25)),
        ((.0357, 46.75, -33.61), (.0371, 46.75, -33.61)),
        ((.099, 39.6, -37.3), (.101, 39.6, -37.3)),
        ((.1, 5., 43.2), (.1, 5., 41.4)),
        ((.1, -39.7, 6.13), (.103, -39.7, 6.13)),
        ((6.713, -8.37, 31.17), (6.817, -8.37, 31.17)),
    )
    write_panel(output, "nc_recoil_cold", 15,
                recoil_pairs, recoil_record)

    alpha_pairs = (
        (("1e12", ".1", "3", "0"), ("1.015625e12", ".1", "3", "0")),
        (("1e14", ".5", "8.3", "-8.2"), ("1e14", ".5", "8.3", "-7.7")),
        (("1e11", ".15", "1.7", "14.2"), ("1e11", ".15", "1.7", "14.5")),
    )
    with mp.workdps(85):
        write_panel(output, "alpha_scattering_grey", 6,
                    alpha_pairs, alpha_record)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="existing destination directory")
    generate(parser.parse_args().output)
