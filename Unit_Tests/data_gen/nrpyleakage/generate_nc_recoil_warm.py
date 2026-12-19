# BSD 2-Clause License
#
# Copyright (c) 2022, Samuel Cupp
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice, this
#    list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

"""Generate the standard and warm recoil panels with independent invariant quadrature."""

import argparse
from functools import lru_cache
from pathlib import Path
from panels import write_pairs

import numpy as np
from scipy.special import expit, roots_legendre


# From GRHayL 0b91b1be, Unit_Tests/data_gen/paired_interaction_references.py.
@lru_cache(maxsize=None)
def nodes(order):
    return roots_legendre(order)


def recoil_factors(temperature, eta):
    # Invariant A/B/C cross section with Sachs form factors, integrated in
    # z = 1 - cos(theta) and neutrino energy x = E/T, split at the Fermi edge.
    t, w = nodes(160)
    z, wz = nodes(128)
    z = z + 1
    edges = sorted({0., max(0., eta - 8), max(0., eta), max(0., eta + 8), max(0., eta) + 90})
    x, wx = (np.concatenate(a) for a in zip(*[
        ((lo + hi + t * (hi - lo)) / 2, w * (hi - lo) / 2)
        for lo, hi in zip(edges, edges[1:])]))
    e = (temperature * x / 939)[:, None]
    recoil = 1 / (1 + e * z)
    tau = e**2 * recoil * z / 2
    dipole = (1 + 4.97 * tau)**-2
    gep, gmp = dipole, 2.793 * dipole
    gen, gmn = 1.913 * tau * dipole / (1 + 5.6 * tau), -1.913 * dipole
    p1, n1 = (gep + tau * gmp) / (1 + tau), (gen + tau * gmn) / (1 + tau)
    p2, n2 = (gmp - gep) / (1 + tau), (gmn - gen) / (1 + tau)
    axial = .625 / (1 + 3.53 * tau)**2
    y = 4 * (e - tau)
    chi = wx * expit(eta - x)
    moments = np.stack([chi * x**4, chi * x**5])
    moments /= moments.sum(axis=1)[:, None]
    targets = ((.04, .04*p1 - .5*n1, .04*p2 - .5*n2, axial),
               (-.5, .04*n1 - .5*p1, .04*n2 - .5*p2, -axial))
    factors = np.empty((2, 2, 2))  # sign, number/energy, proton/neutron
    for i, (v0, v, f, a) in enumerate(targets):
        A = 4*tau*((1+tau)*a**2 - (1-tau)*v**2 + tau*(1-tau)*f**2 + 4*tau*v*f)
        B = 4*tau*a*(v+f)
        C = (a**2 + v**2 + tau*f**2)/4
        pref = wz*z*recoil**2 / (2*e**2) / ((4/3)*(v0**2 + 5*.625**2))
        for j, sign in enumerate((1, -1)):
            factors[j, :, i] = moments @ np.sum(pref * (A + sign*B*y + C*y**2), axis=1)
    return factors


def states():
    """Cover all corners and a seeded log-temperature interior."""
    for temperature in (0.1, 50.0):
        for nue in (-40., 0., 40.):
            for anue in (-40., 0., 40.):
                yield temperature, nue, anue
    rng = np.random.default_rng(17823)
    for _ in range(1411):
        yield np.exp(rng.uniform(np.log(0.1), np.log(50.))), *rng.uniform(-40, 40, 2)


def generate(directory, family, cases):
    rows = []
    for temperature, nue, anue in cases:
        scale = 65 / 64 if temperature <= 50 * 64 / 65 else 64 / 65
        pair = []
        for temp in (temperature, temperature * scale):
            values = (recoil_factors(temp, nue)[0], recoil_factors(temp, anue)[1],
                      recoil_factors(temp, 0.).mean(axis=0))
            pair.append((temp, nue, anue, *np.ravel(values)))
        rows.append(pair)
    write_pairs(directory, family, 15, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    directory = parser.parse_args().directory
    standard = ((.10003, 39.73, -39.98), (3.713, 2.17, -1.37), (18.71, -4.31, 23.87),
                (49.15, 37.86, 39.73), (47.6, 40., -40.))
    generate(directory, "nc_recoil", standard)
    generate(directory, "nc_recoil_warm", states())
