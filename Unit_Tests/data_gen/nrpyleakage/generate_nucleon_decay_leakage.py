# Adapted from GRHayL/TestData 176ef77d, Neutrinos/generate_nucleon_decay_leakage.py
# BSD 2-Clause License
#
# Copyright (c) 2023, Samuel Cupp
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

"""Generate the paired public NRPyLeakage decay fixtures (requires mpmath)."""

import argparse
from pathlib import Path
import struct

import mpmath as mp


# Match the binary64 electron mass used to decide threshold equality.
MASS = 0.5109989499961642


def fd_moments(eta):
    """Historical leakage phase-space fits, evaluated at high precision."""
    if eta > mp.mpf("0.001"):
        return (
            (eta**3 / 3 + mp.mpf("3.2899") * eta)
            / -mp.expm1(-mp.mpf("1.8246") * eta),
            (eta**4 / 4 + mp.mpf("4.9348") * eta**2 + mp.mpf("11.3644"))
            / (1 + mp.exp(-mp.mpf("1.9039") * eta)),
        )
    return (
        2 * mp.exp(eta) / (1 + mp.mpf("0.1092") * mp.exp(mp.mpf("0.8908") * eta)),
        6 * mp.exp(eta) / (1 + mp.mpf("0.0559") * mp.exp(mp.mpf("0.9069") * eta)),
    )


def leakage(gap, mu_e, optical_depth, temperature, density):
    """Return number/energy opacity, lepton source, cooling and luminosity."""
    mass, gap, mu_e, tau = map(mp.mpf, (MASS, gap, mu_e, optical_depth))
    T, rho = map(mp.mpf, (temperature, density))
    if gap <= mass:
        return (0.0,) * 5

    # The synthetic EOS has X_n = X_p = 1/4 with nucleon blocking disabled.
    c = mp.mpf("2.99792458e10")
    phase_space = 4 * mp.pi / mp.mpf("1.905895198207216e-30")
    scale = (
        rho * mp.mpf("6.175828479261933e17") * T**2 / 4
        * mp.mpf("6.02214076e23") * mp.mpf("1.76e-44") / mass**2
        * (1 + 3 * mp.mpf("1.25")**2) / 4
    )
    eta = -mp.expm1(-tau) * (gap + mu_e) / T
    width = (gap - mass) / T

    def integrand(u, order, inverse):
        x = width * (1 - u**2)
        excess = T * width * u**2
        lepton = mass + excess
        phase = 2 * width * u * x**order * lepton * mp.sqrt(excess * (2 * mass + excess)) / T**2
        # Factor the charged-lepton fugacity outside the inverse integral
        # to keep the cold tail resolved by the quadrature.
        denominator = 1 + mp.exp(-(lepton + mu_e) / T)
        if inverse:
            return phase * mp.exp(-lepton / T) / (denominator * (1 + mp.exp(x - eta)))
        return phase / (denominator * (1 + mp.exp(eta - x)))

    opacity, effective = [], []
    for order, fd in zip((2, 3), fd_moments(eta)):
        absorption = scale * mp.exp(-mu_e / T) * mp.quad(
            lambda u: integrand(u, order, True), [0, 1]
        ) / fd
        equilibrium_scale = phase_space * T**(order + 1)
        emission = c * equilibrium_scale * scale * mp.quad(
            lambda u: integrand(u, order, False), [0, 1]
        )
        opacity.append(absorption * mp.mpf("1.476625038050125e5"))
        effective.append(emission / (1 + 6 * tau**2 * emission / (
            c * absorption * equilibrium_scale * fd
        )))

    lepton_source = effective[0] * mp.mpf("1.6605390666e-24") * mp.mpf("7.975433521479384e-24")
    luminosity = effective[1] * mp.mpf("1.421750164721599e-50")
    return (*opacity, lepton_source, -luminosity, luminosity)


def write_fixtures(directory):
    # The public leakage test uses scalar quadrature to check roundoff. The archived
    # moment tests check the faster integration method separately.
    cases = [
        (0.9, 0.1, 0.0, 0.05),
        (0.9, 0.1, 0.3, 0.05),
        (MASS, 0.1, 0.0, 0.05),
        (0.4, 0.1, 0.0, 0.05),
        (MASS * (65.0 / 64), 0.1, 0.0, 0.05),
    ]
    cases += [(4.0, 730.0, tau, 1.0) for tau in (0.0, 1e-15, 1e-9, 1e-6)]
    for endpoint, extra in (("unperturbed", 0.0), ("perturbed", 1e-14)):
        with (directory / f"nucleon_decay_leakage_{endpoint}.bin").open("xb") as out:
            out.write(struct.pack("@i", 2 * len(cases)))
            for sign in (1.0, -1.0):
                for i, (gap, mu_e, tau, T) in enumerate(cases):
                    rho = 2.0**-15 * (1.0 + (extra if i % 2 == 0 else -extra))
                    k_number, k_energy, number, cooling, luminosity = leakage(
                        gap, mu_e, tau, T, rho
                    )
                    out.write(struct.pack(
                        "@11d", sign, gap, mu_e, tau, T, rho, k_number, k_energy,
                        -sign * number, cooling, luminosity,
                    ))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="existing output directory")
    args = parser.parse_args()
    mp.mp.dps = 90
    write_fixtures(args.directory)
