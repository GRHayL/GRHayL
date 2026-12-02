"""Generate two isotropic electron-pair reference states with identical n and J.

Usage: python electron_pair_occupation_reference.py output.bin
Requires NumPy and SciPy for offline quadrature. The matter has T=2 MeV,
zero chemical potentials and massless leptons. Pons et al. (1998), Eqs. 5,
9–12 and Appendix A, give the l=0 energy kernel. Constants match GRHayL.
"""
import argparse
from math import exp, gamma, pi
from pathlib import Path
import struct

import numpy as np
from scipy.special import expit, roots_legendre, zeta

T = 2.0
SHAPE = 0.6
PHASE = 4 * pi / 1.905895198207216e-30
BETA = 2.99792458e10 * 1.76e-44 / 0.5109989499961642**2
COUPLING = (1 + 2 * 0.23)**2 + (2 * 0.23)**2
# The hot component in the archived cold/ex_coldmb witness.
NUMBER = PHASE * 8.039016877360509e-6 * 20**(3 + SHAPE) * gamma(3 + SHAPE)
MEAN = (3 + SHAPE) * 20


def reference(cold_fraction, order, number=NUMBER):
    """Add a cold FD component, adjusting the hot component to keep both moments."""
    f2, f3 = 1.5*zeta(3.), 5.25*zeta(4.)
    hot_T = (MEAN - cold_fraction*T*f3/f2) / ((1-cold_fraction)*(3+SHAPE))
    cold = cold_fraction*number/(PHASE*T**3*f2)
    hot = (1-cold_fraction)*number/(PHASE*hot_T**(3+SHAPE)*gamma(3+SHAPE))
    # Sum of the component maxima bounds the occupation of their mixture.
    peak = cold/2 + hot*(SHAPE*hot_T)**SHAPE*exp(-SHAPE)

    def scaled_occupation(energy):
        # Factor out exp(-energy/hot_T) for stable inverse integration.
        return cold*np.exp(-energy*(1/T - 1/hot_T))*expit(energy/T) + hot*energy**SHAPE

    nodes, weights = roots_legendre(order)
    h = (1+nodes)/2
    # S=(E+E')/T, u=min(E,E')/(T*S), t=E_e/(T*S). Equal chemical
    # potentials allow folding the electron integral about t=1/2.
    u = (h**2/2)[:, None]
    z = 1-u
    t1, t2 = u*h, u+(.5-u)*h
    # Folded Pons polynomials including the two neutrino phase spaces.
    p1 = u*weights/2*(4/15)*t1**3*(2*t1**2-5*t1+10*(u*u+z*z))
    p2 = (.5-u)*weights/2*(4/15)*u**3*(20*t2**2-20*t2+7*u*u+15*u*z+10*z*z)
    x = h/(1-h)
    wx = weights*x**7*np.exp(-x)/(2*(1-h)**2)

    def integrate(inverse):
        scale = T/hot_T if inverse else 1.
        total = 0.
        for node, weight in zip(x, wx):
            S = node/scale
            vacancy = np.sum(p1*expit(S*t1)*expit(S*(1-t1))
                             + p2*expit(S*t2)*expit(S*(1-t2)), axis=1)
            e0, e1 = T*S*u, T*S*z
            f0, f1 = scaled_occupation(e0), scaled_occupation(e1)
            # Electron gain occupations equal exp(-S) times electron vacancies.
            # The incoming Boltzmann exponential in both channels is in wx.
            pair = f0*f1 if inverse else (1-f0*np.exp(-e0/hot_T))*(1-f1*np.exp(-e1/hot_T))
            total += weight * np.sum((weights*h/2)*vacancy*pair[:, 0])
        return PHASE**2*BETA*COUPLING*T**8*total/(4*scale**8)

    return number, number*MEAN, peak, integrate(False), integrate(True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    # Order 192 agrees with order 144 to 3e-13 relative in both net rates.
    with args.output.open('wb') as out:
        out.write(struct.pack('<8sQ', b'GHLPEO02', 2))
        for fraction in (0., .5):
            for number in (NUMBER, NUMBER * 65 / 64):
                out.write(struct.pack('<5d', *reference(fraction, 192, number)))
