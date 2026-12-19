"""Match the NuRates electron capture and decay moments using a separate kernel."""
import argparse
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import quad
from scipy.special import expit, roots_legendre

from panels import write_pairs

SCALE = 65 / 64
ELECTRON_MASS = 0.5109989499961642  # MeV, common to both decay calculations
HERE = Path(__file__).resolve().parent
DOUBLE = ct.c_double
PTR = ct.POINTER(DOUBLE)


@lru_cache(maxsize=None)
def nodes(order):
    return roots_legendre(order)


def load_references(tmp, includes, legacy_build):
    beta = tmp / 'beta.so'
    subprocess.run(['c++', '-O2', '-std=c++17', '-fPIC', '-shared', '-I', includes,
                    HERE / 'interaction_beta_reference.cpp', '-o', beta], check=True)
    lib = legacy_build.resolve() / 'lib'
    beta = ct.CDLL(str(beta)).beta_reference
    beta.argtypes = [DOUBLE]*5 + [ct.c_int, PTR, PTR]
    beta.restype = None
    legacy = ct.CDLL(str(lib / 'libghl.so'))
    legacy.NRPyLeakage_Fermi_Dirac_integrals.argtypes = [ct.c_int, DOUBLE, PTR]
    return beta, legacy


def beta_spectra(beta, energy, T, mu, gap, mass, species):
    absorption, emission = DOUBLE(), DOUBLE()
    values = []
    for E in energy:
        beta(E, T, mu, gap, mass, species, ct.byref(absorption), ct.byref(emission))
        values.append((absorption.value, emission.value))
    return np.array(values).T


def decay(row, beta, legacy, scale=SCALE):
    T, gap, z, eta, mode = row[:5]
    gap *= scale
    sign = 1 if gap < 0 else -1
    # Square the distance to the charged-lepton threshold to integrate its
    # square-root endpoint. Split at the lepton and neutrino Fermi surfaces.
    hi = (abs(gap) - ELECTRON_MASS) / T
    points = sorted({0., hi, *(x for x in (eta, abs(gap)/T + sign*z) if 0 < x < hi)})
    u, w = nodes(96)
    u = (u + 1)/2
    x, wx = (np.concatenate(a) for a in zip(*[
        (right - (right-left)*u*u, w*(right-left)*u)
        for left, right in zip(points, points[1:])]))
    L = abs(gap) - T*x
    phase = L * np.sqrt((L-ELECTRON_MASS)*(L+ELECTRON_MASS)) / T**2
    external = beta_spectra(beta, T*x, T, T*z, gap, ELECTRON_MASS, int(gap > 0))
    argument = L/T + sign*z
    analytic = phase * expit(-argument if mode == 2 else argument)
    vendor = external[0 if mode == 2 else 1] / T**2
    if mode == 1:
        wx *= expit(x-eta)
    elif mode == 2:
        wx *= expit(eta-x)
    moments = []
    for k in (2, 3):
        normal = DOUBLE(1.)
        if mode == 2 and legacy.NRPyLeakage_Fermi_Dirac_integrals(k, eta, ct.byref(normal)):
            raise ValueError('Invalid common Fermi-Dirac normalization')
        measure = wx * x**k / normal.value
        moments.extend((measure @ analytic, measure @ vendor))
    return (T, gap, z, eta, mode, *moments)


def cc_moments(T, mu_over_T, species, beta):
    eta = (1 if species == 0 else -1) * mu_over_T
    fd = np.array([quad(lambda x: x**k*expit(eta-x), 0, np.inf,
                        epsabs=0, epsrel=2e-12)[0] for k in range(2, 6)])
    t, w = nodes(128)
    xmax = max(eta, 0.) + 85.
    x = (1 + t) * xmax/2
    ab, em = beta_spectra(beta, x*T, T, T*mu_over_T, 0., 0., species)
    external = [np.dot(w*x**k*expit(eta-x), ab+em)*xmax/(2*T*T) for k in (2, 3)]
    return fd, np.array(external) / fd[:2]


def stimulated(species, T, z, beta):
    fd, external = cc_moments(T, z, species, beta)
    zero, external_zero = cc_moments(T, 0., species, beta)
    return (species, T, z, *fd, *zero, *((fd[2:] / fd[:2]) / (zero[2:] / zero[:2])),
            *(external / external_zero))



def archived_pairs(args, beta, legacy):
    with args.campaign.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 1800:
        raise ValueError("Expected a number and energy row for each of 900 cases")
    pairs = []
    for number, energy in zip(rows[::2], rows[1::2]):
        keys = ("T", "q", "mu_e_over_T", "eta_nu", "mode")
        if (number["moment"], energy["moment"]) != ("number", "energy") or any(
                number[k] != energy[k] for k in keys):
            raise ValueError("Inconsistent decay states")
        state = [float(number[k]) for k in keys[:-1]] + [int(number["mode"])]
        values = [float(row[k]) for row in (number, energy)
                  for k in ("independent_same_FD_normalization", "NuRates_same_FD_normalization")]
        pairs.append((state + values, decay(state, beta, legacy)))
    return pairs


def generate(args, beta, legacy):
    if args.campaign:
        pairs = archived_pairs(args, beta, legacy)
    else:
        # The archived grey sweep used adaptive quadrature at the first
        # endpoint. Reintegrate both endpoints on the resolved threshold grid
        # when the original results are unavailable.
        states = product((.2, 1., 5., 20., 50.), (-20., -3., 1.29333251, 10., 40.),
                         (-15., 0., 5., 25.), (-20., 0., 10.), (0, 1, 2))
        pairs = [(decay(state, beta, legacy, 1.), decay(state, beta, legacy))
                 for state in states]
    write_pairs(args.output, "nucleon_decay_moment", 9, pairs)

    capture = []
    for z in (-5., 0., 5.):
        for species in (0, 1):
            capture.append([stimulated(species, 4., eta, beta) for eta in (z, z + 1/8)])
    write_pairs(args.output, "stimulated_cc", 15, capture)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path, nargs="?")
    parser.add_argument("output", type=Path)
    parser.add_argument("--nurates-include", type=Path, required=True)
    parser.add_argument("--legacy-build", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        generate(args, *load_references(Path(tmp), args.nurates_include, args.legacy_build))
