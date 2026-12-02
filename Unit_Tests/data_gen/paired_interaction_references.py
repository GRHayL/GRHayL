"""Write paired binary endpoints for the archived interaction reference panels.

Reference inputs are the version-1 TestData files, or the baseline endpoints
of a previous paired publication. See Unit_Tests/README.neutrino_replay.md.
"""
import argparse
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import quad
from scipy.special import expit, roots_legendre

SCALE = 65 / 64
ELECTRON_MASS = 0.5109989499961642  # MeV, common to both decay calculations
HERE = Path(__file__).resolve().parent
DOUBLE = ct.c_double
PTR = ct.POINTER(DOUBLE)


def write_pairs(source, output, name, magic, old_format, paired_format, vary,
                add_inputs=lambda row: row):
    before, after = struct.Struct('<' + old_format), struct.Struct('<' + paired_format)
    data = (source / name).read_bytes()
    tag, count = struct.unpack_from('<8sQ', data)
    paired_tag = magic[:-1] + b'2'
    if tag == magic:
        if len(data) != 16 + count * before.size:
            raise ValueError(f'Invalid size for {name}')
        baseline = (add_inputs(row) for row in before.iter_unpack(data[16:]))
    elif tag == paired_tag:
        if len(data) != 16 + 2 * count * after.size:
            raise ValueError(f'Invalid paired size for {name}')
        baseline = (after.unpack_from(data, 16 + 2 * i * after.size) for i in range(count))
    else:
        raise ValueError(f'Unknown format in {name}')
    payload = bytearray(struct.pack('<8sQ', paired_tag, count))
    for row in baseline:
        varied = tuple(vary(row))
        if not np.isfinite(varied).all() or varied == row:
            raise ValueError(f'Invalid perturbation in {name}')
        payload += after.pack(*row) + after.pack(*varied)
    (output / name).write_bytes(payload)


def density_step(row, rho, outputs):
    # At fixed composition and spectrum every point-target opacity is linear in rho.
    values = list(row)
    for i in (rho, *outputs):
        values[i] *= SCALE
    return values


def massless_pair(row):
    # At fixed dimensionless spectra, n ~ T^3, J ~ T^4, and number/energy
    # collision rates ~ T^8/T^9. This applies to the microscopic net rate too.
    powers = (3, 3, 4, 4, 3, 3, 4, 4, 8, 9, 9, 8, 9, 9, 8, 9, 9, 8, 9, 9, 8)
    return (*(value * SCALE**k for value, k in zip(row, powers)),
            row[21], row[22] * SCALE)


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


def nc_recoil(row):
    T, nue, anue = row[:3]
    T *= SCALE
    values = (recoil_factors(T, nue)[0], recoil_factors(T, anue)[1],
              recoil_factors(T, 0.).mean(axis=0))
    return (T, nue, anue, *np.ravel(values))


def load_references(tmp, includes, legacy_build):
    beta = tmp / 'beta.so'
    capture = tmp / 'legacy.so'
    subprocess.run(['c++', '-O2', '-std=c++17', '-fPIC', '-shared', '-I', includes,
                    HERE / 'interaction_beta_reference.cpp', '-o', beta], check=True)
    lib = legacy_build.resolve() / 'lib'
    subprocess.run(['cc', '-O2', '-std=c99', '-fPIC', '-shared', '-I',
                    legacy_build / 'include/ghl', HERE / 'legacy_leakage_reference.c',
                    '-L', lib, f'-Wl,-rpath,{lib}', '-lghl', '-o', capture], check=True)
    beta = ct.CDLL(str(beta)).beta_reference
    beta.argtypes = [DOUBLE]*5 + [ct.c_int, PTR, PTR]
    beta.restype = None
    legacy = ct.CDLL(str(capture))
    legacy.legacy_reference.argtypes = [DOUBLE, PTR]
    legacy.NRPyLeakage_Fermi_Dirac_integrals.argtypes = [ct.c_int, DOUBLE, PTR]
    return beta, legacy


def beta_spectra(beta, energy, T, mu, gap, mass, species):
    absorption, emission = DOUBLE(), DOUBLE()
    values = []
    for E in energy:
        beta(E, T, mu, gap, mass, species, ct.byref(absorption), ct.byref(emission))
        values.append((absorption.value, emission.value))
    return np.array(values).T


def decay(row, beta, legacy):
    T, gap, z, eta, mode = row[:5]
    gap *= SCALE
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


def stimulated(row, beta):
    species, T, z = row[:3]
    z += 1/8
    fd, external = cc_moments(T, z, species, beta)
    zero, external_zero = cc_moments(T, 0., species, beta)
    return (species, T, z, *fd, *zero, *((fd[2:] / fd[:2]) / (zero[2:] / zero[:2])),
            *(external / external_zero))


def legacy_values(T, legacy):
    values = (DOUBLE*17)()
    if legacy.legacy_reference(T, values):
        raise ValueError('Legacy leakage call failed')
    return tuple(values)


def generate(source, output, beta, legacy):
    def write(name, magic, old, new, vary, add=lambda row: row):
        write_pairs(source, output, name + '.bin', magic, old, new, vary, add)

    write('alpha_scattering_independent', b'GHLALP01', 'd', '2d',
          lambda r: density_step(r, 0, (1,)), lambda r: (1.e12, *r))
    write('alpha_scattering_nulib_reference', b'GHLANL01', '5d', '5d',
          lambda r: density_step(r, 0, (3, 4)))
    write('heavy_nucleus_angular_reference', b'GHLHNA01', '6d', '6d',
          lambda r: density_step(r, 0, (5,)))
    write('heavy_nucleus_weakrates_reference', b'GHLHNW01', 'Q10d', 'Q10d',
          lambda r: density_step(r, 1, range(7, 11)))
    write('nc_recoil_independent', b'GHLNCR01', '15d', '15d', nc_recoil)
    write('nucleon_decay_moment_reference', b'GHLNDM01', '4dQ4d', '4dQ4d',
          lambda r: decay(r, beta, legacy))
    write('stimulated_cc_reference', b'GHLSCC01', 'Q14d', 'Q14d', lambda r: stimulated(r, beta))
    # Only the hot, dilute sign witness calls the material provider. Its
    # baseline T is 2 MeV. Other rows supply the material coefficients directly.
    write('electron_pair_annihilation_reference', b'GHLEPA01', '21dQ', '21dQd',
          massless_pair, lambda r: (*r, 2. if r[21] else 0.))
    write('grey_pair_cold_nurates', b'GHLGPR01', '4d', '5d',
          lambda r: (r[0]*SCALE, r[1]*SCALE**3, r[2]*SCALE**4, r[3], r[4]*SCALE**9),
          lambda r: (2., *r))

    def legacy_step(row):
        # Check the loaded revision and EOS callback against the original
        # state before allowing it to supply any perturbed reference values.
        np.testing.assert_allclose(legacy_values(row[0], legacy), row[1:],
                                   rtol=4096*np.finfo(float).eps, atol=0)
        T = row[0]*SCALE
        return (T, *legacy_values(T, legacy))
    write('nrpyleakage_default_interactions_reference', b'GHLNRI01', '17d', '18d',
          legacy_step, lambda r: (3., *r))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('baselines', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--nurates-include', type=Path, required=True)
    parser.add_argument('--legacy-build', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        generate(args.baselines, args.output,
                 *load_references(Path(tmp), args.nurates_include, args.legacy_build))
