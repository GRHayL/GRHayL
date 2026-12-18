"""Evaluate the supported grey pair model using complete FD integrals."""
import argparse
from pathlib import Path
from panels import ENDPOINTS, read_rows, write_pairs

import mpmath as mp


def fd(k, eta):
    return -mp.factorial(k) * mp.re(mp.polylog(k + 1, -mp.exp(eta)))


def equilibrium(temperature, mue, muhat, tau):
    beta_eta = (mue - muhat) / temperature
    eta = tuple(sign * beta_eta * -mp.expm1(-depth)
                for sign, depth in zip((1, -1), tau))
    phase = 4 * mp.pi / mp.mpf("1.905895198207216e-30")
    n = tuple(phase * temperature**3 * fd(2, z) for z in eta)
    j = tuple(phase * temperature**4 * fd(3, z) for z in eta)
    return eta, n, j


def record(process, inverse, material, moments, peak=(0, 0), absolute=False):
    rho, temperature, xn, xp, mue, muhat, tau_e, tau_a = map(mp.mpf, material)
    eta, n_eq, j_eq = equilibrium(temperature, mue, muhat, (tau_e, tau_a))
    ue, ua, we, wa = map(mp.mpf, moments)
    if absolute:
        ue, ua, we, wa = ue/n_eq[0], ua/n_eq[1], we/j_eq[0], wa/j_eq[1]
    u, w = (ue, ua), (we, wa)
    peak = tuple(map(mp.mpf, peak))
    electron_eta = mue / temperature
    beta = mp.mpf("2.99792458e10") * mp.mpf("1.76e-44") / mp.mpf(".5109989499961642")**2
    hc_cubed = mp.mpf("1.905895198207216e-30")
    cv, ca = mp.mpf(".96"), mp.mpf(".5")

    if process == 0:
        electron, positron = (fd(3, sign * electron_eta) for sign in (1, -1))
        e = fd(4, electron_eta) / electron
        p = fd(4, -electron_eta) / positron
        mean = (e + p) / 2
        weak = (cv - ca)**2 + (cv + ca)**2
        vacuum = 16 * weak * beta * mp.pi**2 * temperature**8 * electron * positron / (9 * hc_cubed**2)
        deficits = tuple(1 - min(1, density) for density in u)
        vacancy = []
        for z, deficit, bound in zip(eta, deficits, peak):
            lte = 1 / (1 + mp.exp(z - mean))
            model = lte + deficit * (1 - lte)
            vacancy.append(max(model, 1 - bound) if bound > 0 else model)
        forward_n = vacuum * mp.fprod(vacancy)
        split = (2 * cv * ca / weak * (e - p) / (e + p) * mp.fprod(deficits))
        mean_energy = forward_n * temperature * mean
        forward_e = (mean_energy * (1 + split), mean_energy * (1 - split))
    elif process == 1:
        gamma = mp.mpf(".05565") * mp.sqrt(mp.pi**2 / 3 + electron_eta**2)
        mean = 1 + gamma**2 / (2 * (1 + gamma))
        phase = cv**2 * mp.pi**3 * beta / (3 * hc_cubed**2 * mp.mpf(".0072973525693"))
        blocking = mp.fprod(1 + mp.exp(z - mean) for z in eta)
        forward_n = phase * temperature**8 * gamma**6 * (1 + gamma) * mp.exp(-gamma) / blocking
        forward_e = (forward_n * temperature * mean,) * 2
    elif process == 2:
        composition = xn*xn + xp*xp + mp.mpf(28)/3 * xn*xp
        scale = mp.mpf(".5") * rho**2 * temperature**mp.mpf("4.5") * composition
        forward_n = mp.mpf("2.9988e7") * scale
        forward_e = (mp.mpf("6.5428e7") * temperature * scale,) * 2
    else:
        raise ValueError(f"Unknown pair process {process}")

    if inverse and process == 0:
        raise ValueError("The forward-only annihilation model has no reciprocal term")
    loss_n = inverse * forward_n * ue * ua
    extinction = tuple(inverse * energy * partner / target for energy, partner, target
                       in zip(forward_e, reversed(u), j_eq))
    losses_e = tuple(inverse * energy * density * partner for energy, density, partner
                     in zip(forward_e, w, reversed(u)))
    net_e = tuple(gain - loss for gain, loss in zip(forward_e, losses_e))
    return (process, inverse, *map(float, (
        rho, temperature, xn, xp, mue, muhat, tau_e, tau_a, *u, *w, *peak,
        *n_eq, *j_eq, forward_n, *forward_e, sum(forward_e),
        loss_n, *losses_e, forward_n - loss_n, *net_e, sum(net_e), *extinction)))


def generate(historical, output):
    endpoints = [read_rows(historical / f"pair_annihilation_energy_{e}.bin", 16)
                 for e in ENDPOINTS]
    if any(len(panel) != 2 for panel in endpoints):
        raise ValueError("Expected two LS220 spectra per endpoint")
    ordinary = ("3e12", "2.4", ".61", ".17", "9", "4", "2", ".5")
    vacuum = (0, 0, 0, 0)
    dilute = (".23", ".61", ".37", "1.51")
    lte = (1, 1, 1, 1)
    missing = (".23", 0, ".37", 0)
    cold = ("3e12", "2", ".61", ".17", "0", "0", 0, 0)
    warm = ("3e12", "2.03125", ".61", ".17", "0", "0", 0, 0)
    rows = [
        ((0, 0, ordinary, vacuum), (0, 0, ordinary, dilute)),
        ((0, 0, ordinary, dilute), (0, 0, ordinary, dilute, (".06", ".14"))),
        ((0, 0, cold, vacuum), (0, 0, warm, vacuum)),
        ((1, 1, ordinary, lte), (1, 1, ordinary, dilute)),
        ((1, 1, ordinary, missing), (1, 0, ordinary, missing)),
        ((2, 1, ordinary, lte), (2, 1, ordinary, dilute)),
        ((2, 1, ordinary, missing), (2, 0, ordinary, missing)),
        ((0, 0, ("6.175828479261933e5", ".01", ".7", ".2", ".05", "-8", 100, 0), vacuum),
         (0, 0, ("6.175828479261933e5", ".01", ".7", ".2", ".05", "-8", 100, 0), lte)),
        ((0, 0, ("6.175828479261933e5", ".01", ".7", ".2", "7.86", "0", 0, 0), vacuum),
         (0, 0, ("6.175828479261933e5", ".01", ".7", ".2", "8.01", "0", 0, 0), vacuum)),
        ((1, 1, ("6.175828479261933e5", "3", ".7", ".2", "2250", "-165", 100, 0), vacuum),
         (1, 1, ("6.175828479261933e5", "3", ".7", ".2", "2250", "-165", 100, 0), lte)),
    ]
    for first, second in zip(*endpoints):
        pair = []
        for rho, ye, temperature, muhat, mue, n, j, peak, *_ in (first, second):
            # The original replay replaces the EOS callback with these fractions.
            material = (rho, temperature, 1 - ye, ye, mue, muhat, 40, 40)
            pair.append((0, 0, material, (n, n, j, j), (peak, peak), True))
        rows.append(tuple(pair))

    def packed(precision):
        with mp.workdps(precision):
            return [[record(*arguments) for arguments in pair] for pair in rows]

    coarse = packed(65)
    refined = packed(100)
    if coarse != refined:
        raise ArithmeticError("Pair calculation did not converge to the same binary64 fields")
    write_pairs(output, "electron_pair_grey", 33, refined)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("historical", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(args.historical, args.output)
