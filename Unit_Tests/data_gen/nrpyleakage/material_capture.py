"""Independent static populations and scalar capture absorption at LS220 nodes."""
import argparse
from math import comb
from hashlib import file_digest
from pathlib import Path

import h5py
import mpmath as mp

from scattering import fd, write_panel


EOS_SHA256 = "d8c4d4f1315942a663e96fc6452f66d90fc87f283e0ed552c8141d1ddba34c19"
PAIRS = (((6, 80, 179), (6, 81, 179)), ((20, 71, 125), (20, 72, 125)))


def verify_fd_budget(shift, number, energy):
    """Bound the inherited fit's effect without using it in expected outputs."""
    lower, raised = max(0, -shift), max(0, shift)
    parameters = ((".1092", ".8908"), (".0559", ".9069"),
                  (".0287", ".9257"), (".0147", ".9431"))

    def fit(order, eta):
        a, b = map(mp.mpf, parameters[order - 2])
        return mp.factorial(order) * mp.exp(eta) / (1 + a * mp.exp(b * eta))

    def fitted_moment(k):
        return sum(comb(k, i) * comb(2, j) * lower**(k-i) * raised**(2-j)
                   * fit(i+j, -lower)
                   for i in range(k+1) for j in range(3)
                   if (lower or i == k) and (raised or j == 2))

    fit_number, fit_energy = fitted_moment(2), fitted_moment(3)
    # A log vacancy has derivative bounded by 1 in dimensionless energy.
    for k, direct, fitted in ((2, number, fit_number), (3, energy, fit_energy)):
        if abs(mp.log(fitted / fit(k, 0) / (direct / fd(k, 0)))) > mp.mpf(".002"):
            raise ArithmeticError("FD fit exceeded the normalized-moment budget")
    if abs(fit_energy/fit_number - energy/number) > mp.mpf(".007"):
        raise ArithmeticError("FD fit exceeded the representative-energy budget")


def reference(eos, node):
    iy, it, ir = node
    rho = (mp.power(10, float(eos["logrho"][ir])) * mp.mpf("1.61887093132742e-18")
           * mp.mpf("6.175828479261933e17"))
    temperature = mp.power(10, float(eos["logtemp"][it]))
    ye = float(eos["ye"][iy])
    xn, xp, mu_e, muhat = (mp.mpf(float(eos[key][node])) for key in
                          ("Xn", "Xp", "mu_e", "muhat"))
    baryons = mp.mpf("6.02214076e23") * rho
    phase_scale = 4 * mp.pi * (2 * mp.mpf("938.91872") * temperature)**mp.mpf("1.5")
    phase_scale /= mp.mpf("1.905895198207216e-30")

    def chemical_potential(fraction):
        density = baryons * fraction / phase_scale
        guess = (3*density/2)**(mp.mpf(2)/3) if density > 1 else mp.log(density/mp.gamma(1.5))
        return mp.findroot(lambda eta: fd(mp.mpf(".5"), eta) - density, guess)

    eta_n, eta_p = map(chemical_potential, (xn, xp))
    difference = eta_n - eta_p
    overlap_np = (xn - xp) / -mp.expm1(-difference)
    overlap_pn = (xp - xn) / -mp.expm1(difference)
    gap = muhat - temperature * difference
    scale = baryons * mp.mpf("1.76e-44") * (temperature/mp.mpf(".5109989499961642"))**2
    coupling = (1 + 3*mp.mpf("1.25")**2)/4

    def opacity(sign, overlap, reaction_gap):
        shift = sign*reaction_gap/temperature
        lower = max(0, -shift)

        def moment(k):
            return mp.quad(lambda x: x**k * (x+shift)**2 / (1+mp.exp(x)),
                           [lower, lower+1, lower+10, lower+40, mp.inf])

        number, energy = moment(2), moment(3)
        verify_fd_budget(shift, number, energy)
        vacancy = 1 / (1 + mp.exp(sign*mu_e/temperature - shift - energy/number))
        return [scale * coupling * overlap * vacancy * value / fd(k, 0)
                for k, value in ((2, number), (3, energy))]

    elastic_ratios = [1 / (1 + mp.mpf(2)/3 * max(0, eta)) for eta in (eta_n, eta_p)]
    return (*node, *map(float, (rho, temperature, ye, xn, xp, mu_e, muhat, gap,
                    *elastic_ratios, *opacity(1, overlap_np, gap), *opacity(-1, overlap_pn, gap),
                    *opacity(1, overlap_np, 0), *opacity(-1, overlap_pn, 0))))


def converged(eos, node):
    with mp.workdps(55):
        coarse = reference(eos, node)
    with mp.workdps(85):
        refined = reference(eos, node)
    if coarse != refined:
        raise ArithmeticError(f"LS220 capture reference did not converge to binary64 at {node}")
    return refined


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("eos", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.eos.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != EOS_SHA256:
            parser.error("LS220 EOS checksum mismatch")
    with h5py.File(args.eos, "r") as eos:
        write_panel(args.output, "material_capture", 21, PAIRS, lambda node: converged(eos, node))
