"""Generate the spectral alpha opacities with separately compiled NuLib."""
import argparse
import ctypes
from itertools import product
from pathlib import Path
import re
import subprocess
from panels import write_pairs
from tempfile import TemporaryDirectory


def generate(source, output):
    scattering = (source / "src/scattering.F90").read_text()
    extract = re.search(r"^subroutine nu_scatter_elastic_alpha_total\b.*?"
                        r"^end subroutine nu_scatter_elastic_alpha_total\b",
                        scattering, re.I | re.M | re.S)
    if extract is None:
        raise ValueError("Missing nu_scatter_elastic_alpha_total in NuLib")
    values = {state: [] for state in product((1e9, 1e12, 1e14), (.01, .15, .5),
                                              (.1, 3., 12., 30., 80.))}
    profiles = (("1.76d-44", ".5109989499961642d0", 1.6605390666e-24),
                ("1.761d-44", ".510998910d0", 931.494061 * 1.782661758e-27))
    with TemporaryDirectory() as directory:
        scratch = Path(directory)
        (scratch / "alpha.F90").write_text(extract.group() + "\n")
        for profile, (sigma, mass, baryon_mass) in enumerate(profiles):
            (scratch / "constants.f90").write_text(
                "module nulib\n"
                f"real*8, parameter :: sigma0={sigma}, m_e={mass}, sin2thetaW=.23d0\n"
                "end module nulib\n")
            library = scratch / f"alpha_{profile}.so"
            subprocess.run(["gfortran", "-O2", "-fPIC", "-shared", "constants.f90",
                            "alpha.F90", "-o", library.name], cwd=scratch, check=True)
            function = ctypes.CDLL(str(library)).nu_scatter_elastic_alpha_total_
            function.restype = None
            D, I = ctypes.c_double, ctypes.c_int
            function.argtypes = [ctypes.POINTER(t) for t in (D, I, I, D, D)]
            for (rho, fraction, energy), rates in values.items():
                cross, delta = D(), D()
                function(D(energy), I(1), I(1), cross, delta)
                if delta.value != 0.:
                    raise ValueError("Unexpected angular correction")
                rates.append(cross.value * rho * fraction / (4 * baryon_mass))
    scale = 65 / 64
    rows = [((rho, x, e, a, b), (rho * scale, x, e, a * scale, b * scale))
            for (rho, x, e), (a, b) in values.items()]
    write_pairs(output, "alpha_scattering_nulib", 5, rows)

    # Point-alpha control at mass fraction 0.4 and unit energy.
    rho = 1e12
    opacity = rho / (4 * 1.6605390666e-24) * 1.76e-44 * (8 * .23 / .5109989499961642)**2 / 24 * .4
    write_pairs(output, "alpha_scattering", 2, [((rho, opacity), (rho * scale, opacity * scale))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="pinned NuLib checkout")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(args.source, args.output)
