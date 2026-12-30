"""Offline comparison against NuLib and analytical limits. Run from repository root."""

import ctypes as c
import struct
import pathlib
import subprocess
import sys
import numpy as np
from scipy.special import zeta

from build_kernel import build_kernel

build = pathlib.Path(sys.argv[1]).resolve()
build.mkdir(exist_ok=True, parents=True)
src = pathlib.Path(sys.argv[2]).resolve() / "src"
build_kernel(build / "neps_reference_kernel.so")


def extract(file, name):
    body = (src / file).read_text()
    return body[
        body.index("function " + name + "(") : body.index("end function " + name)
        + len("end function " + name)
    ]


# Dimensionless units: G_F^2 (hbar c)^2 c / pi = 1.
# Phi0 is the integral over angle. The isotropic average is Phi0/2.
# nuX factors out 2/3 of this unit, leaving 3/4.
kernel = """module nulib
implicit none
real*8, parameter :: Gfermi=1d0,clight=1d0,hbarc_mevcm=1d0,pi=1d0
real*8 :: H0_constants(2,6)
end module
"""
for f, n in [
    ("fermi.F90", "fermidirac_dimensionless"),
    ("inelastic_electron_scattering.F90", "NES_Phi0_ThompsonBruenn"),
    ("inelastic_electron_scattering.F90", "NES_H0_ThompsonBruenn"),
]:
    kernel += extract(f, n) + "\n"
kernel += """
subroutine integrate(n,lo,hi,eta,down) bind(c)
 use nulib
 integer,value:: n
 real*8, value:: eta
 real*8 :: lo(n),hi(n),down(4,n),NES_Phi0_ThompsonBruenn
 integer i,j,k
 real*8,parameter:: w=2d0*0.2325d0
 H0_constants(:,1)=[(1+w)**2,w**2]
 H0_constants(:,2)=H0_constants(2:1:-1,1)
 H0_constants(:,3)=[(w-1)**2,w**2]
 H0_constants(:,4)=H0_constants(2:1:-1,3)
 do i=1,n
  do j=1,4
   k=ieor(j-1,1)+1
   down(j,i)=0.75d0*(NES_Phi0_ThompsonBruenn(hi(i),lo(i),eta,1d0,j)+ &
      NES_Phi0_ThompsonBruenn(hi(i),lo(i),-eta,1d0,k))
  enddo
 enddo
end subroutine
"""
# Also integrate the same NuLib H0 kernel with a longer electron tail.
# Keep the default implementation as a separate native result.
(build / "nulib.f90").write_text(kernel)
(build / "extended.f90").write_text(
    kernel.replace("npoints=128", "npoints=768").replace("+10.0d0", "+32.0d0")
)
(build / "probe.c").write_text("""
#include "ghl_radiation.h"
int probe(int species, double T, double eta, double n, double J, double *out) {
  ghl_m1_neutrino_rates r = { 0 };
  r.species = species;
  r.lepton_weight = species == ghl_m1_neutrino_nue
                          ? 1
                          : (species == ghl_m1_neutrino_anue ? -1 : 0);
  r.spectral.sign = r.lepton_weight;
  r.n_eq = 1;
  r.J_eq = r.mean_energy = 4;
  r.inelastic_scattering = r.spectral.available = true;
  r.spectral.temperature_MeV = T;
  r.spectral.mu_e_MeV = T * eta;
  ghl_m1_neutrino_inelastic_coefficients c;
  int e = ghl_m1_compute_neutrino_inelastic_coefficients(&r, J, n, &c);
  if(e) {
    return e;
  }
  out[0] = c.energy_relaxation;
  out[1] = c.momentum_relaxation;
  out[2] = c.J_eq_number;
  out[3] = c.energy_source;
  return 0;
}
""")


def compile_so(args, name):
    subprocess.run(
        args + ["-shared", "-O3", "-fPIC", "-o", str(build / name)],
        check=True,
        cwd=build,
    )


root = pathlib.Path.cwd()
compile_so(["gfortran", "nulib.f90"], "nulib.so")
compile_so(["gfortran", "extended.f90"], "extended.so")
compile_so(
    [
        "gcc",
        "-I" + str(root / "build/include/ghl"),
        "-I" + str(root / "GRHayL/include"),
        "probe.c",
        str(root / "build/lib/libghl.so"),
        "-lm",
    ],
    "probe.so",
)
# Reuse only FD constants and the independent integration weights.
import generate_reference as reference

ns = vars(reference)
P = c.c_void_p
F = c.c_double
probe = c.CDLL(str(build / "probe.so")).probe
probe.argtypes = [c.c_int, F, F, F, F, P]


class NuLib(ns["Triangular"]):
    def set_e(self, eta):
        if self.eta_e == eta:
            return
        self.down = np.empty((len(self.lo), 4))
        integrate(
            len(self.lo),
            self.lo.ctypes.data,
            self.hi.ctypes.data,
            eta,
            self.down.ctypes.data,
        )
        self.up = self.down * np.exp(-self.d[:, None])
        self.eta_e = eta


def eval_code(s, T, eta, n, j):
    scale = ns["A"] * ns["LENGTH_NM"] ** 3 * T**3 * (4 if s == 2 else 1)
    unit = scale * T * ns["MEV_ERG"] / ns["E0_ERG"]
    result = np.zeros(4)
    err = probe(s, T, eta, scale * n, unit * j, result.ctypes.data)
    assert not err, (s, T, eta, n, j, err)
    return result, unit


for s in range(3):
    n = 1.5 * zeta(3)
    j = 7 * np.pi**4 / 120
    for offset in [0.0, -0.1, 0.1]:
        a, unit = eval_code(s, 5.0, 2.0, n, j * (1 + offset))
        b, _ = eval_code(s, 10.0, 2.0, n, j * (1 + offset))
        assert abs(a[2] / (unit * j) - 1) < 1e-12
        assert np.allclose(b, a * [32, 32, 16, 512], rtol=1e-11, atol=0.0)
        assert a[3] * offset < 0 if offset else abs(a[3]) < 1e-12 * a[0] * a[2]
print("FD equilibrium, signs and temperature scaling passed")
# Store only independent NuLib inputs and outputs for replay without Fortran.
# Both quadratures use the same material and radiation states.
records = []
for mode in ["nulib", "extended"]:
    integrate = c.CDLL(str(build / (mode + ".so"))).integrate
    integrate.argtypes = [c.c_int, P, P, F, P]
    integrate.restype = None
    coarse, fine = NuLib(48), NuLib(80)
    results = []
    for eta in [-3.0, 0.0, 4.0, 12.0]:
        for s in range(3):
            ns["species"] = s
            ns["flavor"] = ["nue", "anue", "nux"][s]
            for eq, theta in [
                (-3.0, 0.6),
                (0.0, 1.0),
                (2.0, 1.4),
                (-1.0, 0.99),
                (0.5, 1.01),
            ]:
                a = np.array(coarse.value(eta, eq, theta)[:2])
                l, d, je, j, _ = fine.value(eta, eq, theta)
                cval, unit = eval_code(s, 5.0, eta, ns["fdi"](2, eq), j)
                ref = np.array([l, d]) * ns["A"] * ns["K"] * 5**5 * ns["CGS_T"]
                scale = ns["A"] * ns["LENGTH_NM"] ** 3 * 5**3 * (4 if s == 2 else 1)
                records.append(struct.pack(
                    "<QQ8d", int(mode == "extended"), s, 5., eta,
                    scale * ns["fdi"](2, eq), unit * j, *ref,
                    unit * je, ref[0] * unit * (je - j),
                ))
                err = cval[:2] / ref - 1
                qerr = (cval[3] / unit / ref[0] - (je - j)) / je
                results.append([eta, s, eq, theta, *err, qerr, *list(a / [l, d] - 1)])
    np.savetxt(
        build / (mode + ".csv"),
        results,
        delimiter=",",
        header="eta_e,species,eta_eq,theta,lambda,drag,Q,order_lambda,order_drag",
    )
    print(
        mode,
        "NuLib max absolute relative errors and convergence",
        np.max(np.abs(np.array(results)[:, 4:]), axis=0),
    )

    errors = np.abs(np.array(results)[:, 4:])
    # The native tail cutoff introduces a measurable bias. Track that
    # independently from the matched-kernel test with extended quadrature.
    limits = [0.0035, 0.0053, 0.001] if mode == "nulib" else [0.005] * 3
    assert np.all(errors[:, :3] <= limits)
    assert np.max(errors[:, 3:]) <= 0.0001

with (build / "neps_nulib_reference.bin").open("wb") as fixture:
    fixture.write(struct.pack("<8sQ", b"GHLNES01", len(records)))
    fixture.writelines(records)
