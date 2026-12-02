"""Shared harness plumbing: ctypes ABI for root's adapter.c DSOs."""
import ctypes, os, sys

I16 = ctypes.c_double * 16
D6 = ctypes.c_double * 6
D2 = ctypes.c_double * 2

CELLS = [(1e9,.5,.1),(1e9,1,.3),(1e10,3,.3),(1e11,1,.3),(1e11,5,.1),
         (1e12,10,.1),(1e12,10,.3),(1e13,30,.1),(1e14,50,.1),(3e14,10,.05),
         (1e14,.1,.1),(1e10,1,.5394897959183673),(1e12,50,.5394897959183673)]
REGIME = ["rho=1e9 T=0.5 Ye=0.10 cold/dilute","rho=1e9 T=1 Ye=0.30 cool/dilute",
          "rho=1e10 T=3 Ye=0.30 hot/dilute","rho=1e11 T=1 Ye=0.30 cold/moderate",
          "rho=1e11 T=5 Ye=0.10 hot/dilute","rho=1e12 T=10 Ye=0.10 hot/dense",
          "rho=1e12 T=10 Ye=0.30 hot/dense-neutronized","rho=1e13 T=30 Ye=0.10 very-hot/dense",
          "rho=1e14 T=50 Ye=0.10 hottest/postbounce","rho=3e14 T=10 Ye=0.05 hot/core",
          "rho=1e14 T=0.1 Ye=0.10 deeply-degenerate(out-of-domain eta_e)",
          "rho=1e10 T=1 Ye=0.5395 electron-rich cold","rho=1e12 T=50 Ye=0.5395 electron-rich hot"]
ETAS = (-3.0, 0.0, 4.0)
THETAS = (0.5, 1.0, 2.0)
# Documented NEPS table axes (model-recommendation / root table slice).
ETA_LO, ETA_HI = -10.0, 30.0      # eta_e axis
ETA_EQ_DOMAIN = 12.0              # eta_number_equilibrium axis is [-12, 12]
THETA_LO, THETA_HI = 0.25, 4.0    # theta axis
PUBLIC_URL = ('https://github.com/GRHayL/GRHayL/tree/'
              '862200fcdd659f74b806c2e3d9bf1fc64efdb34d')  # immutable public source URL
TIMEIT_URL = 'https://docs.python.org/3/library/timeit.html'


def pin_one_cpu():
    """Pin this process to the lowest currently-allowed CPU (stdlib
    os.sched_setaffinity); returns a description for the run record."""
    try:
        allowed = sorted(os.sched_getaffinity(0))
        os.sched_setaffinity(0, {allowed[0]})
        now = sorted(os.sched_getaffinity(0))
        return f"host-allowed={allowed} pinned={now}"
    except (AttributeError, OSError) as exc:
        return f"unpinned ({exc})"

def load(path):
    lib = ctypes.CDLL(path, mode=ctypes.RTLD_LOCAL)
    lib.hf_open.restype = ctypes.c_void_p
    lib.hf_open.argtypes = [ctypes.c_char_p]
    lib.hf_close.argtypes = [ctypes.c_void_p]
    lib.hf_thermo.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.POINTER(ctypes.c_double)]
    lib.hf_seed.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.POINTER(ctypes.c_double)]
    lib.hf_rates.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.POINTER(ctypes.c_double)]
    lib.hf_rate_batch.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    return lib

def open_pair(pub_path, branch_path, table):
    pub, branch = load(pub_path), load(branch_path)
    ph, bh = pub.hf_open(table.encode()), branch.hf_open(table.encode())
    if not ph or not bh: raise SystemExit("hf_open failed")
    # EOS dispatch pointer init at setup (outside timing); exported by both DSOs.
    for lib, h in ((pub, ph), (branch, bh)):
        init = getattr(lib, "NRPyEOS_initialize_tabulated_functions", None)
        if init is not None: init()
    return pub, branch, ph, bh
