"""Run unit_test_code_error in isolation and validate its normal exit and marker."""

import argparse
from pathlib import Path
import re
import subprocess
import sys
import tempfile


# Indexed by test key. These are the public ghl_error_codes_t values.
EXPECTED = (
    32, 33, 40, 40, 18, 2, 32, 36, 38, 33,  # 0
    37, 39, 15, 10, 9, 12, 11, 14, 13, 10,  # 10
    10, 10, 10, 15, 10, 9, 12, 11, 10, 10,  # 20
    10, 10, 2, 1, 27, 28, 28, 28, 28, 28,    # 30 (33 uses pass_test)
    28, 28, 28, 28, 28, 28, 28, 28, 28, 28,  # 40
    28, 28, 28, 28, 28, 28, 28, 28, 28, 28,  # 50
    28, 32, 32, 32, 33, 33, 33, 34, 35, 36,  # 60
    37, 38, 39, 28, 29, 24, 25, 26, 8, 8,    # 70
    8, 8, 8, 24, 27, 28, 47, 48, 52, 17,     # 80
    17,                                       # 90
)
# Direct termination keys map to (exit status, flushed pre-call line, diagnostic).
# Enable each key alongside the corresponding C call and fail_test on return.
TERMINATING = {
    key: (52, f"Calling terminating case {key}", "(GRHayL) Error message: Invalid HLLE wave speeds.")
    for key in range(94, 106)
}
TERMINATING.update({
    91: (1, "Calling terminating case 91", "(GRHayL) Error message: Unrecognized GRHayL error code 999"),
    92: (19, "Calling terminating case 92",
         "(GRHayL) Error message: While computing u^0 squared in Con2Prim, found an invalid value (<0 or >>1)"),
    93: (3, "Calling terminating case 93",
         "(GRHayL) Error message: Negative rho returned from conservative-to-primitive process."),
})
HDF5_ONLY = {*range(6, 33), *range(34, 61), 63, 66, *range(69, 86), 89, 90}
TABLE = "SLy4_3335_rho391_temp163_ye66.h5"


def check_result(key, status, output, no_hdf5):
    lines = output.splitlines()
    markers = [line for line in lines if re.match(r"Test \d+ (passed|failed):", line)]
    skip = no_hdf5 and key in HDF5_ONLY
    actual = f"signal {-status}" if status < 0 else f"exit {status}"
    if key in TERMINATING and not skip:
        expected, identifier, diagnostic = TERMINATING[key]
        if (status != expected or markers or lines.count(identifier) != 1
                or diagnostic not in lines[lines.index(identifier) + 1:]):
            raise SystemExit(f"Test {key} got {actual}, expected exit {expected} after {identifier!r} and {diagnostic!r}")
        return
    if skip:
        expected = 1
        message = "requires HDF5; skipped in no-HDF5 build"
    elif key == 33:
        expected = 1
        message = "ghl_get_con2prim_routine_name returned NULL for invalid key"
    else:
        expected = EXPECTED[key]
        message = rf".+ returned expected error code {expected}"
    if status != expected or len(markers) != 1 or not re.fullmatch(rf"Test {key} passed: {message}", markers[0]):
        raise SystemExit(f"Test {key} got {actual}, expected exit {expected} and one matching success line")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--disable-hdf5", action="store_true")
    args = parser.parse_args()
    executable = Path.cwd() / "test/unit_test_code_error"
    with tempfile.TemporaryDirectory(prefix="ghl-errors-") as directory:
        if not args.disable_hdf5:
            (Path(directory) / TABLE).symlink_to(Path.cwd() / TABLE)
        for key in sorted(set(range(len(EXPECTED))) | TERMINATING.keys()):
            result = subprocess.run([executable, str(key)], cwd=directory, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, errors="replace")
            sys.stdout.write(result.stdout)
            sys.stdout.flush()
            check_result(key, result.returncode, result.stdout, args.disable_hdf5)


if __name__ == "__main__":
    main()
