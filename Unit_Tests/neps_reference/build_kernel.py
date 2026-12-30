"""Build the optional NEPS reference kernel from external nuX_NuRates headers."""

import argparse
import hashlib
import os
from pathlib import Path
import shlex
import subprocess


# nuX_NuRates/src at the recorded reference revision 80dbfa9a819a21bd217c6c1ab250346947e921d6.
HEADERS = {
    "bns_nurates.hpp": "4931b88df6583e696f601fa542ca17d4287704ff31c2f09fc76df54b918e712d",
    "constants.hpp": "e4d84a1081930633b2b62349623658db6c0f3cba69f617dc250a818b4ce38ccf",
    "functions.hpp": "e831391a8de20d3f01813c82970dfa9ae691c5cecf3690657cfc688ceb465241",
    "kernel_nes.hpp": "51f76c205971144cd6374288609d9fb0e0d1da8306e154ae88ba6b9c7b37ddfa",
}


def build_kernel(output):
    src = os.environ.get("NUX_NURATES_SRC")
    if not src:
        raise SystemExit("Set NUX_NURATES_SRC to the external nuX_NuRates/src directory")
    for name, expected in HEADERS.items():
        path = Path(src) / name
        try:
            actual = hashlib.sha256(path.read_bytes()).hexdigest()
        except OSError as error:
            raise SystemExit(f"Cannot read nuX header: {error}") from error
        if actual != expected:
            raise SystemExit(f"SHA-256 mismatch for {path}: expected {expected}, got {actual}")

    compiler = shlex.split(os.environ.get("CXX") or "c++")
    adapter = Path(__file__).with_name("neps_reference_kernel.cpp")
    subprocess.run(
        [*compiler, "-O3", "-std=c++17", "-shared", "-fPIC", "-I", src,
         str(adapter), "-o", str(output)],
        check=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    build_kernel(parser.parse_args().output)
