"""Stage only the requested leakage inputs for the M1 branch's archived readers.

The readers verify these records against the original GRHayL manifest. Keep
the temporary interleaved representation out of both TestData directories.
"""
from hashlib import sha256
from pathlib import Path
import os
import struct
import subprocess
import sys


# Archived stem -> TestData family, historical record tag and field types.
PANELS = {
    "alpha_scattering_independent": ("alpha_scattering", "GHLALP02", "2d"),
    "alpha_scattering_nulib_reference": ("alpha_scattering_nulib", "GHLANL03", "5d"),
    "electron_pair_annihilation_reference": ("electron_pair_annihilation", "GHLEPA02", "21dQd"),
    "heavy_nucleus_angular_reference": ("heavy_nucleus_angular", "GHLHNA02", "6d"),
    "heavy_nucleus_weakrates_reference": ("heavy_nucleus_weakrates", "GHLHNW03", "Q10d"),
    "nucleon_decay_moment_reference": ("nucleon_decay_moment", "GHLNDM02", "4dQ4d"),
    "grey_pair_cold_nurates": ("grey_pair_cold", "GHLGPR02", "5d"),
    "nrpyleakage_default_interactions_reference": ("nrpyleakage_default_interactions", "GHLNRI02", "18d"),
    "pair_annihilation_energy_reference": ("pair_annihilation_energy", "GHLPEA02", "16d"),
    "nc_recoil_independent": ("nc_recoil", "GHLNCR02", "15d"),
    "nc_recoil_cold_reference": ("nc_recoil_cold", "GHLNCC02", "15d"),
    "stimulated_cc_reference": ("stimulated_cc", "GHLSCC02", "Q14d"),
    "alpha_scattering_grey_reference": ("alpha_scattering_grey", "GHLAGY02", "6d"),
    "material_capture_reference": ("material_capture", "GHLCCT01", "3Q18d"),
    "electron_pair_grey_reference": ("electron_pair_grey", "GHLPGM02", "2Q31d"),
    "heavy_nucleus_weakrates_clean_comparison": ("heavy_nucleus_weakrates_matched_output", "GHLHWC01", "3Q9d"),
    "thermal_pair_weakrates_comparison": ("thermal_pair_weakrates_output", "GHLTPW01", "2Q6d"),
    "nucleon_decay_leakage_unperturbed": ("nucleon_decay_leakage_unperturbed", "GHLNDL01", "11d"),
    "nucleon_decay_leakage_perturbed": ("nucleon_decay_leakage_perturbed", "GHLNDL01", "11d"),
}


def interleave(stem, read):
    family, tag, fields = PANELS[stem]
    suffixes = ("",) if family.endswith(("_output", "_unperturbed", "_perturbed")) else ("_unperturbed", "_perturbed")
    record = struct.Struct("<" + fields)
    types = record.unpack(bytes(record.size))
    native = struct.Struct(f"={len(types)}d")
    panels = []
    for suffix in suffixes:
        name = family + suffix + ".bin"
        data = read(name)
        count, = struct.unpack_from("=i", data)
        if count <= 0 or len(data) != 4 + native.size * count:
            raise ValueError(f"Invalid native panel size in {name}")
        panels.append(list(native.iter_unpack(data[4:])))
    if any(len(panel) != count for panel in panels):
        raise ValueError(f"Different endpoint counts for {family}")
    result = bytearray(struct.pack("<8sQ", tag.encode(), count))
    for case in zip(*panels):
        for row in case:
            values = tuple(type(t)(x) for t, x in zip(types, row))
            if native.pack(*values) != native.pack(*row):
                raise ValueError(f"Invalid integer selector in {family}")
            result.extend(record.pack(*values))
    return result


def stage(output, names):
    local = os.getenv("NEUTRINO_FIXTURE_DIR")
    ref = Path(".github/neutrino-replay-testdata-ref").read_text().strip()
    if local:
        directory = Path(local)
        native = (directory / "alpha_scattering_unperturbed.bin").is_file()

        def read(name):
            return (directory / name).read_bytes()
    else:
        if len(ref) != 40 or any(c not in "0123456789abcdef" for c in ref):
            raise ValueError("Invalid TestData revision")
        native = ref != "176ef77dc907722e484db3dc58469443ca6ff146"

        def read(name):
            url = f"https://raw.githubusercontent.com/GRHayL/TestData/{ref}/Neutrinos/{name}"
            return subprocess.check_output(["curl", "-fsSL", "--retry", "5", url])

    for name in names:
        data = interleave(Path(name).stem, read) if native else read(name)
        (output / name).write_bytes(data)


if __name__ == "__main__":
    output = Path(sys.argv[1])
    stage(output, sys.argv[2:])
    manifest = Path(__file__).with_name("SHA256SUMS")
    checksums = {}
    for line in manifest.read_text().splitlines():
        digest, name = line.split()
        if name in checksums:
            raise ValueError(f"Duplicate checksum for {name}")
        checksums[name] = digest
    for path in output.glob("*.bin"):
        if sha256(path.read_bytes()).hexdigest() != checksums.get(path.name):
            raise ValueError(f"SHA-256 mismatch for {path.name}")
