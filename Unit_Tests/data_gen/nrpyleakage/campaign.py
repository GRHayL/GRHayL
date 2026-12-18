"""Reconstruct coherent and pair panels from the original campaign tables."""
import argparse
import csv
from pathlib import Path

from panels import write_pairs

SCALE = 65 / 64


def table(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def scaled(row, powers):
    if len(row) != len(powers):
        raise ValueError("Unexpected column count")
    return row, [x * SCALE**k for x, k in zip(row, powers)]


def coherent(directory, output):
    angular = []
    for r in table(directory / "angular_spectral.csv"):
        fields = ("rho_cgs", "Xh", "Abar", "Zbar", "E_MeV", "analytic_angular_transport_cm_inv")
        angular.append(scaled([float(r[k]) for k in fields], (1, 0, 0, 0, 0, 1)))
    if len(angular) != 315:
        raise ValueError("Incomplete angular campaign")
    write_pairs(output, "heavy_nucleus_angular", 6, angular)

    fields = ("rho_cgs", "T_MeV", "Xh", "Abar", "Zbar", "eta",
              "independent_exact_FD_grey_cm_inv", "weakrates_native_nuclear_cm_inv",
              "weakrates_convention_converted_cm_inv", "grhayl_nuclear_cm_inv")
    # Species and Ye labels can produce the same point-target calculation.
    unique = {}
    for r in table(directory / "code_comparison.csv"):
        row = (("N", "E").index(r["moment"]), *(float(r[k]) for k in fields))
        unique[row] = scaled(row, (0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 1))
    if len(unique) != 1200:
        raise ValueError("Incomplete WeakRates campaign")
    write_pairs(output, "heavy_nucleus_weakrates", 11, unique.values())


def pairs(directory, output):
    moments = {}
    for line in (directory / "reference_channels_raw.log").read_text().splitlines():
        fields = line.split()
        if fields and fields[0] == "MOMENTS":
            moments[tuple(fields[1:3])] = list(map(float, fields[3:]))
    spectra = {}
    for r in table(directory / "model_comparison.csv"):
        if r["blocking_case"] == "blocked" and r["species"] in ("0", "1"):
            key = r["matter_id"], r["rad_id"]
            spectra.setdefault(key, {})[int(r["species"])] = r
    if len(spectra) != 22:
        raise ValueError("Incomplete blocked electron pair campaign")
    records = []
    cold = None
    for key, rates in spectra.items():
        m = moments[key]
        row = [m[0], m[2], m[1], m[3], *m[8:12]]
        for kind in ("gainN_base", "lossN_base", "lossN_B", "lossN_ref_m"):
            energy = kind.replace("N_", "E_")
            row.extend((float(rates[0][kind]), float(rates[0][energy]), float(rates[1][energy])))
        witness = key == ("cold", "ex_coldmb")
        row.extend((float(rates[0]["gainN_ref_m"]) - row[17], int(witness), 2. if witness else 0.))
        # Fixed dimensionless spectra give n ~ T^3, J ~ T^4 and rates ~ T^8 or T^9.
        records.append(scaled(row, (3, 3, 4, 4) * 2 + (8, 9, 9) * 4 + (8, 0, 1)))
        if witness:
            cold = (2., row[0], row[2], 23 / 18, row[18])
    if cold is None:
        raise ValueError("Missing cold irradiation witness")
    write_pairs(output, "grey_pair_cold", 5, [scaled(cold, (1, 3, 4, 0, 9))])
    write_pairs(output, "electron_pair_annihilation", 23, records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coherent", type=Path, nargs="?")
    parser.add_argument("pairs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.coherent:
        coherent(args.coherent, args.output)
    pairs(args.pairs, args.output)
