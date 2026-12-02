"""Generate the transported grey opacity fixture from exact binary64 fractions."""

import argparse
from fractions import Fraction
from pathlib import Path
from struct import pack


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    # Each state is (J, comoving number, LTE mean, number absorption,
    # energy absorption, scattering). Apply all three to each species.
    states = (
        (2.37, 1.7, 4.5, 0.003, 0.125, 0.37),
        (13.75, 0.61, 7.3, 0.88, 0.31, 1.17),
        (0.045, 0.125, 0.42, 2.1e-12, 3.4e-13, 1.9e-11),
    )
    with args.output.open("wb") as stream:
        stream.write(pack("<8sQ", b"GHLTR202", 3 * len(states)))
        for species in range(3):
            for state in states:
                for incident_energy in (state[0], state[0] * 65 / 64):
                    inputs = (incident_energy, *state[1:])
                    energy, number, mean, kn, ke, ks = map(Fraction, inputs)
                    ratio = energy / (number * mean)
                    square = ratio**2
                    expected = (ratio, kn * square, ke * square, ks * square, (ke + ks) * square)
                    stream.write(pack("<Q11d", species, *inputs, *map(float, expected)))


if __name__ == "__main__":
    main()
