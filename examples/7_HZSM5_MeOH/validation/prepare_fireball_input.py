#!/usr/bin/env python3
"""Convert the trial CIF to one fixed-geometry periodic Fireball input."""

import argparse
from pathlib import Path
import warnings

import numpy as np
from ase.io import read


SPECIES_Z = {1, 6, 8, 13, 14}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structure", type=Path,
                        default=Path(__file__).with_name("HZSM5_MeOH_trial_P1.cif"))
    parser.add_argument("--fdata-dir", type=Path, required=True,
                        help="directory containing merged Fdata.h5 and info.dat")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    fdata = args.fdata_dir.resolve(strict=True)
    if not (fdata / "Fdata.h5").is_file() or not (fdata / "info.dat").is_file():
        raise SystemExit("Fdata directory must contain Fdata.h5 and info.dat")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="crystal system.*not interpreted.*", category=UserWarning)
        atoms = read(args.structure)
    numbers = atoms.get_atomic_numbers()
    counts = {int(z): int(np.count_nonzero(numbers == z)) for z in np.unique(numbers)}
    expected = {1: 7, 6: 1, 8: 193, 13: 3, 14: 93}
    if counts != expected:
        raise SystemExit(f"unexpected trial composition: {counts}, expected {expected}")
    if set(counts) != SPECIES_Z:
        raise SystemExit(f"unexpected species set: {sorted(counts)}")

    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    cell = np.asarray(atoms.cell)
    positions = atoms.positions
    with (out / "001.inp").open("w") as stream:
        stream.write(f"{len(atoms)} 0\n")
        for vector in cell:
            stream.write(" ".join(f"{value:16.9f}" for value in vector) + "\n")
        for z, position in zip(numbers, positions):
            stream.write(f"{int(z):3d} " + " ".join(f"{value:16.9f}" for value in position) + "\n")

    (out / "001.KPOINTS").write_text("1\n0.0 0.0 0.0 1.0\n")
    (out / "001.mdet.inp").write_text("1\n1 1.0 1\n")
    (out / "Fdata").symlink_to(fdata, target_is_directory=True)
    (out / "Fdata.inp").write_text(
        "5\n1\n6\n8\n13\n14\nFdata\n"
    )
    (out / "structures.inp").write_text("""1
001.inp
&OUTPUT
 iwriteout_energies = 1
 iwriteout_forces = 1
 iwriteout_density = 0
 iwriteout_charges = 0
 iwriteout_neighbors = 0
&END
&OPTIONS
 nstepi = 1
 nstepf = 1
 T_initial = 0.0
 ifix_CHARGES = 0
 max_scf_iterations_set = 200
 scf_tolerance_set = 1.0d-6
 beta_set = 0.02
&END
""")
if __name__ == "__main__":
    main()
