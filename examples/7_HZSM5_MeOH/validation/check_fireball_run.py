#!/usr/bin/env python3
"""Gate publication on a converged periodic Fireball run with finite energy/forces."""

import argparse
import json
import math
import re
from pathlib import Path

import h5py
import numpy as np
from ase.io import read


def require(ok, message):
    if not ok:
        raise SystemExit(f"FAIL: {message}")


def comma_ints(value):
    return {int(part) for part in value.split(",") if part}


def read_fdata_config(path):
    lines = [line.split("!", 1)[0].strip() for line in path.read_text().splitlines()]
    tokens = [token for line in lines if line for token in line.split()]
    count = int(tokens[0])
    require(len(tokens) >= count + 2, "malformed Fdata.inp")
    return {int(z) for z in tokens[1:count + 1]}, tokens[count + 1]


def read_results(root, stem, natoms):
    hdf5_path = root / f"{stem}.h5"
    if hdf5_path.is_file():
        with h5py.File(hdf5_path, "r") as handle:
            energy = np.asarray(handle["/observables/etot/value"]).reshape(-1)[-1]
            forces = np.asarray(handle["/particles/001/force/value"])
        if forces.ndim == 3:
            if forces.shape[:2] == (3, natoms):
                forces = forces[:, :, -1].T
            elif forces.shape[1:] == (natoms, 3):
                forces = forces[-1]
            elif forces.shape[:2] == (natoms, 3):
                forces = forces[:, :, -1]
        forces = np.squeeze(forces)
        if forces.shape == (3, natoms):
            forces = forces.T
        return "HDF5", float(energy), forces

    json_path = root / f"{stem}.json"
    require(json_path.is_file(), f"missing {stem}.h5 (installed HDF5 writer) or {stem}.json")
    records = json.loads(json_path.read_text()).get("fireball")
    require(isinstance(records, list) and records, "missing Fireball result records")
    result = records[-1]
    return "JSON", float(result["energy"]), np.asarray(result["forces"], dtype=float)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--stem", default="001")
    parser.add_argument("--input-file")
    parser.add_argument("--structure-cif", type=Path,
                        default=Path(__file__).with_name("HZSM5_MeOH_trial_P1.cif"))
    parser.add_argument("--expected-atoms", type=int, default=297)
    parser.add_argument("--atom-z", default="1,6,8,13,14")
    parser.add_argument("--fdata-z", default="1,6,8,13,14")
    parser.add_argument("--triplets", type=int, default=125)
    parser.add_argument("--max-scf-iterations", type=int, default=200)
    parser.add_argument("--periodic", choices=("yes", "no", "any"), default="yes")
    parser.add_argument("--skip-fdata-files", action="store_true",
                        help="legacy-output test only; still checks the logged species and Fdata stages")
    args = parser.parse_args()

    root = args.run_dir.resolve(strict=True)
    stem = args.stem
    main_log = root / "output.log"
    atom_log = root / f"{stem}.log"
    native_input = root / (args.input_file or f"{stem}.inp")
    fdata_input = root / "Fdata.inp"
    mdet_input = root / f"{stem}.mdet.inp"
    for path in (main_log, atom_log, native_input, fdata_input, mdet_input):
        require(path.is_file() and path.stat().st_size > 0, f"missing/empty {path.name}")

    expected_atom_z = comma_ints(args.atom_z)
    expected_fdata_z = comma_ints(args.fdata_z)
    configured_fdata_z, fdata_location = read_fdata_config(fdata_input)
    require(configured_fdata_z == expected_fdata_z,
            f"Fdata species mismatch: {sorted(configured_fdata_z)}")
    fdata_dir = Path(fdata_location)
    if not fdata_dir.is_absolute():
        fdata_dir = root / fdata_dir
    if not args.skip_fdata_files:
        require((fdata_dir / "Fdata.h5").is_file() and (fdata_dir / "info.dat").is_file(),
                "configured Fdata directory lacks Fdata.h5/info.dat")
        info = (fdata_dir / "info.dat").read_text(errors="replace")
        info_z = {int(z) for z in re.findall(r"(?m)^\s*(\d+)\s+- Nuclear Z\b", info)}
        require(info_z == expected_fdata_z,
                f"Fdata info.dat species mismatch: {sorted(info_z)}")

    text = main_log.read_text(errors="replace")
    require("Species Information" in text, "Fireball did not read species info")
    require("FIREBALL EXECUTION COMPLETE" in text, "Fireball execution did not complete")
    loaded_z = {int(z) for z in re.findall(r"Nuclear Z\s*[:=]\s*(\d+)", text, re.I)}
    require(expected_fdata_z <= loaded_z,
            f"Fireball did not report all Fdata species; found {sorted(loaded_z)}")
    require("Reading three-center interactions" in text, "three-center Fdata loading stage missing")
    if not args.skip_fdata_files:
        lower_text = text.lower()
        require("reading one-center interactions" in lower_text, "one-center Fdata loading stage missing")
        require("reading two-center interactions" in lower_text, "two-center Fdata loading stage missing")
    triplets = re.findall(r"species triplet:\s*(\d+)\s+(\d+)\s+(\d+)", text, re.I)
    require(len(triplets) >= args.triplets,
            f"only {len(triplets)} three-center species triplets loaded")
    require(not re.search(r"HDF5-DIAG|forrtl: severe|error stop|SIGSEGV", text, re.I),
            "Fireball output contains a runtime/HDF5 failure")

    rows = native_input.read_text().splitlines()
    n_atoms, cluster_flag = map(int, rows[0].split()[:2])
    require(n_atoms == args.expected_atoms, f"unexpected atom count {n_atoms}")
    if args.periodic == "yes":
        require(cluster_flag == 0, "native input is not marked periodic")
    elif args.periodic == "no":
        require(cluster_flag == 1, "native input is not marked cluster")
    atom_rows = rows[4:4 + n_atoms]
    require(len(atom_rows) == n_atoms, "truncated native atom list")
    coords = np.array([[float(v) for v in line.split()[1:4]] for line in atom_rows])
    atom_z = {int(line.split()[0]) for line in atom_rows}
    require(coords.shape == (n_atoms, 3) and np.isfinite(coords).all(), "invalid native coordinates")
    require(atom_z == expected_atom_z, f"structure species mismatch: {sorted(atom_z)}")
    mdet_records = [line.split() for line in mdet_input.read_text().splitlines() if line.strip()]
    require(len(mdet_records) == 2 and mdet_records[0] == ["1"]
            and mdet_records[1][0] == "1" and float(mdet_records[1][1]) == 1.0
            and int(mdet_records[1][2]) == 1,
            "MDET input must contain one explicitly occupied active band (1 1.0 1)")
    structure = read(args.structure_cif)
    require(structure.get_atomic_numbers().shape == (n_atoms,), "CIF/native atom count mismatch")
    require(np.array_equal(structure.get_atomic_numbers(), np.array([int(line.split()[0]) for line in atom_rows])),
            "CIF/native atom order or species mismatch")
    require(np.allclose(np.asarray(structure.cell), np.array([[float(v) for v in rows[i].split()]
                            for i in range(1, 4)]), atol=1e-7, rtol=0.0),
            "CIF/native cell mismatch (native .inp lengths are Angstrom)")
    require(np.allclose(structure.positions, coords, atol=1e-7, rtol=0.0),
            "CIF/native coordinate mismatch (native .inp positions are Angstrom)")

    atom_text = atom_log.read_text(errors="replace")
    require("FIREBALL EXECUTION COMPLETE" in atom_text, "per-structure execution did not complete")
    residuals = re.findall(
        r"sigma\s*=\s*([+\-0-9.eEdD]+)\s+Must be less than\s+([+\-0-9.eEdD]+)\s+SCF step\s*=\s*(\d+)",
        atom_text, re.I,
    )
    require(residuals, "SCF residual record missing")
    sigma = float(residuals[-1][0].replace("D", "E").replace("d", "e"))
    tolerance = float(residuals[-1][1].replace("D", "E").replace("d", "e"))
    step = int(residuals[-1][2])
    require(math.isfinite(sigma) and math.isfinite(tolerance) and 0 <= sigma <= tolerance,
            f"SCF not converged: sigma={sigma}, tolerance={tolerance}")
    require(step < args.max_scf_iterations, "SCF reached the iteration limit")
    require(re.search(r"Total Forces", atom_text, re.I) is not None,
            "force evaluation/output is missing")

    diagnostics = text + "\n" + atom_text
    for stdout_name in ("fireball.stdout", "console.log"):
        stdout_path = root / stdout_name
        if stdout_path.is_file():
            diagnostics += "\n" + stdout_path.read_text(errors="replace")
    require(not re.search(r"HDF5-DIAG|forrtl: severe|error stop|SIGSEGV|^\s*ERROR\b|cannot open", diagnostics, re.I | re.M),
            "Fireball logs/stdout contain a runtime error")
    output_format, energy, forces = read_results(root, stem, n_atoms)
    require(math.isfinite(energy), f"non-finite energy: {energy}")
    require(forces.shape == (n_atoms, 3) and np.isfinite(forces).all(),
            f"missing/non-finite forces: shape={forces.shape}")
    print(f"PASS: {output_format}; {n_atoms} atoms; Fdata Z={','.join(map(str, sorted(expected_fdata_z)))}; "
          f"SCF {sigma:.3e}<={tolerance:.3e}; finite energy and {n_atoms} force vectors")


if __name__ == "__main__":
    main()
