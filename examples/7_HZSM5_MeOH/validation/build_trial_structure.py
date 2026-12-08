#!/usr/bin/env python3
"""Build an explicitly unrelaxed, P1 H-ZSM-5 + methanol validation model."""

from pathlib import Path

import numpy as np
from ase import Atom
from ase.geometry import get_distances
from ase.io import read, write


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "MFI_IZA_idealized_parent.cif"
OUTPUT = HERE / "HZSM5_MeOH_trial_P1.cif"
RNG = np.random.default_rng(20261208)


def minimum_distances(a, b, cell):
    return get_distances(a, b, cell=cell, pbc=True)[1]


def select_al_sites(atoms, count=3):
    symbols = np.asarray(atoms.get_chemical_symbols())
    si = np.flatnonzero(symbols == "Si")
    oxygen = np.flatnonzero(symbols == "O")
    distances = minimum_distances(atoms.positions[si], atoms.positions[oxygen], atoms.cell)
    nearest = np.argsort(distances, axis=1)[:, :4]

    choices = []
    neighbors_by_t = {}
    for local, t_index in enumerate(si):
        bonded_o = oxygen[nearest[local]]
        bonded_t_neighbors = []
        for o_index in bonded_o:
            d = minimum_distances(atoms.positions[[o_index]], atoms.positions[si], atoms.cell)[0]
            bonded_t_neighbors.append(set(si[np.flatnonzero(d < 1.8)].tolist()))
        choices.append((t_index, bonded_o, bonded_t_neighbors))
        neighbors_by_t[int(t_index)] = set().union(*bonded_t_neighbors)

    # Farthest-point selection avoids adjacent Al sites and is repeatable.
    selected = [int(si[0])]
    while len(selected) < count:
        best = None
        best_score = -1.0
        for t_index, bonded_o, neighbors in choices:
            if t_index in selected:
                continue
            if any(t_index in neighbors_by_t[old] or old in neighbors_by_t[int(t_index)]
                   for old in selected):
                continue
            d = minimum_distances(atoms.positions[[t_index]], atoms.positions[selected], atoms.cell)[0]
            score = float(d.min())
            if score > best_score:
                best, best_score = int(t_index), score
        if best is None:
            raise RuntimeError("Could not find sufficiently separated Al sites")
        selected.append(best)
    return selected


def add_framework_protons(atoms, al_indices):
    symbols = np.asarray(atoms.get_chemical_symbols())
    all_t = np.flatnonzero(np.isin(symbols, ["Si", "Al"]))
    oxygen = np.flatnonzero(symbols == "O")
    h_indices = []
    for al_index in al_indices:
        d_ao = minimum_distances(atoms.positions[[al_index]], atoms.positions[oxygen], atoms.cell)[0]
        for o_index in oxygen[np.argsort(d_ao)[:4]]:
            d_ot = minimum_distances(atoms.positions[[o_index]], atoms.positions[all_t], atoms.cell)[0]
            bonded = all_t[np.flatnonzero(d_ot < 1.8)]
            if len(bonded) != 2 or al_index not in bonded:
                continue
            if any(h_index < len(atoms) and minimum_distances(
                    atoms.positions[[o_index]], atoms.positions[[h_index]], atoms.cell)[0, 0] < 1.2
                   for h_index in h_indices):
                continue
            vectors = np.array([
                atoms.get_distance(int(o_index), int(t_index), mic=True, vector=True)
                for t_index in bonded
            ])
            outward = -vectors.sum(axis=0)
            norm = np.linalg.norm(outward)
            if norm < 1e-8:
                continue
            h_position = atoms.positions[o_index] + 0.98 * outward / norm
            atoms.append(Atom("H", h_position))
            h_indices.append(len(atoms) - 1)
            break
        else:
            raise RuntimeError(f"No unique bridging oxygen found for Al index {al_index}")
    return h_indices


def add_trial_methanol(atoms, acid_h_indices):
    symbols = np.asarray(atoms.get_chemical_symbols())
    framework_indices = np.flatnonzero(np.isin(symbols, ["Si", "Al", "O", "H"]))
    grid = np.linspace(0.04, 0.96, 21)
    frac = np.array(np.meshgrid(grid, grid, grid, indexing="ij")).reshape(3, -1).T
    candidates = frac @ np.asarray(atoms.cell)
    fw = atoms.positions[framework_indices]
    d = minimum_distances(candidates, fw, atoms.cell)
    scores = d.min(axis=1)

    # A rigid, gas-phase-like methanol geometry. Rotations/placement are trial
    # coordinates only; no geometry optimization is performed.
    local = np.array([
        [0.000, 0.000, 0.000],      # C
        [1.430, 0.000, 0.000],      # O
        [1.760, 0.900, 0.000],      # hydroxyl H
        [-0.363, 1.027, 0.000],     # methyl H
        [-0.363, -0.514, 0.890],
        [-0.363, -0.514, -0.890],
    ])
    guest_symbols = ["C", "O", "H", "H", "H", "H"]
    best = None
    best_score = -1e6
    for center_index in np.argsort(scores)[-150:]:
        center = candidates[center_index]
        for _ in range(32):
            q, _r = np.linalg.qr(RNG.normal(size=(3, 3)))
            if np.linalg.det(q) < 0:
                q[:, 0] *= -1
            guest = local @ q.T + center
            guest_fw = minimum_distances(guest, fw, atoms.cell)
            min_clearance = float(guest_fw.min())
            if min_clearance < 1.65:
                continue
            guest_o = guest[1]
            h_positions = atoms.positions[acid_h_indices]
            hbond_d = minimum_distances(guest_o[None, :], h_positions, atoms.cell)[0].min()
            score = min_clearance - 0.15 * abs(hbond_d - 2.2)
            if score > best_score:
                best_score = score
                best = guest.copy()
    if best is None:
        raise RuntimeError("Could not place methanol without an immediate framework clash")
    for symbol, position in zip(guest_symbols, best):
        atoms.append(Atom(symbol, position))


def main():
    atoms = read(SOURCE)
    if atoms.get_chemical_formula() != "O192Si96":
        raise RuntimeError(f"Unexpected parent CIF contents: {atoms.get_chemical_formula()}")

    al_indices = select_al_sites(atoms)
    for index in al_indices:
        atoms[index].symbol = "Al"
    acid_h = add_framework_protons(atoms, al_indices)
    add_trial_methanol(atoms, acid_h)
    write(OUTPUT, atoms, format="cif", wrap=True)

    print(f"output={OUTPUT}")
    print(f"formula={atoms.get_chemical_formula()}")
    print(f"atoms={len(atoms)} Al_sites={al_indices} acid_H={acid_h}")
    print(f"cell_A={atoms.cell.lengths().round(6).tolist()}")


if __name__ == "__main__":
    main()
