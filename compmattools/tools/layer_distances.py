"""Interatomic distances within each layer of a POSCAR, grouped into neighbour shells.

    python poscar-interlayer-distances.py [POSCAR] [--layer-tol 0.1] [--distance-tol 0.05]

A layer is the set of atoms whose z coordinate is within --layer-tol (Angstrom) of a
given atom's z. Distances use the minimum-image convention.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from ase.io import read

from .. import structures as cst
def read_poscar(filename, fmt=None):
    """Any structure file the library reads (POSCAR, QE, SIESTA, ORCA, Gaussian, CIF, xyz)."""
    return cst.read_structure(filename, fmt)


def classify_distances(atoms, layer_tolerance=0.1, distance_tolerance=0.05):
    # Determine unique z-coordinates to identify layers
    z_coords = np.unique(atoms.positions[:, 2].round(decimals=10))
    layers = {}
    for z in z_coords:
        layer_indices = [i for i, atom in enumerate(atoms) if np.isclose(atom.position[2], z, atol=layer_tolerance)]
        layers[z] = layer_indices

    # Calculate and classify distances within each layer
    for z, indices in layers.items():
        print(f"\nDistances within the layer at z = {z:.3f}:")
        distances = []
        for i in range(len(indices)):
            for j in range(i + 1, len(indices)):
                idx_i, idx_j = indices[i], indices[j]
                element_i = atoms[idx_i].symbol
                element_j = atoms[idx_j].symbol
                distance = atoms.get_distance(idx_i, idx_j, mic=True)
                distances.append((f"{element_i} (atom {idx_i})", f"{element_j} (atom {idx_j})", distance))

        # Sort distances and classify them with tolerance
        distances_sorted = sorted(distances, key=lambda x: x[2])
        classified_distances = []
        rank = 1

        if distances_sorted:
            current_distance_group = [distances_sorted[0]]
            for current in distances_sorted[1:]:
                if np.isclose(current[2], current_distance_group[-1][2], atol=distance_tolerance):
                    current_distance_group.append(current)
                else:
                    classified_distances.append((rank, current_distance_group))
                    rank += 1
                    current_distance_group = [current]

            # Append the last group
            classified_distances.append((rank, current_distance_group))

        # Print results
        for rank, group in classified_distances:
            for item in group:
                print(f"{rank}th shortest: Distance between {item[0]} and {item[1]}: {item[2]:.3f} Å")
    return layers


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("poscar", nargs="?", default="POSCAR", help="structure file, any supported code (default POSCAR)")
    p.add_argument("--format", dest="in_format", help="input format (ASE name or 'orca'); default: guessed")
    p.add_argument("--layer-tol", type=float, default=0.1, help="Angstrom (default 0.1)")
    p.add_argument("--distance-tol", type=float, default=0.05, help="Angstrom (default 0.05)")
    a = p.parse_args(argv)
    classify_distances(read_poscar(a.poscar, a.in_format), a.layer_tol, a.distance_tol)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
