"""Substitute or remove atoms around the centre of a diamond supercell (C3v-type defects).

    python C3vDefects.py POSCAR --elements V N C C -o POSCAR_NV

--elements gives four symbols, 'V' meaning a vacancy:
  1. the atom closest to the cell centre;
  2. its first neighbour (in the order returned by ASE's NeighborList);
  3. its other neighbours;
  4. the carbon neighbours of that first neighbour (the central atom included, if it
     is still carbon at that point).
"""

import argparse
import sys
from pathlib import Path

from ase.io import read, write
from ase.neighborlist import NeighborList
import numpy as np

from ..provenance import write_provenance
from .. import structures as cst
TOOL_ID = "c3v_defects"


def substitute_and_write(diamond, sub_elements, filename, cutoff=1.6, out_code="vasp"):
    """
    Substitutes specified atoms in the diamond structure and writes to a POSCAR file in a C3v symmetry.

    Parameters:
    diamond (Atoms): ASE Atoms object representing the diamond structure.
    sub_elements (list): List of elements for substitution. 'V' denotes a vacancy.
    filename (str): Filename for the output POSCAR file.
    cutoff (float): C-C bond cutoff in Angstrom (default 1.6, as in the original script).
    """
    # Create a NeighborList
    neighbor_list = NeighborList([cutoff/2.0] * len(diamond), self_interaction=False, bothways=True)
    neighbor_list.update(diamond)

    # Find the central carbon atom
    central_atom_index = find_central_atom(diamond)

    # Function to mark for substitution or vacancy
    def mark_substitution_or_vacancy(atom_index, element):
        if element == 'V':
            return (atom_index, True)  # Mark for deletion
        else:
            diamond[atom_index].symbol = element  # Substitute atom
            return (atom_index, False)  # Not marked for deletion

    # List to store indices of atoms marked for vacancy
    vacancies = []

    # Mark the central carbon atom for substitution or vacancy
    central_marked = mark_substitution_or_vacancy(central_atom_index, sub_elements[0])
    if central_marked[1]:
        vacancies.append(central_marked[0])

    # Find the neighbors of the central atom
    neighbors = neighbor_list.get_neighbors(central_atom_index)[0]

    # Substitute or mark for vacancy the neighbors
    for i, neighbor_index in enumerate(neighbors):
        if i == 0:
            marked = mark_substitution_or_vacancy(neighbor_index, sub_elements[1])
        else:
            marked = mark_substitution_or_vacancy(neighbor_index, sub_elements[2])
        if marked[1]:
            vacancies.append(marked[0])

    # Handle the carbon neighbors of the first neighbor
    C2_index = neighbors[0] if len(neighbors) > 0 else None
    if C2_index is not None:
        C2_neighbors = neighbor_list.get_neighbors(C2_index)[0]
        for neighbor_index in C2_neighbors:
            if diamond[neighbor_index].symbol == 'C':
                marked = mark_substitution_or_vacancy(neighbor_index, sub_elements[3])
                if marked[1]:
                    vacancies.append(marked[0])

    if len(set(vacancies)) != len(vacancies):
        # Deleting the same index twice would silently remove an unrelated atom.
        raise ValueError(f"the same site was marked as a vacancy twice: {sorted(vacancies)}; "
                         "check the --elements combination")

    # Delete atoms marked for vacancies
    for index in sorted(vacancies, reverse=True):  # Reverse sort to maintain correct indices
        del diamond[index]

    # Write the modified structure to a new POSCAR file
    if out_code == "vasp":
        write(filename, diamond, format='vasp', vasp5=True, direct=True)
    else:
        cst.write_structure(diamond, filename, out_code)
    return {"central_index": int(central_atom_index), "first_neighbour_index": None if C2_index is None else int(C2_index),
            "neighbour_indices": [int(i) for i in neighbors], "vacancy_indices": sorted(int(i) for i in vacancies)}


def find_central_atom(atoms):
    center = np.array(atoms.get_cell().diagonal()) / 2
    distances = [np.linalg.norm(atom.position - center) for atom in atoms]
    return np.argmin(distances)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("poscar", nargs="?", default="POSCAR", help="pristine diamond supercell (default: POSCAR)")
    p.add_argument("--elements", nargs=4, required=True, metavar=("CENTRE", "FIRST", "OTHERS", "SECOND"),
                   help="symbols for the four groups of sites described above; 'V' = vacancy")
    p.add_argument("--cutoff", type=float, default=1.6, help="C-C bond cutoff in Angstrom (default 1.6)")
    p.add_argument("-o", "--output", default="POSCAR_C3v", help="output file (default POSCAR_C3v)")
    p.add_argument("--format", dest="in_format", help="input format (ASE name); default: guessed (POSCAR, QE, SIESTA, CIF, ...)")
    p.add_argument("--out-code", choices=cst.WRITE_CODES,
                   default=__import__("compmattools.io", fromlist=["x"]).default_code(
                       __import__("compmattools.io", fromlist=["x"]).PERIODIC_CODES) or "vasp",
                   help="write the defect cell for this code (default vasp)")
    a = p.parse_args(argv)

    diamond = cst.read_structure(a.poscar, a.in_format)
    if diamond.cell.rank != 3:
        p.error("needs a periodic supercell (a molecular geometry has no cell)")
    info = substitute_and_write(diamond, a.elements, a.output, cutoff=a.cutoff, out_code=a.out_code)
    write_provenance(a.output, TOOL_ID, __file__, argv, [a.poscar])
    print(f"centre atom {info['central_index']}, neighbours {info['neighbour_indices']}, "
          f"vacancies {info['vacancy_indices']} -> {a.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
