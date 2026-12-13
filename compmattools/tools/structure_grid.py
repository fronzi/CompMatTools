#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Apr 23 19:28:17 2023

@author: marco

Two-atom orthorhombic cells (sites at (0,0,0) and (1/2,1/2,1/2)) for every pair of the
given elements and every combination of lattice constants; prints the space group of each
group of equivalent structures and writes each structure as a POSCAR.

    python GenerateStructure.py --elements Si Si Li --a 3 4 --b 3 4 --c 3 4 [--outdir .] [--unique]

Lattice constants in Angstrom. The cell is always orthogonal.
"""

import argparse
import os

from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.analysis.structure_matcher import StructureMatcher


def generate(elements, a_range, b_range, c_range):
    # Generate all possible structures
    structures = []
    for a in a_range:
        for b in b_range:
            for c in c_range:
                lattice = [[a, 0, 0], [0, b, 0], [0, 0, c]]
                for i in range(len(elements)):
                    for j in range(len(elements)):
                        if j >= i:
                            structure = Structure(lattice, [elements[i], elements[j]], [[0, 0, 0], [0.5, 0.5, 0.5]])
                            structures.append(structure)
    return structures


def _write_for_code(structure, filename, code):
    import sys
    from pathlib import Path
    from ..structures import write_structure
    from pymatgen.io.ase import AseAtomsAdaptor

    write_structure(AseAtomsAdaptor.get_atoms(structure), filename, code)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--elements", nargs="+", default=["Si", "Si", "Li"], help="default Si Si Li, as in the original")
    p.add_argument("--a", nargs="+", type=float, default=[3, 4], help="values of a, Angstrom (default 3 4)")
    p.add_argument("--b", nargs="+", type=float, default=[3, 4], help="values of b, Angstrom (default 3 4)")
    p.add_argument("--c", nargs="+", type=float, default=[3, 4], help="values of c, Angstrom (default 3 4)")
    p.add_argument("--outdir", default=".", help="where to write the POSCAR files (default: current directory)")
    p.add_argument("--out-code", choices=__import__("compmattools.structures", fromlist=["x"]).PERIODIC_WRITE_CODES,
                   default=__import__("compmattools.io", fromlist=["x"]).default_code(
                       __import__("compmattools.io", fromlist=["x"]).PERIODIC_CODES) or "vasp",
                   help="file format of the structures (default vasp POSCAR)")
    p.add_argument("--unique", action="store_true",
                   help="write one structure per group of equivalent structures (default: all, as in the original)")
    a = p.parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)

    structures = generate(a.elements, a.a, a.b, a.c)

    # Remove duplicate structures
    matcher = StructureMatcher()
    unique_structures = matcher.group_structures(structures)
    # Analyze the symmetry of each group and print the space group symbol
    for i, group in enumerate(unique_structures):
        analyzer = SpacegroupAnalyzer(group[0])
        print(i, analyzer.get_space_group_symbol(), f"({len(group)} equivalent)")

    to_write = [g[0] for g in unique_structures] if a.unique else structures
    # Analyze the symmetry of each structure and print the space group symbol
    for i, structure in enumerate(to_write):
        analyzer = SpacegroupAnalyzer(structure)
        space_group = analyzer.get_space_group_symbol()
        formula = structure.formula.replace(" ", "")
        # "/" in symbols such as I4/mmm would be read as a directory separator
        from ..structures import FILE_EXT

        ext = FILE_EXT[a.out_code]
        poscar_filename = os.path.join(a.outdir, f"{formula}_{space_group.replace('/', '_')}_cell{i+1}.{ext}")
        if a.out_code == "vasp":
            structure.to(filename=poscar_filename, fmt="poscar")
        else:
            _write_for_code(structure, poscar_filename, a.out_code)
        print(f"POSCAR file for {formula} with {space_group} symmetry saved as {poscar_filename}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
