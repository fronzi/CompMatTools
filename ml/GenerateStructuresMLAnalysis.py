#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Apr 28 07:32:07 2023

@author: marco

Fetch every Materials Project entry in a chemical system and write each structure as
poscar_<i>.vasp, with a table of formula, space group, lattice constants and crystal system.

    export MP_API_KEY=...        # your own key; never put it in a file or on the command line
    python GenerateStructuresMLAnalysis.py --elements Si Li C O --outdir structures [--table structures.csv]

The original file continued after an early sys.exit with draft phase-diagram and
descriptor code that never ran and referred to undefined names. It was removed in stage 2A;
it is in the git history (commit d4eda9d and earlier).
"""
import argparse
import os
import sys
from pathlib import Path

import pandas as pd
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

try:
    from compmattools.provenance import write_provenance
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import write_provenance

TOOL_ID = "mp_structures_ml"


def entry_material_id(entry):
    """Materials Project id of an entry, whichever attribute this client version uses."""
    return (getattr(entry, "material_id", None) or (getattr(entry, "data", None) or {}).get("material_id")
            or getattr(entry, "entry_id", None))


def fetch_entries(elements, api_key):
    from mp_api.client import MPRester

    with MPRester(api_key) as mpr:
        return mpr.get_entries_in_chemsys(elements)


def structure_table(entries):
    formulas = []
    space_groups = []
    lattice_constants_a = []
    lattice_constants_b = []
    lattice_constants_c = []
    crystal_systems = []
    mp_ids = []

    for entry in entries:
        # Get structure and symmetry data
        mp_ids.append(entry_material_id(entry))
        structure = entry.structure
        analyzer = SpacegroupAnalyzer(structure)
        space_groups.append(analyzer.get_space_group_symbol())
        crystal_systems.append(analyzer.get_crystal_system())
        formulas.append(entry.composition.reduced_formula)
        lattice_constants_a.append(structure.lattice.a)
        lattice_constants_b.append(structure.lattice.b)
        lattice_constants_c.append(structure.lattice.c)

    # Create dataframe with data
    return pd.DataFrame({'Material ID': mp_ids,
                         'Formula': formulas,
                         'Space Group': space_groups,
                         'Lattice Constant a': lattice_constants_a,
                         'Lattice Constant b': lattice_constants_b,
                         'Lattice Constant c': lattice_constants_c,
                         'Crystal System': crystal_systems})


def write_poscars(entries, outdir):
    paths = []
    for i, entry in enumerate(entries):
        structure = entry.structure
        poscar = structure.to(fmt="poscar")
        file_path = os.path.join(outdir, f"poscar_{i}.vasp")
        with open(file_path, "w") as f:
            f.write(poscar)
        paths.append(file_path)
    return paths


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--elements", nargs="+", default=["Si", "Li", "C", "O"],
                   help="chemical system (default Si Li C O, as in the original)")
    p.add_argument("--outdir", default=".", help="where to write poscar_<i>.vasp (default: current directory)")
    p.add_argument("--table", help="also write the structure table (CSV, lattice constants in Angstrom)")
    a = p.parse_args(argv)

    api_key = os.environ.get("MP_API_KEY")
    if not api_key:
        p.error("set the environment variable MP_API_KEY to your Materials Project API key")
    Path(a.outdir).mkdir(parents=True, exist_ok=True)

    entries = fetch_entries(a.elements, api_key)
    paths = write_poscars(entries, a.outdir)
    print(f"{len(paths)} structures written to {a.outdir}")
    if a.table:
        structure_table(entries).to_csv(a.table, index=False)
        write_provenance(a.table, TOOL_ID, __file__, argv, [])
        print(f"Table written to {a.table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
