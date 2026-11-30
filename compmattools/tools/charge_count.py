"""Electrons below and above an interface plane in a CHGCAR (e.g. a metal/MoS2 slab).

    python ChargeCount.py [CHGCAR] [--poscar POSCAR] [--lower Au] [--upper S] [--json out.json]

The interface is the plane halfway (in fractional z) between the highest atom of the
lower species and the lowest atom of the upper species. VASP stores rho(r) * V_cell on
the grid, so the electron count in a region is (sum of grid values) / N_grid.
"""

import argparse
import sys
from pathlib import Path

from pymatgen.io.vasp import Chgcar, Poscar
import numpy as np

from ..provenance import add_json_argument, write_summary
TOOL_ID = "charge_count"

ASSUMPTIONS = [
    "CHGCAR grid values are rho(r) * V_cell (VASP convention); electrons = grid sum / N_grid.",
    "The c axis is along z and a, b lie in the xy plane, so a plane of constant fractional z is a plane of constant z.",
    "The interface is halfway in fractional z between the highest lower-species atom and the lowest upper-species atom; atoms wrapped across the cell boundary are not unwrapped.",
    "The 'total' density is used (for spin-polarised runs, up + down).",
]


def interface_fraction(structure, lower, upper):
    """Fractional z of the plane between the top `lower` atom and the bottom `upper` atom."""
    lower_z = [site.frac_coords[2] for site in structure if site.species_string == lower]
    upper_z = [site.frac_coords[2] for site in structure if site.species_string == upper]
    if not lower_z or not upper_z:
        raise ValueError(f"no {lower if not lower_z else upper} atoms in the structure")
    return (max(lower_z) + min(upper_z)) / 2


def load_density(path, structure_path=None):
    """Density in the CHGCAR convention (grid values sum to electrons x N_grid) and a pymatgen
    structure, from a VASP CHGCAR or a Gaussian-cube file (QE pp.x, SIESTA, ORCA orca_plot,
    Gaussian cubegen; cube density in e/Bohr^3). The structure comes from structure_path if it
    exists (any format the library reads), otherwise from the density file."""
    from .. import io as cio
    from ..structures import read_structure, to_pymatgen

    per_voxel, atoms, kind = cio.read_density(path)
    if structure_path and Path(structure_path).exists():
        atoms = read_structure(structure_path)
    return per_voxel * per_voxel.size, to_pymatgen(atoms), kind


def partition(density, interface_frac):
    """Grid sums and electron counts below and above a plane of constant fractional z."""
    n_grid = density.size
    index = int(interface_frac * density.shape[-1])
    raw = {"total": float(np.sum(density)),
           "below": float(np.sum(density[:, :, :index])),
           "above": float(np.sum(density[:, :, index:]))}
    return index, raw, {k: v / n_grid for k, v in raw.items()}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("chgcar", nargs="?", default="CHGCAR",
                   help="VASP CHGCAR or a density cube (QE pp.x, SIESTA, ORCA, Gaussian); default CHGCAR")
    p.add_argument("--poscar", default="POSCAR",
                   help="structure used to place the interface, any format (default POSCAR; if absent, the density file's)")
    p.add_argument("--lower", default="Au", help="species below the interface (default Au)")
    p.add_argument("--upper", default="S", help="species above the interface (default S)")
    add_json_argument(p)
    a = p.parse_args(argv)

    density, structure, kind = load_density(a.chgcar, a.poscar)
    frac = interface_fraction(structure, a.lower, a.upper)
    index, raw, electrons = partition(density, frac)

    print(f"Grid: {density.shape}, N_grid = {density.size}")
    print(f"Interface at fractional z = {frac:.6f} (grid index {index} of {density.shape[-1]})")
    print(f"Electrons, total:            {electrons['total']:.6f}")
    print(f"Electrons below interface:   {electrons['below']:.6f}")
    print(f"Electrons above interface:   {electrons['above']:.6f}")
    print(f"(raw grid sums, as printed by the original script: total {raw['total']:.6g}, "
          f"below {raw['below']:.6g}, above {raw['above']:.6g})")

    if a.json_out:
        write_summary(
            a.json_out, TOOL_ID, __file__,
            results={
                "N_electrons_total": electrons["total"],
                "N_electrons_below": electrons["below"],
                "N_electrons_above": electrons["above"],
                "grid_sum_total": raw["total"], "grid_sum_below": raw["below"], "grid_sum_above": raw["above"],
                "n_grid": int(density.size), "grid_shape": list(density.shape),
                "interface_frac_z": frac, "interface_grid_index": index,
                "lower_species": a.lower, "upper_species": a.upper,
            },
            inputs=[a.chgcar, a.poscar], assumptions=ASSUMPTIONS, argv=argv,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
