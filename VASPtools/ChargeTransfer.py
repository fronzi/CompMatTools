"""Charge transfer across a metal/MoS2-type interface from CHGCARs of the combined
system and of the two isolated fragments in the same cell.

    python ChargeTransfer.py --metals Au Ni Cu Ag Pd Al [--json out.json]

For each metal m the defaults expect (as the original script did):
    {m}-MoS2/CHGCAR        combined system      {m}-MoS2/CONTCAR   structure
    {m}-MoS2/CHGCAR.{m}    lower fragment       {m}-MoS2/OUTCAR    NELECT
    {m}-MoS2/CHGCAR.MoS2   upper fragment
All CHGCARs of one system must share the grid. Patterns are configurable.

Rewritten in stage 2A from the documented purpose: the original stopped at an
incomplete line (`tran1=`, line 85) and divided grid sums by the cell volume. Here
electrons = grid sum / N_grid (VASP stores rho * V_cell). Two definitions are reported:

* plane partition of the density difference (recommended, reported first):
      dN_lower = N_below(AB) - N_below(A) - N_below(B),   dN_upper likewise above;
  it is the integral of delta_rho = rho_AB - rho_A - rho_B on each side of the plane,
  so the fragments' own density tails across the plane cancel;
* the original script's definition, kept for comparison with earlier results:
      to_lower = N_below(AB) - N_total(A),   to_upper = N_above(AB) - N_total(B).
  It counts any tail of A above the plane (and of B below it) as transferred charge.
"""

import argparse
import sys
from pathlib import Path

import re

from pymatgen.io.vasp import Chgcar, Poscar
import numpy as np

try:
    from compmattools.provenance import add_json_argument, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import add_json_argument, write_summary

TOOL_ID = "charge_transfer"

ASSUMPTIONS = [
    "CHGCAR grid values are rho(r) * V_cell (VASP convention); electrons = grid sum / N_grid.",
    "The combined system and both fragments use the same cell and FFT grid.",
    "The c axis is along z and a, b lie in the xy plane.",
    "The interface is halfway in fractional z between the highest lower-species atom and the lowest upper-species atom of the combined structure; no unwrapping across the cell boundary.",
    "A plane partition assigns all density below the plane to the lower fragment; it is not a Bader or Hirshfeld partition.",
    "Rewritten from the documented purpose in stage 2A; the original right-hand side of line 85 was not recoverable.",
]


def interface_fraction(structure, lower, upper):
    lower_z = [site.frac_coords[2] for site in structure if site.species_string == lower]
    upper_z = [site.frac_coords[2] for site in structure if site.species_string == upper]
    if not lower_z or not upper_z:
        raise ValueError(f"no {lower if not lower_z else upper} atoms in the structure")
    return (max(lower_z) + min(upper_z)) / 2


def read_nelect(outcar):
    """NELECT from the 'NELECT =' line of an OUTCAR (last occurrence); None if absent."""
    value = None
    with open(outcar, errors="ignore") as f:
        for line in f:
            m = re.search(r"NELECT\s*=\s*([-+0-9.Ee]+)", line)
            if m:
                value = float(m.group(1))
    return value


def electrons_below_above(density, index):
    n = density.size
    return {"total": float(np.sum(density)) / n,
            "below": float(np.sum(density[:, :, :index])) / n,
            "above": float(np.sum(density[:, :, index:])) / n}


def charge_transfer(ab, lower, upper, structure, lower_species, upper_species):
    """ab, lower, upper: 3D density arrays (CHGCAR 'total'); returns a dict of electron counts."""
    if not (ab.shape == lower.shape == upper.shape):
        raise ValueError(f"grids differ: {ab.shape}, {lower.shape}, {upper.shape}")
    frac = interface_fraction(structure, lower_species, upper_species)
    index = int(frac * ab.shape[-1])
    n_ab, n_a, n_b = (electrons_below_above(d, index) for d in (ab, lower, upper))
    return {
        "interface_frac_z": frac, "interface_grid_index": index,
        "N_AB": n_ab, "N_lower_fragment": n_a, "N_upper_fragment": n_b,
        "dN_lower_e": n_ab["below"] - n_a["below"] - n_b["below"],
        "dN_upper_e": n_ab["above"] - n_a["above"] - n_b["above"],
        "original_definition_to_lower_e": n_ab["below"] - n_a["total"],
        "original_definition_to_upper_e": n_ab["above"] - n_b["total"],
        "N_total_change_e": n_ab["total"] - (n_a["total"] + n_b["total"]),
        "recommended_definition": "dN_lower_e / dN_upper_e (plane partition of rho_AB - rho_A - rho_B)",
    }


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--metals", nargs="+", required=True, help="values substituted for {m} in the patterns below")
    p.add_argument("--dir-pattern", default="{m}-MoS2", help="system directory (default '{m}-MoS2')")
    p.add_argument("--lower-chgcar", default="CHGCAR.{m}", help="lower fragment CHGCAR in the system dir")
    p.add_argument("--upper-chgcar", default="CHGCAR.MoS2", help="upper fragment CHGCAR in the system dir")
    p.add_argument("--lower-species", default="{m}", help="species marking the top of the lower slab (default '{m}')")
    p.add_argument("--upper-species", default="S", help="species marking the bottom of the upper slab (default S)")
    add_json_argument(p)
    a = p.parse_args(argv)

    results, inputs = {}, []
    for m in a.metals:
        d = Path(a.dir_pattern.format(m=m))
        files = {"ab": d / "CHGCAR", "lower": d / a.lower_chgcar.format(m=m), "upper": d / a.upper_chgcar.format(m=m),
                 "structure": d / "CONTCAR", "outcar": d / "OUTCAR"}
        inputs += [str(f) for f in files.values()]
        dens = {k: Chgcar.from_file(str(files[k])).data["total"] for k in ("ab", "lower", "upper")}
        structure = Poscar.from_file(str(files["structure"])).structure
        nelect = read_nelect(files["outcar"])
        r = charge_transfer(dens["ab"], dens["lower"], dens["upper"], structure,
                            a.lower_species.format(m=m), a.upper_species)
        r["NELECT_outcar"] = nelect
        r["N_AB_minus_NELECT_e"] = None if nelect is None else r["N_AB"]["total"] - nelect
        results[d.name] = r

        print(f"Crystal: {d.name}")
        print(f"NELECT (OUTCAR): {nelect}    electrons in CHGCAR: {r['N_AB']['total']:.4f}")
        print(f"Interface at fractional z = {r['interface_frac_z']:.4f}")
        print(f"Electrons below / above (combined): {r['N_AB']['below']:.4f} / {r['N_AB']['above']:.4f}")
        print(f"Transfer (recommended, plane partition of delta-rho): lower {r['dN_lower_e']:+.4f} e, upper {r['dN_upper_e']:+.4f} e")
        print(f"Original definition (for comparison):              to {a.lower_species.format(m=m)} {r['original_definition_to_lower_e']:+.4f} e, "
              f"to upper {r['original_definition_to_upper_e']:+.4f} e")
        print(f"Change of total electron count on forming the interface: {r['N_total_change_e']:+.4f} e")
        print("---------------------------------")

    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=results, inputs=inputs,
                      assumptions=ASSUMPTIONS, argv=argv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
