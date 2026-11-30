#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Sep 27 11:55:44 2023

@author: marco

For every directory below ROOT that contains a 'dos' sub-folder with vasprun.xml: plot
per-atom element-resolved and element/orbital-resolved pDOS, and compute the overlap
integral of every pair of element-orbital pDOS between EMIN and EMAX (eV from E_F).

    python pDOS-StatesOverlap.py [ROOT] [--dos-subdir dos] [--emin -6 --emax 6]
"""

import argparse
import os
import sys
from pathlib import Path
from pymatgen.io.vasp import Vasprun
from pymatgen.electronic_structure.core import OrbitalType
import matplotlib.pyplot as plt
import itertools
import csv
import traceback

import numpy as np

try:
    from compmattools import plotting, style
    from compmattools.compat import simpson
    from compmattools.provenance import write_provenance
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import plotting, style
    from compmattools.compat import simpson
    from compmattools.provenance import write_provenance

TOOL_ID = "pdos_states_overlap"


def overlap_integral(x, f, g):
    """
    Compute the overlap integral of two functions, f(x) and g(x),
    over the domain specified by x.
    """
    return simpson(f * g, x)

def calculate_overlap(dos1, dos2, e_min=-6, e_max=6):
    """
    Calculate the overlap of two DOS curves.
    
    Args:
        dos1, dos2: DOS objects for the elements/orbitals of interest.
        e_min, e_max: Energy range of interest.
    
    Returns:
        Overlap value.
    """
    energies = dos1.energies - dos1.efermi  # Shift by Fermi energy
    
    # Filter based on the energy range
    indices = (energies >= e_min) & (energies <= e_max)
    
    key1 = list(dos1.densities.keys())[0]
    key2 = list(dos2.densities.keys())[0]

    # Get the densities for each DOS and filter them based on the energy range
    densities1 = dos1.densities[key1][indices]
    densities2 = dos2.densities[key2][indices]
    
    # Return the overlap integral for the filtered densities and energies
    return overlap_integral(energies[indices], densities1, densities2)

# Example of usage:
# Assume we have dos_object_element1 and dos_object_element2 as DOS objects corresponding to two different elements.
# overlap = calculate_overlap(dos_object_element1, dos_object_element2)
# print(f"Overlap: {overlap:.4f}")

def calculate_all_overlaps(cdos, e_min=-6, e_max=6):
    """
    Calculate overlaps for all possible element-orbital pairs.
    
    Args:
        cdos: CompleteDOS object.
        e_min, e_max: Energy range of interest.
    
    Returns:
        Dictionary with overlaps.
    """
    overlaps = {}
    elements = cdos.structure.composition.elements
    orbitals = [OrbitalType.s, OrbitalType.p, OrbitalType.d]  # you can add more if needed
    
    # Generate all possible element-orbital pairs
    pairs = list(itertools.product(elements, orbitals))
    
    for i, pair1 in enumerate(pairs):
        for j, pair2 in enumerate(pairs):
            if j > i:  # To avoid calculating overlap for the same pair twice
                key = f"{pair1[0]}-{pair1[1]} vs {pair2[0]}-{pair2[1]}"
                dos1 = cdos.get_element_spd_dos(str(pair1[0]))[pair1[1]]
                dos2 = cdos.get_element_spd_dos(str(pair2[0]))[pair2[1]]
                overlap = calculate_overlap(dos1, dos2, e_min, e_max)
                overlaps[key] = overlap
                print(f"{key}: Overlap = {overlap:.4f}")
                
    return overlaps




def _per_atom_curves(cdos, resolved):
    """{label: [nspin, ne] per-atom densities} for elements ('element') or element-orbital ('spd')."""
    composition = cdos.structure.composition
    curves = {}
    for element in composition.elements:
        el = str(element)
        n = composition[el]
        if resolved == "spd":
            for orbital_type, d in cdos.get_element_spd_dos(el).items():
                if orbital_type in (OrbitalType.s, OrbitalType.p, OrbitalType.d):
                    curves[f"{el} {orbital_type.name}"] = np.array([d.densities[s] for s in d.densities]) / n
        else:
            d = cdos.get_element_dos()[element]
            curves[el] = np.array([d.densities[s] for s in d.densities]) / n
    return curves


def _plot_per_atom(cdos, resolved, save_path, vasprun_path, e_min=-6, e_max=6, style_name="editorial"):
    """Per-atom pDOS between e_min and e_max (eV from E_F), y-limit = largest value in the window."""
    curves = _per_atom_curves(cdos, resolved)
    if not curves:
        raise ValueError(f"no projected DOS in {vasprun_path} (needs LORBIT >= 10)")
    energies = np.asarray(cdos.energies)
    win = (energies - cdos.efermi >= e_min) & (energies - cdos.efermi <= e_max)
    max_pDOS = max(float(np.abs(c[:, win]).max()) for c in curves.values()) if curves else 1.0
    with style.use(style_name):
        fig, ax = style.figure("single", aspect=0.78)
        plotting.dos(ax, energies, None, curves, reference=cdos.efermi, window=(e_min, e_max), max_lines=12)
        if len(next(iter(curves.values()))) == 1:
            ax.set_ylim(0, 1.05 * max_pDOS)
        ax.set_ylabel("pDOS per atom (states/eV/atom)")
        ax.legend(loc="upper right", ncol=2 if len(curves) > 4 else 1, fontsize="x-small")
        stem = os.path.splitext(save_path)[0]
        caveats = ["Element (or element and l) projected DOS divided by the number of atoms of that element.",
                   "Energies relative to E_F from vasprun.xml; projections inside the PAW spheres.",
                   "Spin down (if any) drawn with negative sign."]
        style.save(fig, stem, TOOL_ID, __file__, None, [vasprun_path], caveats, dpi=600)
        plt.close(fig)


def plot_version1(v, path, e_min=-6, e_max=6, style_name="editorial"):
    """Element- and orbital-resolved pDOS per atom -> Element_spd_dos_normalized.pdf/.png"""
    try:
        v = Vasprun(path + '/vasprun.xml')
        _plot_per_atom(v.complete_dos, "spd", os.path.join(path, 'Element_spd_dos_normalized.png'),
                       os.path.join(path, 'vasprun.xml'), e_min, e_max, style_name)
    except Exception as e:
        print(f"An error occurred in directory {path}: {e}")


def plot_version2(vasprun_path, e_min=-6, e_max=6, style_name="editorial"):
    """Element-resolved pDOS per atom -> Element_dos_normalized.pdf/.png"""
    v = Vasprun(vasprun_path)
    _plot_per_atom(v.complete_dos, "element", os.path.join(os.path.dirname(vasprun_path), 'Element_dos_normalized.png'),
                   vasprun_path, e_min, e_max, style_name)


def generate_plot(path, e_min=-6, e_max=6, style_name="editorial"):
    try:
        # Print the exact path we are trying to read
        vasprun_path = os.path.join(path, 'vasprun.xml')
        print(f"Trying to read {vasprun_path}")
        
        # Read the VASP output
        v = Vasprun(vasprun_path)

        # Extract the complete density of states
        cdos = v.complete_dos

        # Generate different versions of the plot
        plot_version1(v, path, e_min, e_max, style_name)
        plot_version2(vasprun_path, e_min, e_max, style_name)
        overlaps = calculate_all_overlaps(cdos, e_min, e_max)

        if overlaps:  # Check if there's any overlap data
            # Saving overlaps to a CSV file
            with open(os.path.join(path, "overlaps.csv"), "w", newline='') as csvfile:
                writer = csv.writer(csvfile)
                writer.writerow(["Pair", "Overlap"])  # header row
                for key, value in overlaps.items():
                    writer.writerow([key, value])
            write_provenance(os.path.join(path, "overlaps.csv"), TOOL_ID, __file__, None, [vasprun_path])

            print(f"Overlaps saved to {os.path.join(path, 'overlaps.csv')}")

        else:
            print(f"No overlaps data for directory {path}")

    except Exception as e:
        print(f"An error occurred in directory {path}: {e}")
        traceback.print_exc()  # This will print the full traceback

        
        
        
def crawl_directory(root_path, dos_subdir='dos', e_min=-6, e_max=6, style_name='editorial'):
    found = 0
    for root, dirs, files in os.walk(root_path):
        if dos_subdir in dirs:
            dos_path = os.path.join(root, dos_subdir)
            print(f"Generating plot for {dos_path}")
            generate_plot(dos_path, e_min, e_max, style_name)
            found += 1
    return found


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("root", nargs="?", default=".", help="directory to search (default: current directory)")
    p.add_argument("--dos-subdir", default="dos", help="name of the sub-folder holding vasprun.xml (default dos)")
    p.add_argument("--emin", type=float, default=-6, help="eV relative to E_F (default -6)")
    p.add_argument("--emax", type=float, default=6, help="eV relative to E_F (default 6)")
    p.add_argument("--style", choices=list(style.STYLES), default="editorial", help="figure style (default editorial)")
    a = p.parse_args(argv)
    import matplotlib
    matplotlib.use("Agg")
    found = crawl_directory(a.root, a.dos_subdir, a.emin, a.emax, a.style)
    if not found:
        print(f"No '{a.dos_subdir}' sub-folder found below {a.root}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
