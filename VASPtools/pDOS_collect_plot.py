"""Normalised element-projected DOS for every sub-directory that holds a vasprun.xml.

    python pDOS_collect_plot.py [ROOT] [--emin -5 --emax 5]

Writes normalized_pdos_<subdir>.png in ROOT. Densities are divided by the largest
element-projected density inside the energy window, over all elements, so the tallest
curve reaches 1.
"""
import argparse
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from pymatgen.io.vasp.outputs import Vasprun
from cycler import cycler

try:
    from compmattools.provenance import write_provenance
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import write_provenance

TOOL_ID = "pdos_collect_plot"


def plot_pdos(vasprun_path, plot_path, subdir_name="", x_min=-5, x_max=5):
    vasprun = Vasprun(vasprun_path)
    pdos = vasprun.complete_dos.get_element_dos()

    # Setting plot parameters for aesthetics
    fig = plt.figure(figsize=(12, 8))
    plt.rc('font', size=20)  # controls default text size
    plt.rc('axes', titlesize=20)  # fontsize of the title
    plt.rc('axes', labelsize=20)  # fontsize of the x and y labels
    plt.rc('xtick', labelsize=18)  # fontsize of the x tick labels
    plt.rc('ytick', labelsize=18)  # fontsize of the y tick labels
    plt.rc('legend', fontsize=18)  # fontsize of the legend

    # Setting a color cycle for multiple lines
    plt.gca().set_prop_cycle(cycler('color', ['b', 'g', 'r', 'c', 'm', 'y', 'k']))

    # First, find the maximum density within the specified range (over all elements)
    max_density = 0
    for element, dos in pdos.items():
        energies = dos.energies - vasprun.efermi
        densities = dos.get_densities()
        within_range = (energies >= x_min) & (energies <= x_max)
        if within_range.any():  # Check if there are points within the range
            max_density = max(max_density, max(densities[within_range]))

    print(f"{subdir_name}: max element pDOS in window = {max_density}")

    # Plot normalized densities after finding max density
    for element, dos in pdos.items():
        energies = dos.energies - vasprun.efermi
        densities = dos.get_densities() / max_density  # Normalize
        within_range = (energies >= x_min) & (energies <= x_max)
        plt.plot(energies[within_range], densities[within_range], label=str(element), linewidth=2)
    plt.xlim(x_min, x_max)
    plt.ylim(0, 1.05)
    plt.xlabel("E - E$_F$ (eV)")
    plt.ylabel("Normalized Density of States")
    plt.title(f"Normalized Projected Density of States {subdir_name}")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()

    plt.savefig(plot_path, dpi=300)
    write_provenance(plot_path, TOOL_ID, __file__, None, [vasprun_path])
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("root", nargs="?", default=".", help="directory whose sub-directories are searched (default .)")
    p.add_argument("--emin", type=float, default=-5, help="eV relative to E_F (default -5)")
    p.add_argument("--emax", type=float, default=5, help="eV relative to E_F (default 5)")
    a = p.parse_args(argv)

    # Iterate over subdirectories and plot normalized pDOS
    for subdir in sorted(next(os.walk(a.root))[1]):
        vasprun_path = os.path.join(a.root, subdir, 'vasprun.xml')
        subdir_name = os.path.basename(subdir)
        plot_path = os.path.join(a.root, f'normalized_pdos_{subdir_name}.png')

        if os.path.exists(vasprun_path):
            plot_pdos(vasprun_path, plot_path, subdir_name, a.emin, a.emax)
        else:
            print(f"vasprun.xml not found in {subdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
