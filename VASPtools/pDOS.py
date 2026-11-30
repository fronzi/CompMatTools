"""Total and element-projected DOS from a vasprun.xml, energies relative to E_F.

    python pDOS.py [vasprun.xml] [--emin -10 --emax 10] [--sigma 0.05] [--stack] [--out NAME_pdos]
"""
import argparse
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from pymatgen.io.vasp import Vasprun
from pymatgen.electronic_structure.plotter import DosPlotter

try:
    from compmattools.compat import plot_axes
    from compmattools.provenance import add_plot_arguments, save_figure
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.compat import plot_axes
    from compmattools.provenance import add_plot_arguments, save_figure

TOOL_ID = "pdos_element"


def element_dos_plot(vasprun_path, energy_range=(-10, 10), dos_sigma=0.05, stack_dos=False,
                     plot_title="Element-Resolved Density of States"):
    # === Load VASP data ===
    vasprun = Vasprun(vasprun_path)
    complete_dos = vasprun.complete_dos

    # === Initialize plotter ===
    dos_plotter = DosPlotter(sigma=dos_sigma, stack=stack_dos)

    # Add total DOS
    dos_plotter.add_dos("Total DOS", complete_dos)

    # Add element-projected DOS
    element_dos_dict = complete_dos.get_element_dos()
    for el in element_dos_dict:
        dos_plotter.add_dos(el, element_dos_dict[el])

    # === Generate and style the plot ===
    ax = plot_axes(dos_plotter.get_plot(xlim=energy_range, ylim=(0, None)))

    # Plot styling
    ax.set_title(plot_title, fontsize=16, fontweight='bold')
    ax.set_xlabel("Energy (eV)", fontsize=14)
    ax.set_ylabel("DOS (states/eV)", fontsize=14)
    ax.axvline(x=0, color='k', linestyle='--', linewidth=1)  # Fermi level
    ax.grid(True, linestyle=':', alpha=0.6)

    # === Remove duplicate legend entries ===
    handles, labels = ax.get_legend_handles_labels()
    unique = dict(zip(labels, handles))
    ax.legend(unique.values(), unique.keys(), fontsize=10)

    ax.figure.tight_layout()
    return ax.figure


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("vasprun", nargs="?", default="vasprun.xml")
    p.add_argument("--emin", type=float, default=-10, help="eV relative to E_F (default -10)")
    p.add_argument("--emax", type=float, default=10, help="eV relative to E_F (default 10)")
    p.add_argument("--sigma", type=float, default=0.05, help="Gaussian smearing in eV (default 0.05)")
    p.add_argument("--stack", action="store_true", help="stacked areas instead of lines")
    p.add_argument("--title", default="Element-Resolved Density of States")
    p.add_argument("--out", help="figure stem (default: <current directory name>_pdos)")
    add_plot_arguments(p)
    a = p.parse_args(argv)
    if a.no_plot:
        return 0
    fig = element_dos_plot(a.vasprun, (a.emin, a.emax), a.sigma, a.stack, a.title)

    # === Save figure with current directory name ===
    stem = a.out or f"{os.path.basename(os.getcwd())}_pdos"
    for f in save_figure(fig, stem, TOOL_ID, __file__, argv, [a.vasprun], dpi=300):
        print(f"Saved {f}")
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
