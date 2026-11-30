"""Normalised element-projected DOS for every sub-directory that holds a vasprun.xml.

    python pDOS_collect_plot.py [ROOT] [--emin -5 --emax 5] [--style editorial|modern|both]

Writes normalized_pdos_<subdir>.pdf/.png in ROOT. Densities are divided by the largest
element-projected density inside the energy window, over all elements, so the tallest
curve reaches 1.
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
from pymatgen.io.vasp.outputs import Vasprun

try:
    from compmattools import plotting, style
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import plotting, style

TOOL_ID = "pdos_collect_plot"


def normalised_element_dos(vasprun_path, x_min=-5, x_max=5):
    """({element: densities / max over elements in the window}, energies - E_F, max_density)."""
    vasprun = Vasprun(vasprun_path)
    pdos = vasprun.complete_dos.get_element_dos()
    if not pdos:
        raise ValueError(f"no projected DOS in {vasprun_path} (needs LORBIT >= 10)")
    # First, find the maximum density within the specified range (over all elements)
    max_density = 0
    for element, dos in pdos.items():
        energies = dos.energies - vasprun.efermi
        densities = dos.get_densities()
        within_range = (energies >= x_min) & (energies <= x_max)
        if within_range.any():  # Check if there are points within the range
            max_density = max(max_density, max(densities[within_range]))
    curves = {str(el): (dos.get_densities() / max_density)[None, :] for el, dos in pdos.items()}
    energies = next(iter(pdos.values())).energies - vasprun.efermi
    return curves, energies, max_density


def plot_pdos(vasprun_path, stem, subdir_name="", x_min=-5, x_max=5, style_name="editorial"):
    curves, energies, max_density = normalised_element_dos(vasprun_path, x_min, x_max)
    print(f"{subdir_name}: max element pDOS in window = {max_density}")
    with style.use(style_name):
        fig, ax = style.figure("single", aspect=0.72)
        plotting.dos(ax, energies, None, curves, reference=0.0, window=(x_min, x_max))
        ax.set_ylabel("Element pDOS (normalised)")
        ax.set_ylim(0, 1.05)
        ax.legend(loc="upper right")
        ax.set_title(subdir_name, loc="left", fontsize="small", color=style.MUTED)
        caveats = [f"Each curve divided by {max_density:.4g} states/eV, the largest element-projected density between "
                   f"{x_min} and {x_max} eV over all elements.",
                   "Energies relative to E_F from vasprun.xml.",
                   "Spin channels summed (pymatgen get_densities)."]
        out = style.save(fig, stem, TOOL_ID, __file__, None, [vasprun_path], caveats)
        import matplotlib.pyplot as plt
        plt.close(fig)
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("root", nargs="?", default=".", help="directory whose sub-directories are searched (default .)")
    p.add_argument("--emin", type=float, default=-5, help="eV relative to E_F (default -5)")
    p.add_argument("--emax", type=float, default=5, help="eV relative to E_F (default 5)")
    p.add_argument("--style", choices=[*style.STYLES, "both"], default="editorial")
    a = p.parse_args(argv)
    import matplotlib
    matplotlib.use("Agg")

    # Iterate over subdirectories and plot normalized pDOS
    for subdir in sorted(next(os.walk(a.root))[1]):
        vasprun_path = os.path.join(a.root, subdir, 'vasprun.xml')
        subdir_name = os.path.basename(subdir)
        if not os.path.exists(vasprun_path):
            print(f"vasprun.xml not found in {subdir}")
            continue
        for name, stem in style.variants(a.style, os.path.join(a.root, f'normalized_pdos_{subdir_name}')):
            try:
                plot_pdos(vasprun_path, stem, subdir_name, a.emin, a.emax, name)
            except ValueError as e:
                print(f"{subdir}: {e}")
                break
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
