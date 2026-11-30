"""Band structure plot from a line-mode VASP run (pymatgen BSPlotter).

    python plot_bs.py [vasprun.xml] [--kpoints KPOINTS] [--ylim -4 8] [--out band_structure]
"""
import argparse
import sys
from pathlib import Path

from pymatgen.io.vasp import BSVasprun
from pymatgen.electronic_structure.plotter import BSPlotter
import matplotlib.pyplot as plt

try:
    from compmattools.compat import plot_axes
    from compmattools.provenance import add_plot_arguments, save_figure
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.compat import plot_axes
    from compmattools.provenance import add_plot_arguments, save_figure

TOOL_ID = "plot_bandstructure"


def band_structure_plot(vasprun_path="./vasprun.xml", kpoints="./KPOINTS", ylim=(-4, 8), linewidth=2.5):
    # Load the VASP band structure data
    vasprun = BSVasprun(vasprun_path, parse_projected_eigen=True)
    bs = vasprun.get_band_structure(kpoints_filename=kpoints, line_mode=True)

    # Create the plot
    plotter = BSPlotter(bs)
    ax = plot_axes(plotter.get_plot(vbm_cbm_marker=False, ylim=ylim))  # No line_width here

    # Increase line thickness by updating each line in the Axes object
    for line in ax.get_lines():
        line.set_linewidth(linewidth)  # Set desired line thickness

    # Beautify the plot
    ax.set_title("Electronic Band Structure", fontsize=16)
    ax.set_xlabel("Wave Vector", fontsize=14)
    ax.set_ylabel("Energy (eV)", fontsize=14)
    ax.grid(alpha=0.3)  # Add light grid lines
    ax.tick_params(axis='both', which='major', labelsize=12)
    return ax.figure, bs


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("vasprun", nargs="?", default="./vasprun.xml")
    p.add_argument("--kpoints", default="./KPOINTS", help="line-mode KPOINTS (default ./KPOINTS)")
    p.add_argument("--ylim", nargs=2, type=float, default=[-4, 8], metavar=("EMIN", "EMAX"),
                   help="energy window in eV, as plotted by BSPlotter (default -4 8)")
    p.add_argument("--linewidth", type=float, default=2.5)
    p.add_argument("--out", default="band_structure", help="figure stem (default band_structure; PDF and PNG)")
    add_plot_arguments(p)
    a = p.parse_args(argv)
    if a.no_plot:
        return 0
    fig, bs = band_structure_plot(a.vasprun, a.kpoints, tuple(a.ylim), a.linewidth)
    gap = bs.get_band_gap()
    print(f"Band gap {gap['energy']:.4f} eV ({'direct' if gap['direct'] else 'indirect'})")

    # Save the figure
    for f in save_figure(fig, a.out, TOOL_ID, __file__, argv, [a.vasprun, a.kpoints], dpi=600):
        print(f"Saved {f}")
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
