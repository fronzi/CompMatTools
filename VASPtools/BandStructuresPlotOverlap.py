"""Overlay band structures from several VASP runs (e.g. PBE, HSE06, CAM-B3LYP), each
shifted so that its own VBM is at 0 eV.

    python BandStructuresPlotOverlap.py PBE-prim HSE-prim CAM-prim \
        --labels PBE HSE06 CAM-B3LYP [--kpoints KPOINTS] [--ylim -18 18] [--out band_structure_shifted]

Each directory holds a line-mode vasprun.xml; the KPOINTS file supplies the labels.
"""

import argparse
import sys
from pathlib import Path

from pymatgen.io.vasp import BSVasprun
import matplotlib.pyplot as plt
import numpy as np

try:
    from compmattools.provenance import add_plot_arguments, save_figure
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import add_plot_arguments, save_figure

TOOL_ID = "bandstructure_overlay"
COLORS = ["black", "blue", "red"]


def load_band_structure(directory, kpoints):
    # Load the VASP band structure data
    vasprun = BSVasprun(str(Path(directory) / "vasprun.xml"), parse_projected_eigen=True)
    return vasprun.get_band_structure(kpoints_filename=kpoints, line_mode=True)


# Function to extract band data, shift VBM to 0 eV, and plot
def plot_band_structure(bs, VBM, ax, color, label):
    spin = list(bs.bands.keys())[0]  # first spin channel (Spin.up)
    kpoints = bs.distance  # Get k-point distances
    for i, band in enumerate(bs.bands[spin]):
        shifted_band = np.array(band) - VBM  # Shift energy by VBM
        ax.plot(kpoints, shifted_band, color=color, linewidth=1.5, alpha=0.8, label=label if i == 0 else None)


def overlay(band_structures, labels, ylim=(-18, 18)):
    # Create figure and axis
    fig, ax = plt.subplots(figsize=(8, 6))
    for k, (bs, label) in enumerate(zip(band_structures, labels)):
        color = COLORS[k] if k < len(COLORS) else f"C{k}"
        plot_band_structure(bs, bs.get_vbm()['energy'], ax, color, label)

    # ---- Correctly Add k-Point Labels ----
    bs1 = band_structures[0]
    kpt_positions = []
    kpt_labels = []
    for i, kpt in enumerate(bs1.kpoints):
        if kpt.label is not None:  # Only use labeled k-points (Γ, X, L, etc.)
            kpt_labels.append(kpt.label)
            kpt_positions.append(bs1.distance[i])  # Corresponding k-point distance

    ax.set_xticks(kpt_positions)
    ax.set_xticklabels(kpt_labels, fontsize=14)

    # Beautify the plot
    ax.set_title("Overlapping Band Structures (VBM at 0 eV)", fontsize=16)
    ax.set_xlabel("Wave Vector", fontsize=18)
    ax.set_ylabel("Energy (eV)", fontsize=18)
    ax.axhline(0, color="black", linestyle="--", linewidth=1, label="VBM (0 eV)")
    ax.grid(alpha=0.3)
    ax.tick_params(axis='both', which='major', labelsize=18)
    ax.tick_params(axis='y', which='minor', labelsize=12)

    # Set x-axis and y-axis limits
    ax.set_ylim(*ylim)  # Adjust energy range
    ax.set_xlim(0, max(bs1.distance))  # Fit the plot within the box
    ax.legend(loc="lower left", fontsize=12)  # Adjust location and font size
    return fig


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dirs", nargs="+", help="run directories, each with a line-mode vasprun.xml")
    p.add_argument("--labels", nargs="+", help="legend labels (default: directory names)")
    p.add_argument("--kpoints", default="KPOINTS", help="line-mode KPOINTS shared by all runs (default ./KPOINTS)")
    p.add_argument("--ylim", nargs=2, type=float, default=[-18, 18], metavar=("EMIN", "EMAX"), help="eV relative to each VBM")
    p.add_argument("--out", default="band_structure_shifted", help="figure stem (PDF and PNG)")
    add_plot_arguments(p)
    a = p.parse_args(argv)
    labels = a.labels or [Path(d).name for d in a.dirs]
    if len(labels) != len(a.dirs):
        p.error("--labels needs one label per directory")

    # Extract band structures
    band_structures = [load_band_structure(d, a.kpoints) for d in a.dirs]
    for d, bs in zip(a.dirs, band_structures):
        gap = bs.get_band_gap()
        print(f"{d}: VBM {bs.get_vbm()['energy']:.4f} eV, gap {gap['energy']:.4f} eV ({'direct' if gap['direct'] else 'indirect'})")
    if a.no_plot:
        return 0
    fig = overlay(band_structures, labels, a.ylim)
    inputs = [str(Path(d) / "vasprun.xml") for d in a.dirs] + [a.kpoints]
    # Save and Show
    for f in save_figure(fig, a.out, TOOL_ID, __file__, argv, inputs, dpi=600):
        print(f"Saved {f}")
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
