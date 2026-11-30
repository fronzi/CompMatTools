"""Overlay band structures from several VASP runs (e.g. PBE, HSE06, CAM-B3LYP), each
shifted so that its own VBM is at 0 eV; the legend gives each run's gap on the path.

    python BandStructuresPlotOverlap.py PBE-prim HSE-prim CAM-prim \
        --labels PBE HSE06 CAM-B3LYP [--kpoints KPOINTS] [--ylim -6 8] [--out band_structure_shifted]

Each directory holds a line-mode vasprun.xml; the KPOINTS file supplies the labels.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

try:
    from compmattools import io, plotting, style
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import io, plotting, style

TOOL_ID = "bandstructure_overlay"
LINESTYLES = ["-", (0, (4, 1.6)), (0, (1.2, 1.4)), (0, (5, 1.5, 1.2, 1.5))]


def load_band_structure(directory, kpoints):
    return io.read_band_path(Path(directory) / "vasprun.xml", "vasp", kpoints)


def overlay(paths, labels, ylim=(-6, 8)):
    fig, ax = style.figure("onehalf", aspect=0.72)
    infos = []
    for k, (bp, label) in enumerate(zip(paths, labels)):
        color = style.PALETTE[k % len(style.PALETTE)] if k else style.INK
        edges = plotting._edges_from(bp.energies, bp.efermi if bp.efermi is not None else 0.0)
        g = None if edges is None else edges[1] - edges[0]
        lab = f"{label}  ($E_\\mathrm{{g}}$ = {g:.2f} eV)" if g and g > 1e-3 else f"{label} (metal)"
        info = plotting.band_structure(ax, bp, reference="VBM", window=ylim, show_gap=False, color=color,
                                       label=lab, linestyle=LINESTYLES[k % len(LINESTYLES)])
        infos.append(info)
    ax.set_ylabel(style.energy_label("VBM") + "  (each run at its own VBM)")
    ax.legend(loc="lower right", fontsize="x-small", frameon=True, facecolor="white", edgecolor="none", framealpha=0.9)
    return fig, infos


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dirs", nargs="+", help="run directories, each with a line-mode vasprun.xml")
    p.add_argument("--labels", nargs="+", help="legend labels (default: directory names)")
    p.add_argument("--kpoints", default="KPOINTS", help="line-mode KPOINTS shared by all runs (default ./KPOINTS)")
    p.add_argument("--ylim", nargs=2, type=float, default=[-6, 8], metavar=("EMIN", "EMAX"), help="eV relative to each VBM")
    p.add_argument("--out", default="band_structure_shifted", help="figure stem (PDF and PNG)")
    style.add_arguments(p)
    a = p.parse_args(argv)
    labels = a.labels or [Path(d).name for d in a.dirs]
    if len(labels) != len(a.dirs):
        p.error("--labels needs one label per directory")

    paths = [load_band_structure(d, a.kpoints) for d in a.dirs]
    for d, bp in zip(a.dirs, paths):
        occ = bp.energies <= bp.efermi + 1e-6
        print(f"{d}: VBM {bp.energies[occ].max():.4f} eV, lowest empty {bp.energies[~occ].min():.4f} eV")
    if a.no_plot:
        return 0
    import matplotlib
    if not a.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    inputs = [str(Path(d) / "vasprun.xml") for d in a.dirs] + [a.kpoints]
    caveats = ["Each run is shifted to its own VBM; absolute band positions of different functionals are not aligned.",
               "k-point labels and path from the first run; all runs must use the same path.",
               "Gaps in the legend are read on this path only."]
    for name, stem in style.variants(a.style, a.out):
        with style.use(name):
            fig, _ = overlay(paths, labels, a.ylim)
            for f in style.save(fig, stem, TOOL_ID, __file__, argv, inputs, caveats, dpi=600):
                print(f"Saved {f}")
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
