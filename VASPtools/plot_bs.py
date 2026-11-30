"""Band structure plot from a line-mode VASP run, in the shared style (gap shaded and
labelled, VBM/CBM marked). The same plot for QE and SIESTA: multicode/band_structure.py.

    python plot_bs.py [vasprun.xml] [--kpoints KPOINTS] [--ylim -4 8] [--reference auto] [--out band_structure]
"""
import argparse
import sys
from pathlib import Path

try:
    from compmattools import io, plotting, style
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import io, plotting, style

TOOL_ID = "plot_bandstructure"


def band_structure_plot(vasprun_path="./vasprun.xml", kpoints="./KPOINTS", ylim=(-4, 8), reference="auto"):
    bp = io.read_band_path(vasprun_path, "vasp", kpoints)
    fig, ax = style.figure("single", aspect=0.9)
    info = plotting.band_structure(ax, bp, reference=reference, window=ylim)
    if len(ax.get_legend_handles_labels()[0]) > 1:
        ax.legend(loc="upper right", fontsize="x-small")
    return fig, info


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("vasprun", nargs="?", default="./vasprun.xml")
    p.add_argument("--kpoints", default="./KPOINTS", help="line-mode KPOINTS (default ./KPOINTS)")
    p.add_argument("--ylim", nargs=2, type=float, default=[-4, 8], metavar=("EMIN", "EMAX"),
                   help="energy window in eV relative to the reference (default -4 8)")
    p.add_argument("--reference", default="auto", help="auto (VBM if gapped, else E_F), E_F, VBM or a number (eV)")
    p.add_argument("--out", default="band_structure", help="figure stem (default band_structure)")
    style.add_arguments(p)
    a = p.parse_args(argv)
    if a.no_plot:
        return 0
    import matplotlib
    if not a.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ref = a.reference
    try:
        ref = float(ref)
    except ValueError:
        pass
    for name, stem in style.variants(a.style, a.out):
        with style.use(name):
            fig, info = band_structure_plot(a.vasprun, a.kpoints, tuple(a.ylim), ref)
            caveats = [f"Energies relative to the {info['reference']} ({info['reference_eV']:.4f} eV in the vasprun energy zero).",
                       "The gap is read on this k-path only; it can differ from the gap over the full Brillouin zone.",
                       "Spin up solid, spin down dashed when spin-polarised."]
            for f in style.save(fig, stem, TOOL_ID, __file__, argv, [a.vasprun, a.kpoints], caveats, dpi=600):
                print(f"Saved {f}")
    if info.get("gap_eV") is not None:
        print(f"Band gap on the path: {info['gap_eV']:.4f} eV ({info.get('gap_kind', 'metal')})")
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
