"""Kohn-Sham / molecular-orbital level diagram near the gap, for VASP, Quantum ESPRESSO,
SIESTA, ORCA or Gaussian 16.

    python energy_levels.py OUTPUT [--kpoint 0] [--below 4] [--above 4] [--reference HOMO]
                            [--out levels] [--style editorial|modern|both] [--json levels.json]

One column per spin channel; solid bars are occupied, dashed bars empty; each level is
labelled with its energy relative to the reference. Periodic codes: grey regions mark the
continua beyond the levels drawn (e.g. host bands around defect levels at Gamma).
"""

import argparse
import sys
from pathlib import Path

try:
    import compmattools  # noqa: F401
    from compmattools import io, plotting, style
    from compmattools.provenance import add_json_argument, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import io, plotting, style
    from compmattools.provenance import add_json_argument, write_summary

TOOL_ID = "energy_levels"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("output", help="eigenvalue file (any supported code)")
    p.add_argument("--code", choices=io.CODES)
    p.add_argument("--kpoint", type=int, default=0, help="0-based k-point index (default 0, usually Gamma)")
    p.add_argument("--below", type=int, default=4, help="occupied levels shown per spin (default 4)")
    p.add_argument("--above", type=int, default=4, help="empty levels shown per spin (default 4)")
    p.add_argument("--reference", default="HOMO", help="HOMO (highest occupied, default), E_F or a number in eV")
    p.add_argument("--out", default="levels")
    style.add_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)

    ev = io.read_eigenvalues(a.output, a.code)
    ref = a.reference
    try:
        ref = float(ref)
    except ValueError:
        pass
    caveats = [f"Levels of {Path(a.output).name} ({ev.code}) at k-point index {a.kpoint}"
               + ("" if ev.molecular else " (check that it is Gamma for a defect supercell)") + ".",
               "Thick bars occupied, thin light bars empty (occupations from the file, or E <= E_F when absent); "
               "levels within 0.01 eV are drawn side by side as one degenerate set (xN).",
               "Kohn-Sham eigenvalues are not excitation energies; level positions depend on the functional."] + ev.notes
    info = plotting.level_table(ev, a.below, a.above, a.kpoint, ref)
    outputs = []
    if not a.no_plot:
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for name, stem in style.variants(a.style, a.out):
            with style.use(name):
                fig, ax = style.figure(3.0 if ev.nspin == 2 else 2.2, height=3.3)
                info = plotting.levels(ax, ev, a.below, a.above, a.kpoint, ref)
                ax.set_title(f"{Path(a.output).name}", loc="left", fontsize="x-small", color=style.MUTED, pad=14 if ev.nspin == 2 else 4)
                outputs += style.save(fig, stem, TOOL_ID, __file__, argv, [a.output], caveats)
                if not a.show:
                    plt.close(fig)
        if a.show:
            plt.show()
    for lv in info["levels"]:
        print(f"spin {lv['spin']} band {lv['band_index_1based']:5d}  {lv['E_minus_ref_eV']:+8.3f} eV  {'occ' if lv['occupied'] else 'empty'}")
    if a.json_out:
        res = {"code": ev.code, "edges": ev.edges(), **info}
        write_summary(a.json_out, TOOL_ID, __file__, results=res, inputs=[a.output], assumptions=caveats,
                      argv=argv, outputs=outputs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
