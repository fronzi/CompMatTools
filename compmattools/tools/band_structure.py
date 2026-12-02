"""Band structure for VASP, Quantum ESPRESSO or SIESTA, optionally with a DOS panel.

    python band_structure.py BANDS_FILE [--kpoints KPOINTS] [--dos SCF_OUTPUT] [--window -4 4]
                             [--reference auto] [--labels G X W L G] [--out bands] [--style both]

BANDS_FILE: VASP line-mode vasprun.xml (labels from --kpoints, default KPOINTS next to it);
QE pw.x output of a 'bands' calculation (give the high-symmetry labels with --labels, in
path order, and their k-point indices with --label-index); SIESTA <label>.bands (BandLines).
--dos adds a side panel with the total DOS from any eigenvalue file of the same system
(e.g. the SCF run), on the same energy reference.

ORCA and Gaussian are molecular codes: they have no band structure; use energy_levels.py.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

from .. import io, plotting, style
from ..provenance import add_json_argument, write_summary

TOOL_ID = "band_structure"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("bands", help="band-structure output (see above)")
    p.add_argument("--code", choices=("vasp", "qe", "siesta"), default=io.default_code(("vasp", "qe", "siesta")))
    p.add_argument("--overlay", nargs="+", metavar="FILE",
                   help="more band files of the same path (e.g. other functionals), each aligned at its own VBM")
    p.add_argument("--overlay-labels", nargs="+", help="legend labels: first the main file, then each --overlay file")
    p.add_argument("--kpoints", help="VASP line-mode KPOINTS (default: KPOINTS next to vasprun.xml)")
    p.add_argument("--labels", nargs="+", help="high-symmetry labels along the path (QE; overrides file labels)")
    p.add_argument("--label-index", nargs="+", type=int, help="0-based k-point index of each label (QE)")
    p.add_argument("--dos", help="eigenvalue file for a DOS side panel (any code)")
    p.add_argument("--sigma", type=float, default=0.1, help="DOS broadening, eV (default 0.1)")
    p.add_argument("--window", nargs=2, type=float, default=[-4, 4], metavar=("EMIN", "EMAX"))
    p.add_argument("--reference", default="auto", help="auto (VBM if gapped, else E_F), E_F, VBM or a number (eV)")
    p.add_argument("--out", default="bands")
    style.add_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)

    bp = io.read_band_path(a.bands, a.code, a.kpoints)
    if a.labels:
        if not a.label_index or len(a.label_index) != len(a.labels):
            p.error("--labels needs --label-index with one 0-based k-point index per label")
        bp.ticks = [(bp.distance[i], lab.replace("G", "Γ") if lab in ("G", "Gamma") else lab)
                    for i, lab in zip(a.label_index, a.labels)]
    overlays = [io.read_band_path(f, a.code, a.kpoints) for f in (a.overlay or [])]
    names = a.overlay_labels or [Path(x).parent.name or Path(x).name for x in [a.bands, *(a.overlay or [])]]
    if overlays and len(names) != 1 + len(overlays):
        p.error("--overlay-labels needs one label per file (main file first)")
    inputs = [a.bands] + ([a.kpoints] if a.kpoints else []) + ([a.dos] if a.dos else []) + list(a.overlay or [])
    ref = a.reference
    try:
        ref = float(ref)
    except ValueError:
        pass

    caveats = [f"Bands from {Path(a.bands).name} ({bp.code}); spin up solid, spin down dashed when spin-polarised.",
               "The gap is read from the bands on this path only; it can differ from the gap on the full Brillouin zone.",
               f"Path coordinate in {bp.distance_unit}."]
    if bp.energies.shape[0] == 2 and np.allclose(bp.energies[0], bp.energies[1], atol=1e-4):
        caveats.append("The two spin channels are identical (within 0.1 meV) and are drawn once.")
    if bp.code == "qe" and "Band Structure Calculation" not in Path(a.bands).read_text(errors="ignore"):
        msg = ("WARNING: this pw.x output does not contain 'Band Structure Calculation', so it is probably an SCF run "
               "on a k-point mesh; lines join mesh points, not a path through the Brillouin zone.")
        print(msg)
        caveats.append(msg)
    if bp.code == "qe" and not a.labels:
        caveats.append("No high-symmetry labels: pw.x output does not name the path points; pass --labels and --label-index.")
    info = {}
    outputs = []
    if not a.no_plot:
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for name, stem in style.variants(a.style, a.out):
            with style.use(name):
                if a.dos:
                    fig, (ax, axd) = style.figure("onehalf", aspect=0.62, ncols=2, sharey=True,
                                                  gridspec_kw={"width_ratios": [3, 1]})
                else:
                    fig, ax = style.figure("single", aspect=0.85)
                if overlays:
                    dashes = ["-", (0, (4, 1.6)), (0, (1.2, 1.4)), (0, (5, 1.5, 1.2, 1.5))]
                    info = {}
                    for k, (b_, nm) in enumerate(zip([bp, *overlays], names)):
                        ed = plotting._edges_from(b_.energies, b_.efermi if b_.efermi is not None else 0.0)
                        g = None if ed is None else ed[1] - ed[0]
                        lab = f"{nm}  ($E_\\mathrm{{g}}$ = {g:.2f} eV)" if g and g > 1e-3 else f"{nm} (metal)"
                        i_ = plotting.band_structure(ax, b_, reference="VBM" if ed else "E_F", window=a.window,
                                                     show_gap=False, label=lab, linestyle=dashes[k % 4],
                                                     color=style.INK if k == 0 else style.PALETTE[k % len(style.PALETTE)])
                        info = info or dict(i_)
                        info.setdefault("overlay", []).append({"label": nm, "gap_eV": g if g and g > 1e-3 else 0.0})
                    ax.legend(loc="lower right", fontsize="x-small", frameon=True, facecolor="white", edgecolor="none")
                    if name == style.variants(a.style, a.out)[0][0]:
                        caveats.append("Overlay: each file is aligned at its own VBM; absolute band positions of "
                                       "different runs are not compared. All files must use the same k-path. "
                                       "Spin-polarised runs: spin down is drawn with a short dash in the run's colour.")
                else:
                    info = plotting.band_structure(ax, bp, reference=ref, window=a.window)
                if len(ax.get_legend_handles_labels()[0]) > 1 and not overlays:
                    ax.legend(loc="upper right", fontsize="x-small")
                if a.dos:
                    ev = io.read_eigenvalues(a.dos)
                    e0 = info["reference_eV"]
                    if ev.efermi is not None and bp.efermi is not None and info["reference"] == "VBM":
                        # same reference in the DOS file's own energy zero: its VBM
                        e0 = ev.edges()["HOMO_eV"]
                    grid, tot = io.broadened_dos(ev, sigma=a.sigma, emin=e0 + a.window[0] - 1, emax=e0 + a.window[1] + 1)
                    plotting.dos(axd, grid, tot, None, reference=e0, window=a.window, horizontal=True)
                    axd.set_ylabel("")
                    axd.tick_params(labelleft=False)
                    if name == style.variants(a.style, a.out)[0][0]:
                        caveats.append(f"DOS panel: eigenvalues of {Path(a.dos).name} broadened with sigma = {a.sigma} eV, "
                                       f"aligned at its own {'VBM' if info['reference'] == 'VBM' else 'reference'}.")
                outputs += style.save(fig, stem, TOOL_ID, __file__, argv, inputs, caveats)
                if not a.show:
                    plt.close(fig)
        if a.show:
            plt.show()
    else:
        # the same numbers as the figure reports, without drawing (overlays: those of the main file)
        info = plotting.band_info(bp, ref)
    print({k: v for k, v in info.items()})
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results={"code": bp.code, **info,
                                                                "ticks": [(float(x), l) for x, l in bp.ticks]},
                      inputs=inputs, assumptions=caveats, argv=argv, outputs=outputs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
