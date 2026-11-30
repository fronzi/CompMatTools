"""Density of states for VASP, Quantum ESPRESSO, SIESTA, ORCA or Gaussian 16.

    python dos_plot.py OUTPUT [--pdos PDOS] [--sigma 0.1] [--window -6 6] [--reference auto]
                       [--out dos] [--style editorial|modern|both] [--json dos.json]

The total DOS is built from the eigenvalues in OUTPUT (any code) with Gaussian broadening
--sigma and the k-point weights. Projected DOS is drawn when the code writes it:
  VASP  vasprun.xml (element-resolved, LORBIT >= 10)    --pdos vasprun.xml
  QE    projwfc.x *.pdos_atm#* files (element and l)     --pdos <directory or prefix>
  SIESTA <label>.PDOS (element and l)                    --pdos label.PDOS
For ORCA and Gaussian the curve is the broadened orbital spectrum (a molecular 'DOS').
"""

import argparse
import sys
from pathlib import Path

import numpy as np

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

TOOL_ID = "dos_plot"


def reference_energy(ev, choice):
    ed = ev.edges()
    if choice == "auto":
        choice = "VBM" if (ed.get("gap_eV") or 0) > 0.01 else "E_F"
        if ev.molecular:
            choice = "HOMO"
    if choice in ("VBM", "HOMO"):
        return ed["HOMO_eV"], choice
    if choice == "E_F":
        if ev.efermi is None:
            return ed["HOMO_eV"], "HOMO"
        return ev.efermi, "E_F"
    return float(choice), "E_\\mathrm{ref}"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("output", help="file with eigenvalues (see electronic_gap.py for the accepted files)")
    p.add_argument("--code", choices=io.CODES)
    p.add_argument("--pdos", help="projected DOS source (see above)")
    p.add_argument("--sigma", type=float, default=0.1, help="Gaussian broadening of the total DOS, eV (default 0.1)")
    p.add_argument("--window", nargs=2, type=float, default=[-6, 6], metavar=("EMIN", "EMAX"),
                   help="energy window relative to the reference, eV (default -6 6)")
    p.add_argument("--reference", default="auto", help="auto (VBM/HOMO if gapped, else E_F), E_F, VBM, HOMO or a number in eV")
    p.add_argument("--max-projections", type=int, default=8)
    p.add_argument("--out", default="dos", help="figure stem (default dos)")
    style.add_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)

    ev = io.read_eigenvalues(a.output, a.code)
    e0, refname = reference_energy(ev, a.reference)
    grid, tot = io.broadened_dos(ev, sigma=a.sigma, emin=e0 + a.window[0] - 1, emax=e0 + a.window[1] + 1, npts=3000)
    proj_src, pd, proj_ref = None, None, None
    if a.pdos:
        pd = io.read_projected_dos(a.pdos)
        proj_src = a.pdos
        # Projections keep their own energy axis. VASP and SIESTA write absolute energies (same zero
        # as the eigenvalues); QE projwfc.x too. If the pDOS file gives its own E_F, the shift is the
        # same reference expressed in that file's zero.
        proj_ref = e0 if pd.efermi is None or ev.efermi is None else e0 - ev.efermi + pd.efermi
    inputs = [a.output] + ([a.pdos] if a.pdos else [])

    caveats = [f"Total DOS: eigenvalues of {Path(a.output).name} ({ev.code}) broadened with Gaussians of sigma = {a.sigma} eV and the k-point weights; it is not the tetrahedron DOS.",
               f"Energies relative to {refname} = {e0:.4f} eV.",
               "Spin down (if any) is drawn with negative sign."]
    if ev.molecular:
        caveats.append("Molecular code: each orbital counts once; the curve is a broadened orbital spectrum, not a bulk DOS.")
    if pd is not None:
        caveats.append(f"Projected DOS from {proj_src} ({pd.code}), as written by the code (its own smearing); "
                       "projections onto atomic orbitals do not sum to the total DOS in general.")
    caveats += ev.notes

    outputs = []
    ed = ev.edges()
    gap = None
    if ed.get("gap_eV") and ed["gap_eV"] > 0.01:
        gap = (ed["HOMO_eV"] - e0, ed["LUMO_eV"] - e0)
    if not a.no_plot:
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for name, stem in style.variants(a.style, a.out):
            with style.use(name):
                fig, ax = style.figure("single", aspect=0.75)
                info = plotting.dos(ax, pd.energies if pd is not None else grid, tot,
                                    pd.projections if pd is not None else None, reference=e0, window=a.window,
                                    reference_name=refname, max_lines=a.max_projections, total_energies=grid,
                                    total_label=f"total ($\\sigma$ = {a.sigma} eV)",
                                    proj_reference=proj_ref, gap=gap)
                if info["projections_omitted"] and name == style.variants(a.style, a.out)[0][0]:
                    caveats.append("Projections not drawn (over --max-projections): " + ", ".join(info["projections_omitted"]))
                ax.legend(loc="upper right")
                ax.set_title(f"{Path(a.output).name} ({ev.code.upper() if ev.code != 'qe' else 'QE'})", loc="left", fontsize="small", color=style.MUTED)
                outputs += style.save(fig, stem, TOOL_ID, __file__, argv, inputs, caveats)
                if not a.show:
                    plt.close(fig)
        if a.show:
            plt.show()
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__,
                      results={"reference": refname, "reference_eV": e0, "sigma_eV": a.sigma, "code": ev.code,
                               "edges": ev.edges(), "projections": sorted(pd.projections) if pd else []},
                      inputs=inputs, assumptions=caveats, argv=argv, outputs=outputs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
