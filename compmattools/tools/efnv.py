"""Extended FNV (Kumagai-Oba) correction of a charged point defect from atomic-site potentials.

    python efnv.py --bulk bulk/OUTCAR --defect qm1/OUTCAR --charge -1 --dielectric 14.0
                   [--dielectric-tensor e11 e12 e13 e21 ... e33] [--defect-frac x y z] [--radius R]
                   [--neutral q0/OUTCAR --vbm-from bulk/vasprun.xml]   # also the transition level
                   [--out efnv] [--json efnv.json]

Site potentials: VASP OUTCAR 'average (electrostatic) potential at core' (structures from POSCAR/CONTCAR next
to the OUTCAR, or --bulk-structure / --defect-structure). The dielectric tensor may be anisotropic. The
defect position is found as the defect-cell site farthest from any bulk site (a substitution or interstitial)
or the empty bulk site (a vacancy), unless --defect-frac is given. Numerics: compmattools.efnv.
"""

import argparse
import re
from pathlib import Path

import numpy as np

from .. import efnv as E
from .. import style
from ..provenance import add_json_argument, write_summary

TOOL_ID = "efnv"


def structure_next_to(outcar, explicit=None):
    from ase.io import read

    if explicit:
        return read(explicit)
    d = Path(outcar).parent
    for name in ("CONTCAR", "POSCAR"):
        f = d / name
        if f.is_file() and f.stat().st_size > 0:
            return read(str(f), format="vasp")
    raise SystemExit(f"no CONTCAR/POSCAR next to {outcar}; give the structure explicitly")


def find_defect(def_frac, def_symbols, bulk_frac, bulk_symbols, cell):
    """Fractional position of the defect: a defect-cell site whose nearest bulk site differs in species or is
    far away; otherwise (vacancy) the bulk site with no defect-cell atom near it."""
    j, d = E.match_sites(def_frac, bulk_frac, cell)
    bad = [i for i in range(len(def_frac)) if d[i] > 0.5 or def_symbols[i] != bulk_symbols[j[i]]]
    if bad:
        return def_frac[bad[0]], f"site {bad[0] + 1} of the defect cell ({def_symbols[bad[0]]})"
    jj, dd = E.match_sites(bulk_frac, def_frac, cell)
    empty = int(np.argmax(dd))
    return bulk_frac[empty], f"empty bulk site {empty + 1} ({bulk_symbols[empty]}, vacancy)"


def total_energy(outcar):
    v = re.findall(r"free  energy   TOTEN  =\s+([-\d.]+)", Path(outcar).read_text(errors="ignore"))
    if not v:
        raise SystemExit(f"no TOTEN in {outcar}")
    return float(v[-1])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bulk", required=True, help="bulk OUTCAR (site potentials)")
    p.add_argument("--defect", required=True, help="charged-defect OUTCAR (site potentials)")
    p.add_argument("--bulk-structure")
    p.add_argument("--defect-structure")
    p.add_argument("--charge", type=int, required=True)
    p.add_argument("--dielectric", type=float, help="isotropic dielectric constant")
    p.add_argument("--dielectric-tensor", type=float, nargs=9, help="full tensor, row by row")
    p.add_argument("--defect-frac", type=float, nargs=3)
    p.add_argument("--radius", type=float, help="sites closer than this to the defect are not used (Angstrom)")
    p.add_argument("--neutral", help="neutral-defect OUTCAR: also report eps(0/q)")
    p.add_argument("--vbm-from", help="bulk eigenvalue file for the VBM (with --neutral)")
    p.add_argument("--out", default="efnv")
    style.add_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)
    if (a.dielectric is None) == (a.dielectric_tensor is None):
        p.error("give --dielectric or --dielectric-tensor")
    eps = np.array(a.dielectric_tensor).reshape(3, 3) if a.dielectric_tensor else a.dielectric
    bulk, defc = structure_next_to(a.bulk, a.bulk_structure), structure_next_to(a.defect, a.defect_structure)
    pb, pd = E.read_site_potentials_outcar(a.bulk), E.read_site_potentials_outcar(a.defect)
    if len(pb) != len(bulk) or len(pd) != len(defc):
        raise SystemExit("number of site potentials differs from the number of atoms; check the structures")
    if a.defect_frac:
        pos, where = np.array(a.defect_frac), "given (--defect-frac)"
    else:
        pos, where = find_defect(defc.get_scaled_positions(), defc.get_chemical_symbols(), bulk.get_scaled_positions(),
                                 bulk.get_chemical_symbols(), bulk.cell[:])
    r = E.efnv_correction(bulk.cell[:], eps, a.charge, pos, defc.get_scaled_positions(), pd,
                          bulk.get_scaled_positions(), pb, radius=a.radius)
    res = {k: v for k, v in r.items() if not k.startswith("site_")}
    res.update(defect_position_frac=[float(x) for x in pos], defect_position=where,
               dielectric=np.asarray(eps).tolist() if np.ndim(eps) else float(eps))
    if a.neutral:
        from .. import io

        vbm = io.read_eigenvalues(a.vbm_from or a.bulk).edges()["HOMO_eV"]
        e0, eq = total_energy(a.neutral), total_energy(a.defect)
        unc = (e0 - eq) / a.charge - vbm
        res.update(VBM_eV=vbm, E_q0_eV=e0, E_q_eV=eq, eps_uncorrected_eV=unc,
                   eps_corrected_eV=(e0 - eq - r["E_corr_eV"]) / a.charge - vbm)
    print(f"eFNV: E_lat {r['E_lat_eV']:.4f} eV, alignment C {r['alignment_C_eV']:+.4f} eV ({r['n_sites_used']} sites beyond "
          f"{r['radius_A']:.2f} A, spread {r['spread_eV']:.4f}), E_corr {r['E_corr_eV']:.4f} eV; defect: {where}")
    if "eps_corrected_eV" in res:
        print(f"eps(0/{a.charge:+d}) = {res['eps_corrected_eV']:.4f} eV above the VBM (uncorrected {res['eps_uncorrected_eV']:.4f})")
    caveats = [
        "Point-charge model in the given dielectric tensor (Kumagai-Oba); the alignment averages site-potential "
        f"differences minus the model over the {r['n_sites_used']} atoms beyond {r['radius_A']:.2f} A from the defect.",
        "Site potentials as printed by VASP ('average (electrostatic) potential at core'); same settings needed in both cells.",
        "Relaxed defect cells: the sites are matched to the nearest bulk site; displaced atoms near the defect are inside "
        "the excluded sphere only if the radius covers them.",
        f"Defect position: {where}.",
    ]
    outputs = []
    if not a.no_plot:
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        d = np.array(r["site_distance_A"])
        dV, vm, used = np.array(r["site_dV_eV"]), np.array(r["site_model_eV"]), np.array(r["site_used"])
        ok = np.isfinite(vm)
        for name, stem in style.variants(a.style, a.out):
            with style.use(name):
                fig, ax = style.figure("single", aspect=0.85)
                ax.axvspan(0, r["radius_A"], color=style.FILL, alpha=0.35, lw=0, zorder=0)
                ax.plot(d[ok], dV[ok], "o", ms=2.5, color=style.INK, label=r"$\Delta V$ (DFT)")
                ax.plot(d[ok], vm[ok], "s", ms=2.5, mfc="none", mew=0.7, color=style.BLUE, label="point-charge model")
                ax.plot(d[ok & used], (dV - vm)[ok & used], "^", ms=2.5, color=style.VERMILLION, label="difference (used)")
                ax.axhline(r["alignment_C_eV"], color=style.VERMILLION, lw=0.8, ls=(0, (4, 2)))
                ax.set_xlim(0, d.max() * 1.03)
                ax.set_xlabel("Distance from the defect (Å)")
                ax.set_ylabel("Electron potential energy (eV)")
                ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, fontsize="x-small", handletextpad=0.3,
                          columnspacing=0.8)
                ax.set_title(f"$C$ = {r['alignment_C_eV']:+.3f} eV; $E_\\mathrm{{corr}}$ = {r['E_corr_eV']:.3f} eV; "
                             f"shaded: < {r['radius_A']:.1f} Å, not used", loc="left", fontsize="x-small", color=style.MUTED)
                outputs += style.save(fig, stem, TOOL_ID, __file__, argv, [a.bulk, a.defect], caveats)
                if not a.show:
                    plt.close(fig)
        if a.show:
            plt.show()
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=res, inputs=[x for x in (a.bulk, a.defect, a.neutral) if x],
                      assumptions=caveats, argv=argv, outputs=[str(x) for x in outputs])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
