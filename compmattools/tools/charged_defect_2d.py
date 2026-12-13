"""Finite-size correction of a charged defect in a slab or 2D material (model charge with a dielectric profile).

    python charged_defect_2d.py --bulk-pot pristine/LOCPOT --charged-pot qp1/LOCPOT --charge 1
                                --eps-par 4.5 --eps-perp 2.0 --thickness 3.3 [--defect-frac x y z]
                                [--neutral-out q0/OUTCAR --charged-out qp1/OUTCAR --bulk-out pristine/OUTCAR]
    (cell-averaged constants instead: --eps-cell-par / --eps-cell-perp with --thickness)

Potentials: VASP LOCPOT, or cube files (QE pp.x, SIESTA, ...) with --potential-unit and --potential-sign as in
freysoldt.py. The slab is centred on the mean height of the atoms unless --slab-center is given; its
dielectric profile is eps_par / eps_perp inside --thickness, 1 outside, with error-function edges. The lattice
term E_iso - E_per comes from compmattools.defects2d (E_iso computed directly); the alignment C compares the
in-plane averaged DFT potential difference with the model in the vacuum (default) or in --align-window.
E_corr = E_lat + q C is added to the charged-defect energy.
"""

import argparse
from pathlib import Path

import numpy as np

from .. import defects2d as D
from .. import style
from ..provenance import add_json_argument, write_summary
from .freysoldt import planar_averages

TOOL_ID = "charged_defect_2d"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bulk-pot", required=True)
    p.add_argument("--charged-pot", required=True)
    p.add_argument("--charge", type=int, required=True)
    p.add_argument("--eps-par", type=float, help="in-plane dielectric constant of the slab")
    p.add_argument("--eps-perp", type=float, help="out-of-plane dielectric constant of the slab")
    p.add_argument("--eps-cell-par", type=float, help="cell-averaged in-plane constant (with --thickness)")
    p.add_argument("--eps-cell-perp", type=float, help="cell-averaged out-of-plane constant (with --thickness)")
    p.add_argument("--eps-cell-c", type=float,
                   help="height (Angstrom) of the cell in which the cell-averaged constants were computed (default: the "
                        "height of this cell; they depend on it, so give it when they come from another cell)")
    p.add_argument("--thickness", type=float, required=True, help="effective slab thickness, Angstrom (a modelling choice)")
    p.add_argument("--slab-center", type=float, help="height of the slab centre, Angstrom (default: mean atomic height)")
    p.add_argument("--smooth", type=float, default=0.5, help="width of the dielectric edges, Angstrom (default 0.5)")
    p.add_argument("--sigma", type=float, default=1.0, help="width of the Gaussian model charge, Angstrom (default 1.0)")
    p.add_argument("--defect-frac", type=float, nargs=3, help="defect position (default: the slab centre at x = y = 0)")
    p.add_argument("--align-window", type=float, nargs=2, metavar=("Z1", "Z2"),
                   help="heights (Angstrom) between which C is averaged (default: 2 A around the middle of the vacuum)")
    p.add_argument("--potential-unit", choices=["eV", "Ry", "Ha"])
    p.add_argument("--potential-sign", type=float, default=1.0)
    p.add_argument("--out", default="defect_2d")
    style.add_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)

    bulk, lat, struct = planar_averages(a.bulk_pot, a.potential_unit, a.potential_sign)
    chg, _, _ = planar_averages(a.charged_pot, a.potential_unit, a.potential_sign)
    cell = np.array(lat.matrix)
    if abs(cell[2, 0]) > 1e-6 or abs(cell[2, 1]) > 1e-6 or abs(cell[0, 2]) > 1e-6 or abs(cell[1, 2]) > 1e-6:
        raise SystemExit("the cell must have c along z and a, b in the xy plane")
    c = cell[2, 2]
    zc = a.slab_center if a.slab_center is not None else float(np.mean([s.coords[2] for s in struct]))
    if a.eps_par is not None and a.eps_perp is not None:
        eps_par, eps_perp, eps_src = a.eps_par, a.eps_perp, "given for the slab"
    elif a.eps_cell_par is not None and a.eps_cell_perp is not None:
        c_eps = a.eps_cell_c if a.eps_cell_c is not None else c
        eps_par, eps_perp = D.slab_eps_from_cell(a.eps_cell_par, a.eps_cell_perp, c_eps, a.thickness)
        eps_src = (f"from cell-averaged {a.eps_cell_par:g} / {a.eps_cell_perp:g} computed in a {c_eps:.2f} A cell, "
                   f"thickness {a.thickness:g} A")
    else:
        p.error("give --eps-par/--eps-perp, or --eps-cell-par/--eps-cell-perp")
    diel = D.SlabDielectric(eps_par, eps_perp, zc - a.thickness / 2, zc + a.thickness / 2, smooth=a.smooth)
    z0 = (a.defect_frac[2] * c) if a.defect_frac else zc
    lat_res = D.lattice_correction(cell, a.charge, z0, a.sigma, diel)
    nz = len(chg[2])
    zg, vmod = D.model_potential_z(cell, a.charge, z0, a.sigma, diel, nzgrid=nz)
    dV = chg[2] - bulk[2]
    if a.align_window:
        z1, z2 = sorted(a.align_window)
    else:
        zv = (zc + c / 2) % c                                       # middle of the vacuum
        z1, z2 = zv - 1.0, zv + 1.0
    rel = (zg - z1) % c
    win = rel <= (z2 - z1)
    C = float(np.mean(dV[win] - vmod[win]))
    e_corr = lat_res["E_lat_eV"] + a.charge * C
    res = {**lat_res, "alignment_C_eV": C, "E_corr_eV": e_corr, "q": a.charge, "eps_par": eps_par,
           "eps_perp": eps_perp, "eps_source": eps_src, "thickness_A": a.thickness, "slab_center_A": zc,
           "defect_height_A": z0, "sigma_A": a.sigma, "align_window_A": [z1, z2],
           "align_spread_eV": float(np.std(dV[win] - vmod[win]))}
    print(f"E_lat {lat_res['E_lat_eV']:.4f} eV (E_iso {lat_res['E_iso_eV']:.4f}, E_per {lat_res['E_per_eV']:.4f}); "
          f"alignment C {C:+.4f} eV in {z1:.1f}-{z2:.1f} A; E_corr {e_corr:.4f} eV")
    caveats = [
        "Gaussian model charge in a slab with an anisotropic dielectric profile (eps inside, 1 outside, error-function "
        f"edges of {a.smooth:g} A); E_iso computed directly, not extrapolated (compmattools.defects2d).",
        f"Slab dielectric constants {eps_par:.3g} (in-plane), {eps_perp:.3g} (out-of-plane): {eps_src}. The thickness is "
        "a modelling choice; the out-of-plane value is sensitive to it.",
        f"Alignment: in-plane average of the DFT potential difference minus the model, averaged over z = {z1:.1f}-{z2:.1f} A.",
        "Only the electrostatic finite-size error is corrected; band-edge and image-interaction effects of states "
        "delocalised in the plane are not.",
    ]
    outputs = []
    if not a.no_plot:
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for name, stem in style.variants(a.style, a.out):
            with style.use(name):
                fig, ax = style.figure("single", aspect=0.8)
                ax.axvspan(zc - a.thickness / 2, zc + a.thickness / 2, color=style.FILL, alpha=0.35, lw=0, zorder=0)
                ax.axvspan(z1, z2, color=style.SKY, alpha=0.2, lw=0, zorder=0)
                ax.plot(zg, dV, color=style.INK, label=r"$\Delta V$ (DFT)")
                ax.plot(zg, vmod, color=style.BLUE, ls=(0, (4, 2)), label="model")
                ax.plot(zg, dV - vmod, color=style.VERMILLION, label="difference")
                ax.axhline(C, color=style.VERMILLION, lw=0.7, ls=":")
                ax.set_xlim(0, c)
                ax.set_xlabel("z (Å)")
                ax.set_ylabel("Electron potential energy (eV)")
                ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, fontsize="x-small")
                ax.set_title(f"$E_\\mathrm{{corr}}$ = {e_corr:.3f} eV; grey: slab, blue: alignment window", loc="left",
                             fontsize="x-small", color=style.MUTED)
                outputs += style.save(fig, stem, TOOL_ID, __file__, argv, [a.bulk_pot, a.charged_pot], caveats)
                if not a.show:
                    plt.close(fig)
        if a.show:
            plt.show()
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=res, inputs=[a.bulk_pot, a.charged_pot], assumptions=caveats,
                      argv=argv, outputs=[str(x) for x in outputs])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
