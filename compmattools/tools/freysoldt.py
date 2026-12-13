"""Charge transition level eps(0/q) of a defect with the Freysoldt (FNV) finite-size correction,
for VASP, Quantum ESPRESSO, SIESTA and CP2K.

Any code (engine pymatgen-analysis-defects):

    python freysoldt.py --bulk-out BULK_OUT --neutral-out Q0_OUT --charged-out Q_OUT \
        --bulk-pot BULK_POT --charged-pot Q_POT --charge -1 --dielectric 5.7 [--potential-unit Ry]

  *_OUT: outputs with the total energy (VASP vasprun.xml/OUTCAR, QE pw.x output, SIESTA .out, CP2K output);
  the bulk VBM is read from --vbm-from (default: BULK_OUT).
  *_POT: electrostatic potential on the grid: VASP LOCPOT, or a cube file (QE pp.x plot_num = 11,
  SIESTA VH via grid2cube, CP2K V_HARTREE_CUBE: --potential-unit Ha, sign +1). Cube potentials need --potential-unit (eV, Ry or Ha) and must be the
  potential energy of an electron (the sign convention of VASP's LOCPOT); --potential-sign -1 flips it.

VASP with doped (the original NV workflow):

    python freysoldt.py --bulk BULK_DIR --neutral NV0_DIR --charged NVm_DIR --dielectric 5.7

eps(0/q) = [E(0) - E(q) - E_corr(q)] / q - E_VBM(bulk), in eV above the bulk VBM
(for q = -1: E(q) + E_corr(q) - E(0) - E_VBM).
"""

import argparse
import sys
from pathlib import Path

import numpy as np

from .. import style
from ..provenance import add_json_argument, write_summary
TOOL_ID = "freysoldt_nv"


# ---------------------------------------------------------------------------
# Monkey patch for doped structure-matcher issue (NV center compatibility)
# ---------------------------------------------------------------------------
def _patched_get_species(composition_diff, el_change):
    try:
        return next(el for el, amt in composition_diff.items() if amt == el_change)
    except StopIteration:
        pass
    if el_change < 0:
        return min(composition_diff, key=lambda el: composition_diff[el])
    else:
        return max(composition_diff, key=lambda el: composition_diff[el])


def apply_doped_patch():
    import doped.utils.parsing as _doped_parsing

    _doped_parsing._get_species_from_composition_diff = _patched_get_species
    print("Monkey-patch applied: doped structure-matcher fixed.")


def transition_level(bulk_path, nv0_path, nvm_path, dielectric):
    """Returns (results dict in eV, matplotlib figure or None)."""
    from pymatgen.io.vasp.outputs import Vasprun, Locpot

    apply_doped_patch()
    from doped.analysis import DefectParser

    # 1. Parse bulk
    bulk_vr = Vasprun(f"{bulk_path}/vasprun.xml")
    E_bulk = bulk_vr.final_energy

    band_gap, cbm, vbm, is_direct = bulk_vr.eigenvalue_band_properties

    print("\n--- Bulk properties ---")
    print(f"VBM:  {vbm:.6f} eV")
    print(f"CBM:  {cbm:.6f} eV")
    print(f"Gap:  {band_gap:.6f} eV")
    print(f"Direct gap: {is_direct}")

    # 2. Parse NV0
    print("\nParsing NV0 (q=0)...")
    nv0_entry = DefectParser.from_paths(
        defect_path=nv0_path,
        bulk_path=bulk_path,
        dielectric=dielectric,
        charge_state=0,
        skip_corrections=True,
    ).defect_entry

    E_nv0 = nv0_entry.sc_entry.energy

    print(f"NV0 energy: {E_nv0:.6f} eV")

    # 3. Parse NV-
    print("\nParsing NV- (q=-1)...")
    nvm_entry = DefectParser.from_paths(
        defect_path=nvm_path,
        bulk_path=bulk_path,
        dielectric=dielectric,
        charge_state=-1,
        skip_corrections=True,
    ).defect_entry

    E_nvm = nvm_entry.sc_entry.energy

    print(f"NV- energy: {E_nvm:.6f} eV")

    # 4. Load LOCPOTs and apply Freysoldt correction
    print("\nLoading LOCPOT files...")
    bulk_locpot = Locpot.from_file(f"{bulk_path}/LOCPOT")
    nvm_locpot  = Locpot.from_file(f"{nvm_path}/LOCPOT")

    print("Applying Freysoldt correction...")
    correction, fig = nvm_entry.get_freysoldt_correction(
        dielectric=dielectric,
        defect_locpot=nvm_locpot,
        bulk_locpot=bulk_locpot,
        plot=True,  # as in the original; doped then returns (correction, figure)
    )

    E_corr = correction.correction_energy

    print(f"Freysoldt correction: {E_corr:.6f} eV")

    # 5. Raw energy differences
    print("\n--- Energy differences ---")
    print(f"NV0 - bulk: {E_nv0 - E_bulk:.6f} eV")
    print(f"NV- - bulk: {E_nvm - E_bulk:.6f} eV")

    # 6. Charge transition level eps(0/-)
    # First compute absolute Fermi level (relative to VASP internal reference),
    # then convert to "above VBM" by subtracting the bulk VBM.
    epsilon_abs = (E_nvm + E_corr) - E_nv0          # absolute reference (VASP zero)
    epsilon_0m  = epsilon_abs - vbm                 # relative to VBM

    print("\n--- Charge Transition Level eps(0/-) ---")
    print(f"eps_abs (VASP ref): {epsilon_abs:.6f} eV")
    print(f"eps(0/-) above VBM: {epsilon_0m:.6f} eV")
    print(f"As % of gap: {epsilon_0m / band_gap * 100:.2f} %")

    inside = bool(0 < epsilon_0m < band_gap)
    if inside:
        print("eps(0/-) lies inside the band gap")
    else:
        print("WARNING: eps(0/-) outside band gap -> check alignment / convergence")

    # 7. Optional: print KS HOMO-LUMO gap
    print("\n--- Sanity check ---")
    print(f"Kohn-Sham gap: {band_gap:.6f} eV")

    results = {
        "E_bulk_eV": E_bulk, "E_q0_eV": E_nv0, "E_qm1_eV": E_nvm,
        "VBM_bulk_eV": vbm, "CBM_bulk_eV": cbm, "gap_KS_bulk_eV": band_gap, "gap_direct": bool(is_direct),
        "E_corr_Freysoldt_qm1_eV": E_corr,
        "epsilon_0m_abs_eV": epsilon_abs, "epsilon_0m_above_VBM_eV": epsilon_0m,
        "epsilon_0m_fraction_of_gap": epsilon_0m / band_gap, "epsilon_inside_gap": inside,
        "dielectric_constant": dielectric,
    }
    return results, fig


# ----------------------------------------------------------------------------- any periodic code


RY_EV, HA_EV = 13.605693122994, 27.211386245988  # CODATA 2018


def planar_averages(path, unit=None, sign=1.0):
    """Planar averages (eV) of a potential along the three lattice axes, the lattice and the structure.
    VASP LOCPOT (eV) or a cube file in `unit` (eV, Ry, Ha)."""
    from pymatgen.core import Lattice

    p = Path(path)
    if p.suffix.lower() in (".cube", ".cub"):
        if unit not in ("eV", "Ry", "Ha"):
            raise ValueError(f"{path}: give --potential-unit (eV, Ry or Ha) for cube potentials")
        from ..io import read_cube
        from ..structures import to_pymatgen

        data, atoms = read_cube(p)
        data = np.asarray(data) * {"eV": 1.0, "Ry": RY_EV, "Ha": HA_EV}[unit] * sign
        lattice, structure = Lattice(atoms.cell), to_pymatgen(atoms)
    else:
        from pymatgen.io.vasp.outputs import Locpot

        loc = Locpot.from_file(str(p))
        data = loc.data["total"] * sign
        lattice, structure = loc.structure.lattice, loc.structure
    avgs = {0: data.mean(axis=(1, 2)), 1: data.mean(axis=(0, 2)), 2: data.mean(axis=(0, 1))}
    return avgs, lattice, structure


def total_energy(path):
    from ..structures import read_structure

    if str(path).endswith(".out") and "Siesta" in Path(path).read_text(errors="ignore")[:20000]:
        from ase.io.siesta_output import OutputReader

        return OutputReader(prefix=Path(path).name[:-4], directory=Path(path).parent).read_energy()["energy"]
    from .. import io

    try:
        code = io.detect_code(path)
    except ValueError:
        code = None
    if code in ("cp2k", "abinit"):
        import re

        text = Path(path).read_text(errors="ignore")
        if code == "cp2k":
            m = re.findall(r"ENERGY\| Total FORCE_EVAL \( \w+ \) energy \[(?:hartree|a\.u\.)\]\s+([-\d.Ee+]+)", text)
        else:  # ABINIT: etotal of the outvars echo (last dataset)
            from ..adapters.abinit import _var, outvars

            m = [_var(outvars(text), "etotal", None)[0]]
        if not m:
            raise ValueError(f"no total energy in {path}")
        return float(m[-1]) * io.HARTREE_EV
    return read_structure(path).get_potential_energy()


def transition_level_any(bulk_out, neutral_out, charged_out, bulk_pot, charged_pot, q, dielectric,
                         vbm_from=None, unit=None, sign=1.0, defect_frac=None):
    """eps(0/q) with the FNV correction of pymatgen-analysis-defects; returns (results in eV, plot data)."""
    from pymatgen.analysis.defects.corrections.freysoldt import get_freysoldt_correction

    from .. import io as cio

    bulk_avg, lattice, bulk_struct = planar_averages(bulk_pot, unit, sign)
    def_avg, lattice_d, def_struct = planar_averages(charged_pot, unit, sign)
    if defect_frac is None:
        from pymatgen.analysis.defects.finder import DefectSiteFinder

        defect_frac = DefectSiteFinder().get_defect_fpos(defect_structure=def_struct, base_structure=bulk_struct)
    corr = get_freysoldt_correction(q, dielectric, def_avg, bulk_avg, defect_frac_coords=np.asarray(defect_frac),
                                    lattice=lattice_d)
    E_b, E_0, E_q = total_energy(bulk_out), total_energy(neutral_out), total_energy(charged_out)
    ev = cio.read_eigenvalues(vbm_from or bulk_out)
    ed = ev.edges()
    vbm = ed["HOMO_eV"]
    gap = ed.get("gap_eV")
    E_corr = float(corr.correction_energy)
    eps = (E_0 - E_q - E_corr) / q - vbm
    res = {"charge": q, "E_bulk_eV": E_b, "E_q0_eV": E_0, f"E_q{q:+d}_eV": E_q, "VBM_bulk_eV": vbm,
           "gap_KS_bulk_eV": gap, "E_corr_FNV_eV": E_corr,
           "E_corr_electrostatic_eV": float(corr.metadata["electrostatic"]),
           "E_corr_alignment_eV": float(corr.metadata["potential"]),
           "alignment_per_axis_eV": {int(k): float(v) for k, v in corr.metadata["alignments"].items()},
           "defect_frac_coords": [float(x) for x in defect_frac], "dielectric_constant": dielectric,
           f"epsilon_0/{q:+d}_above_VBM_eV": eps,
           "epsilon_inside_gap": None if gap is None else bool(0 < eps < gap)}
    return res, corr.metadata["plot_data"]


def plot_alignment(plot_data, q):
    """Three panels (lattice axes a, b, c): DFT potential difference, FNV model, short-range part and
    the sampling region of the alignment."""
    fig, axes = style.figure("double", aspect=0.32, ncols=3, sharey=True)
    for k, ax in enumerate(axes):
        d = plot_data[k]["pot_plot_data"]
        x = np.asarray(d["x"])
        ax.plot(x, d["dft_diff"], color=style.INK, label=r"$\Delta V$ (DFT)")
        ax.plot(x, d["Vr"], color=style.BLUE, ls=(0, (4, 2)), label="model (long range)")
        ax.plot(x, d["short_range"], color=style.VERMILLION, label="short range")
        i0, i1 = d["check"]
        ax.axvspan(x[max(i0, 0)], x[min(i1, len(x) - 1)], color=style.FILL, alpha=0.6, lw=0)
        ax.axhline(d["shift"], color=style.VERMILLION, lw=0.7, ls=(0, (1, 1.5)))
        ax.set_xlabel(f"Position along {'abc'[k]} (Å)")
        ax.set_title(f"{'abc'[k]}: C = {d['shift']:.3f} eV", loc="left", fontsize="small")
    axes[0].set_ylabel("Potential (eV)")
    axes[0].legend(loc="best", fontsize="x-small")
    return fig


ASSUMPTIONS = [
    "eps(0/-) = E(q=-1) + E_corr(q=-1) - E(q=0) - E_VBM(bulk); only the charged state is corrected (the neutral needs none).",
    "E_VBM is the bulk Kohn-Sham VBM from vasprun.xml eigenvalues (no separate VBM alignment beyond the FNV potential alignment inside E_corr).",
    "Isotropic scalar dielectric constant as given by --dielectric.",
    "A private doped function (_get_species_from_composition_diff) is replaced at run time; this depends on the installed doped version.",
    "Kohn-Sham band gap of the functional used; not a quasiparticle gap.",
]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bulk", help="doped engine (VASP): bulk calculation directory (vasprun.xml, LOCPOT)")
    p.add_argument("--neutral", help="doped engine (VASP): q = 0 defect directory (vasprun.xml)")
    p.add_argument("--charged", help="doped engine (VASP): q = -1 defect directory (vasprun.xml, LOCPOT)")
    p.add_argument("--bulk-out", help="any code: bulk output with the total energy")
    p.add_argument("--neutral-out", help="any code: q = 0 defect output")
    p.add_argument("--charged-out", help="any code: charged defect output")
    p.add_argument("--bulk-pot", help="any code: bulk potential (LOCPOT or cube)")
    p.add_argument("--charged-pot", help="any code: charged defect potential (LOCPOT or cube)")
    p.add_argument("--vbm-from", help="file with the bulk eigenvalues (default: --bulk-out)")
    p.add_argument("--charge", type=int, default=-1, help="charge state q of the charged defect (default -1)")
    p.add_argument("--potential-unit", choices=["eV", "Ry", "Ha"], help="unit of cube potentials")
    p.add_argument("--potential-sign", type=float, default=1.0, choices=[1.0, -1.0],
                   help="-1 if the cube holds the electrostatic potential rather than the electron's potential energy")
    p.add_argument("--defect-frac", nargs=3, type=float, help="fractional coordinates of the defect (default: found by "
                   "comparing the two structures)")
    p.add_argument("--code", choices=["vasp", "qe", "siesta"], default=None, help="(informational)")
    p.add_argument("--dielectric", type=float, required=True,
                   help="static dielectric constant (the original script used 5.7 for diamond)")
    p.add_argument("--out", default="freysoldt_correction_NVm", help="figure stem (default freysoldt_correction_NVm)")
    p.add_argument("--no-plot", action="store_true", help="do not save the correction plot")
    p.add_argument("--style", choices=list(style.STYLES), default="editorial")
    add_json_argument(p)
    a = p.parse_args(argv)
    if a.bulk_out:
        return main_any(a, argv)
    if not (a.bulk and a.neutral and a.charged):
        p.error("give either --bulk/--neutral/--charged (VASP with doped) or --bulk-out/--neutral-out/--charged-out "
                "with --bulk-pot/--charged-pot (any code)")

    import matplotlib
    matplotlib.use("Agg")

    with style.use(a.style):  # doped draws the figure; the shared rc settings apply to it
        results, fig = transition_level(a.bulk, a.neutral, a.charged, a.dielectric)
    inputs = [f"{a.bulk}/vasprun.xml", f"{a.neutral}/vasprun.xml", f"{a.charged}/vasprun.xml",
              f"{a.bulk}/LOCPOT", f"{a.charged}/LOCPOT"]
    outputs = []
    if fig is not None and not a.no_plot:
        with style.use(a.style):
            outputs = style.save(fig, a.out, TOOL_ID, __file__, argv, inputs,
                                 ["Planar-averaged electrostatic potential difference and FNV alignment as drawn by doped.",
                                  f"Isotropic dielectric constant {a.dielectric}; charge state -1 only."] + ASSUMPTIONS)
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=results, inputs=inputs,
                      assumptions=ASSUMPTIONS, argv=argv, outputs=outputs)
    return 0


def main_any(a, argv):
    import matplotlib
    matplotlib.use("Agg")
    res, plot_data = transition_level_any(a.bulk_out, a.neutral_out, a.charged_out, a.bulk_pot, a.charged_pot,
                                          a.charge, a.dielectric, a.vbm_from, a.potential_unit, a.potential_sign,
                                          a.defect_frac)
    q = a.charge
    for k, v in res.items():
        print(f"{k:32s} {v}")
    inputs = [x for x in (a.bulk_out, a.neutral_out, a.charged_out, a.bulk_pot, a.charged_pot, a.vbm_from) if x]
    caveats = [f"FNV correction (Freysoldt, Neugebauer, Van de Walle 2009) from pymatgen-analysis-defects: Gaussian "
               f"model charge (1 Bohr), isotropic dielectric constant {a.dielectric}, alignment averaged over the three axes.",
               f"eps(0/{q:+d}) = [E(0) - E(q) - E_corr(q)] / q - E_VBM(bulk); E_VBM is the bulk Kohn-Sham VBM.",
               "Potentials: " + ("VASP LOCPOT (eV)" if not a.potential_unit else
                                 f"cube files in {a.potential_unit}, sign {a.potential_sign:+g} (electron potential energy)") + ".",
               "Kohn-Sham band gap of the functional used; not a quasiparticle gap."]
    outputs = []
    if not a.no_plot:
        with style.use(a.style):
            outputs = style.save(plot_alignment(plot_data, q), a.out, TOOL_ID, __file__, argv, inputs, caveats)
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=res, inputs=inputs, assumptions=caveats, argv=argv,
                      outputs=outputs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
