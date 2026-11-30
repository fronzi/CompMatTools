"""Charge transition level eps(0/-) of a defect (written for NV in diamond) with the
Freysoldt (FNV) correction from doped.

    python freysoldt_correction.py --bulk BULK_DIR --neutral NV0_DIR --charged NVm_DIR \
        --dielectric 5.7 [--json nv.json] [--no-plot]

Each directory holds vasprun.xml; BULK_DIR and NVm_DIR also hold LOCPOT.
eps(0/-) = E(q=-1) + E_corr(q=-1) - E(q=0) - E_VBM(bulk), in eV above the bulk VBM.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

try:
    from compmattools import style
    from compmattools.provenance import add_json_argument, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import style
    from compmattools.provenance import add_json_argument, write_summary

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


ASSUMPTIONS = [
    "eps(0/-) = E(q=-1) + E_corr(q=-1) - E(q=0) - E_VBM(bulk); only the charged state is corrected (the neutral needs none).",
    "E_VBM is the bulk Kohn-Sham VBM from vasprun.xml eigenvalues (no separate VBM alignment beyond the FNV potential alignment inside E_corr).",
    "Isotropic scalar dielectric constant as given by --dielectric.",
    "A private doped function (_get_species_from_composition_diff) is replaced at run time; this depends on the installed doped version.",
    "Kohn-Sham band gap of the functional used; not a quasiparticle gap.",
]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bulk", required=True, help="bulk calculation directory (vasprun.xml, LOCPOT)")
    p.add_argument("--neutral", required=True, help="q = 0 defect directory (vasprun.xml)")
    p.add_argument("--charged", required=True, help="q = -1 defect directory (vasprun.xml, LOCPOT)")
    p.add_argument("--dielectric", type=float, required=True,
                   help="static dielectric constant (the original script used 5.7 for diamond)")
    p.add_argument("--out", default="freysoldt_correction_NVm", help="figure stem (default freysoldt_correction_NVm)")
    p.add_argument("--no-plot", action="store_true", help="do not save the correction plot")
    p.add_argument("--style", choices=list(style.STYLES), default="editorial")
    add_json_argument(p)
    a = p.parse_args(argv)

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


if __name__ == "__main__":
    raise SystemExit(main())
