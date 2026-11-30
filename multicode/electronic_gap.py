"""Band gap / HOMO-LUMO gap from VASP, Quantum ESPRESSO, SIESTA, ORCA or Gaussian 16 output.

    python electronic_gap.py vasprun.xml pw.out siesta.EIG molecule.out molecule.log [--json gaps.json]

The code is detected from each file (or set with --code). Reports, per spin and overall,
the highest occupied and lowest unoccupied level, the gap and (periodic codes) the
smallest direct gap on the sampled k-points.

Accepted files: VASP vasprun.xml, OUTCAR or EIGENVAL; QE pw.x output; SIESTA <label>.EIG
(with <label>.KP next to it for k-point weights); ORCA output; Gaussian 16 log.
"""

import argparse
import sys
from pathlib import Path

try:
    import compmattools  # noqa: F401
    from compmattools import io
    from compmattools.provenance import add_json_argument, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import io
    from compmattools.provenance import add_json_argument, write_summary

TOOL_ID = "electronic_gap"

ASSUMPTIONS = [
    "Kohn-Sham (or Hartree-Fock) eigenvalue gaps of the functional used; not quasiparticle or optical gaps.",
    "Periodic codes: the gap is taken over the k-points present in the file; on a uniform grid it can exceed the true gap.",
    "Occupied states: from the occupations in the file when present (> 0.5 per spin channel), otherwise E <= E_F. QE pw.x output and SIESTA .EIG use E_F.",
    "Spin-orbit SIESTA runs (.EIG with 8 Hamiltonian components) are read as one spinor channel.",
]


def gap_report(path, code=None):
    ev = io.read_eigenvalues(path, code)
    ed = ev.edges()
    return {
        "code": ev.code, "file": str(path), "molecular": ev.molecular,
        "n_spin": ev.nspin, "n_kpoints": int(ev.energies.shape[1]), "n_bands": int(ev.energies.shape[2]),
        "E_F_eV": ev.efermi,
        "HOMO_or_VBM_eV": ed.get("HOMO_eV"), "LUMO_or_CBM_eV": ed.get("LUMO_eV"), "gap_eV": ed.get("gap_eV"),
        "per_spin": ed["per_spin"], "notes": ev.notes,
    }


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("files", nargs="+", help="output files (any mix of codes)")
    p.add_argument("--code", choices=io.CODES, help="force the code for all files (default: detect)")
    add_json_argument(p)
    a = p.parse_args(argv)

    results, failed = [], []
    for f in a.files:
        try:
            r = gap_report(f, a.code)
        except Exception as e:  # report and continue with the other files
            print(f"{f}: ERROR {type(e).__name__}: {e}")
            failed.append({"file": f, "error": f"{type(e).__name__}: {e}"})
            continue
        results.append(r)
        hl = "HOMO/LUMO" if r["molecular"] else "VBM/CBM"
        fmt = lambda v: "n/a" if v is None else f"{v:.4f}"
        print(f"{f} [{r['code']}]: gap {fmt(r['gap_eV'])} eV; {hl} {fmt(r['HOMO_or_VBM_eV'])} / {fmt(r['LUMO_or_CBM_eV'])} eV")
        if r["gap_eV"] is None:
            print("    no empty states in the file, so no gap")
        if r["n_spin"] == 2:
            for s, x in zip(("up", "down"), r["per_spin"]):
                print(f"    spin {s}: gap {fmt(x['gap_eV'])} eV" + ("" if r["molecular"] else f" (direct {fmt(x['direct_gap_eV'])} eV)"))
        elif not r["molecular"] and r["gap_eV"] is not None:
            print(f"    smallest direct gap {fmt(r['per_spin'][0]['direct_gap_eV'])} eV")
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results={"gaps": results, "failed": failed},
                      inputs=[r["file"] for r in results], assumptions=ASSUMPTIONS, argv=argv)
    return 1 if failed and not results else 0


if __name__ == "__main__":
    raise SystemExit(main())
