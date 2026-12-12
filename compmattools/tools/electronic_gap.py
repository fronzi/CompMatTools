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

from .. import io
from ..provenance import add_json_argument, write_summary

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
        "per_spin": ed["per_spin"], "notes": ev.notes, "warnings": ev.warnings,
    }


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("files", nargs="*", help="output files (any mix of codes)")
    p.add_argument("--code", choices=io.CODES, default=io.default_code(), help="force the code for all files (default: detect)")
    p.add_argument("--recursive", metavar="DIR", help="also collect every output of --code below DIR (needs --code)")
    p.add_argument("--csv", help="write file, gap_eV, HOMO_or_VBM_eV, LUMO_or_CBM_eV, direct gap (one row per file)")
    add_json_argument(p)
    a = p.parse_args(argv)
    files = list(a.files)
    if a.recursive:
        if not a.code:
            p.error("--recursive needs --code")
        files += [str(x) for x in io.find_outputs(a.recursive, a.code)]
    if not files:
        p.error("no input files")

    results, failed = [], []
    for f in files:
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
        for w in r["warnings"]:
            print(f"    WARNING: {w}")
    if a.csv:
        import csv

        with open(a.csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["file", "code", "gap_eV", "HOMO_or_VBM_eV", "LUMO_or_CBM_eV", "direct_gap_eV_spin1"])
            for r in results:
                w.writerow([r["file"], r["code"], r["gap_eV"], r["HOMO_or_VBM_eV"], r["LUMO_or_CBM_eV"],
                            r["per_spin"][0]["direct_gap_eV"]])
        from ..provenance import write_provenance
        write_provenance(a.csv, TOOL_ID, __file__, argv, [r["file"] for r in results])
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results={"gaps": results, "failed": failed},
                      inputs=[r["file"] for r in results], assumptions=ASSUMPTIONS, argv=argv)
    return 1 if failed and not results else 0


if __name__ == "__main__":
    raise SystemExit(main())
