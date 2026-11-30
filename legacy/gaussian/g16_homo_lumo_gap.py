"""HOMO, LUMO and HOMO-LUMO gaps from a Gaussian 16 log file (after the last 'SCF Done').

    python g16_homo_lumo_gap.py molecule.log [--json gap.json]

Alpha gap; for open-shell runs also the beta gap, the overall gap (lowest LUMO minus
highest HOMO) and the two spin-flip gaps. Same quantities and conversion factor
(1 Ha = 27.2114 eV) as the original g16-get-band-gap.sh, which now calls this script.
"""

import argparse
import re
import sys
from pathlib import Path

try:
    from compmattools.provenance import add_json_argument, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import add_json_argument, write_summary

TOOL_ID = "g16_homo_lumo_gap"
HA_TO_EV = 27.2114  # as in the original shell script (CODATA 2018: 27.211386...)
# Gaussian prints eigenvalues as F10.5; large negative values run together ("-10.12345-10.12340"),
# so numbers are matched by their 5 decimals rather than split on spaces.
_NUMBER = re.compile(r"-?\d+\.\d{5}")


def homo_lumo(lines, spin="Alpha"):
    """(HOMO, LUMO) in Hartree for one spin, from the lines after the last 'SCF Done'; None if absent."""
    occ = [l for l in lines if f"{spin}  occ. eigenvalues" in l]
    virt = [l for l in lines if f"{spin} virt. eigenvalues" in l]
    if not occ or not virt:
        return None, None
    homo = float(_NUMBER.findall(occ[-1].split("--", 1)[1])[-1])
    lumo = float(_NUMBER.findall(virt[0].split("--", 1)[1])[0])
    return homo, lumo


def gaps(logfile):
    lines = Path(logfile).read_text(errors="ignore").splitlines()
    scf = [i for i, l in enumerate(lines) if "SCF Done" in l]
    if not scf:
        raise ValueError(f"no 'SCF Done' line in {logfile}")
    after = lines[scf[-1] + 1:]
    r = {}
    for spin in ("Alpha", "Beta"):
        h, l = homo_lumo(after, spin)
        if h is None:
            continue
        r[spin] = {"HOMO_Ha": h, "LUMO_Ha": l, "gap_Ha": l - h,
                   "HOMO_eV": h * HA_TO_EV, "LUMO_eV": l * HA_TO_EV, "gap_eV": (l - h) * HA_TO_EV}
    if "Alpha" not in r:
        raise ValueError("Alpha orbitals not found in log file")
    if "Beta" in r:
        a, b = r["Alpha"], r["Beta"]
        hi, lo = max(a["HOMO_Ha"], b["HOMO_Ha"]), min(a["LUMO_Ha"], b["LUMO_Ha"])
        r["overall"] = {"highest_HOMO_Ha": hi, "lowest_LUMO_Ha": lo, "gap_eV": (lo - hi) * HA_TO_EV}
        r["spin_flip"] = {
            "beta_LUMO_minus_alpha_HOMO_Ha": b["LUMO_Ha"] - a["HOMO_Ha"],
            "beta_LUMO_minus_alpha_HOMO_eV": (b["LUMO_Ha"] - a["HOMO_Ha"]) * HA_TO_EV,
            "alpha_LUMO_minus_beta_HOMO_Ha": a["LUMO_Ha"] - b["HOMO_Ha"],
            "alpha_LUMO_minus_beta_HOMO_eV": (a["LUMO_Ha"] - b["HOMO_Ha"]) * HA_TO_EV,
        }
    return r


def report(r):
    for spin in ("Alpha", "Beta"):
        if spin not in r:
            continue
        x = r[spin]
        print(f"\n{spin} Band Gap:")
        print(f"  HOMO (Ha): {x['HOMO_Ha']:.5f}")
        print(f"  LUMO (Ha): {x['LUMO_Ha']:.5f}")
        print(f"  Gap  (Ha): {x['gap_Ha']:.5f}")
        print(f"  HOMO (eV): {x['HOMO_eV']:.6f}")
        print(f"  LUMO (eV): {x['LUMO_eV']:.6f}")
        print(f"  Gap  (eV): {x['gap_eV']:.6f}")
    if "Beta" not in r:
        print("\nNo Beta orbitals found. Skipping Beta and spin-flip calculations.")
        return
    o, s = r["overall"], r["spin_flip"]
    print("\nOverall HOMO-LUMO Gap:")
    print(f"  Largest HOMO (Ha): {o['highest_HOMO_Ha']:.5f}")
    print(f"  Smallest LUMO (Ha): {o['lowest_LUMO_Ha']:.5f}")
    print(f"  Gap      (eV): {o['gap_eV']:.6f}")
    print("\nSpin-Flip Band Gaps:")
    print("  Beta LUMO - Alpha HOMO:")
    print(f"    Gap (Ha): {s['beta_LUMO_minus_alpha_HOMO_Ha']:.5f}")
    print(f"    Gap (eV): {s['beta_LUMO_minus_alpha_HOMO_eV']:.6f}")
    print("\n  Alpha LUMO - Beta HOMO:")
    print(f"    Gap (Ha): {s['alpha_LUMO_minus_beta_HOMO_Ha']:.5f}")
    print(f"    Gap (eV): {s['alpha_LUMO_minus_beta_HOMO_eV']:.6f}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("logfile", help="Gaussian 16 log file")
    add_json_argument(p)
    a = p.parse_args(argv)
    try:
        r = gaps(a.logfile)
    except ValueError as e:
        print(f"Error: {e}. Cannot proceed.")
        return 1
    report(r)
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=r, inputs=[a.logfile],
                      assumptions=["Orbital energies printed after the last 'SCF Done' line (final geometry).",
                                   "HOMO = last occupied eigenvalue, LUMO = first virtual eigenvalue of each spin.",
                                   "Kohn-Sham/Hartree-Fock orbital gaps, not optical or fundamental gaps.",
                                   f"1 Ha = {HA_TO_EV} eV, as in the original script."],
                      argv=argv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
