"""Collect the band gap of every vasprun.xml below a directory into a CSV.

    python BandGap_collect_save.py [ROOT] [--out band_gaps.csv] [--json gaps.json]
"""
import argparse
import os
import csv
import sys
from pathlib import Path

from pymatgen.io.vasp.outputs import Vasprun

try:
    from compmattools.provenance import add_json_argument, write_provenance, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import add_json_argument, write_provenance, write_summary

TOOL_ID = "bandgap_collect"

ASSUMPTIONS = [
    "Kohn-Sham gap of the functional used, from pymatgen BandStructure.get_band_gap() on the k-points present in each vasprun.xml; for a uniform grid it is the minimum over the sampled k-points, not the true gap.",
    "Spin-polarised runs: the gap reported by get_band_gap() over both spin channels.",
    "Files that fail to parse are listed under 'failed' and left out of the CSV.",
]


# Function to extract band gap
def extract_band_gap(vasprun_path):
    try:
        vasprun = Vasprun(vasprun_path)
        band_structure = vasprun.get_band_structure()
        band_gap = band_structure.get_band_gap()
        return band_gap
    except Exception as e:
        print(f"Error parsing {vasprun_path}: {e}")
        return None  # or appropriate default value/error indicator


def collect(working_dir='.'):
    """Returns ([[directory, gap_eV, direct], ...], [failed paths], [parsed paths])."""
    band_gaps, failed, parsed = [], [], []
    for subdir, dirs, files in sorted(os.walk(working_dir)):
        for file in files:
            if file == 'vasprun.xml':
                file_path = os.path.join(subdir, file)
                band_gap_info = extract_band_gap(file_path)
                if band_gap_info is not None:
                    band_gaps.append([subdir, band_gap_info['energy'], band_gap_info['direct']])
                    parsed.append(file_path)
                else:
                    failed.append(file_path)
    return band_gaps, failed, parsed


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("root", nargs="?", default=".", help="directory to search (default: current directory)")
    p.add_argument("--out", default="band_gaps.csv", help="CSV file to write (default band_gaps.csv)")
    add_json_argument(p)
    a = p.parse_args(argv)

    band_gaps, failed, parsed = collect(a.root)

    # Write band gaps to CSV file
    with open(a.out, mode='w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['Directory', 'Band Gap (eV)', 'Direct'])
        writer.writerows(band_gaps)
    write_provenance(a.out, TOOL_ID, __file__, argv, parsed)
    print(f"Band gap data written to {a.out}")

    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__,
                      results={"gaps": [{"directory": d, "gap_eV": g, "direct": bool(x)} for d, g, x in band_gaps],
                               "failed": failed},
                      inputs=parsed, assumptions=ASSUMPTIONS, argv=argv, outputs=[a.out])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
