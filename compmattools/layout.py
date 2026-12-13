"""The analyses offered for every code, and the per-code folders generated from them.

Each analysis is implemented once, in compmattools/tools/<module>.py. The folders vasp/, qe/,
siesta/, orca/ and gaussian/ hold one small entry script per analysis, with the same file name in
every folder; each script presets the code (COMPMATTOOLS_CODE) and calls the shared module.
Where an analysis does not exist for a code, the folder README says why, instead of offering an
empty script.

    python -m compmattools.layout          # regenerate the per-code folders and their READMEs
"""

from __future__ import annotations

from pathlib import Path

CODES = {"vasp": "VASP", "qe": "Quantum ESPRESSO", "siesta": "SIESTA", "orca": "ORCA", "gaussian": "Gaussian 16"}
PERIODIC = ("vasp", "qe", "siesta")
MOLECULAR = ("orca", "gaussian")
ALL = tuple(CODES)

NO_CELL = "molecular code: no periodic cell"

# script name -> (module, catalogue id, title, supported codes, {code: reason it is not available})
ANALYSES = {
    "gap": ("electronic_gap", "electronic_gap", "Band gap / HOMO-LUMO gap (one file, many files, or a whole tree)", ALL, {}),
    "dos": ("dos_plot", "dos_plot", "Density of states, total and projected; overlap integrals of projections", ALL, {}),
    "bands": ("band_structure", "band_structure", "Band structure, overlays of several runs, DOS side panel", PERIODIC,
              {c: "molecular code: no k-points, so no band structure; use levels.py" for c in MOLECULAR}),
    "levels": ("energy_levels", "energy_levels", "Kohn-Sham / orbital level diagram (defect levels with --reference bulk-VBM)", ALL, {}),
    "vibrations": ("vibrational_spectrum", "vibrational_spectrum", "IR (and Raman) spectrum", ("vasp", "qe", "orca", "gaussian"),
                   {"siesta": "SIESTA's vibra writes frequencies and modes but no IR intensities; no reader here"}),
    "thermochemistry": ("thermal_properties", "phonopy_thermal_compare",
                        "Thermal properties: phonopy F, S, Cv, E (periodic) or the program's thermochemistry (molecules)", ALL, {}),
    "charge_partition": ("charge_count", "charge_count", "Electrons on each side of a plane (CHGCAR or density cube)", ALL, {}),
    "charge_transfer": ("charge_transfer", "charge_transfer", "Charge transfer between two fragments (CHGCAR or density cubes)", ALL, {}),
    "elastic": ("elastic_properties", "elastic_properties",
                "Elastic tensor and moduli (VASP IBRION = 6 OUTCAR, or stress-strain fit for any periodic code)", PERIODIC,
                {c: NO_CELL for c in MOLECULAR}),
    "vacf": ("vacf_from_md", "vacf_from_md", "Velocity autocorrelation from an MD trajectory", ("vasp", "qe", "siesta", "orca"),
             {"gaussian": "no reader for Gaussian ADMP/BOMD trajectories (ASE has none)"}),
    "diffusion": ("diffusion_green_kubo", "diffusion_green_kubo", "Diffusion coefficient from the VACF (Green-Kubo)",
                  ("vasp", "qe", "siesta", "orca"), {"gaussian": "no VACF source: see vacf"}),
    "huang_rhys": ("huang_rhys", "huang_rhys", "Huang-Rhys factors (energy, displacement and mode-resolved methods)", ALL, {}),
    "lineshape": ("pl_lineshape", "pl_lineshape", "Photoluminescence / absorption line shape from Huang-Rhys factors (generating function)", ALL, {}),
    "defect_2d": ("charged_defect_2d", "charged_defect_2d", "Charged-defect correction for slabs and 2D materials (dielectric profile)", PERIODIC,
                  {c: "molecular code: no periodic images, so no finite-size correction" for c in MOLECULAR}),
    "efnv": ("efnv", "efnv", "Charged-defect correction, extended FNV (Kumagai-Oba) from atomic-site potentials", ("vasp",),
             {"qe": "pw.x does not print atomic-site potentials; use freysoldt.py (planar averages of pp.x cubes)",
              "siesta": "SIESTA does not print atomic-site potentials; use freysoldt.py (planar averages of cubes)",
              "orca": "molecular code: no periodic images, so no finite-size correction",
              "gaussian": "molecular code: no periodic images, so no finite-size correction"}),
    "freysoldt": ("freysoldt", "freysoldt_nv", "Charge-transition level with the Freysoldt (FNV) correction", PERIODIC,
                  {"orca": "molecular code: no periodic images, so no finite-size correction",
                   "gaussian": "molecular code: no periodic images, so no finite-size correction"}),
    "orbitals": ("orbital_cubes", "orbital_cubes", "Orbital / band wavefunctions as volumetric files (inputs for the code's post-processor)", ALL, {}),
    "defect_c3v": ("c3v_defects", "c3v_defects", "Substitutions and vacancies around a supercell centre (C3v-type defects)", PERIODIC,
                   {c: NO_CELL for c in MOLECULAR}),
    "layer_distances": ("layer_distances", "poscar_layer_distances", "Distances within each atomic layer", PERIODIC,
                        {c: NO_CELL + " (layers are defined in a slab)" for c in MOLECULAR}),
    "bilayer_info": ("bilayer_info", "bilayer_info", "Vacuum, bilayer thickness and interlayer distance of a slab", PERIODIC,
                     {c: NO_CELL for c in MOLECULAR}),
    "bilayers": ("bilayers", "generate_bilayers", "Commensurate bilayer supercells (ZSL)", PERIODIC, {c: NO_CELL for c in MOLECULAR}),
    "bond_histograms": ("bond_histograms", "bond_angle_histograms", "Bond-length and bond-angle histograms", ALL, {}),
    "chem_groups": ("chem_groups", "chem_group_count", "Chemical groups (OH, CH, CH2, CH3, CH4, water)", ALL, {}),
    "structure_grid": ("structure_grid", "generate_structure_grid", "Grid of two-atom cells over lattice constants", PERIODIC,
                       {c: NO_CELL for c in MOLECULAR}),
    "timings": ("run_timings", "run_timings", "Wall time and cores of runs, as a CSV for the HPC speed-up scripts", ALL, {}),
}

WRAPPER = '''#!/usr/bin/env python3
"""{title} - {codename} entry point.

The same analysis exists for every code; the implementation is compmattools/tools/{module}.py.
Run with --help. Generated by compmattools.layout: edit the module, not this file.
"""
import os
import sys
from pathlib import Path

os.environ.setdefault("COMPMATTOOLS_CODE", "{code}")
try:
    from compmattools.tools import {module} as tool
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.tools import {module} as tool

if __name__ == "__main__":
    raise SystemExit(tool.main(sys.argv[1:]))
'''

ACCEPTS = {
    "vasp": "vasprun.xml(.gz), OUTCAR, EIGENVAL, CHGCAR, POSCAR/CONTCAR, XDATCAR",
    "qe": "pw.x input and output, projwfc.x *.pdos_atm#* files, dynmat.x output, pp.x density cubes",
    "siesta": "<label>.EIG (+ .KP), .bands, .PDOS, .XV / .STRUCT_OUT, .out, .ANI, density cubes",
    "orca": "output (.out), MD trajectory (.xyz), orca_plot cubes",
    "gaussian": "log / out (pop=full for projected DOS), cubegen cubes",
}


def wrapper_text(script, code):
    module, _, title, _, _ = ANALYSES[script]
    return WRAPPER.format(title=title, codename=CODES[code], module=module, code=code)


def readme_text(code):
    rows = ["| Script | Analysis |", "|---|---|"]
    na = ["| Analysis | Why not for this code |", "|---|---|"]
    for script, (module, tid, title, codes, reasons) in ANALYSES.items():
        if code in codes:
            rows.append(f"| [`{script}.py`]({script}.py) | {title} |")
        else:
            na.append(f"| {title} | {reasons.get(code, 'not available')} |")
    out = [f"# {CODES[code]}", "",
           f"The analyses of this library for {CODES[code]}. Every code folder has the same scripts with the same "
           "names; each one calls the shared implementation in `compmattools/tools/` with this code preset. "
           "Run any script with `--help`.", "",
           f"Files read: {ACCEPTS[code]}.", "", *rows, ""]
    if len(na) > 2:
        out += ["Not available for this code, and why:", "", *na, ""]
    out += ["Generated by `python -m compmattools.layout`; edit `compmattools/layout.py`, not this file.", ""]
    return "\n".join(out)


def expected_files(root="."):
    root = Path(root)
    files = {}
    for code in CODES:
        for script, (_, _, _, codes, _) in ANALYSES.items():
            if code in codes:
                files[root / code / f"{script}.py"] = wrapper_text(script, code)
        files[root / code / "README.md"] = readme_text(code)
    return files


def generate(root="."):
    for path, text in expected_files(root).items():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        if path.suffix == ".py":
            path.chmod(0o755)
    return sorted(expected_files(root))


def matrix():
    """{analysis title: {code: script path or 'n/a: reason'}}"""
    return {title: {c: (f"{c}/{s}.py" if c in codes else "n/a: " + reasons.get(c, "not available")) for c in CODES}
            for s, (_, _, title, codes, reasons) in ANALYSES.items()}


if __name__ == "__main__":
    for p in generate(Path(__file__).resolve().parents[1]):
        print(p)
