"""The analyses offered for every code, and the per-code folders generated from them.

Each analysis is implemented once, in compmattools/tools/<module>.py. The folders vasp/, qe/,
siesta/, orca/, gaussian/, cp2k/, fhi-aims/, abinit/, castep/ and dmol3/ hold one small entry script per analysis, with the same file name in
every folder; each script presets the code (COMPMATTOOLS_CODE) and calls the shared module.
Where an analysis does not exist for a code, the folder README says why, instead of offering an
empty script.

    python -m compmattools.layout          # regenerate the per-code folders and their READMEs
"""

from __future__ import annotations

from pathlib import Path

CODES = {"vasp": "VASP", "qe": "Quantum ESPRESSO", "siesta": "SIESTA", "orca": "ORCA", "gaussian": "Gaussian 16",
         "cp2k": "CP2K", "fhi-aims": "FHI-aims", "abinit": "ABINIT", "castep": "CASTEP", "dmol3": "DMol3"}
PW = ("vasp", "qe", "siesta")                                     # the original periodic codes
NEW = ("cp2k", "fhi-aims", "abinit", "castep", "dmol3")            # added 2026-12
PERIODIC = PW + NEW
MOLECULAR = ("orca", "gaussian")
ALL = tuple(CODES)

NO_CELL = "molecular code: no periodic cell"
NOT_YET = "no reader for this code's files in this analysis yet"


def _na(reason, codes):
    return {c: reason for c in codes}

# script name -> (module, catalogue id, title, supported codes, {code: reason it is not available})
ANALYSES = {
    "gap": ("electronic_gap", "electronic_gap", "Band gap / HOMO-LUMO gap (one file, many files, or a whole tree)", ALL, {}),
    "dos": ("dos_plot", "dos_plot", "Density of states, total and projected; overlap integrals of projections", ALL, {}),
    "bands": ("band_structure", "band_structure", "Band structure, overlays of several runs, DOS side panel", PW + ("abinit", "castep"),
              {**{c: "molecular code: no k-points, so no band structure; use levels.py" for c in MOLECULAR},
               "cp2k": "k-point band-structure runs of CP2K are not parsed yet",
               "fhi-aims": "the band*.out files of FHI-aims are not parsed yet",
               "dmol3": "DMol3 band-structure files are not parsed yet"}),
    "levels": ("energy_levels", "energy_levels", "Kohn-Sham / orbital level diagram (defect levels with --reference bulk-VBM)", ALL, {}),
    "vibrations": ("vibrational_spectrum", "vibrational_spectrum", "IR (and Raman) spectrum", ("vasp", "qe", "orca", "gaussian"),
                   {"siesta": "SIESTA's vibra writes frequencies and modes but no IR intensities; no reader here",
                    **_na("no vibrational (frequency and IR) reader for this code yet", NEW)}),
    "thermochemistry": ("thermal_properties", "phonopy_thermal_compare",
                        "Thermal properties: phonopy F, S, Cv, E (periodic) or the program's thermochemistry (molecules)",
                        tuple(c for c in ALL if c != "dmol3"),
                        {"dmol3": "phonopy has no DMol3 interface, and DMol3's own thermochemistry (.outmol) is not parsed"}),
    "charge_partition": ("charge_count", "charge_count", "Electrons on each side of a plane (CHGCAR or density cube)",
                         PW + MOLECULAR + ("cp2k",), _na(NO_DENSITY := "no density file of this code checked yet (a Gaussian "
                                                         "cube in e/Bohr^3 from any code works with the cp2k/ script)",
                                                         ("fhi-aims", "abinit", "castep", "dmol3"))),
    "charge_transfer": ("charge_transfer", "charge_transfer", "Charge transfer between two fragments (CHGCAR or density cubes)",
                        PW + MOLECULAR + ("cp2k",), _na(NO_DENSITY, ("fhi-aims", "abinit", "castep", "dmol3"))),
    "elastic": ("elastic_properties", "elastic_properties",
                "Elastic tensor and moduli (VASP IBRION = 6 OUTCAR, or stress-strain fit for any periodic code)",
                PW + ("cp2k", "fhi-aims", "abinit", "castep"),
                {**{c: NO_CELL for c in MOLECULAR}, "dmol3": "the DMol3 stress is not parsed yet"}),
    "vacf": ("vacf_from_md", "vacf_from_md", "Velocity autocorrelation from an MD trajectory",
             ("vasp", "qe", "siesta", "orca", "cp2k", "fhi-aims", "castep"),
             {"gaussian": "no reader for Gaussian ADMP/BOMD trajectories (ASE has none)",
              "abinit": "ABINIT MD trajectories (_HIST.nc) are not read yet",
              "dmol3": "DMol3 MD trajectories are not read yet"}),
    "diffusion": ("diffusion_green_kubo", "diffusion_green_kubo", "Diffusion coefficient from the VACF (Green-Kubo)",
                  ("vasp", "qe", "siesta", "orca", "cp2k", "fhi-aims", "castep"),
                  {"gaussian": "no VACF source: see vacf", "abinit": "no VACF source: see vacf", "dmol3": "no VACF source: see vacf"}),
    "huang_rhys": ("huang_rhys", "huang_rhys", "Huang-Rhys factors (energy, displacement and mode-resolved methods)", PW + MOLECULAR,
                   _na("huang_rhys.py reads energies and phonon modes of VASP, QE, SIESTA, ORCA and Gaussian only; "
                       "S and hw from elsewhere go straight into lineshape.py", NEW)),
    "lineshape": ("pl_lineshape", "pl_lineshape", "Photoluminescence / absorption line shape from Huang-Rhys factors (generating function)", ALL, {}),
    "defect_2d": ("charged_defect_2d", "charged_defect_2d", "Charged-defect correction for slabs and 2D materials (dielectric profile)",
                  PW + ("cp2k",),
                  {**{c: "molecular code: no periodic images, so no finite-size correction" for c in MOLECULAR},
                   **_na(NO_POT := "no electrostatic-potential file of this code checked yet", ("fhi-aims", "abinit", "castep", "dmol3"))}),
    "efnv": ("efnv", "efnv", "Charged-defect correction, extended FNV (Kumagai-Oba) from atomic-site potentials", ("vasp",),
             {"qe": "pw.x does not print atomic-site potentials; use freysoldt.py (planar averages of pp.x cubes)",
              "siesta": "SIESTA does not print atomic-site potentials; use freysoldt.py (planar averages of cubes)",
              "orca": "molecular code: no periodic images, so no finite-size correction",
              "gaussian": "molecular code: no periodic images, so no finite-size correction",
              **_na("atomic-site potentials of this code are not read; use freysoldt.py where available", NEW)}),
    "freysoldt": ("freysoldt", "freysoldt_nv", "Charge-transition level with the Freysoldt (FNV) correction", PW + ("cp2k",),
                  {"orca": "molecular code: no periodic images, so no finite-size correction",
                   "gaussian": "molecular code: no periodic images, so no finite-size correction",
                   **_na(NO_POT, ("fhi-aims", "abinit", "castep", "dmol3"))}),
    "orbitals": ("orbital_cubes", "orbital_cubes", "Orbital / band wavefunctions as volumetric files (inputs for the code's post-processor)",
                 PW + MOLECULAR, _na("no post-processor input is written for this code yet", NEW)),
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
    "timings": ("run_timings", "run_timings", "Wall time and cores of runs, as a CSV for the HPC speed-up scripts",
                PW + MOLECULAR + ("cp2k", "abinit", "castep"),
                _na("no output with the timing lines was available to check a reader", ("fhi-aims", "dmol3"))),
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
    "cp2k": "output (MO and STRESS prints), -k<N>-1.pdos files, -pos-1.xyz trajectories (cell from the .inp), "
            ".restart, ELECTRON_DENSITY / V_HARTREE cubes (V_HARTREE: --potential-unit Ha, sign +1)",
    "fhi-aims": "output (eigenvalues, stress, MD), geometry.in",
    "abinit": ".abo output (eigenvalues, band datasets, structure, stress)",
    "castep": "<seed>.bands (eigenvalues, band paths), .castep (structure, MD, stress), .cell, .geom, .md",
    "dmol3": ".outmol (eigenvalues), .car / .arc structures",
}

# readers of a code that are not checked on a real output of that program (registry status 'reads'):
UNCHECKED = {
    "castep": "The CASTEP eigenvalue and band readers (.bands) are not checked on a real file: no CASTEP output was "
              "available to us. The trajectory reader is checked (CASTEP 23.1 MD).",
    "dmol3": "The DMol3 eigenvalue reader (.outmol, through ASE) is not checked on a real file: no DMol3 output was "
             "available to us. Structures (.car/.arc) are read by ASE.",
    "fhi-aims": "Checked on the FHI-aims outputs of ASE's test data (eigenvalues, stress); trajectories through ASE.",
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
           f"Files read: {ACCEPTS[code]}.", "", *([UNCHECKED[code], ""] if code in UNCHECKED else []), *rows, ""]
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
