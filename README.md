# CompMatTools

Scripts I use day to day for first-principles materials modelling: preparing
structures, post-processing VASP, ORCA and Gaussian output, analysing defects
and heterostructures, and benchmarking parallel performance on HPC systems.
Everything here was written for my own research and is shared as is; each
folder has a README describing its scripts, inputs and outputs.

| Folder | Contents |
|---|---|
| [`VASPtools/`](VASPtools/) | 28 Python tools for VASP: structure generation (bilayers, supercells, ML datasets), band structures, total and projected DOS, Kohn–Sham level diagrams, defect analysis (in-gap states, wavefunction extraction, Freysoldt correction, Huang–Rhys factors), elastic properties, diffusion coefficients, bond-length histograms, phonon thermal properties and charge-transfer analysis. |
| [`ORCA/`](ORCA/) | IR/Raman spectrum extraction and plotting from ORCA output; automatic HOMO/LUMO cube-file generation with `orca_plot`. |
| [`gaussian16/`](gaussian16/) | HOMO–LUMO gap extraction from Gaussian 16 log files. |
| [`HPCbenchmarking/`](HPCbenchmarking/) | Speed-up and parallel-efficiency analysis for VASP SCF timings across cores and nodes, and OpenMP scaling. |
| [`scripts/`](scripts/) | Shell helpers, e.g. batch rendering of wavefunction isosurfaces with VESTA. |
| [`multicode/`](multicode/) | The same analysis for every code: band gap, DOS, band structure, level diagram, IR/Raman spectrum. |

## Same analysis, every code

The readers in `compmattools/io.py` and `compmattools/vibrations.py` give one interface to
VASP, Quantum ESPRESSO, SIESTA, ORCA and Gaussian 16, so the `multicode/` tools work on any of them:

| Tool | VASP | QE | SIESTA | ORCA | Gaussian 16 |
|---|---|---|---|---|---|
| `electronic_gap` | vasprun.xml, OUTCAR, EIGENVAL | pw.x output | .EIG | output | log |
| `dos_plot` (total; projected where written) | yes; projected from vasprun.xml | yes; projwfc.x files | yes; .PDOS | orbital spectrum | orbital spectrum |
| `band_structure` | line-mode vasprun.xml | pw.x 'bands' output | .bands | n/a (molecular) | n/a (molecular) |
| `energy_levels` | yes | yes | yes | yes | yes |
| `vibrational_spectrum` | vasprun.xml (IBRION 7/8 + LEPSILON) | dynmat.x output | n/a (no IR intensities) | output | freq log |

Readers run on real files so far: VASP (vasprun.xml, OUTCAR) and SIESTA (.EIG), using ASE's
test outputs. The QE, ORCA and Gaussian readers, SIESTA .bands/.PDOS and the QE projwfc.x
reader still need real files to be checked (`compmattools.io.READER_STATUS`).

## Figures

Every figure (except the HPC benchmark plots and the paper-specific level-scheme template)
uses one style, `compmattools/style.py`, in two variants drawn from the same data:
`--style editorial` (journal: serif, ticks inside, no grid) or `--style modern` (slides: sans
serif, open axes, light grid); `--style both` writes both. The palette is colour-blind safe
(Okabe-Ito). Each figure is saved as vector PDF and 300 dpi PNG with a `<stem>.caveats.txt`
(the assumptions a reader needs) and a provenance record. `--no-plot` gives the numbers only.

## Catalogue

Every script is described in [`catalog.json`](catalog.json) (machine-readable)
and [`TOOLS.md`](TOOLS.md) (generated from it): purpose, code, inputs,
outputs, dependencies, how to run it, and a status.

| Status | Meaning |
|---|---|
| `validated` | A test compares the tool with a known answer; the entry names the tests, what they check and what they do not cover. |
| `ok` | Runs; files and settings are command-line arguments. |
| `hardcoded_paths` | Paths or dataset names are fixed in the source (none left). |
| `broken` | Cannot produce its output as written (none left). |

Each entry lists the tool's known issues and, under `changes`, every behaviour
change made since the original script, with the reason. Nine tools are
`validated` against closed-form cases (`tests/test_benchmarks.py`; nothing fitted):
elastic moduli, Green-Kubo diffusion, the two speed-up tools, bond-length and
angle histograms, charge partition and transfer, Huang-Rhys factors, and the
band-gap tool. Validation covers the formulas; for most of them the file readers
have not yet been checked on real program output (see each entry).

## Installation

```bash
pip install "git+https://github.com/fronzi/CompMatTools.git"
```

Extras: `[ml]` (scikit-learn, matminer, mp-api, seaborn, umap-learn,
adjustText), `[defects]` (doped), `[test]` (pytest). Some tools also need
external programs (VASPKIT, `orca_plot`, VESTA, Phonopy output); see the
catalogue.

The install ships the scripts with the catalogue and adds a command to find
and run them:

```bash
compmattools list --code VASP --status ok
compmattools show elastic_properties
compmattools run elastic_properties -- OUTCAR --json elastic.json
```

Every script also runs directly from a clone (`python VASPtools/ElasticProperties.py --help`)
and loads as a module without running anything:

```python
import compmattools
el = compmattools.load_tool("elastic_properties")
el.moduli(C)          # C: 6x6 stiffness matrix in GPa -> dict of K, G, Poisson ratio
```

### Machine-readable output

Tools that produce numbers accept `--json FILE`. The summary holds the results,
with units in the key names (`K_VRH_GPa`, `D_cm2_s`, `gap_eV`), the input files,
and the assumptions the numbers depend on. Every output (summary, CSV, figure)
gets a `<output>.provenance.json` with the tool id, package version, git commit,
arguments, SHA-256 of each input file and a UTC timestamp. `compmattools list --json`
shows which tools support it (`json_output`).

Figures are saved as PDF and PNG; `--no-plot` skips them and `--show` opens a window.

### API keys

`GenerateStructuresMLAnalysis.py` reads the Materials Project key from the
environment variable `MP_API_KEY` only. Never put a key in a file or on the
command line. `tests/test_secrets.py` fails on key-like strings, and
`.pre-commit-config.yaml` offers an optional gitleaks hook.

## Use with Kohn Ensemble

Kohn Ensemble agents should check this library before they write a new
script. They read `catalog.json` (or run `compmattools list --json`), pick a
tool whose status is `ok`, and use its `usage` line. A tool marked
`hardcoded_paths` needs the listed edits first. A `broken` tool is not used.
Its known issues and version constraints are read before any result is
trusted.

A proposed skill for this is in
[`integrations/kohn-ensemble-skill/SKILL.md`](integrations/kohn-ensemble-skill/SKILL.md).

## Tests

```bash
pip install -e ".[test]"
pytest
```

The tests check that every script parses, that its imports resolve, that it
answers `--help` and loads as a module, that the catalogue matches the files,
that no key-like string is committed, the readers on real VASP and SIESTA outputs
shipped with ASE, the benchmark cases with closed-form answers, and the
JSON/provenance output. They run no electronic-structure calculation. A script
whose dependency is missing is skipped with the reason. Test inputs and their
sources are listed in [`tests/fixtures/README.md`](tests/fixtures/README.md).
`.github/workflows/tests.yml` runs the suite on Linux and macOS (Python 3.9 and
3.12) with a gitleaks scan, once the repository is on GitHub.

When you change `catalog.json`, regenerate `TOOLS.md`:

```bash
python -m compmattools markdown > TOOLS.md
```

## History

This repository absorbs two earlier ones, `VASPpostproc` and
`POSCAR-2D-utilities`, whose scripts now live in `VASPtools/`.

## Author

Marco Fronzi, School of Physics, The University of Sydney —
marco.fronzi@sydney.edu.au
