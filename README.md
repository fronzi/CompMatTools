<p align="center">
  <img src="compmattools/assets/logo.png" alt="CompMatTools" width="640">
</p>

# CompMatTools

Scripts I use day to day for first-principles materials modelling: preparing
structures, post-processing VASP, ORCA and Gaussian output, analysing defects
and heterostructures, and benchmarking parallel performance on HPC systems.
Everything here was written for my own research and is shared as is; each
folder has a README describing its scripts, inputs and outputs.

## Layout

| Folder | Contents |
|---|---|
| [`vasp/`](vasp/), [`qe/`](qe/), [`siesta/`](siesta/), [`orca/`](orca/), [`gaussian/`](gaussian/) | One folder per code with **the same scripts under the same names**: `gap.py`, `dos.py`, `bands.py`, `levels.py`, `vibrations.py`, `thermochemistry.py`, `charge_partition.py`, `charge_transfer.py`, `elastic.py`, `vacf.py`, `diffusion.py`, `huang_rhys.py`, `freysoldt.py`, `orbitals.py`, the structure tools and `timings.py`. Each folder's README lists its scripts and says why an analysis is missing where it does not exist for that code. |
| [`compmattools/`](compmattools/) | The library: readers for all five codes (`io.py`, `structures.py`, `vibrations.py`), figure style (`style.py`, `plotting.py`), provenance, catalogue, and one implementation per analysis in [`compmattools/tools/`](compmattools/tools/). The per-code scripts call these. The logo is in [`compmattools/assets/`](compmattools/assets/) (`logo.png`, 1200 px; `logo.webp`, original 2000 px). |
| [`templates/`](templates/) | Paper-figure templates (projected DOS panels, level schemes). |
| [`hpc/`](hpc/) | Speed-up, efficiency and OpenMP plots for benchmark timings, with example CSVs. `timings.py` in any code folder collects the timings. |
| [`ml/`](ml/) | Machine-learning and dataset tools (tables, Materials Project). |
| [`visualisation/`](visualisation/) | VESTA batch rendering. |
| [`legacy/`](legacy/) | The original single-code scripts that the shared tools replace, unchanged, with a table of replacements. |
| [`tests/`](tests/) | Load tests, benchmarks with closed-form answers, real outputs from cclib and pymatgen (`tests/fixtures/`). |

## Same analyses for every code

Every analysis is implemented once and offered for every code where it exists.
"n/a" means the quantity does not exist for that code (for example, band structures
for molecular codes) or that no reader exists yet; each code folder's README gives the reason.

| Analysis | VASP | Quantum ESPRESSO | SIESTA | ORCA | Gaussian 16 |
|---|---|---|---|---|---|
| `gap.py` | yes | yes | yes | yes | yes |
| `dos.py` | yes | yes | yes | yes | yes |
| `bands.py` | yes | yes | yes | n/a | n/a |
| `levels.py` | yes | yes | yes | yes | yes |
| `vibrations.py` | yes | yes | n/a | yes | yes |
| `thermochemistry.py` | yes | yes | yes | yes | yes |
| `charge_partition.py` | yes | yes | yes | yes | yes |
| `charge_transfer.py` | yes | yes | yes | yes | yes |
| `elastic.py` | yes | yes | yes | n/a | n/a |
| `vacf.py` | yes | yes | yes | yes | n/a |
| `diffusion.py` | yes | yes | yes | yes | n/a |
| `huang_rhys.py` | yes | yes | yes | yes | yes |
| `freysoldt.py` | yes | yes | yes | n/a | n/a |
| `orbitals.py` | yes | yes | yes | yes | yes |
| `defect_c3v.py` | yes | yes | yes | n/a | n/a |
| `layer_distances.py` | yes | yes | yes | n/a | n/a |
| `bilayer_info.py` | yes | yes | yes | n/a | n/a |
| `bilayers.py` | yes | yes | yes | n/a | n/a |
| `bond_histograms.py` | yes | yes | yes | yes | yes |
| `chem_groups.py` | yes | yes | yes | yes | yes |
| `structure_grid.py` | yes | yes | yes | n/a | n/a |
| `timings.py` | yes | yes | yes | yes | yes |

Readers checked on real program output: VASP (vasprun.xml, OUTCAR), QE (pw.x),
SIESTA (.EIG), ORCA and Gaussian 16 (orbitals, frequencies, thermochemistry, timings).
Not yet checked on real files: QE projwfc.x and dynmat.x, SIESTA .bands and .PDOS, VASP
projected DOS and Born-charge IR (`compmattools.io.READER_STATUS`).

The old paths (`VASPtools/`, `ORCA/`, `gaussian16/`, `HPCbenchmarking/`, `scripts/`,
`multicode/`) are gone; every catalogue entry lists its `former_paths`, and
`compmattools run <id>` works as before.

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

Every script also runs directly from a clone (`python qe/elastic.py --help`, `python orca/gap.py mol.out`)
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
`POSCAR-2D-utilities`, whose scripts were in `VASPtools/` and are now shared tools (see `legacy/README.md`).

## Author

Marco Fronzi, School of Physics, The University of Sydney —
marco.fronzi@sydney.edu.au
