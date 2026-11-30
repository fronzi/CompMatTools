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

## Catalogue

Every script is described in [`catalog.json`](catalog.json) (machine-readable)
and [`TOOLS.md`](TOOLS.md) (generated from it): purpose, code, inputs,
outputs, dependencies, how to run it, and a status.

| Status | Meaning |
|---|---|
| `validated` | A test compares the tool with a known answer (none yet; see below). |
| `ok` | Runs; files and settings are command-line arguments. |
| `hardcoded_paths` | Paths or dataset names are fixed in the source (none left). |
| `broken` | Cannot produce its output as written (none left). |

Each entry lists the tool's known issues and, under `changes`, every behaviour
change made since the original script, with the reason. No tool is marked
`validated` yet: `tests/test_elastic_moduli.py` checks the elastic-moduli
formulas against closed forms, but most tools have only been run on analytic or
code-generated inputs, not on reference calculations.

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
that no key-like string is committed, the elastic-moduli formulas against closed
forms, and the JSON/provenance output on the shipped benchmark CSV. They run no
electronic-structure calculation. A script whose dependency is missing is skipped
with the reason.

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
