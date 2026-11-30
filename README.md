# CompMatTools

Scripts I use day to day for first-principles materials modelling: preparing
structures, post-processing VASP, ORCA and Gaussian output, analysing defects
and heterostructures, and benchmarking parallel performance on HPC systems.
Everything here was written for my own research and is shared as is; each
folder has a README describing its scripts, inputs and outputs.

| Folder | Contents |
|---|---|
| [`VASPtools/`](VASPtools/) | 29 Python tools for VASP: structure generation (bilayers, supercells, ML datasets), band structures, total and projected DOS, Kohn–Sham level diagrams, defect analysis (in-gap states, wavefunction extraction, Freysoldt correction, Huang–Rhys factors), elastic properties, diffusion coefficients, bond-length histograms, phonon thermal properties and charge-transfer analysis. |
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
| `ok` | Runs on standard input files in the working directory. |
| `hardcoded_paths` | Paths or dataset names are fixed in the source. Edit the lines listed before use. |
| `broken` | Cannot produce its output as written. The reason is given; it has not been fixed. |

Known issues found while writing the catalogue are listed per script, not
fixed. Some scripts need older library versions; these are recorded as
`version_constraints`.

## Installation

```bash
pip install "git+https://github.com/fronzi/CompMatTools.git"
```

Extras: `[ml]` (scikit-learn, matminer, mp-api, seaborn, umap-learn,
adjustText), `[defects]` (doped), `[test]` (pytest). Some tools also need
external programs (VASPKIT, `orca_plot`, VESTA, Phonopy output); see the
catalogue.

The install does not turn the scripts into modules. It ships them with the
catalogue and adds a small command to find them:

```bash
compmattools list --code VASP --status ok
compmattools show plot_pdos_template
python "$(compmattools path plot_pdos_template)" scf_dir --group "O 2p=O:p"
```

You can also clone the repository and run the scripts directly.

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

The tests check that every working script parses, that its imports resolve,
that command-line scripts answer `--help`, and that the catalogue matches the
files. They run no calculation. A script whose dependency is missing, or whose
recorded version constraint is not met, is skipped with the reason.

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
