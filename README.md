<p align="center">
  <img src="logo.png" alt="CompMatTools" width="640">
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
| [`cp2k/`](cp2k/), [`fhi-aims/`](fhi-aims/), [`abinit/`](abinit/), [`castep/`](castep/), [`dmol3/`](dmol3/) | The same scripts for five more codes, where a reader exists: 20 for CP2K, 17 for CASTEP, 15 each for FHI-aims and ABINIT, 11 for DMol3. CP2K and ABINIT readers are checked on real outputs (CP2K 2026.2 runs; the ABINIT test-suite references); CASTEP and FHI-aims on the real outputs in ASE's test data. The CASTEP eigenvalue/band readers and the DMol3 eigenvalue reader are **not** checked on any real file (no access to either program); they print a warning when used. |
| [`compmattools/`](compmattools/) | The library: readers for every code (`io.py`, `structures.py`, `vibrations.py`, `adapters/`), figure style (`style.py`, `plotting.py`), provenance, catalogue, and one implementation per analysis in [`compmattools/tools/`](compmattools/tools/). The per-code scripts call these. |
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
| `lineshape.py` | yes | yes | yes | yes | yes |
| `freysoldt.py` | yes | yes | yes | n/a | n/a |
| `efnv.py` | yes | n/a | n/a | n/a | n/a |
| `defect_2d.py` | yes | yes | yes | n/a | n/a |
| `orbitals.py` | yes | yes | yes | yes | yes |
| `defect_c3v.py` | yes | yes | yes | n/a | n/a |
| `layer_distances.py` | yes | yes | yes | n/a | n/a |
| `bilayer_info.py` | yes | yes | yes | n/a | n/a |
| `bilayers.py` | yes | yes | yes | n/a | n/a |
| `bond_histograms.py` | yes | yes | yes | yes | yes |
| `chem_groups.py` | yes | yes | yes | yes | yes |
| `structure_grid.py` | yes | yes | yes | n/a | n/a |
| `timings.py` | yes | yes | yes | yes | yes |

## Reading any code: adapters

The analyses never parse files. Adapters turn each program's output into the same objects, with
fixed units (eV; states/eV per spin; cm^-1; Angstrom), and most of them delegate the parsing to an
established library (ASE, pymatgen, cclib) instead of repeating it. Each adapter states how far it
was checked: **validated** (run on a real output of that program and compared with numbers the
program prints elsewhere, or with a closed-form relation), **delegated** (parsed by the named library,
which tests that program; the mapping is validated on other programs it reads), **reads** (not yet
checked on a real file).

```python
from compmattools import registry
ev = registry.read("eigenvalues", "run.out")      # the code is detected from the file
sp = registry.read("spectrum", "freq.log")
print(registry.formats_table())
```

```bash
compmattools formats            # the table below; --json adds the evidence for every entry
compmattools detect run.out     # which code wrote it, and what can be read from it
```

<!-- formats:start -->
| code | eigenvalues | bands | pdos | spectrum | structure | trajectory |
|---|---|---|---|---|---|---|
| abinit | validated (own) | validated (own) | - | - | validated (own) | - |
| adf | delegated (cclib) | - | - | delegated (cclib) | delegated (cclib) | - |
| ase | - | - | - | - | delegated (ase) | delegated (ase) |
| castep | reads (ase) | reads (ase) | - | - | delegated (ase) | validated (ase) |
| cp2k | validated (own) | - | validated (own) | - | delegated (ase) | validated (ase) |
| dalton | delegated (cclib) | - | - | delegated (cclib) | delegated (cclib) | - |
| dmol3 | reads (ase) | - | - | - | delegated (ase) | - |
| fhi-aims | validated (own) | - | - | - | delegated (ase) | delegated (ase) |
| gamess | validated (cclib) | - | - | validated (cclib) | delegated (cclib) | - |
| gamess-uk | delegated (cclib) | - | - | delegated (cclib) | delegated (cclib) | - |
| gaussian | validated (own) | - | - | validated (own) | validated (ase) | - |
| gpaw | validated (ase) | - | - | - | delegated (ase) | - |
| jaguar | delegated (cclib) | - | - | delegated (cclib) | delegated (cclib) | - |
| molcas | delegated (cclib) | - | - | delegated (cclib) | delegated (cclib) | - |
| molpro | delegated (cclib) | - | - | delegated (cclib) | delegated (cclib) | - |
| mopac | delegated (cclib) | - | - | delegated (cclib) | delegated (cclib) | - |
| nwchem | validated (cclib) | - | - | validated (cclib) | delegated (cclib) | - |
| orca | validated (own) | - | - | validated (own) | validated (ase) | reads (ase) |
| psi4 | validated (own) | - | - | validated (own) | - | - |
| qchem | delegated (cclib) | - | - | delegated (cclib) | delegated (cclib) | - |
| qe | validated (ase) | validated (ase) | validated (own) | validated (own) | validated (ase) | reads (ase) |
| siesta | validated (ase) | validated (own) | validated (own) | - | validated (ase) | validated (ase) |
| turbomole | delegated (cclib) | - | - | delegated (cclib) | delegated (cclib) | - |
| vasp | validated (pymatgen/ase) | validated (pymatgen) | validated (pymatgen) | validated (own) | validated (ase) | validated (ase) |
<!-- formats:end -->

Other packages add codes through the entry-point group `compmattools.adapters` (a module that
registers adapters when imported). Findings that shaped the table: cclib 1.8.1 does not read ORCA 6
outputs, so ORCA keeps its own reader; ASE does not return FHI-aims eigenvalues, so they are parsed
here; FHI-aims prints the eigenvalues of the first k-point only unless `output k_eigenvalue` is set.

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

### Examples

Made by the per-code scripts from the public test files (cclib, pymatgen), small validation runs (Si, c-BN, B in Si; not production settings) and one synthetic benchmark. Regenerate with `python docs/gallery/make_gallery.py`; each figure's caveats are next to it in [`docs/gallery/`](docs/gallery/).

<table>
<tr>
<td width="50%" valign="top"><img src="docs/gallery/bands_dos_si_qe.png" alt="bands_dos_si_qe"><br><sub><b>Band structure with DOS panel</b> (QE, Si, PBE). Gap, edges and the indirect/direct kind are found and marked automatically. <code>qe/bands.py si_bands.out --labels L G X --label-index 0 30 60 --dos si_nscf.out</code></sub></td>
<td width="50%" valign="top"><img src="docs/gallery/pdos_si_qe.png" alt="pdos_si_qe"><br><sub><b>Projected DOS</b> (QE projwfc.x, Si). Total and projections in states/eV per spin for every code, so the projections sit under the total. <code>qe/dos.py si_nscf.out --pdos .</code></sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="docs/gallery/ir_raman_divinylbenzene_g16.png" alt="ir_raman_divinylbenzene_g16"><br><sub><b>IR and Raman spectra</b> (Gaussian 16, divinylbenzene, cclib test file). Degenerate modes are one band; the strongest band's absolute intensity is in the title. <code>gaussian/vibrations.py dvb_raman.out</code></sub></td>
<td width="50%" valign="top"><img src="docs/gallery/ir_cubic_bn_qe.png" alt="ir_cubic_bn_qe"><br><sub><b>IR of a crystal</b> (QE ph.x + dynmat.x, c-BN at &Gamma;). The triply degenerate TO mode; its intensity equals (Z*)&sup2;/&mu; from the Born charges. <code>qe/vibrations.py bn_dynmat.out</code></sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="docs/gallery/levels_divinylbenzene_g16.png" alt="levels_divinylbenzene_g16"><br><sub><b>Orbital levels</b> (Gaussian 16, divinylbenzene). Occupied thick, empty thin, relative to the HOMO; degenerate levels are grouped. <code>gaussian/levels.py dvb_sp.out</code></sub></td>
<td width="50%" valign="top"><img src="docs/gallery/bands_si_qe_modern_style.png" alt="bands_si_qe_modern_style"><br><sub><b>The same band structure in the <code>modern</code> style</b> (slides): sans serif, open axes, light grid. <code>--style modern</code>; <code>--style both</code> writes both.</sub></td>
</tr>
</table>

<p><img src="docs/gallery/diffusion_ornstein_uhlenbeck_synthetic.png" alt="diffusion_ornstein_uhlenbeck_synthetic" width="100%"><br><sub><b>Diffusion from MD</b> (synthetic Ornstein&ndash;Uhlenbeck trajectory, exact D = 1&times;10<sup>&minus;5</sup> cm&sup2;/s). (a) velocity autocorrelation, (b) running Green&ndash;Kubo integral with the Green&ndash;Kubo and Einstein values and their block errors, (c) MSD with the linear fit. <code>vasp/vacf.py traj.extxyz --timestep 1 --max-lag 1000</code></sub></p>
<p><img src="docs/gallery/freysoldt_alignment_BSi_216_vasp.png" alt="freysoldt_alignment_BSi_216_vasp" width="100%"><br><sub><b>Freysoldt (FNV) potential alignment</b> (VASP, B<sub>Si</sub><sup>&minus;</sup> in a 216-atom Si cell). DFT potential difference, model long-range potential and their difference along each axis; the short-range part is flat in the sampling region (shaded). <code>vasp/freysoldt.py --bulk-out ... --charge -1 --dielectric ...</code></sub></p>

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

The core needs numpy, scipy, pandas, matplotlib, ASE and PyYAML, and reads QE, SIESTA, FHI-aims, GPAW,
ORCA and Gaussian output. Extras: `[pymatgen]` (VASP vasprun.xml and CHGCAR, structure and symmetry
tools), `[molecular]` (cclib: NWChem, Psi4, Q-Chem, Turbomole, Molpro, GAMESS, ...), `[defects]`
(pymatgen-analysis-defects, doped), `[ml]` (scikit-learn, matminer, mp-api, seaborn, umap-learn,
adjustText), `[all]`, `[test]` (pytest). A reader that needs an extra says which one. Some tools also
need external programs (VASPKIT, `orca_plot`, VESTA, Phonopy output); see the catalogue.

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
