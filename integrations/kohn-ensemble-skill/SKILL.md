---
name: compmattools
description: Use before writing any new script for VASP, ORCA, Gaussian 16, Phonopy or HPC-benchmark pre- or post-processing (band structures, DOS/pDOS, band gaps, Kohn-Sham level diagrams, defect levels and wavefunctions, Freysoldt corrections, Huang-Rhys factors, elastic moduli, diffusion from VACF, bilayer/supercell generation, IR/Raman spectra, HOMO-LUMO gaps, speed-up and efficiency plots). Consult the CompMatTools catalog.json first and reuse a working tool instead of writing one from scratch.
---

# CompMatTools

CompMatTools is the PI's public library of research scripts (MIT licence,
https://github.com/fronzi/CompMatTools). `catalog.json` describes every
script: purpose, codes, inputs, outputs, dependencies, a `usage` line, a
`status`, the lines to edit before use, known issues and version constraints.

> Proposal. This file lives in the CompMatTools repository until it is
> integrated into Kohn Ensemble.

## When to use

Before writing a script that reads or plots output from VASP, ORCA,
Gaussian 16 or Phonopy, builds structures, or analyses HPC timings.

## Steps

1. **Find the catalogue.** Use the first one that works:
   - `compmattools list --json` if the package is installed
     (`pip install "git+https://github.com/fronzi/CompMatTools.git"`);
   - `catalog.json` in a local clone;
   - https://raw.githubusercontent.com/fronzi/CompMatTools/main/catalog.json
2. **Search it** by `purpose`, `codes`, `category` and `inputs`. Check
   `TOOLS.md` if you want the same content in prose.
3. **Choose by `status`:**
   - `ok`: use it. Run the `usage` line in the calculation directory.
   - `hardcoded_paths`: make the edits in `edit_before_use` on a copy, never
     in the library itself, and say which lines you changed.
   - `broken`: do not use it. Say so, quote `status_detail`, and write a
     new script only if the PI agrees.
4. **Read `known_issues` and `version_constraints` before you trust a
   result.** If one applies to the case at hand (e.g. a non-spin-polarised
   run, Direct coordinates, a unit assumption), report it with the result.
   If the environment breaks a version constraint, say so; do not patch the
   script without being asked.
5. **Locate the file** with `compmattools path <id>` or the catalogue `path`.

## Rules

- Do not write a new script while an `ok` tool does the job. If none fits,
  say what is missing and propose the new tool as an addition to the library.
- Numbers from demo modes or template examples (`huang_rhys` with no
  subcommand, the `EXAMPLE` data in `level_scheme_template`, the timings
  typed into `omp_parallelism`) are illustrative. Never report them as
  results.
- Fixes to the library go to the PI as a proposed change (branch or pull
  request), never as a silent edit. The catalogue entry is updated in the
  same change, and `TOOLS.md` is regenerated with
  `python -m compmattools markdown > TOOLS.md`.
- No script in the catalogue has been validated against a benchmark inside
  this repository. Treat each result as unvalidated until it is checked
  against a system with a known answer.
