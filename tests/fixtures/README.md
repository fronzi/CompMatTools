# Test inputs

No output file is copied into this repository. The tests use three kinds of input:

1. **Analytic or code-generated cases** (`tests/test_benchmarks.py`, `tests/test_elastic_moduli.py`):
   the input is built by the test from a model with a closed-form answer (isotropic and cubic
   elastic tensors, Amdahl timings, Ornstein-Uhlenbeck velocities, perfect crystals, uniform and
   step charge densities, a displaced harmonic oscillator, a two-band model). Each test states the
   model and the expected value.
2. **Real program output shipped with ASE** (`tests/test_io.py`, `test_electronic_gap_cli_json`):
   `ase/test/testdata/vasp/vasprun_dfpt.xml`, `.../vasp/OUTCAR_example_1` and
   `.../siesta/siesta.EIG`, read in place from the installed `ase` package
   (ASE, https://gitlab.com/ase/ase, licence LGPL-2.1). The tests skip if the files are absent.
3. **Benchmark timings committed by the author** (`HPCbenchmarking/*.csv`), used only to check the
   JSON and provenance bookkeeping.

Not available yet, and needed to validate the readers for QE pw.x/projwfc.x/dynmat.x, ORCA and
Gaussian 16 output, SIESTA .bands/.PDOS, and VASP line-mode and LORBIT runs: real outputs, either
from the author or from a licensed public source (e.g. the cclib regression data, BSD-3-Clause, or
the pymatgen test files, MIT). They must be added with their source and licence listed here.
