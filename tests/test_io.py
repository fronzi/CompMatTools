"""Readers in compmattools.io on real program output.

The files are ASE's own test data (ase/test/testdata, LGPL-2.1, shipped with the ase
package). They are read in place from the installed ase, never copied into this
repository; the tests skip if that folder is absent.
"""

from pathlib import Path

import numpy as np
import pytest

from compmattools.compat import trapezoid

from compmattools import io

ase = pytest.importorskip("ase")
DATA = Path(ase.__file__).parent / "test" / "testdata"


def need(rel):
    p = DATA / rel
    if not p.is_file():
        pytest.skip(f"ASE test file {rel} not installed")
    return p


def test_siesta_eig():
    ev = io.read_eigenvalues(need("siesta/siesta.EIG"))
    assert ev.code == "siesta"
    assert ev.energies.shape == (1, 1, 30)            # what ASE's own test asserts for this file
    assert ev.efermi == pytest.approx(-6.37963263)    # first line of the file
    first = float(need("siesta/siesta.EIG").read_text().split()[5])
    assert ev.energies[0, 0, 0] == pytest.approx(first)
    ed = ev.edges()
    assert ed["HOMO_eV"] <= ev.efermi < ed["LUMO_eV"]


def test_vasp_vasprun_gap_matches_pymatgen():
    pytest.importorskip("pymatgen")
    from pymatgen.io.vasp.outputs import Vasprun

    f = need("vasp/vasprun_dfpt.xml")
    ev = io.read_eigenvalues(f)
    ref = Vasprun(str(f), parse_potcar_file=False).get_band_structure().get_band_gap()["energy"]
    assert ev.edges()["gap_eV"] == pytest.approx(ref, abs=1e-6)
    assert ev.weights.sum() == pytest.approx(1.0)


def test_vasp_outcar_spin_polarised():
    ev = io.read_eigenvalues(need("vasp/OUTCAR_example_1"), "vasp")
    assert ev.nspin == 2 and ev.efermi == pytest.approx(-3.7404)
    ed = ev.edges()
    assert len(ed["per_spin"]) == 2


def test_broadened_dos_counts_states():
    """Integral of the Gaussian-broadened DOS over all energies = number of bands per spin
    (k-point weights sum to 1). Analytic property; checked on the real SIESTA file."""
    ev = io.read_eigenvalues(need("siesta/siesta.EIG"))
    E, d = io.broadened_dos(ev, sigma=0.2, npts=20000)
    assert trapezoid(d[0], E) == pytest.approx(ev.energies.shape[2], rel=1e-4)


def test_level_groups_detect_kramers_pairs():
    """The SIESTA file is a spin-orbit run: eigenvalues come in degenerate pairs."""
    from compmattools.plotting import level_table

    ev = io.read_eigenvalues(need("siesta/siesta.EIG"))
    t = level_table(ev, n_below=3, n_above=3)
    assert all(g["degeneracy"] % 2 == 0 for g in t["groups"])


def test_detect_code_from_names(tmp_path):
    assert io.detect_code(tmp_path / "vasprun.xml") == "vasp"
    assert io.detect_code(tmp_path / "x.EIG") == "siesta"
    assert io.detect_code(tmp_path / "Si.pdos_atm#1(Si)_wfc#1(s)") == "qe"
