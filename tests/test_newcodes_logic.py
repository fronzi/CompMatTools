"""Pure logic of the CP2K / ABINIT / CASTEP / FHI-aims / DMol3 support, on small synthetic inputs (seconds).

The readers themselves are checked on real program output in test_realdata.py and test_adapters.py; here
only the parsing rules and the writers are exercised.
"""

import numpy as np
import pytest

pytest.importorskip("ase")


def test_cube_with_numbers_run_together(tmp_path):
    """CP2K writes '-0.12E+001-0.34E+001': io.read_cube re-reads such data with a number pattern."""
    from compmattools.io import read_cube

    vals = np.arange(8, dtype=float).reshape(2, 2, 2) - 4.0
    flat = "".join(f"{v:12.5E}".replace("E+00", "E+000").replace("E-00", "E-000") for v in vals.ravel())
    head = ("cube\ntest\n    1    0.000000    0.000000    0.000000\n"
            "    2    1.000000    0.000000    0.000000\n    2    0.000000    1.000000    0.000000\n"
            "    2    0.000000    0.000000    1.000000\n   14    0.000000    0.000000    0.000000    0.000000\n")
    f = tmp_path / "v.cube"
    f.write_text(head + flat + "\n")
    data, atoms = read_cube(f)
    assert data.shape == (2, 2, 2) and np.allclose(data, vals)
    assert atoms.get_chemical_symbols() == ["Si"]


def test_abinit_outvars_parser_expands_repeats_and_suffixes():
    from compmattools.adapters.abinit import _var, outvars

    text = """
 -outvars: echo values of variables after computation  --------
            acell      3*1.0000000000E+01 Bohr
            natom           2
           xangst      0.0000000000E+00  0.0000000000E+00  0.0000000000E+00
                       1.0000000000E+00  1.0000000000E+00  1.0000000000E+00
           etotal1    -8.5E+00
           etotal2    -8.6E+00
            typat      1  1
            znucl       14.00000

================================================================================
"""
    v = outvars(text)
    assert v["acell"] == [10.0, 10.0, 10.0]
    assert len(v["xangst"]) == 6 and v["xangst"][3:] == [1.0, 1.0, 1.0]
    assert _var(v, "etotal", 1) == [-8.5] and _var(v, "etotal", None) == [-8.6]   # last dataset by default


@pytest.mark.parametrize("code", ["cp2k", "fhi-aims", "abinit", "castep", "dmol3"])
def test_structure_writers_round_trip_or_are_well_formed(tmp_path, code):
    """Each writer keeps species and positions (re-read where ASE reads the format; CP2K and ABINIT blocks are
    parsed back here)."""
    import re

    from ase.build import bulk

    from compmattools.structures import FILE_EXT, read_structure, write_structure

    a = bulk("GaAs", "zincblende", a=5.65)
    f = tmp_path / f"s.{FILE_EXT[code]}"
    write_structure(a, f, code)
    if code in ("fhi-aims", "castep", "dmol3"):
        fmt = {"fhi-aims": "aims", "castep": "castep-cell", "dmol3": "dmol-car"}[code]
        b = read_structure(f, fmt)
        assert b.get_chemical_symbols() == a.get_chemical_symbols()
        # .car stores a, b, c, alpha, beta, gamma with 4 decimals: volume to ~1e-5
        assert np.allclose(b.get_volume(), a.get_volume(), rtol=1e-6 if code != "dmol3" else 1e-4)
    else:
        t = f.read_text()
        nums = [float(x) for x in re.findall(r"-?\d+\.\d{10}", t)]
        pos = np.array(nums[-6:]).reshape(2, 3)
        assert np.allclose(pos, a.positions, atol=1e-8)
        cell = np.array(nums[:9]).reshape(3, 3)
        assert np.allclose(cell, a.cell[:], atol=1e-8)


def test_cp2k_cell_from_input(tmp_path):
    from compmattools.adapters.cp2k import cell_from_input

    (tmp_path / "a.inp").write_text("&FORCE_EVAL\n &SUBSYS\n  &CELL\n   ABC 10.0 11.0 12.0\n  &END CELL\n &END SUBSYS\n&END FORCE_EVAL\n")
    assert np.allclose(cell_from_input(tmp_path), np.diag([10, 11, 12]))
    (tmp_path / "a.inp").write_text("&CELL\n A 1 0 0\n B 0.5 2 0\n C 0 0 3\n&END CELL\n")
    assert np.allclose(cell_from_input(tmp_path), [[1, 0, 0], [0.5, 2, 0], [0, 0, 3]])


def test_cp2k_stress_sign_convention(tmp_path):
    """CP2K prints positive stress under compression; the library returns ASE's sign (tensile positive)."""
    from compmattools.adapters.cp2k import stress_cp2k

    f = tmp_path / "x.out"
    f.write_text(" STRESS| Analytical stress tensor [bar]\n STRESS|                        x                   y                   z\n"
                 " STRESS|      x        1.0E+04   0.0E+00   0.0E+00\n STRESS|      y        0.0E+00   1.0E+04   0.0E+00\n"
                 " STRESS|      z        0.0E+00   0.0E+00   1.0E+04\n")
    assert np.allclose(stress_cp2k(f), [-1, -1, -1, 0, 0, 0])


def test_unchecked_readers_add_a_warning(monkeypatch, tmp_path):
    """Adapters with status 'reads' attach a warning to what they return, so the tools print it."""
    from compmattools import registry
    from compmattools.io import Eigenvalues

    def fake(path):
        return Eigenvalues(np.zeros((1, 1, 2)), np.array([[[1.0, 0.0]]]))

    registry.adapter("eigenvalues", "unit-test-code", status="reads", evidence="none")(fake)
    f = tmp_path / "x"
    f.write_text("x")
    ev = registry.read("eigenvalues", f, "unit-test-code")
    assert ev.warnings and "not been checked" in ev.warnings[0]
    registry._ADAPTERS.pop(("eigenvalues", "unit-test-code"))
