"""Extended FNV (compmattools.efnv) against closed forms. Validation: nothing fitted.

1. Isotropic dielectric: the point-charge lattice energy equals pymatgen's Ewald energy / eps.
2. Anisotropic tensor (off-diagonal terms) in a non-orthogonal cell: equals the vacuum Ewald energy of the
   transformed lattice eps^(-1/2) L divided by sqrt(det eps) (exact identity; pymatgen as independent code).
3. The point-charge potential is periodic, and V(r) - q / (sqrt(det eps) d(r)) tends to 2 E_PC / q at r -> 0.
4. Site-potential parsing and the defect-position search on a small synthetic cell.
"""

import numpy as np
import pytest

from compmattools import efnv as E


def ewald(cell):
    pytest.importorskip("pymatgen")
    from pymatgen.analysis.ewald import EwaldSummation
    from pymatgen.core import Lattice, Structure

    st = Structure(Lattice(cell), ["H"], [[0, 0, 0]])
    st.add_oxidation_state_by_site([1])
    return EwaldSummation(st).total_energy


CELL = np.array([[5.0, 0, 0], [2.0, 6.0, 0], [0.5, 1.0, 8.0]])
EPS = np.array([[6.0, 0.5, 0], [0.5, 4.0, 0.3], [0, 0.3, 9.0]])


def test_isotropic_equals_ewald_over_eps():
    cell = np.eye(3) * 10.86
    assert E.point_charge_energy(cell, 14.0) == pytest.approx(ewald(cell) / 14.0, rel=1e-9)


def test_anisotropic_equals_transformed_vacuum_ewald():
    w, v = np.linalg.eigh(EPS)
    ism = v @ np.diag(w ** -0.5) @ v.T
    ref = ewald(CELL @ ism.T) / np.sqrt(np.linalg.det(EPS))
    assert E.point_charge_energy(CELL, EPS) == pytest.approx(ref, rel=1e-9)


def test_potential_periodic_and_its_limit_gives_the_energy():
    p = np.array([[1.0, 0.7, 1.3]])
    assert E.point_charge_potential(CELL, EPS, p)[0] == pytest.approx(E.point_charge_potential(CELL, EPS, p + CELL[1])[0], rel=1e-9)
    r = np.array([[1e-3, 2e-3, -1.5e-3]])
    d = np.sqrt(r[0] @ np.linalg.inv(EPS) @ r[0]) / E.BOHR
    near = E.point_charge_potential(CELL, EPS, r)[0] - E.HA / (np.sqrt(np.linalg.det(EPS)) * d)
    assert near == pytest.approx(2 * E.point_charge_energy(CELL, EPS), abs=2e-4)


def test_site_potentials_and_defect_search(tmp_path):
    from compmattools.tools.efnv import find_defect

    (tmp_path / "OUTCAR").write_text(" average (electrostatic) potential at core\n  the test charge radii are 0.7\n"
                                     "  (the norm of the test charge is 1.0)\n"
                                     "      1 -40.1234      2 -39.5678      3 -41.0000\n\n")
    assert E.read_site_potentials_outcar(tmp_path / "OUTCAR") == pytest.approx([-40.1234, -39.5678, -41.0])
    cell = np.eye(3) * 5.0
    bulk = np.array([[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0, 0]])
    pos, where = find_defect(bulk.copy(), ["Si", "B", "Si"], bulk, ["Si", "Si", "Si"], cell)
    assert np.allclose(pos, [0.5, 0.5, 0.5]) and "B" in where
    pos, where = find_defect(bulk[[0, 2]], ["Si", "Si"], bulk, ["Si", "Si", "Si"], cell)
    assert np.allclose(pos, [0.5, 0.5, 0.5]) and "vacancy" in where
