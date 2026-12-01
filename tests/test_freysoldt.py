"""Freysoldt (FNV) correction for any periodic code, through pymatgen-analysis-defects.

1. Point charge in a cubic cell (stage 2B benchmark): the FNV electrostatic term for a narrow model
   charge must equal minus the Ewald energy of a unit point charge with neutralising background,
   computed by pymatgen's EwaldSummation (a different algorithm). Validation, nothing fitted.
2. Cube potentials: unit (Ry, Ha) and sign conversion of planar averages.
3. End to end with cube files: if the defect potential is exactly the FNV model potential of the
   model charge, the short-range part vanishes, the alignment is zero and the total correction
   equals the electrostatic term.
"""

import os

import numpy as np
import pytest

if os.environ.get("COMPMATTOOLS_REQUIRE_DEFECTS"):
    # the CI 'defects' job sets this, so a broken install fails instead of skipping silently
    import pymatgen.analysis.defects.corrections.freysoldt  # noqa: F401
else:
    pytest.importorskip("pymatgen.analysis.defects.corrections.freysoldt",
                        reason="pymatgen-analysis-defects not installed (optional extra [defects])")

from pymatgen.analysis.defects.corrections.freysoldt import get_freysoldt_correction, perform_es_corr  # noqa: E402
from pymatgen.analysis.defects.utils import QModel  # noqa: E402
from pymatgen.core import Lattice, Structure  # noqa: E402

from compmattools.tools import freysoldt as fr  # noqa: E402

BOHR = 0.529177210903  # Angstrom
HA = 27.211386245988   # eV


@pytest.mark.parametrize("L", [8.0, 12.0])
def test_electrostatic_term_equals_ewald_madelung(L):
    from pymatgen.analysis.ewald import EwaldSummation

    s = Structure(Lattice.cubic(L), ["H"], [[0, 0, 0]])
    s.add_oxidation_state_by_site([1])
    ewald = EwaldSummation(s).total_energy  # = -q^2 alpha_M / (2 L) in eV (Gaussian units, CODATA)
    es = perform_es_corr(Lattice.cubic(L), 1, 1.0, QModel(beta=1.0), energy_cutoff=520)
    # the package uses rounded constants (27.2114 eV/Ha, 1.8897 Bohr^-1/A, pi to 6 digits): 1e-3 relative
    assert es == pytest.approx(-ewald, rel=1e-3)
    es_eps = perform_es_corr(Lattice.cubic(L), -2, 4.0, QModel(beta=1.0), energy_cutoff=520)
    assert es_eps == pytest.approx(-ewald * 4 / 4.0, rel=1e-3)  # q^2 / eps scaling


def write_cube(path, cell, data_eV, unit="Ry", sign=1.0):
    from ase import Atoms
    from ase.io.cube import write_cube

    factor = {"eV": 1.0, "Ry": fr.RY_EV, "Ha": fr.HA_EV}[unit]
    with open(path, "w") as f:
        write_cube(f, Atoms("C", positions=[[0, 0, 0]], cell=cell, pbc=True), data_eV / factor * sign)


@pytest.mark.parametrize("unit,sign", [("Ry", 1.0), ("Ha", 1.0), ("eV", -1.0)])
def test_cube_potential_units_and_sign(tmp_path, unit, sign):
    x = np.linspace(0, 1, 16, endpoint=False)
    data = np.broadcast_to(2.0 + np.sin(2 * np.pi * x)[:, None, None], (16, 16, 16)).copy()
    write_cube(tmp_path / "v.cube", np.eye(3) * 6.0, data, unit, sign)
    avgs, lattice, _ = fr.planar_averages(tmp_path / "v.cube", unit, sign)
    assert np.allclose(avgs[0], data.mean(axis=(1, 2)), atol=1e-4)
    assert np.allclose(avgs[1], 2.0, atol=1e-4) and lattice.abc == pytest.approx((6.0, 6.0, 6.0))
    with pytest.raises(ValueError):
        fr.planar_averages(tmp_path / "v.cube", None)


def model_potential_eV(L, n, q, eps, qm):
    """FNV model potential energy of an electron (eV) on an n^3 grid of a cubic cell of side L (A),
    for charge q at the origin: V(G) = 4 pi (-q) rho(G^2) / (eps G^2), G = 0 term as in the package."""
    g1 = 2 * np.pi / (L / BOHR) * np.fft.fftfreq(n, 1.0 / n)         # 1/Bohr
    gx, gy, gz = np.meshgrid(g1, g1, g1, indexing="ij")
    g2 = gx ** 2 + gy ** 2 + gz ** 2
    vg = np.zeros_like(g2)
    nz = g2 > 0
    vg[nz] = 4 * np.pi * (-q) / (eps * g2[nz]) * np.array([qm.rho_rec(v) for v in g2[nz]])
    vg[~nz] = 4 * np.pi * (-q) / eps * qm.rho_rec_limit0
    vol = (L / BOHR) ** 3
    v = np.real(np.fft.ifftn(vg)) * n ** 3 / vol                        # Hartree
    return v * HA


def test_alignment_vanishes_for_the_model_potential(tmp_path):
    L, n, q, eps = 8.0, 24, -1, 2.0
    qm = QModel()
    v = model_potential_eV(L, n, q, eps, qm)
    write_cube(tmp_path / "bulk.cube", np.eye(3) * L, np.zeros((n, n, n)), "Ry")
    write_cube(tmp_path / "def.cube", np.eye(3) * L, v, "Ry")
    bulk, lat, _ = fr.planar_averages(tmp_path / "bulk.cube", "Ry")
    dfc, _, _ = fr.planar_averages(tmp_path / "def.cube", "Ry")
    corr = get_freysoldt_correction(q, eps, dfc, bulk, defect_frac_coords=np.zeros(3), lattice=lat)
    assert abs(corr.metadata["mean_alignments"]) < 2e-3                  # eV; cube writes 5 significant digits
    assert corr.correction_energy == pytest.approx(corr.metadata["electrostatic"], abs=3e-3)
