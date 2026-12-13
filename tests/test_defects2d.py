"""2D / slab charged-defect correction (compmattools.defects2d): the periodic and isolated model energies
checked against closed forms. Validation: nothing fitted.

1. Isolated Gaussian in a uniform dielectric: self-energy q^2 / (sqrt(2 pi) s eps).
2. Periodic Gaussian in a uniform dielectric: E_iso - E_per = point-charge Madelung energy (pymatgen's
   Ewald, an independent algorithm) minus the width term pi q^2 s^2 / (eps Omega) (second moment
   <r^2> = 3 s^2 / 2 of the Gaussian).
3. Dielectric half-space: image-charge energy -q^2 (eps2 - eps1) / (4 d eps1 (eps1 + eps2)).
4. Charge at the centre of a dielectric slab in vacuum: image series -(q^2 / (eps t)) ln(1 - beta),
   beta = (eps - 1) / (eps + 1).
5. The per-k kernels of the two solvers (Fourier-space periodic operator, real-space 1D finite
   differences) agree as the period along z grows.
"""

import numpy as np
import pytest

from compmattools import defects2d as d

B, H = d.BOHR, d.HA


def self_energy(s, eps):
    return 1 / (np.sqrt(2 * np.pi) * (s / B) * eps) * H


def test_isolated_self_energy_uniform():
    assert d.isolated_energy(1, 0.0, 0.6, d.SlabDielectric.uniform(4.0)) == pytest.approx(self_energy(0.6, 4.0), rel=2e-4)


@pytest.mark.parametrize("L", [8.0, 12.0])
def test_periodic_minus_isolated_is_madelung_plus_width_term(L):
    pytest.importorskip("pymatgen")
    from pymatgen.analysis.ewald import EwaldSummation
    from pymatgen.core import Lattice, Structure

    s, eps = 0.6, 4.0
    diel = d.SlabDielectric.uniform(eps)
    e_lat = self_energy(s, eps) - d.periodic_energy(np.eye(3) * L, 1, L / 2, s, diel)
    st = Structure(Lattice.cubic(L), ["H"], [[0, 0, 0]])
    st.add_oxidation_state_by_site([1])
    madelung = -EwaldSummation(st).total_energy / eps
    width = np.pi * (s / B) ** 2 / (eps * (L / B) ** 3) * H
    assert e_lat == pytest.approx(madelung - width, abs=2e-5)


@pytest.mark.parametrize("eps1,eps2,dist", [(1.0, 10.0, 5.0), (4.0, 1.0, 10.0)])
def test_half_space_image_charge(eps1, eps2, dist):
    hs = d.SlabDielectric(eps1, eps1, 0.0, np.inf, smooth=0.01, eps_out=eps2)
    e = d.isolated_energy(1, dist, 0.4, hs) - self_energy(0.4, eps1)
    image = -(eps2 - eps1) / (4 * (dist / B) * eps1 * (eps2 + eps1)) * H
    assert e == pytest.approx(image, rel=5e-3)                      # interface resolved to dz/2 ~ 0.3 % of d


@pytest.mark.parametrize("eps,t", [(4.0, 10.0), (10.0, 10.0)])
def test_slab_image_series(eps, t):
    diel = d.SlabDielectric(eps, eps, -t / 2, t / 2, smooth=0.01)
    e = d.isolated_energy(1, 0.0, 0.4, diel, nk=600) - self_energy(0.4, eps)
    beta = (eps - 1) / (eps + 1)
    assert e == pytest.approx(-(1 / (eps * (t / B))) * np.log(1 - beta) * H, rel=2e-3)


@pytest.mark.parametrize("k", [0.2, 1.0])
def test_periodic_and_isolated_kernels_agree(k):
    """Anisotropic slab (eps_par 4, eps_perp 2.5, 3.3 A, smooth edges): the Fourier-space periodic kernel
    approaches the real-space isolated one as the period grows (measured 1e-6 relative at 80 A)."""
    t = 3.3
    iso = d.kernel_isolated(k, 0.0, 0.6, d.SlabDielectric(4.0, 2.5, -t / 2, t / 2, smooth=0.5), dz=0.02, zpad=60)
    lz = 80.0
    per = d.kernel_periodic(k, lz, lz / 2, 0.6, d.SlabDielectric(4.0, 2.5, lz / 2 - t / 2, lz / 2 + t / 2, smooth=0.5))
    assert per == pytest.approx(iso, rel=1e-4)


def test_slab_correction_decreases_with_cell_size_at_low_contrast():
    """eps = 1.5 slab, cells scaled uniformly by 1, 2, 4: E_iso - E_per falls (measured 0.615, 0.348,
    0.197 eV). For strongly screening slabs (eps = 4) it is not monotonic up to ~12x larger cells (in-plane
    screening length; measured 0.049, 0.062, 0.061, 0.051 eV at 4, 6, 8, 12x): the reason the
    isolated energy is computed directly instead of being extrapolated from cell sizes."""
    a, c, t, s = 7.5, 20.0, 3.3, 0.6
    e_lat = []
    for alpha in (1, 2, 4):
        A, Lz = a * alpha, c * alpha
        cell = np.array([[A, 0, 0], [-A / 2, A * np.sqrt(3) / 2, 0], [0, 0, Lz]])
        diel = d.SlabDielectric(1.5, 1.5, Lz / 2 - t / 2, Lz / 2 + t / 2, smooth=0.5)
        if alpha == 1:
            e_iso = d.isolated_energy(1, Lz / 2, s, diel)
        e_lat.append(e_iso - d.periodic_energy(cell, 1, Lz / 2, s, diel))
    assert e_lat[0] > e_lat[1] > e_lat[2] > 0


def test_tool_alignment_vanishes_when_the_dft_potential_is_the_model(tmp_path):
    """Cube files: pristine potential 0, 'charged' potential = the model's in-plane average spread over x and y.
    The alignment must vanish and E_corr equal E_lat; the slab constants come back from the cell-averaged ones."""
    pytest.importorskip("pymatgen")
    from ase import Atoms
    from ase.io.cube import write_cube

    from compmattools.tools import charged_defect_2d as tool

    a, c, t, q = 6.0, 18.0, 3.3, 1
    cell = np.array([[a, 0, 0], [-a / 2, a * np.sqrt(3) / 2, 0], [0, 0, c]])
    eps_par, eps_perp = d.slab_eps_from_cell(1.6, 1.15, c, t)
    diel = d.SlabDielectric(eps_par, eps_perp, c / 2 - t / 2, c / 2 + t / 2, smooth=0.5)
    nz = 90
    _, vz = d.model_potential_z(cell, q, c / 2, 1.0, diel, nzgrid=nz)
    atoms = Atoms("BN", positions=[[0, 0, c / 2], [a / 2, a / (2 * np.sqrt(3)), c / 2]], cell=cell, pbc=True)
    for name, data in (("bulk", np.zeros((12, 12, nz))), ("chg", np.broadcast_to(vz, (12, 12, nz)).copy())):
        with open(tmp_path / f"{name}.cube", "w") as f:
            write_cube(f, atoms, data)
    assert tool.main(["--bulk-pot", str(tmp_path / "bulk.cube"), "--charged-pot", str(tmp_path / "chg.cube"),
                      "--charge", "1", "--eps-cell-par", "1.6", "--eps-cell-perp", "1.15", "--thickness", str(t),
                      "--potential-unit", "eV", "--no-plot", "--json", str(tmp_path / "r.json")]) == 0
    import json

    r = json.loads((tmp_path / "r.json").read_text())["results"]
    assert abs(r["alignment_C_eV"]) < 2e-4                          # cube files keep 5 significant digits
    assert r["E_corr_eV"] == pytest.approx(r["E_lat_eV"], abs=2e-4)
    # the cube stores the cell in Bohr to 6 decimals, so c (and the converted constants) differ in 1e-7
    assert r["eps_par"] == pytest.approx(eps_par, rel=1e-5) and r["eps_perp"] == pytest.approx(eps_perp, rel=1e-5)
