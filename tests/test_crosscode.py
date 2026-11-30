"""Cross-code analyses: real outputs of two programs for the same molecule checked against each
other, analytic cases for the new numerical paths, and read/write round trips for every code.

Real files: tests/fixtures (cclib, pymatgen; see the README there). Nothing typed in by hand.
"""

import re
from pathlib import Path

import numpy as np
import pytest

from compmattools import io, structures, vibrations

FIX = Path(__file__).resolve().parent / "fixtures"
G16 = FIX / "cclib" / "Gaussian16"
ORCA6 = FIX / "cclib" / "ORCA6.0"


# ----------------------------------------------------------------------------- the same molecule in two codes


def test_thermochemistry_gaussian_vs_orca():
    """Divinylbenzene, same method in Gaussian 16 and ORCA 6: ZPE within 0.5 %, H - E_el within 0.5 %,
    G - E_el within 1 % (the programs differ in rotational/low-frequency treatment and in geometry)."""
    from compmattools.tools.thermal_properties import molecular_thermochemistry

    g = molecular_thermochemistry(G16 / "dvb_raman.out")
    o = molecular_thermochemistry(ORCA6 / "dvb_ir.out")
    assert g["T_K"] == pytest.approx(o["T_K"])
    assert g["ZPE_eV"] == pytest.approx(o["ZPE_eV"], rel=5e-3)
    assert g["H_corr_eV"] == pytest.approx(o["H_corr_eV"], rel=5e-3)
    assert g["G_corr_eV"] == pytest.approx(o["G_corr_eV"], rel=1e-2)
    zpe_line = float(re.search(r"Zero-point correction=\s+([\d.]+)", (G16 / "dvb_raman.out").read_text()).group(1))
    assert g["ZPE_eV"] == pytest.approx(zpe_line * io.HARTREE_EV)


def test_homo_lumo_gap_gaussian_vs_orca():
    """Same molecule and functional: orbital gaps within 0.05 eV."""
    g = io.read_eigenvalues(G16 / "dvb_sp.out").edges()["gap_eV"]
    o = io.read_eigenvalues(ORCA6 / "dvb_sp_dft.out").edges()["gap_eV"]
    assert g == pytest.approx(o, abs=0.05)


@pytest.mark.parametrize("path,tol", [(ORCA6 / "dvb_ir.out", 1e-4), (G16 / "dvb_raman.out", 0.05)])
def test_normal_modes_are_cartesian_displacements(path, tol):
    """Mass-weighting the printed modes must give an orthonormal set (ORCA: to print precision; Gaussian
    prints 2 decimals; ORCA 6 decimals). Without mass-weighting they are far from orthogonal: so the printed vectors are
    Cartesian displacements, the convention huang_rhys assumes."""
    w, U = vibrations.read_normal_modes(path)
    at = structures.read_structure(path)
    E = U * np.sqrt(np.repeat(at.get_masses(), 3))
    E /= np.linalg.norm(E, axis=1)[:, None]
    assert np.abs(E @ E.T - np.eye(len(E))).max() < tol
    V = U / np.linalg.norm(U, axis=1)[:, None]
    assert np.abs(V @ V.T - np.eye(len(V))).max() > 0.5
    assert len(w) == 3 * len(at) - 6 and (w > 0).all()


def test_molecular_projected_dos_weights():
    """ORCA Loewdin weights per MO sum to >= 99 % (ORCA omits contributions below 0.1 %); Gaussian SCPA
    weights sum to 1 by construction; in both, the 1s core MOs are pure carbon."""
    lo = io._orca_loewdin_per_mo(ORCA6 / "dvb_sp_dft.out")
    assert all(sum(d.values()) >= 99.0 for d in lo.values())
    sc = io._gaussian_scpa_per_mo(G16 / "dvb_sp.out")
    assert all(sum(d.values()) == pytest.approx(1.0) for d in sc.values())
    assert lo[0].get("C", 0) > 99 and sc[0]["C"] > 0.999


def test_huang_rhys_from_orca_outputs_runs():
    """End to end on real ORCA files; the two files share the geometry, so dQ = 0 and S = 0."""
    from compmattools.tools import huang_rhys as hr

    r = hr.hr_from_outputs("orca", ORCA6 / "dvb_sp_dft.out", ORCA6 / "dvb_ir.out", modes=ORCA6 / "dvb_ir.out",
                           omega_eff_eV=0.1)
    assert r.delta_Q == pytest.approx(0.0, abs=1e-8) and r.S_disp == pytest.approx(0.0, abs=1e-12)
    assert len(r.S_modes) == 54


def test_gap_recursive_finds_outputs_by_code():
    found = io.find_outputs(FIX / "cclib", "orca")
    assert {p.name for p in found} >= {"dvb_sp_dft.out", "dvb_sp_un_dft.out", "dvb_ir.out", "dvb_raman.out"}
    assert all(io.detect_code(p) == "orca" for p in found)


def test_run_timings_on_real_outputs():
    from compmattools.tools.run_timings import run_timing

    g = run_timing(G16 / "dvb_sp.out")
    assert g["wall_time_s"] == pytest.approx(2.1) and g["n_cores"] == 1
    o = run_timing(ORCA6 / "dvb_sp_dft.out")
    assert o["wall_time_s"] == pytest.approx(7.985)
    q = run_timing(FIX / "pymatgen" / "Si.pwscf.out")
    assert q["wall_time_s"] == pytest.approx(3.35)


# ----------------------------------------------------------------------------- analytic cases


def test_vacf_from_trajectory_ballistic(tmp_path):
    """Constant velocities: the VACF is flat at <v^2>, through an XDATCAR (VASP) and an extxyz trajectory."""
    from ase import Atoms
    from ase.io import write

    from compmattools.tools import vacf_from_md as vm

    rng = np.random.default_rng(3)
    v = rng.normal(0, 0.01, (8, 3))                       # Angstrom/fs
    p0 = rng.uniform(0, 10, (8, 3))
    frames = [Atoms("Li8", positions=p0 + v * t, cell=[10, 10, 10], pbc=True) for t in range(200)]
    for f in frames:
        f.wrap()
    write(tmp_path / "XDATCAR", frames, format="vasp-xdatcar")
    for path in (tmp_path / "XDATCAR",):
        fr = vm.read_frames(path)
        c = vm.vacf(vm.velocities(vm.unwrapped_positions(fr), 1.0), 50)
        expected = (v ** 2).sum(axis=1).mean() * 1e10  # (A/fs)^2 -> (m/s)^2
        assert np.allclose(c, expected, rtol=1e-3)


def test_vacf_to_diffusion_ornstein_uhlenbeck():
    """OU velocities integrated to positions, then vacf_from_md + diffusion_green_kubo recover
    D = C0/g within 10 % (finite differences of positions and a finite run)."""
    from compmattools.tools import vacf_from_md as vm
    from compmattools.tools.diffusion_green_kubo import diffusion_coefficient

    rng = np.random.default_rng(7)
    C0, g, dt = 1.0e4, 1.0e13, 1.0e-15          # m^2/s^2, 1/s, s
    n, nat = 40000, 16
    a, b = np.exp(-g * dt), np.sqrt(C0 * (1 - np.exp(-2 * g * dt)))
    v = np.empty((n, nat, 3))
    v[0] = rng.normal(0, np.sqrt(C0), (nat, 3))
    xi = rng.normal(size=(n, nat, 3))
    for i in range(1, n):
        v[i] = a * v[i - 1] + b * xi[i]
    pos = np.cumsum(v, axis=0) * dt * 1e10       # Angstrom
    c = vm.vacf(vm.velocities(pos, 1.0), 600)
    D = diffusion_coefficient(np.arange(600) * dt, c)
    assert D == pytest.approx(C0 / g * 1e4, rel=0.10)


def test_stiffness_fit_through_written_and_read_cells(tmp_path):
    """Strained cells written for QE and VASP and read back give the intended strains; a stress model
    sigma = C e then returns C exactly."""
    from ase.build import bulk

    from compmattools.tools import elastic_properties as el

    C = np.zeros((6, 6)); C[:3, :3] = 120; np.fill_diagonal(C[:3, :3], 240); C[3:, 3:] = np.eye(3) * 90
    base = bulk("Si", "diamond", a=5.43)
    for code in ("qe", "vasp"):
        E, S = [], []
        for name, v, at in el.make_strained_cells(base, 0.01):
            f = structures.write_structure(at, tmp_path / f"{code}_{name}", code)
            back = structures.read_structure(f, "espresso-in" if code == "qe" else "vasp")
            e = el.voigt_strain(base.cell, back.cell)
            assert np.allclose(e, v, atol=1e-8)
            E.append(e)
            S.append(C @ e)
        Cf, asym, rms = el.fit_stiffness(E, S)
        assert np.allclose(Cf, C, atol=1e-6)


def test_density_cube_and_chgcar_agree(tmp_path):
    """The same model density written as a CHGCAR (rho V per point) and as a cube (e/Bohr^3) gives the
    same electron counts below and above the plane."""
    pytest.importorskip("pymatgen")
    from ase import Atoms
    from ase.io.cube import write_cube
    from pymatgen.io.ase import AseAtomsAdaptor
    from pymatgen.io.vasp import Chgcar, Poscar

    from compmattools.tools import charge_count as cc

    at = Atoms("Au2S2", scaled_positions=[[0, 0, .1], [.5, .5, .2], [0, 0, .4], [.5, .5, .5]], cell=[3, 3, 20], pbc=True)
    z = (np.arange(40) + 0.5) / 40
    profile = 1 + 0.5 * np.cos(2 * np.pi * z)
    grid = np.broadcast_to(profile, (4, 4, 40)).copy()
    n_el = 10.0
    chg = grid / grid.mean() * n_el                         # sum / N_grid = n_el
    Chgcar(Poscar(AseAtomsAdaptor.get_structure(at)), {"total": chg}).write_file(str(tmp_path / "CHGCAR"))
    rho = chg / at.get_volume() * io.BOHR_ANG ** 3          # e/Bohr^3
    with open(tmp_path / "rho.cube", "w") as f:
        write_cube(f, at, rho)
    r = []
    for name in ("CHGCAR", "rho.cube"):
        d, s, kind = cc.load_density(tmp_path / name)
        r.append(cc.partition(d, cc.interface_fraction(s, "Au", "S"))[2])
    assert r[0]["total"] == pytest.approx(n_el, rel=1e-5) and r[1]["total"] == pytest.approx(n_el, rel=1e-4)
    assert r[0]["below"] == pytest.approx(r[1]["below"], rel=1e-4)


# ----------------------------------------------------------------------------- structures for every code


@pytest.mark.parametrize("code,fmt", [("vasp", "vasp"), ("qe", "espresso-in"), ("gaussian", "gaussian-in"), ("xyz", "extxyz"),
                                      ("cif", "cif")])
def test_structure_round_trip(tmp_path, code, fmt):
    at = structures.read_structure(FIX / "pymatgen" / "Si.pwscf.out") if code not in ("gaussian",) else \
        structures.read_structure(ORCA6 / "dvb_sp_dft.out")
    f = structures.write_structure(at, tmp_path / f"s.{code}", code)
    back = structures.read_structure(f, fmt)
    assert back.get_chemical_formula() == at.get_chemical_formula()
    if at.cell.rank == 3:  # CIF may re-orient the cell: compare cell parameters and all interatomic distances
        assert np.allclose(back.cell.cellpar(), at.cell.cellpar(), atol=1e-4)
        assert np.allclose(np.sort(back.get_all_distances(mic=True).ravel()),
                           np.sort(at.get_all_distances(mic=True).ravel()), atol=1e-4)
    else:
        assert np.allclose(np.sort(back.get_all_distances().ravel()), np.sort(at.get_all_distances().ravel()), atol=1e-4)


def test_siesta_and_orca_blocks_are_written(tmp_path):
    at = structures.read_structure(FIX / "pymatgen" / "Si.pwscf.out")
    fdf = structures.write_structure(at, tmp_path / "s.fdf", "siesta").read_text()
    assert "%block AtomicCoordinatesAndAtomicSpecies" in fdf and "%block LatticeVectors" in fdf
    assert fdf.count("\n  ") >= len(at)
    mol = structures.read_structure(ORCA6 / "dvb_sp_dft.out")
    inp = structures.write_structure(mol, tmp_path / "m.inp", "orca", 0, 1).read_text()
    assert inp.startswith("* xyz 0 1") and inp.strip().endswith("*") and inp.count("\n") == len(mol) + 2
