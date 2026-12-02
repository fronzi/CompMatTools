"""Closed-form benchmarks for the shared analyses that had no check against a known answer.

Each test builds an input whose correct output is known analytically (or by symmetry) and runs the
tool's own code path on it. Nothing is fitted: these are validations. Synthetic files follow each
reader's documented format; that the formats match the programs' real output is checked separately
in tests/test_fixtures.py, where real files exist.
"""

import json
import re

import numpy as np
import pytest

# ----------------------------------------------------------------------------- synthetic writers


def write_eigenval(path, kpts, energies, occ, nelect=0):
    """VASP EIGENVAL. energies/occ: [nspin, nk, nb]; kpts: [nk, 3]; equal weights."""
    nspin, nk, nb = energies.shape
    lines = [f"    1    1    1    {nspin}", "  0.1E+02  0.1E-09  0.1E-09  0.1E-09  0.5E-15", "  1.0E-004",
             "  CAR", " synthetic", f"    {nelect}    {nk}    {nb}"]
    for k in range(nk):
        lines += ["", "  " + "  ".join(f"{x:.10E}" for x in kpts[k]) + f"  {1.0 / nk:.10E}"]
        for b in range(nb):
            if nspin == 1:
                lines.append(f"  {b + 1:5d}  {energies[0, k, b]:14.8f}  {occ[0, k, b]:10.6f}")
            else:
                lines.append(f"  {b + 1:5d}  {energies[0, k, b]:14.8f}  {energies[1, k, b]:14.8f}"
                             f"  {occ[0, k, b]:10.6f}  {occ[1, k, b]:10.6f}")
    path.write_text("\n".join(lines) + "\n")
    return path


def ionic_chain(nk, t=1.0, delta=0.5):
    """Two-band chain with alternating on-site energies +-delta: E(k) = +-sqrt(delta^2 + 4 t^2 cos^2(k a / 2)),
    k a in [0, pi]. The gap is direct, 2 delta, at the zone boundary."""
    ka = np.linspace(0, np.pi, nk)
    c = np.sqrt(delta ** 2 + 4 * t ** 2 * np.cos(ka / 2) ** 2)
    return ka, np.stack([-c, c], axis=1)                     # [nk, 2]


def read_json(path):
    return json.loads(path.read_text())["results"]


# ----------------------------------------------------------------------------- band_structure


def test_band_structure_ionic_chain_gap_and_edges(tmp_path):
    """SIESTA .bands of the two-band ionic chain: gap 2 delta, direct, at the zone boundary; reference = VBM."""
    from compmattools.tools import band_structure as bs

    delta = 0.5
    ka, e = ionic_chain(101, delta=delta)
    k = ka / np.pi * 0.5                                       # path coordinate (1/Bohr in SIESTA's file)
    rows = "\n".join(f"{kk:.6f} {e1:.8f} {e2:.8f}" for kk, (e1, e2) in zip(k, e))
    f = tmp_path / "chain.bands"
    f.write_text(f"0.0\n{k[0]:.6f} {k[-1]:.6f}\n{e.min():.6f} {e.max():.6f}\n2 1 {len(k)}\n{rows}\n"
                 f"2\n{k[0]:.6f} 'Gamma'\n{k[-1]:.6f} 'X'\n")
    assert bs.main([str(f), "--code", "siesta", "--out", str(tmp_path / "bands"), "--json", str(tmp_path / "b.json")]) == 0
    r = read_json(tmp_path / "b.json")
    assert r["gap_eV"] == pytest.approx(2 * delta, abs=1e-6)
    assert r["VBM_eV"] == pytest.approx(-delta, abs=1e-6) and r["CBM_eV"] == pytest.approx(delta, abs=1e-6)
    assert r["gap_kind"] == "direct"
    assert r["reference"] == "VBM" and r["reference_eV"] == pytest.approx(-delta, abs=1e-6)
    assert [lab for _, lab in r["ticks"]] == ["Γ", "X"]
    assert (tmp_path / "bands.png").is_file() and (tmp_path / "bands.caveats.txt").is_file()
    # regression: --no-plot used to write a JSON without the gap (it was computed only while drawing)
    assert bs.main([str(f), "--code", "siesta", "--no-plot", "--json", str(tmp_path / "np.json")]) == 0
    r2 = read_json(tmp_path / "np.json")
    assert {k: r2[k] for k in ("gap_eV", "gap_kind", "VBM_eV", "CBM_eV", "reference")} == \
        {k: r[k] for k in ("gap_eV", "gap_kind", "VBM_eV", "CBM_eV", "reference")}


# ----------------------------------------------------------------------------- dos_plot


def test_dos_one_dimensional_chain_van_hove_free_value(tmp_path):
    """1D nearest-neighbour band E = -2 t cos(k a): g(0) = 1 / (2 pi t) per state, away from the van Hove
    edges. Gaussian broadening sigma shifts it by ~sigma^2 / (8 t^2) (3e-4 here); the k sum on 4000
    points by less. Then dos_plot picks the VBM as reference for a gapped two-band chain."""
    from compmattools import io
    from compmattools.tools import dos_plot

    t, nk = 1.0, 4000
    ka = (np.arange(nk) + 0.5) / nk * 2 * np.pi - np.pi        # full zone, uniform weights
    e = (-2 * t * np.cos(ka))[None, :, None]
    f = write_eigenval(tmp_path / "EIGENVAL", np.c_[ka / (2 * np.pi), np.zeros((nk, 2))], e, np.ones_like(e) * 0.5)
    grid, dos = io.broadened_dos(io.read_eigenvalues(f, "vasp"), sigma=0.05, emin=-0.5, emax=0.5, npts=1001)
    assert dos[0][500] == pytest.approx(1 / (2 * np.pi * t), rel=1e-3)

    delta = 0.4
    ka2, e2 = ionic_chain(400, delta=delta)
    E = e2.T[None, :, :].transpose(0, 2, 1)                    # [1, nk, 2]
    occ = np.zeros_like(E); occ[..., 0] = 1.0
    f2 = write_eigenval(tmp_path / "EIGENVAL_gap", np.c_[ka2 / (2 * np.pi), np.zeros((len(ka2), 2))], E, occ, 2)
    assert dos_plot.main([str(f2), "--code", "vasp", "--out", str(tmp_path / "dos"), "--json", str(tmp_path / "d.json")]) == 0
    r = read_json(tmp_path / "d.json")
    assert r["reference"] == "VBM" and r["reference_eV"] == pytest.approx(-delta, abs=1e-6)
    assert r["edges"]["gap_eV"] == pytest.approx(2 * delta, abs=1e-6)


def test_dos_overlap_integral_of_two_gaussian_projections(tmp_path):
    """Two Gaussian projections (QE projwfc layout): int g1 g2 dE = exp(-d^2 / (2 s^2)) / sqrt(2 pi s^2),
    s^2 = s1^2 + s2^2, d = mu1 - mu2; / 4 because the reader converts the unpolarised files to per spin.
    Simpson on a 0.002 eV grid."""
    from compmattools.tools import dos_plot

    E = np.linspace(-10, 10, 10001)
    gauss = lambda mu, s: np.exp(-(E - mu) ** 2 / (2 * s ** 2)) / (s * np.sqrt(2 * np.pi))  # noqa: E731
    pd = tmp_path / "pdos"
    pd.mkdir()
    for n, (el, mu, s) in enumerate([("Si", -1.0, 0.3), ("O", -0.5, 0.4)], 1):
        np.savetxt(pd / f"x.pdos_atm#{n}({el})_wfc#1(p)", np.c_[E, gauss(mu, s), gauss(mu, s)], header="E (eV)  ldos(E)  pz(E)")
    ka, e2 = ionic_chain(50, delta=0.4)
    E2 = e2[None]
    occ = np.zeros_like(E2); occ[..., 0] = 1.0
    f = write_eigenval(tmp_path / "EIGENVAL", np.c_[ka / (2 * np.pi), np.zeros((len(ka), 2))], E2, occ, 2)
    assert dos_plot.main([str(f), "--code", "vasp", "--pdos", str(pd), "--reference", "0", "--window", "-8", "8",
                          "--overlap", "--no-plot", "--out", str(tmp_path / "dos"), "--json", str(tmp_path / "d.json")]) == 0
    ov = read_json(tmp_path / "d.json")["overlaps_per_spin"]
    s2 = 0.3 ** 2 + 0.4 ** 2
    # projwfc.x files of an unpolarised run count both spins; the library works per spin (each curve / 2)
    exact = np.exp(-0.5 ** 2 / (2 * s2)) / np.sqrt(2 * np.pi * s2) / 4
    (key, val), = ov.items()
    assert set(key.split(" vs ")) == {"Si p", "O p"}
    assert val[0] == pytest.approx(exact, rel=1e-6)


# ----------------------------------------------------------------------------- energy_levels


def huckel_benzene(alpha=-5.0, beta=-2.5):
    """Hueckel pi levels of benzene: alpha + 2 beta cos(2 pi j / 6): degeneracies 1, 2, 2, 1; gap 2 |beta|."""
    return np.sort(alpha + 2 * beta * np.cos(2 * np.pi * np.arange(6) / 6))


def test_energy_levels_huckel_benzene_degeneracies(tmp_path):
    from compmattools.tools import energy_levels

    beta = -2.5
    e = huckel_benzene(beta=beta)[None, None, :]
    occ = np.zeros_like(e); occ[..., :3] = 1.0
    f = write_eigenval(tmp_path / "EIGENVAL", np.zeros((1, 3)), e, occ, 6)
    assert energy_levels.main([str(f), "--code", "vasp", "--out", str(tmp_path / "lv"), "--json", str(tmp_path / "l.json")]) == 0
    r = read_json(tmp_path / "l.json")
    g = [(round(x["E_minus_ref_eV"], 6), x["degeneracy"], x["occupied"]) for x in r["groups"]]
    b = abs(beta)
    assert g == [(round(-b, 6), 1, 1), (0.0, 2, 2), (round(2 * b, 6), 2, 0), (round(3 * b, 6), 1, 0)]
    assert r["edges"]["gap_eV"] == pytest.approx(2 * b, abs=1e-6)


def nv_like_levels():
    """Spin-polarised Gamma levels of a model defect supercell (eV): host valence -3, -2, -1 in both spins;
    in the gap a1 (up 0.30 occ, down 0.35 occ) and e x 2 (up 1.00 occ, down 1.60 empty); host CBM 4.0."""
    up = np.array([-3, -2, -1, 0.30, 1.00, 1.00, 4.0])
    dn = np.array([-3, -2, -1, 0.35, 1.60, 1.60, 4.0])
    e = np.stack([up, dn])[:, None, :]
    occ = np.zeros_like(e)
    occ[0, 0, :6] = 1
    occ[1, 0, :4] = 1
    return e, occ


def test_energy_levels_bulk_vbm_reference_on_a_model_defect(tmp_path):
    """--reference bulk-VBM skips the singly occupied in-gap levels and returns the host VBM (-1 eV)."""
    from compmattools.tools import energy_levels

    e, occ = nv_like_levels()
    f = write_eigenval(tmp_path / "EIGENVAL", np.zeros((1, 3)), e, occ, 10)
    assert energy_levels.main([str(f), "--code", "vasp", "--reference", "bulk-VBM", "--no-plot",
                               "--json", str(tmp_path / "l.json")]) == 0
    r = read_json(tmp_path / "l.json")
    assert r["reference_eV"] == pytest.approx(-1.0)
    grp = {(x["spin"], round(x["E_minus_ref_eV"], 6)): (x["degeneracy"], x["occupied"]) for x in r["groups"]}
    assert grp[(0, 2.0)] == (2, 2) and grp[(1, 2.6)] == (2, 0) and grp[(1, 1.35)] == (1, 1)


# ----------------------------------------------------------------------------- orbital_cubes


def test_orbital_cubes_band_selection_and_generated_inputs(tmp_path):
    """Benzene: HOMO = band 3, LUMO = band 4 (1-based). Model defect: --defect selects the in-gap bands 4-6.
    The generated inputs carry those indices (QE kband; ORCA counts from 0)."""
    import argparse

    from compmattools import io
    from compmattools.tools import orbital_cubes as oc

    e = huckel_benzene()[None, None, :]
    occ = np.zeros_like(e); occ[..., :3] = 1.0
    ev = io.read_eigenvalues(write_eigenval(tmp_path / "EIGENVAL", np.zeros((1, 3)), e, occ, 6), "vasp")
    args = argparse.Namespace(bands=None, defect=False, spin=1, orbitals=["homo-1", "homo", "lumo", "lumo+1"],
                              prefix="pw", outdir="./out", grid=80)
    assert oc.frontier(ev) == (2, 3)
    assert oc.select_bands(ev, args) == [2, 3, 4, 5]

    ed, od = nv_like_levels()
    evd = io.read_eigenvalues(write_eigenval(tmp_path / "EIGENVAL_d", np.zeros((1, 3)), ed, od, 10), "vasp")
    args.defect = True
    assert oc.select_bands(evd, args) == [4, 5, 6]

    out = tmp_path / "qe"; out.mkdir()
    oc.write_inputs("qe", [3, 4], args, out)
    assert re.search(r"kband = 3\b", (out / "pp_band3.in").read_text())
    out = tmp_path / "orca"; out.mkdir()
    script = oc.write_inputs("orca", [3], args, out).read_text()
    assert "printf '1\\n1\\n2\\n2\\n" in script                 # MO 3 (1-based) is index 2 for orca_plot


# ----------------------------------------------------------------------------- vibrational_spectrum


def test_vibrational_spectrum_modes_match_the_file(tmp_path):
    """Real Gaussian 16 output of divinylbenzene (20 atoms): 3N - 6 = 54 real modes, every frequency equal to
    the 'Frequencies --' lines of the file, and the JSON intensities equal the 'IR Inten' lines."""
    from pathlib import Path

    from compmattools.tools import vibrational_spectrum as vs

    f = Path(__file__).parent / "fixtures" / "cclib" / "Gaussian16" / "dvb_raman.out"
    if not f.exists():
        pytest.skip("fixture missing")
    assert vs.main([str(f), "--code", "gaussian", "--no-plot", "--json", str(tmp_path / "v.json")]) == 0
    r = read_json(tmp_path / "v.json")
    text = f.read_text()
    freqs = [float(x) for line in re.findall(r"Frequencies --(.*)", text) for x in line.split()]
    ir = [float(x) for line in re.findall(r"IR Inten\s+--(.*)", text) for x in line.split()]
    assert len(r["modes"]) == 3 * 20 - 6 == len(freqs) and not r["imaginary_modes_cm1"]
    assert [m["freq_cm1"] for m in r["modes"]] == pytest.approx(freqs, abs=1e-4)
    assert [m["IR"] for m in r["modes"]] == pytest.approx(ir, abs=1e-4)


# ----------------------------------------------------------------------------- thermal_properties (phonopy)


def test_phonopy_thermal_properties_of_an_einstein_solid(tmp_path):
    """One atom with on-site force constants only: every phonon has the same frequency nu, so phonopy's
    thermal properties must equal the Einstein solid, 3 modes per atom (x = h nu / kT):
        Cv = 3 R x^2 e^x / (e^x - 1)^2,  S = 3 R [x / (e^x - 1) - ln(1 - e^-x)],
        F = 3 N_A [h nu / 2 + kT ln(1 - e^-x)],  E = 3 N_A h nu [1/2 + 1 / (e^x - 1)].
    The tool must report phonopy's numbers at T on the grid, and null off the grid."""
    phonopy = pytest.importorskip("phonopy")
    from phonopy.structure.atoms import PhonopyAtoms
    from scipy import constants as sc

    from compmattools.tools import thermal_properties as tp

    ph = phonopy.Phonopy(PhonopyAtoms(symbols=["Si"], cell=np.eye(3) * 3.0, scaled_positions=[[0, 0, 0]]), np.eye(3))
    ph.force_constants = np.eye(3)[None, None] * 5.0
    ph.run_mesh([4, 4, 4])
    nu = ph.get_frequencies([0, 0, 0])[0] * 1e12                  # Hz; identical at every q
    assert np.allclose(ph.mesh.frequencies * 1e12, nu)
    ph.run_thermal_properties(t_min=0, t_max=1000, t_step=50)
    d = tmp_path / "einstein"; d.mkdir()
    ph.write_yaml_thermal_properties(filename=str(d / "thermal_properties.yaml"))

    assert tp.main([str(d), "--labels", "E", "--at-T", "300", "325", "--no-plot", "--json", str(tmp_path / "t.json")]) == 0
    r = read_json(tmp_path / "t.json")["E"]["at_T_K"]
    assert r["325"] is None
    T = 300.0
    x = sc.h * nu / (sc.k * T)
    R = sc.R
    cv = 3 * R * x ** 2 * np.exp(x) / np.expm1(x) ** 2
    S = 3 * R * (x / np.expm1(x) - np.log(-np.expm1(-x)))
    F = 3 * sc.N_A * (sc.h * nu / 2 + sc.k * T * np.log(-np.expm1(-x))) / 1000
    E = 3 * sc.N_A * sc.h * nu * (0.5 + 1 / np.expm1(x)) / 1000
    v = r["300"]
    assert v["Cv_J_K_mol"] == pytest.approx(cv, rel=1e-4)
    assert v["S_J_K_mol"] == pytest.approx(S, rel=1e-4)
    assert v["F_kJ_mol"] == pytest.approx(F, rel=1e-4)
    assert v["E_kJ_mol"] == pytest.approx(E, rel=1e-4)


# ----------------------------------------------------------------------------- structural tools


def test_c3v_defects_symmetry_of_nv_and_substitution(tmp_path):
    """64-atom cubic diamond cell. NV (centre vacancy, first neighbour N): the defect pair lies on a <111>
    axis, so the cell's space group is R3m (160, point group 3m = C3v). A lone substitution keeps the
    site symmetry Td: P-43m (215). The NV cell has 63 atoms, one N."""
    import spglib
    from ase.build import bulk
    from ase.io import read

    from compmattools.tools import c3v_defects as cd

    def sg(atoms):
        return spglib.get_symmetry_dataset((atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers), symprec=1e-3).number

    cell = bulk("C", "diamond", a=3.567, cubic=True) * (2, 2, 2)
    assert sg(cell) == 227
    info = cd.substitute_and_write(cell.copy(), ["V", "N", "C", "C"], tmp_path / "NV.vasp")
    nv = read(tmp_path / "NV.vasp")
    assert len(nv) == 63 and list(nv.symbols).count("N") == 1 and info["vacancy_indices"] == [info["central_index"]]
    assert sg(nv) == 160
    cd.substitute_and_write(cell.copy(), ["N", "C", "C", "C"], tmp_path / "Ns.vasp")
    assert sg(read(tmp_path / "Ns.vasp")) == 215


def graphene_bilayer(d=3.35, c=25.0, z0=10.0):
    from ase import Atoms

    a = 2.46
    cell = [[a, 0, 0], [-a / 2, a * np.sqrt(3) / 2, 0], [0, 0, c]]
    frac = [[0, 0, z0 / c], [1 / 3, 2 / 3, z0 / c], [1 / 3, 2 / 3, (z0 + d) / c], [2 / 3, 1 / 3, (z0 + d) / c]]  # AB
    return Atoms("C4", scaled_positions=frac, cell=cell, pbc=True)


def test_bilayer_info_graphene_ab(tmp_path):
    """AB graphene bilayer, layers at 10 and 13.35 A in a 25 A cell: interlayer 3.35, thickness 3.35, vacuum 21.65."""
    pytest.importorskip("sklearn", reason="bilayer_info needs scikit-learn (extra [ml])")
    from compmattools.tools.bilayer_info import bilayer_info

    graphene_bilayer().write(tmp_path / "POSCAR", format="vasp")
    vac, thick, inter = bilayer_info(str(tmp_path / "POSCAR"))
    assert inter == pytest.approx(3.35, abs=1e-6)
    assert thick == pytest.approx(3.35, abs=1e-6)
    assert vac == pytest.approx(25.0 - 3.35, abs=1e-6)


def test_layer_distances_graphene_shells(capsys, tmp_path):
    """One graphene layer, 3 x 3 cell: the in-layer shells are a / sqrt(3), a, 2 a / sqrt(3), ... (a = 2.46 A)."""
    from ase.build import graphene

    from compmattools.tools import layer_distances as ld

    g = graphene(a=2.46, vacuum=8.0) * (3, 3, 1)
    g.write(tmp_path / "POSCAR", format="vasp")
    layers = ld.classify_distances(ld.read_poscar(str(tmp_path / "POSCAR")))
    assert len(layers) == 1
    out = capsys.readouterr().out
    shell = {}
    for rank, d in re.findall(r"(\d+)th shortest: .*: ([\d.]+) Å", out):
        shell.setdefault(int(rank), float(d))
    a = 2.46
    assert [shell[i] for i in (1, 2, 3)] == pytest.approx([a / np.sqrt(3), a, 2 * a / np.sqrt(3)], abs=1e-3)


def test_chem_groups_known_molecules(capsys, tmp_path):
    """Methane, ethane, ethylene, benzene, methanol and water, 12 A apart in a box: the counts are exact."""
    from ase import Atoms
    from ase.build import molecule

    from compmattools.tools import chem_groups

    mols = ["CH4", "C2H6", "C2H4", "C6H6", "CH3OH", "H2O"]
    atoms = Atoms(cell=[12 * len(mols), 15, 15], pbc=True)
    for i, m in enumerate(mols):
        x = molecule(m)
        x.translate([12 * i + 6, 7.5, 7.5] - x.get_center_of_mass())
        atoms += x
    atoms.write(tmp_path / "box.xyz", format="extxyz")
    chem_groups.main([str(tmp_path / "box.xyz")])
    out = capsys.readouterr().out
    n = {k: int(v) for k, v in re.findall(r"Number of ([\w ]+?)(?: groups| molecules| atoms)?: (\d+)", out)}
    assert n["CH4"] == 1 and n["CH3"] == 3 and n["CH2"] == 2 and n["CH"] == 6
    assert n["hydroxyl"] == 1 and n["water"] == 1 and n["isolated carbon"] == 0 and n["isolated"] == 0


def test_structure_grid_symmetry_and_count(tmp_path):
    """Two-atom cells at (0,0,0) and (1/2,1/2,1/2): a = b = c with equal atoms is bcc (Im-3m, 229), with
    different atoms CsCl (Pm-3m, 221); a = b != c with equal atoms is body-centred tetragonal (I4/mmm, 139).
    The grid holds n_a n_b n_c x (pairs with i <= j) cells."""
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    from compmattools.tools.structure_grid import generate

    s = generate(["Li", "Cs"], [3.0, 4.0], [3.0, 4.0], [3.0, 5.0])
    assert len(s) == 2 * 2 * 2 * 3
    by = {(tuple(np.round(x.lattice.abc, 6)), x.composition.reduced_formula): SpacegroupAnalyzer(x).get_space_group_number()
          for x in s}
    assert by[((3.0, 3.0, 3.0), "Li")] == 229
    assert by[((3.0, 3.0, 3.0), "CsLi")] == 221
    assert by[((3.0, 3.0, 5.0), "Cs")] == 139


def hexagonal(a):
    from pymatgen.core import Lattice, Structure

    return Structure(Lattice.hexagonal(a, 20.0), ["C", "C"], [[0, 0, 0.5], [1 / 3, 2 / 3, 0.5]])


def test_bilayers_commensurate_fallback_finds_the_exact_match():
    """Film a = 2.46 A on a substrate with a = 4.92 A: 2 x 2 film cells match 1 x 1 substrate cells with zero
    strain and zero angle change. The near-commensurate search must return that cell first."""
    from compmattools.tools.bilayers import best_near_commensurate

    best = best_near_commensurate(hexagonal(2.46), hexagonal(4.92))[0]
    assert best["score"] == pytest.approx(0.0, abs=1e-9)
    assert abs(np.linalg.det(best["Mf"])) == 4 and abs(np.linalg.det(best["Ms"])) == 1
