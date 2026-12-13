"""Readers checked on real program output from the PI's own small validation runs.

The data are not in the repository: set COMPMATTOOLS_VALIDATION_DATA to the folder that holds
setonix_20261202/ (QE 7.4.1 and VASP 6.4.3 runs made for these checks, inputs from make_inputs.py)
gadi_vasp_C_atom_PBE/ (a VASP LORBIT = 11 run), gadi_20261202/siesta/ (SIESTA 5.4.2 on gadi),
gadi_20261213/newcodes/cp2k/ (CP2K 2026.2 on gadi) and abinit_tests_9be8702/ (reference outputs of the
ABINIT test suite, tests/tutorial/Refs at commit 9be8702, copied unchanged).
Without it every test here skips.

Each check compares the library with a number the program itself prints elsewhere, or with a
closed-form relation between printed quantities. Nothing is fitted.
"""

import json
import os
import re
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(os.environ.get("COMPMATTOOLS_VALIDATION_DATA", "/nonexistent"))
QE = ROOT / "setonix_20261202" / "qe"
VASP = ROOT / "setonix_20261202" / "vasp"
GADI = ROOT / "gadi_vasp_C_atom_PBE"
SIESTA = ROOT / "gadi_20261202" / "siesta"
QC = ROOT / "gadi_20261213" / "qc"
CP2K = ROOT / "gadi_20261213" / "newcodes" / "cp2k"
ABI = ROOT / "abinit_tests_9be8702"


def need(*paths):
    for p in paths:
        if not Path(p).exists():
            pytest.skip(f"validation data not found: {p} (set COMPMATTOOLS_VALIDATION_DATA)")


def results(path):
    return json.loads(Path(path).read_text())["results"]


# ----------------------------------------------------------------------------- Quantum ESPRESSO


def test_qe_projected_dos_integrates_to_the_loewdin_charges():
    """projwfc.x pDOS files summed per element and l, integrated to E_F and multiplied by 2 spins, equal
    the Loewdin charges that projwfc.x prints (Si: 2 atoms x s, p) within 1e-3 electrons."""
    from compmattools import io
    from compmattools.compat import trapezoid

    need(QE / "si_projwfc.out", QE / "si.pdos_tot")
    pd = io.read_projected_dos(QE, "qe")
    ef = float(re.search(r"the Fermi energy is\s+([-\d.]+)", (QE / "si_nscf.out").read_text()).group(1))
    E = np.asarray(pd.energies)
    occ = E <= ef
    out = (QE / "si_projwfc.out").read_text()
    s = sum(float(x) for x in re.findall(r"total charge =\s+[\d.]+, s =\s+([\d.]+)", out))
    p = sum(float(x) for x in re.findall(r"total charge =\s+[\d.]+, p =\s+([\d.]+)", out))
    # the library's unit is states/eV per spin: x 2 for the electrons of an unpolarised run
    assert 2 * trapezoid(np.asarray(pd.projections["Si s"])[0][occ], E[occ]) == pytest.approx(s, abs=1e-3)
    assert 2 * trapezoid(np.asarray(pd.projections["Si p"])[0][occ], E[occ]) == pytest.approx(p, abs=1e-3)


def test_qe_bands_run_gap_and_edges(tmp_path):
    """A pw.x 'bands' run prints no Fermi level: the filling comes from the electron count. The band tool
    must agree with an independent parse of the eigenvalue blocks, put the VBM at Gamma (the scf run's
    'highest occupied level') and find an indirect gap with the CBM on Gamma-X."""
    from compmattools.tools import band_structure as bs

    need(QE / "si_bands.out", QE / "si_scf.out")
    assert bs.main([str(QE / "si_bands.out"), "--code", "qe", "--labels", "L", "G", "X", "--label-index", "0", "30", "60",
                    "--no-plot", "--json", str(tmp_path / "b.json")]) == 0
    r = results(tmp_path / "b.json")
    t = (QE / "si_bands.out").read_text()
    t = t[t.index("End of band structure calculation"):]
    E = np.array([[float(x) for x in re.findall(r"-?\d+\.\d+", m.group(1))]
                  for m in re.finditer(r"bands \(ev\):\s*\n\s*\n(.*?)\n\s*\n", t, re.S)])
    assert E.shape == (61, 8)
    homo_scf = float(re.search(r"highest occupied level \(ev\):\s+([-\d.]+)", (QE / "si_scf.out").read_text()).group(1))
    assert E[:, 3].argmax() == 30 and r["VBM_eV"] == pytest.approx(E[:, 3].max()) == pytest.approx(homo_scf, abs=1e-4)
    assert r["CBM_eV"] == pytest.approx(E[:, 4].min()) and 30 < E[:, 4].argmin() < 60
    assert r["gap_kind"] == "indirect" and r["gap_eV"] == pytest.approx(E[:, 4].min() - E[:, 3].max(), abs=1e-6)


def test_qe_dynmat_ir_intensity_equals_born_charge_formula(tmp_path):
    """c-BN at Gamma. For the triply degenerate TO mode of a two-atom cell the IR intensity is
    (Z*)^2 / mu per mode, Z* the Born charge after the acoustic sum rule (mean of +Z_B and -Z_N), mu the
    reduced mass; dynmat.x reports it in (D/A)^2/amu, 1 e = 4.80320 D/A. The tool must read those numbers,
    and report the three acoustic modes as zero modes, not as imaginary ones."""
    from scipy import constants as sc

    from compmattools.tools import vibrational_spectrum as vs

    need(QE / "bn_dynmat.out", QE / "bn_ph.out")
    assert vs.main([str(QE / "bn_dynmat.out"), "--code", "qe", "--no-plot", "--json", str(tmp_path / "v.json")]) == 0
    r = results(tmp_path / "v.json")
    assert r["imaginary_modes_cm1"] == [] and len(r["zero_modes_cm1"]) == 3
    ph = (QE / "bn_ph.out").read_text()
    zb, zn = (float(x) for x in re.findall(r"Mean Z\*:\s+([-\d.]+)", ph)[:2])
    z = (zb - zn) / 2                                                  # ASR: the mean of |Z_B| and |Z_N|
    inp = (QE / "bn_scf.in").read_text()
    mb, mn = (float(re.search(rf"^{el}\s+([\d.]+)", inp, re.M).group(1)) for el in ("B", "N"))
    mu = mb * mn / (mb + mn)
    debye_per_eA = sc.e * 1e-10 / (1e-21 / sc.c)
    to = [m for m in r["modes"] if m["freq_cm1"] > 100]
    assert len(to) == 3
    for m in to:
        assert m["IR"] == pytest.approx(z ** 2 / mu * debye_per_eA ** 2, rel=2e-4)


# ----------------------------------------------------------------------------- VASP


def test_vasp_lorbit_element_pdos_equals_doscar_columns():
    """vasprun.xml element-projected DOS (pymatgen path) against the DOSCAR atom block summed over lm,
    read independently: same energies (DOSCAR prints 3 decimals) and densities within 3e-4 relative."""
    from compmattools import io

    need(GADI / "vasprun.xml", GADI / "DOSCAR")
    pd = io.read_projected_dos(GADI / "vasprun.xml", "vasp")
    lines = (GADI / "DOSCAR").read_text().splitlines()
    nedos = int(float(lines[5].split()[2]))
    blk = np.array([ln.split() for ln in lines[6 + nedos + 1: 6 + 2 * nedos + 1]], float)
    assert np.allclose(pd.energies, blk[:, 0], atol=5.1e-4)
    p = np.asarray(pd.projections["C"])
    for s, cols in ((0, slice(1, None, 2)), (1, slice(2, None, 2))):
        ref = blk[:, cols].sum(axis=1)
        big = ref > 0.1
        assert np.max(np.abs(p[s][big] - ref[big]) / ref[big]) < 3e-4


# ----------------------------------------------------------------------------- SIESTA


def mulliken_by_l(out_text):
    """Mulliken orbital populations summed over atoms per l, from the 'Atomic and Orbital Populations' block."""
    blk = out_text[out_text.index("mulliken: Atomic and Orbital Populations"):out_text.index("mulliken: Qtot")]
    lines = blk.splitlines()
    i = next(k for k, ln in enumerate(lines) if ln.split()[:3] == ["Atom", "Qatom", "Qorb"])
    labels, j = [], i + 1
    while not lines[j].split()[0].isdigit():
        labels += lines[j].split()
        j += 1
    vals = []
    for ln in lines[j:]:
        t = ln.split()
        if not t:
            continue
        vals += [float(x) for x in (t[2:] if t[0].isdigit() and len(t) > 1 and "." in t[1] else t)]
    norb = len(labels)
    vals = np.array(vals).reshape(-1, norb)
    lof = {"s": "s", "p": "p", "P": "d"}
    out, count = {}, {}
    for k, lab in enumerate(labels):
        l = lof[lab.lstrip("0123456789")[0]]
        out[l] = out.get(l, 0.0) + vals[:, k].sum()
        count[l] = count.get(l, 0) + vals.shape[0]
    return out, count


def test_siesta_bands_and_eig_agree():
    """.bands (path) and .EIG (scf mesh, Gamma included): same E_F, same VBM at Gamma; the path CBM lies on
    Gamma-X between mesh points, so it is at or below the mesh CBM; the gap is indirect."""
    from compmattools import io
    from compmattools.plotting import band_info

    need(SIESTA / "si2.bands", SIESTA / "si2.EIG")
    bp = io.read_band_path(SIESTA / "si2.bands", "siesta")
    ev = io.read_eigenvalues(SIESTA / "si2.EIG", "siesta")
    r = band_info(bp)
    assert bp.efermi == pytest.approx(ev.efermi, abs=1e-6)
    assert r["VBM_eV"] == pytest.approx(ev.edges()["HOMO_eV"], abs=1e-4)
    assert r["CBM_eV"] <= ev.edges()["LUMO_eV"] + 1e-6 and r["gap_kind"] == "indirect"
    assert [lab for _, lab in bp.ticks] == ["L", "\u0393", "X"]


def test_siesta_pdos_integrates_to_the_mulliken_populations():
    """.PDOS summed per l, integrated to E_F (states per spin, x 2 spins) equals the Mulliken orbital
    populations of the .out summed over the two atoms. Tolerance: 0.0005 per printed value summed (the
    populations are printed to 3 decimals) plus 0.002 because the PDOS uses its own 12^3 k-mesh."""
    from compmattools import io
    from compmattools.compat import trapezoid

    need(SIESTA / "si2.PDOS", SIESTA / "si2.out")
    pd = io.read_projected_dos(SIESTA / "si2.PDOS", "siesta")
    E = np.asarray(pd.energies)
    occ = E <= pd.efermi
    mull, count = mulliken_by_l((SIESTA / "si2.out").read_text())
    assert sum(mull.values()) == pytest.approx(8.0, abs=1e-3)
    for l, q in mull.items():
        key = next(k for k in pd.projections if k.endswith(" " + l))
        tol = 0.0005 * count[l] + 0.002
        assert 2 * trapezoid(np.asarray(pd.projections[key])[0][occ], E[occ]) == pytest.approx(q, abs=tol), l


def test_siesta_md_velocities_reproduce_the_reported_temperature(tmp_path):
    """Si8 Nose MD (300 frames x 2 fs, .ANI): <v^2> from finite differences of the positions equals
    N_f k_B <T> / (N m) with SIESTA's Temp_ion and N_f = 3N - 3, within 1 %. (With N_f = 3N the ratio
    would be 0.874: the convention is identified, not fitted.)"""
    from scipy import constants as sc

    from compmattools.tools import vacf_from_md as vm

    need(SIESTA / "si8md.ANI", SIESTA / "si8md.out", SIESTA / "si8md.STRUCT_OUT")
    assert vm.main([str(SIESTA / "si8md.ANI"), "--timestep", "2", "--cell-from", str(SIESTA / "si8md.STRUCT_OUT"),
                    "--max-lag", "60", "--blocks", "1", "--no-plot", "--out-dir", str(tmp_path),
                    "--json", str(tmp_path / "md.json")]) == 0
    r = results(tmp_path / "md.json")
    assert r["frames"] == 300
    T = np.array([float(x) for x in re.findall(r"Temp_ion =\s+([\d.]+)", (SIESTA / "si8md.out").read_text())])
    n = 8
    pred = (3 * n - 3) * sc.k * T.mean() / (n * 28.0855 * sc.atomic_mass)
    assert r["species"]["Si"]["VACF0_m2_s2"] == pytest.approx(pred, rel=0.01)


def test_siesta5_timings_from_the_times_file():
    """SIESTA 5 writes the wall time to <label>.times; run_timings must find it and the process count."""
    from compmattools.tools.run_timings import run_timing

    need(SIESTA / "si2.out", SIESTA / "si2.times")
    secs = float(re.search(r"Total elapsed wall-clock time \(sec\)\s*=\s*([\d.]+)", (SIESTA / "si2.times").read_text()).group(1))
    t = run_timing(SIESTA / "si2.out")
    assert t["wall_time_s"] == pytest.approx(secs) and t["n_cores"] == 8


def test_vasp6_dfpt_frequencies_and_ir_of_cubic_bn(tmp_path):
    """VASP 6.4.3, c-BN, IBRION = 7 + LEPSILON. The <dynmat> eigenvalues of VASP 6 are -nu^2 in THz^2 (VASP 5:
    eV/(A^2 amu)); the reader must give the OUTCAR frequencies (cm^-1, 1e-5 relative) and the IR intensity
    (Z*)^2 / mu of the TO mode, with the Born charge and masses printed in the OUTCAR."""
    from compmattools.tools import vibrational_spectrum as vs

    d = VASP / "bn_dfpt"
    need(d / "vasprun.xml", d / "OUTCAR")
    assert vs.main([str(d / "vasprun.xml"), "--code", "vasp", "--no-plot", "--json", str(tmp_path / "v.json")]) == 0
    r = results(tmp_path / "v.json")
    out = (d / "OUTCAR").read_text()
    ref = sorted(float(x) for x in re.findall(r"f\s+=\s*[\d.]+ THz\s+[\d.]+ 2PiTHz\s+([\d.]+) cm-1", out))
    to = sorted(m["freq_cm1"] for m in r["modes"] if m["freq_cm1"] > 100)
    assert to == pytest.approx(ref, rel=1e-5) and len(r["zero_modes_cm1"]) == 3
    zb = float(re.search(r"BORN EFFECTIVE CHARGES.*?ion\s+1\s+1\s+([-\d.]+)", out, re.S).group(1))
    mb, mn = (float(x) for x in re.findall(r"POMASS =\s+([\d.]+);", out)[:2])
    for m in r["modes"]:
        if m["freq_cm1"] > 100:
            assert m["IR"] == pytest.approx(zb ** 2 / (mb * mn / (mb + mn)), rel=1e-4)


def test_cubic_bn_vasp_and_qe_agree():
    """Same c-BN structure in VASP (PAW, 500 eV) and QE (SSSP, 50 Ry): TO frequency, eps_inf and Z*(B) agree
    within 1 %, 3 % and 1 % (different pseudopotentials and cutoffs: a cross-code check, not a convergence
    test). Measured when written: 1041.6 vs 1033.0 cm^-1, 4.607 vs 4.697, 1.903 vs 1.909."""
    from compmattools import vibrations

    need(VASP / "bn_dfpt" / "vasprun.xml", QE / "bn_dynmat.out", QE / "bn_ph.out")
    fv = vibrations.read_spectrum(VASP / "bn_dfpt" / "vasprun.xml", "vasp").freqs_cm1.max()
    fq = vibrations.read_spectrum(QE / "bn_dynmat.out", "qe").freqs_cm1.max()
    assert fv == pytest.approx(fq, rel=0.01)
    out = (VASP / "bn_dfpt" / "OUTCAR").read_text()
    eps_v = float(re.search(r"MACROSCOPIC STATIC DIELECTRIC TENSOR \(including local field effects in DFT\)\s*-+\s*([\d.]+)",
                            out).group(1))
    ph = (QE / "bn_ph.out").read_text()
    eps_q = float(re.search(r"Dielectric constant in cartesian axis\s*\(\s*([\d.]+)", ph).group(1))
    assert eps_v == pytest.approx(eps_q, rel=0.03)
    zv = float(re.search(r"BORN EFFECTIVE CHARGES.*?ion\s+1\s+1\s+([-\d.]+)", out, re.S).group(1))
    zq = float(re.search(r"Mean Z\*:\s+([-\d.]+)", ph).group(1))
    assert zv == pytest.approx(zq, rel=0.01)


def test_vasp_unpolarised_pdos_is_per_spin_and_matches_the_outcar_charges():
    """ISPIN = 1 Si: the library divides VASP's DOS by 2 (per spin). Then the total integrates to N_el / 2 = 4
    up to E_F, and 2 x the Si projection equals the 'total charge' table of the OUTCAR (3 decimals)."""
    from compmattools import io
    from compmattools.compat import trapezoid

    d = VASP / "si_dos"
    need(d / "vasprun.xml", d / "OUTCAR")
    pd = io.read_projected_dos(d / "vasprun.xml", "vasp")
    ev = io.read_eigenvalues(d / "vasprun.xml", "vasp")
    E = np.asarray(pd.energies)
    occ = E <= ev.edges()["HOMO_eV"] + 0.2                               # inside the gap (0.57 eV)
    assert trapezoid(np.asarray(pd.total)[0][occ], E[occ]) == pytest.approx(4.0, abs=0.01)
    out = (d / "OUTCAR").read_text()
    tot = float(re.findall(r"^tot\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)", out, re.M)[-1])
    assert 2 * trapezoid(np.asarray(pd.projections["Si"])[0][occ], E[occ]) == pytest.approx(tot, abs=0.003)


def test_vasp_md_velocities_reproduce_the_reported_temperature(tmp_path):
    """Si8, 400 x 2 fs Nose-Hoover (XDATCAR): <v^2> from finite differences equals N_f k_B <T> / (N m) with the
    OSZICAR temperatures and N_f = 3N - 3, within 1 % (with 3N the ratio would be 0.875)."""
    from scipy import constants as sc

    from compmattools.tools import vacf_from_md as vm

    d = VASP / "si8_md"
    need(d / "XDATCAR", d / "OSZICAR")
    assert vm.main([str(d / "XDATCAR"), "--timestep", "2", "--max-lag", "60", "--blocks", "1", "--no-plot",
                    "--out-dir", str(tmp_path), "--json", str(tmp_path / "md.json")]) == 0
    r = results(tmp_path / "md.json")
    T = np.array([float(x) for x in re.findall(r"T=\s*([\d.]+)", (d / "OSZICAR").read_text())])
    mass = float(re.search(r"POMASS =\s+([\d.]+);", (d / "OUTCAR").read_text()).group(1))
    assert r["frames"] == len(T) == 400
    pred = 21 * sc.k * T.mean() / (8 * mass * sc.atomic_mass)
    assert r["species"]["Si"]["VACF0_m2_s2"] == pytest.approx(pred, rel=0.01)


def fnv(tmp_path, code, folder_or_files, dielectric, sign=1.0):
    pytest.importorskip("pymatgen.analysis.defects.corrections.freysoldt")
    from compmattools.tools import freysoldt as fr

    f = folder_or_files
    out = tmp_path / f"fnv_{code}_{sign:+.0f}.json"
    args = ["--bulk-out", str(f["bulk_out"]), "--neutral-out", str(f["q0_out"]), "--charged-out", str(f["qm1_out"]),
            "--bulk-pot", str(f["bulk_pot"]), "--charged-pot", str(f["qm1_pot"]), "--vbm-from", str(f["vbm"]),
            "--charge", "-1", "--dielectric", str(dielectric), "--defect-frac", "0", "0", "0", "--no-plot",
            "--json", str(out)]
    if code == "qe":
        args += ["--potential-unit", "Ry", "--potential-sign", str(sign)]
    assert fr.main(args) == 0
    return results(out)


def vasp_eps_inf():
    out = (VASP / "si_eps" / "OUTCAR").read_text()
    return float(re.search(r"MACROSCOPIC STATIC DIELECTRIC TENSOR \(including local field effects in DFT\)\s*-+\s*([\d.]+)",
                           out).group(1))


def vasp_fnv_files(n):
    d = VASP / f"fnv_si{n}"
    return {"bulk_out": d / "bulk" / "OUTCAR", "q0_out": d / "B_q0" / "OUTCAR", "qm1_out": d / "B_qm1" / "OUTCAR",
            "bulk_pot": d / "bulk" / "LOCPOT", "qm1_pot": d / "B_qm1" / "LOCPOT", "vbm": d / "bulk" / "vasprun.xml"}


def test_freysoldt_qe_cube_sign_and_units_against_vasp(tmp_path):
    """B_Si^- in the same 8-atom Si cell, VASP LOCPOT vs QE pp.x (plot_num = 11, Ry) cube, eps from VASP.
    The electrostatic term depends on the cell only and must agree to 1e-5 eV; with sign +1 (pp.x writes the
    potential energy of an electron, like LOCPOT) the alignment agrees with VASP within 0.15 eV, with sign -1
    it has the opposite sign. (In 8 atoms the alignment still holds pseudopotential-dependent short-range
    parts: measured 0.777 vs 0.683 eV when written.)"""
    need(VASP / "fnv_si8" / "B_qm1" / "LOCPOT", QE / "si8_B_qm1_v.cube", VASP / "si_eps" / "OUTCAR")
    eps = vasp_eps_inf()
    v = fnv(tmp_path, "vasp", vasp_fnv_files(8), eps)
    qe = {"bulk_out": QE / "si8_bulk.out", "q0_out": QE / "si8_B_q0.out", "qm1_out": QE / "si8_B_qm1.out",
          "bulk_pot": QE / "si8_bulk_v.cube", "qm1_pot": QE / "si8_B_qm1_v.cube", "vbm": QE / "si8_bulk.out"}
    qp, qm = fnv(tmp_path, "qe", qe, eps, +1.0), fnv(tmp_path, "qe", qe, eps, -1.0)
    assert qp["E_corr_electrostatic_eV"] == pytest.approx(v["E_corr_electrostatic_eV"], abs=1e-5)
    assert qp["E_corr_alignment_eV"] == pytest.approx(v["E_corr_alignment_eV"], abs=0.15)
    assert np.sign(qm["E_corr_alignment_eV"]) != np.sign(v["E_corr_alignment_eV"])


def test_freysoldt_supercell_scaling_of_boron_in_silicon(tmp_path):
    """B_Si^- in Si cells of 8, 64 and 216 atoms (VASP 6.4.3, unrelaxed, equivalent Gamma-centred meshes 6/3/2,
    eps_inf from the Si LEPSILON run). Checks: (1) the FNV electrostatic term scales as 1/L to 1e-3 (closed form
    q^2 alpha_M / (2 eps L) for the same model charge); (2) from 64 to 216 atoms the corrected eps(0/-) changes
    at least 3 times less than the uncorrected one, and by less than 0.05 eV. Measured when written:
    uncorrected -0.119 -> -0.018 eV, corrected 0.121 -> 0.104 eV. The 8-atom cell is outside the FNV regime
    (alignment 0.78 eV) and is only used for the 1/L check."""
    need(*(VASP / f"fnv_si{n}" / "B_qm1" / "LOCPOT" for n in (8, 64, 216)), VASP / "si_eps" / "OUTCAR")
    eps = vasp_eps_inf()
    r = {n: fnv(tmp_path, "vasp", vasp_fnv_files(n), eps) for n in (8, 64, 216)}
    es = {n: r[n]["E_corr_electrostatic_eV"] for n in r}
    # 1e-3: the package's reciprocal-space sum has a finite cutoff and the model charge a finite width
    # (as in the Ewald benchmark of tests/test_freysoldt.py); measured 2.3e-4 for 64 vs 8 atoms
    assert es[64] == pytest.approx(es[8] / 2, rel=1e-3) and es[216] == pytest.approx(es[8] / 3, rel=1e-3)
    unc = {n: r[n]["E_q-1_eV"] - r[n]["E_q0_eV"] - r[n]["VBM_bulk_eV"] for n in r}
    cor = {n: r[n]["epsilon_0/-1_above_VBM_eV"] for n in r}
    assert cor[64] == pytest.approx(unc[64] + r[64]["E_corr_FNV_eV"], abs=1e-9)
    d_unc, d_cor = abs(unc[216] - unc[64]), abs(cor[216] - cor[64])
    assert d_cor < d_unc / 3 and d_cor < 0.05


# ----------------------------------------------------------------------------- molecular codes, one molecule


QC_FILES = {"gaussian": "h2o_g16.log", "psi4": "h2o_psi4.out", "nwchem": "h2o_nwchem.out", "gamess": "h2o_gamess.log"}


def test_four_molecular_codes_agree_on_water():
    """The same water HF/6-31G optimisation + frequencies (gadi, 2026-12-13) in Gaussian 16 and Psi4 1.9.1 (own
    readers) and NWChem 7.0.0 and GAMESS 2024-R2 (cclib): HOMO and LUMO within 3 meV (GAMESS prints 4 decimals
    in Eh), the three real frequencies within 0.05 cm^-1, IR intensities within 1e-3 relative. Each code is
    detected from its file. Same method and basis: any difference above print precision is a reader error."""
    pytest.importorskip("cclib")
    from compmattools import registry

    need(*(QC / f for f in QC_FILES.values()))
    res = {}
    for code, f in QC_FILES.items():
        assert registry.detect(QC / f) == code
        ev, sp = registry.read("eigenvalues", QC / f), registry.read("spectrum", QC / f)
        real = sp.freqs_cm1 > 5
        res[code] = (ev.edges()["HOMO_eV"], ev.edges()["LUMO_eV"], np.sort(sp.freqs_cm1[real]),
                     sp.ir[real][np.argsort(sp.freqs_cm1[real])])
    ref = res["gaussian"]
    for code, (homo, lumo, f, ir) in res.items():
        assert homo == pytest.approx(ref[0], abs=3e-3) and lumo == pytest.approx(ref[1], abs=3e-3), code
        assert len(f) == 3 and np.allclose(f, ref[2], atol=0.05), code
        # 1e-3: GAMESS prints IR intensities in D^2/(amu A^2), converted by cclib; measured 7.5e-4 on the weak
        # 2.96 km/mol mode (0.002 km/mol), below 2e-4 on the strong ones
        assert np.allclose(ir, ref[3], rtol=1e-3), code


def test_efnv_supercell_scaling_of_boron_in_silicon(tmp_path):
    """eFNV (own implementation) on the B_Si^- series (VASP 6.4.3, 64 and 216 atoms): the point-charge lattice
    energy equals the FNV electrostatic term (0.1342, 0.0895 eV), and the corrected eps(0/-) changes by less than
    5 meV from 64 to 216 atoms (measured 1 meV; FNV 17 meV; uncorrected 101 meV)."""
    from compmattools.tools import efnv as tool

    need(*(VASP / f"fnv_si{n}" / "B_qm1" / "OUTCAR" for n in (64, 216)), VASP / "si_eps" / "OUTCAR")
    eps = vasp_eps_inf()
    out = {}
    for n in (64, 216):
        d = VASP / f"fnv_si{n}"
        f = tmp_path / f"e{n}.json"
        assert tool.main(["--bulk", str(d / "bulk" / "OUTCAR"), "--defect", str(d / "B_qm1" / "OUTCAR"), "--charge", "-1",
                          "--dielectric", str(eps), "--neutral", str(d / "B_q0" / "OUTCAR"),
                          "--vbm-from", str(d / "bulk" / "vasprun.xml"), "--no-plot", "--json", str(f)]) == 0
        out[n] = results(f)
    assert out[64]["E_lat_eV"] == pytest.approx(0.1342, abs=2e-4) and out[216]["E_lat_eV"] == pytest.approx(0.0895, abs=2e-4)
    assert abs(out[216]["eps_corrected_eV"] - out[64]["eps_corrected_eV"]) < 0.005


# ----------------------------------------------------------------------------- CP2K 2026.2 (gadi)


def test_cp2k_eigenvalues_gap_equals_the_printed_band_gap():
    """Si64, PBE, Gamma point: 128 doubly occupied MOs; HOMO-LUMO gap equals the 'MO| Band gap' CP2K prints
    (to its print precision, 1e-6 Ha = 2.7e-5 eV)."""
    from compmattools import registry

    need(CP2K / "si64.out")
    f = CP2K / "si64.out"
    assert registry.detect(f) == "cp2k"
    ev = registry.read("eigenvalues", f)
    assert ev.occupied_mask().sum() == 128
    printed = float(re.search(r"MO\| Band gap:\s+([\d.]+) a\.u\.", f.read_text()).group(1)) * 27.211386245988
    assert abs(ev.edges()["gap_eV"] - printed) < 3e-5


def test_cp2k_pdos_matches_the_mo_print_and_counts_the_electrons():
    """The .pdos MO energies equal the output's MO print; per-MO projections sum to 1; the broadened occupied
    DOS integrates to 128 states per spin (256 valence electrons)."""
    from compmattools import io, registry
    from compmattools.adapters.cp2k import read_pdos_file

    need(CP2K / "si64-k1-1.pdos", CP2K / "si64.out")
    kind, ef, d, labels = read_pdos_file(CP2K / "si64-k1-1.pdos")
    ev = registry.read("eigenvalues", CP2K / "si64.out")
    assert kind == "Si" and labels[0] == "Total"
    assert np.abs(d[:, 1] - ev.energies[0, 0, :len(d)]).max() < 1e-9
    assert np.abs(d[:, 4:].sum(axis=1) - d[:, 3]).max() < 1e-6
    pd = io.read_projected_dos(CP2K / "si64-k1-1.pdos", sigma=0.05)
    dE = pd.energies[1] - pd.energies[0]
    occ = pd.energies <= pd.efermi + 0.3          # the LUMO lies 0.754 eV above E_F: 0.3 eV is 6 sigma
    assert abs(pd.total[0][occ].sum() * dE - 128) < 1e-3


def test_cp2k_md_positions_reproduce_the_kinetic_energy():
    """Si64 NVT MD, 2 fs: frames align with the .ener file (potential energy to 1e-9 Ha) and the kinetic energy
    from central differences of the positions equals the printed one on average within 1 % (the difference
    quotient underestimates v by ~(omega dt)^2/6, about 0.6 % for the Si optical mode; per-frame scatter 4 %)."""
    from ase.units import _amu, _e

    from compmattools import registry
    from compmattools.adapters.cp2k import kinetic_energies

    need(CP2K / "si64md-pos-1.xyz", CP2K / "si64md-1.ener")
    fr = registry.read("trajectory", CP2K / "si64md-pos-1.xyz")
    assert np.allclose(np.diag(fr[0].cell), 10.86)
    epos = [float(re.search(r"E =\s*([-\d.]+)", l).group(1)) for l in (CP2K / "si64md-pos-1.xyz").read_text().splitlines() if "i =" in l]
    ener = np.loadtxt(CP2K / "si64md-1.ener")
    assert np.abs(np.array(epos) - ener[:len(epos), 4]).max() < 1e-8
    X = np.array([f.positions for f in fr])
    v = (X[2:] - X[:-2]) / 4.0                                  # Angstrom/fs
    ke = 0.5 * fr[0].get_masses()[0] * _amu * (v ** 2).sum(axis=(1, 2)) * 1e10 / _e
    K, _ = kinetic_energies(CP2K / "si64md-1.ener")
    assert abs((ke / K[1:len(fr) - 1]).mean() - 1) < 0.01


def test_cp2k_stress_sign_and_density_and_hartree_cube():
    """Stress: the negated CP2K tensor (ASE sign), so -trace/3 equals the printed '1/3 Trace' pressure; Si at
    a = 5.43 A is below the PBE lattice constant, so it is compressive. Density cube: 256 electrons. V_HARTREE
    cube (numbers run together, re-read by io.read_cube): negative at the nuclei, so it is the potential
    energy of an electron, the LOCPOT convention (--potential-unit Ha, sign +1)."""
    from compmattools import io

    need(CP2K / "si64.out", CP2K / "si64-ELECTRON_DENSITY-1_0.cube", CP2K / "si64-v_hartree-1_0.cube")
    s, atoms = io.read_stress(CP2K / "si64.out")
    trace = float(re.search(r"STRESS\| 1/3 Trace\s+([-\d.Ee+]+)", (CP2K / "si64.out").read_text()).group(1)) * 1e-4
    assert abs(-s[:3].mean() - trace) < 1e-8 and s[0] < 0
    rho, _, _ = io.read_density(CP2K / "si64-ELECTRON_DENSITY-1_0.cube")
    assert abs(rho.sum() - 256) < 0.01
    v, at = io.read_cube(CP2K / "si64-v_hartree-1_0.cube")
    n = np.array(v.shape)
    idx = np.round(at.get_scaled_positions() * n).astype(int) % n
    assert np.mean([v[tuple(i)] for i in idx]) < -4 and abs(v.mean()) < 1e-4


def test_cp2k_timings():
    from compmattools.tools.run_timings import run_timing

    need(CP2K / "si64.out")
    r = run_timing(CP2K / "si64.out")
    assert r["code"] == "cp2k" and r["n_cores"] == 8 and abs(r["wall_time_s"] - 10.201) < 1e-9


# ----------------------------------------------------------------------------- ABINIT test-suite references


@pytest.mark.parametrize("name", ["tbase1_1.abo", "tbase3_5.abo", "tbase4_1.abo"])
def test_abinit_homo_and_structure_against_printed_values(name):
    """HOMO (or top occupied level) equals the printed 'Fermi (or HOMO) energy' where the dataset prints every
    k-point; the cell from the outvars echo reproduces the last printed cell volume and the stress reproduces
    the printed pressure (-trace/3)."""
    from compmattools import registry
    from compmattools.adapters.abinit import stress_abinit
    from compmattools.structures import read_structure

    need(ABI / name)
    f = ABI / name
    t = f.read_text()
    assert registry.detect(f) == "abinit"
    a = read_structure(f)
    vols = re.findall(r"Unitary Cell Volume \(ucvol\) \[Bohr\^3\]=\s*([\d.E+-]+)", t) or re.findall(r"ucvol=\s*([\d.E+-]+)", t)
    assert abs(a.get_volume() / 0.529177210903 ** 3 / float(vols[-1]) - 1) < 1e-7
    P = float(re.findall(r"Pressure=\s*([-\d.E+]+)\s*GPa", t)[-1])
    assert abs(-stress_abinit(f)[:3].mean() - P) < 1e-4 * max(1, abs(P))
    if name == "tbase1_1.abo":
        ev = registry.read("eigenvalues", f)
        homo = float(re.findall(r"Fermi \(or HOMO\) energy \(hartree\) =\s*([-\d.]+)", t)[-1]) * 27.211386245988
        assert ev.molecular and abs(ev.edges()["HOMO_eV"] - homo) < 1e-6


def test_abinit_band_dataset_of_silicon():
    """tbase3_5 dataset 2 (iscf = -2, 39 k-points along L-G-X-G, printed in eV): indirect gap, VBM at Gamma,
    CBM on Gamma-X; the SCF dataset prints only one of its 10 k-points and is flagged."""
    from compmattools import registry
    from compmattools.plotting import band_info

    need(ABI / "tbase3_5.abo")
    bp = registry.read("bands", ABI / "tbase3_5.abo")
    info = band_info(bp)
    e = bp.energies[0]
    assert info["gap_kind"] == "indirect" and abs(info["gap_eV"] - 0.45208) < 1e-5
    assert np.allclose(registry.read("eigenvalues", ABI / "tbase3_5.abo").kpoints[e[:, 3].argmax()], 0)
    assert [lab for _, lab in bp.ticks] == ["(0.5,0,0)", "(0,0,0)", "(0,0.5,0.5)", "(1,1,1)"]
    scf = registry.read("eigenvalues", ABI / "tbase3_5.abo", dataset=1)
    assert scf.warnings and "1 of 10" in scf.warnings[0]
