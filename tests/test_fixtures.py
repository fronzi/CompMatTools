"""Readers and tools on real program output from cclib and pymatgen (tests/fixtures/README.md).

The expected values are not typed in from memory: each test reads them from the file itself
by an independent route (counts printed by the program, a different column, the program's
own header) or from an independent implementation (pymatgen's band-gap code).
"""

import re
from pathlib import Path

import numpy as np
import pytest

import compmattools
from compmattools import io, vibrations

FIX = Path(__file__).resolve().parent / "fixtures"
G16 = FIX / "cclib" / "Gaussian16"
ORCA6 = FIX / "cclib" / "ORCA6.0"
ORCA5 = FIX / "cclib" / "ORCA5.0"
PMG = FIX / "pymatgen"


def g16_electrons(path):
    m = re.search(r"(\d+) alpha electrons\s+(\d+) beta electrons", path.read_text())
    return int(m.group(1)), int(m.group(2))


def orca_nel(path):
    return int(re.search(r"Number of Electrons\s+NEL\s+\.+\s+(\d+)", path.read_text()).group(1))


# ----------------------------------------------------------------------------- Gaussian 16


@pytest.mark.parametrize("name", ["dvb_sp.out", "dvb_un_sp.log"])
def test_gaussian_occupied_orbitals_match_electron_count(name):
    f = G16 / name
    ev = io.read_eigenvalues(f)
    assert ev.code == "gaussian" and ev.molecular
    na, nb = g16_electrons(f)
    occ = (ev.occupations[:, 0] > 0.5).sum(axis=1)
    assert list(occ) == ([na] if ev.nspin == 1 else [na, nb])
    if ev.nspin == 1:
        assert na == nb


def test_gaussian_reader_agrees_with_gap_tool():
    """The shared reader and legacy/gaussian/g16_homo_lumo_gap.py (separate parser, 27.2114 eV/Ha)."""
    g16 = compmattools.load_tool("g16_homo_lumo_gap")
    r = g16.gaps(G16 / "dvb_sp.out")
    ed = io.read_eigenvalues(G16 / "dvb_sp.out").edges()
    assert ed["gap_eV"] == pytest.approx(r["Alpha"]["gap_eV"], rel=1e-5)  # CODATA vs 27.2114


def test_gaussian_frequencies():
    """dvb (C10H10, 20 atoms, non-linear): 3N - 6 = 54 modes with IR and Raman for each."""
    f = G16 / "dvb_raman.out"
    nat = int(re.search(r"NAtoms=\s*(\d+)", f.read_text()).group(1))
    sp = vibrations.read_spectrum(f)
    assert len(sp.freqs_cm1) == 3 * nat - 6
    assert sp.ir is not None and sp.raman is not None and len(sp.ir) == len(sp.raman) == len(sp.freqs_cm1)
    assert (sp.freqs_cm1 > 0).all()


# ----------------------------------------------------------------------------- ORCA


@pytest.mark.parametrize("name", ["dvb_sp_dft.out", "dvb_sp_un_dft.out"])
def test_orca_occupied_orbitals_match_nel(name):
    f = ORCA6 / name
    ev = io.read_eigenvalues(f)
    assert ev.code == "orca" and ev.molecular
    nocc = (ev.occupations[:, 0] > 0.5).sum(axis=1)
    if ev.nspin == 1:
        assert 2 * nocc[0] == orca_nel(f)
    else:
        assert nocc.sum() == orca_nel(f)


def test_orca_ev_column_matches_hartree_column():
    """The reader uses the E(eV) column; it must equal E(Eh) x 27.2114 to ORCA's printed precision."""
    f = ORCA6 / "dvb_sp_dft.out"
    lines = f.read_text().splitlines()
    i = max(k for k, l in enumerate(lines) if l.strip() == "ORBITAL ENERGIES")
    rows = [l.split() for l in lines[i:i + 80] if re.match(r"^\s*\d+\s+\d\.\d{4}\s", l)]
    eh = np.array([float(r[2]) for r in rows])
    ev = io.read_eigenvalues(f).energies[0, 0, :len(eh)]
    assert np.allclose(ev, eh * io.HARTREE_EV, atol=2e-3)


@pytest.mark.parametrize("path", [ORCA6 / "dvb_ir.out", ORCA5 / "dvb_ir.out"])
def test_orca_ir_column_is_int_in_km_per_mol(path):
    """ORCA 5 and 6 print 'Mode freq eps Int T**2 ...'. The reader must take 'Int' (km/mol). The
    original IR_Raman script took the third field, 'eps' (L/(mol cm)): proportional to Int here
    (ratio constant within 1 %), so its normalised shape was right but its axis unit was not."""
    sp = vibrations.read_spectrum(path)
    assert sp.ir_unit == "km/mol"
    lines = path.read_text().splitlines()
    i = max(k for k, l in enumerate(lines) if l.strip() == "IR SPECTRUM")
    header = next(l for l in lines[i:i + 10] if l.strip().startswith("Mode")).split()
    assert header[:4] == ["Mode", "freq", "eps", "Int"]
    rows = [l.split() for l in lines[i:i + 100] if re.match(r"^\s*\d+:", l)]
    eps = np.array([float(r[2]) for r in rows])
    intens = np.array([float(r[3]) for r in rows])
    assert np.allclose(sp.ir, intens)
    strong = intens > 1
    ratio = intens[strong] / eps[strong]
    assert ratio.max() / ratio.min() < 1.01


def test_orca_ir_orca5_vs_orca6_strongest_band():
    """Same molecule and method in two ORCA versions: the strongest IR band within 1 cm^-1 and 1 %."""
    a, b = vibrations.read_spectrum(ORCA5 / "dvb_ir.out"), vibrations.read_spectrum(ORCA6 / "dvb_ir.out")
    ia, ib = a.ir.argmax(), b.ir.argmax()
    assert a.freqs_cm1[ia] == pytest.approx(b.freqs_cm1[ib], abs=1.0)
    assert a.ir[ia] == pytest.approx(b.ir[ib], rel=0.01)


# ----------------------------------------------------------------------------- Quantum ESPRESSO


def test_qe_pw_output():
    """Si SCF: k-points and weights as printed ('k(...) = (...), wk = ...'), 4 bands for 8 electrons,
    E_F = the 'highest occupied level' line, all 4 bands occupied (no empty band in this run)."""
    f = PMG / "Si.pwscf.out"
    text = f.read_text()
    wk = np.array([float(x) for x in re.findall(r"wk =\s*([\d.]+)", text)])
    nk = int(re.search(r"number of k points=\s*(\d+)", text).group(1))
    homo = float(re.search(r"highest occupied level \(ev\):\s*([-\d.]+)", text).group(1))
    ev = io.read_eigenvalues(f)
    assert ev.code == "qe" and ev.energies.shape[:2] == (1, nk)
    assert np.allclose(ev.weights, wk[:nk] / wk[:nk].sum())
    assert ev.efermi == pytest.approx(homo)
    ed = ev.edges()
    assert ed["HOMO_eV"] == pytest.approx(homo) and ed.get("gap_eV") is None


# ----------------------------------------------------------------------------- VASP


def test_vasp_line_mode_gap_matches_pymatgen():
    pytest.importorskip("pymatgen")
    from pymatgen.io.vasp.outputs import Vasprun

    v, k = PMG / "vasprun_Si_bands.xml.gz", PMG / "KPOINTS_Si_bands"
    ref = Vasprun(str(v), parse_potcar_file=False).get_band_structure(str(k), line_mode=True).get_band_gap()
    ev = io.read_eigenvalues(v)
    assert ev.edges()["gap_eV"] == pytest.approx(ref["energy"], abs=1e-6)
    bp = io.read_band_path(v, "vasp", str(k))
    labels = [t for _, t in bp.ticks]
    assert labels[0] == "Γ" and "X" in labels and "L" in labels


def test_vasp_spin_polarised_gap_matches_pymatgen():
    pytest.importorskip("pymatgen")
    from pymatgen.io.vasp.outputs import Vasprun

    v = PMG / "vasprun.magmom_ldau.xml.gz"
    ref = Vasprun(str(v), parse_potcar_file=False).get_band_structure().get_band_gap()["energy"]
    ev = io.read_eigenvalues(v)
    assert ev.nspin == 2
    assert ev.edges()["gap_eV"] == pytest.approx(ref, abs=1e-6)


def test_vasp_dfpt_frequencies_sign_convention():
    """IBRION = 8, 16 Si atoms: 48 modes; translational invariance gives exactly 3 modes with
    |freq| < 1 cm^-1, and a relaxed crystal has no imaginary modes. With the opposite sign
    convention for the dynmat eigenvalues all modes would come out imaginary."""
    sp = vibrations.read_spectrum(PMG / "vasprun.dfpt.phonon.xml.gz", "vasp")
    f = sp.freqs_cm1
    assert len(f) == 48
    assert (np.abs(f) < 1).sum() == 3
    assert (f[np.abs(f) >= 1] > 0).all()
    assert sp.ir is None  # this run has no Born charges (LEPSILON = .FALSE.)
