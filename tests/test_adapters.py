"""The adapter registry (compmattools.registry) and the adapters added with it.

1. Registry logic, on throw-away registrations: duplicates, unknown kinds, detector order, missing
   optional dependencies, plugins through entry points, the formats table.
2. Detection of the original five codes is unchanged on the real test files.
3. FHI-aims (own parser) and GPAW (ASE) on ASE's real test outputs: every number is compared with a
   value the program prints elsewhere in the same file.
4. cclib: the mapping onto Eigenvalues and Spectrum equals the library's own readers on Gaussian 16 and
   ORCA 5.0 files (cclib 1.8.1 does not read the ORCA 6.0 file).
Nothing is fitted.
"""

import os
import re
from pathlib import Path

import numpy as np
import pytest

from compmattools import registry

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / "tests" / "fixtures"


def ase_testdata():
    ase = pytest.importorskip("ase")
    d = Path(os.path.dirname(ase.__file__)) / "test" / "testdata"
    if not d.is_dir():
        pytest.skip("ASE test data not installed")
    return d


# ----------------------------------------------------------------------------- registry logic


@pytest.fixture
def scratch_registry():
    """Undo every registration a test makes."""
    registry._ensure_loaded()
    adapters, detectors = dict(registry._ADAPTERS), list(registry._DETECTORS)
    yield registry
    registry._ADAPTERS.clear()
    registry._ADAPTERS.update(adapters)
    registry._DETECTORS[:] = detectors


def test_registration_rules(scratch_registry):
    r = scratch_registry
    r.adapter("eigenvalues", "toycode", status="reads")(lambda p: "first")
    with pytest.raises(ValueError, match="already registered"):
        r.adapter("eigenvalues", "toycode")(lambda p: "second")
    r.adapter("eigenvalues", "toycode", replace=True)(lambda p: "second")
    assert r.get("eigenvalues", "toycode").func(None) == "second"
    with pytest.raises(ValueError, match="unknown kind"):
        r.adapter("phonons", "toycode")
    with pytest.raises(ValueError, match="status"):
        r.adapter("bands", "toycode", status="probably fine")
    with pytest.raises(ValueError, match="no bands reader for 'toycode'"):
        r.get("bands", "toycode")


def test_detector_priority_and_read(scratch_registry, tmp_path):
    r = scratch_registry
    f = tmp_path / "toy.out"
    f.write_text("TOYCODE v1\n")
    r.detector(priority=1)(lambda p, head: "toycode" if head.startswith("TOYCODE") else None)
    r.detector(priority=0)(lambda p, head: None)                  # earlier, no opinion
    r.adapter("eigenvalues", "toycode")(lambda p, scale=1: {"path": p.name, "scale": scale})
    assert r.detect(f) == "toycode"
    assert r.read("eigenvalues", f, scale=3) == {"path": "toy.out", "scale": 3}
    with pytest.raises(ValueError, match="cannot tell which code"):
        r.detect(tmp_path / "nothing_known.txt")


def test_missing_optional_dependency_names_the_extra(scratch_registry, tmp_path):
    r = scratch_registry
    r.adapter("spectrum", "toycode", requires=("no_such_module_xyz",), extra="toy")(lambda p: None)
    with pytest.raises(ImportError, match=r"compmattools\[toy\]"):
        r.read("spectrum", tmp_path / "x", code="toycode")


def test_plugins_through_entry_points(scratch_registry, monkeypatch):
    """A package registers adapters by naming a module in the 'compmattools.adapters' entry-point group."""
    from importlib import metadata

    loaded = []

    class EP:
        name = "toyplugin"

        def load(self):
            loaded.append(True)
            scratch_registry.adapter("bands", "toyplugin-code")(lambda p: "bands")

    class EPs(list):
        def select(self, group):
            return self if group == registry.ENTRY_POINT_GROUP else []

    monkeypatch.setattr(metadata, "entry_points", lambda: EPs([EP()]))
    assert registry.load_plugins() == ["toyplugin"] and loaded
    assert registry.get("bands", "toyplugin-code").func(None) == "bands"


def test_formats_table_lists_every_code_and_status():
    t = registry.formats_table()
    for c in ("vasp", "qe", "siesta", "orca", "gaussian", "fhi-aims", "gpaw", "nwchem", "psi4"):
        assert f"| {c} |" in t
    assert all(a.status in registry.STATUSES for a in registry.adapters())
    assert all(a.evidence for a in registry.adapters()), "every adapter must say what was checked"


# ----------------------------------------------------------------------------- detection unchanged


@pytest.mark.parametrize("rel,code", [
    ("pymatgen/vasprun_Si_bands.xml.gz", "vasp"), ("pymatgen/Si.pwscf.out", "qe"),
    ("cclib/ORCA6.0/dvb_sp_dft.out", "orca"), ("cclib/Gaussian16/dvb_sp.out", "gaussian")])
def test_detection_of_the_original_codes(rel, code):
    assert registry.detect(FIX / rel) == code


# ----------------------------------------------------------------------------- FHI-aims


@pytest.mark.parametrize("name", ["singlepoint.out", "md.out", "socket.out", "DFPT_dielectric.out",
                                  "issue_3345_spin_md_light.out", "relax.out"])
def test_fhi_aims_eigenvalues_against_the_printed_edges(name):
    """HOMO equals the printed 'Highest occupied state (VBM)'; occupations sum to the printed electron
    count. Where every printed k-point is read the LUMO equals the printed CBM; relax.out prints only
    k-point 1 of 36 (the FHI-aims default), so there the LUMO of that k-point lies at or above the
    printed CBM and the reader says why in its notes."""
    f = ase_testdata() / "aims" / name
    assert registry.detect(f) == "fhi-aims"
    ev = registry.read("eigenvalues", f)
    text = f.read_text()
    tail = text[text.rfind("Writing Kohn-Sham eigenvalues."):]
    vbm = float(re.search(r"Highest occupied state \(VBM\) at\s+([-\d.]+) eV", tail).group(1))
    cbm = float(re.search(r"Lowest unoccupied state \(CBM\) at\s+([-\d.]+) eV", tail).group(1))
    nel = float(re.findall(r"and a total of\s+([\d.]+) electrons", text)[-1])
    ed = ev.edges()
    assert ed["HOMO_eV"] == pytest.approx(vbm, abs=1e-4)
    per_channel = ev.occupations.sum(axis=2).mean(axis=1)               # mean over (equally weighted) k
    assert per_channel.sum() * (2 if ev.nspin == 1 else 1) == pytest.approx(nel, abs=1e-6)
    if name == "relax.out":
        assert ed["LUMO_eV"] >= cbm - 1e-6 and "output k_eigenvalue" in " ".join(ev.warnings)
    else:
        assert ed["LUMO_eV"] == pytest.approx(cbm, abs=1e-4)


# ----------------------------------------------------------------------------- GPAW


def test_gpaw_eigenvalues_against_the_printed_table():
    f = ase_testdata() / "gpaw_expected_text_output"
    assert registry.detect(f) == "gpaw"
    ev = registry.read("eigenvalues", f)
    text = f.read_text()
    table = re.search(r"Band\s+Eigenvalues\s+Occupancy\s*\n((?:\s+\d+\s+[-\d.]+\s+[\d.]+\n)+)", text).group(1)
    rows = np.array([[float(x) for x in ln.split()] for ln in table.strip().splitlines()])
    assert ev.energies[0, 0] == pytest.approx(rows[:, 1], abs=1e-5)
    assert ev.occupations[0, 0] == pytest.approx(rows[:, 2] / 2)          # 0..1 per spin channel
    assert ev.efermi == pytest.approx(float(re.search(r"Fermi level:\s+([-\d.]+)", text).group(1)))
    assert ev.edges()["gap_eV"] == pytest.approx(float(re.search(r"Gap:\s+([\d.]+) eV", text).group(1)), abs=1e-3)


# ----------------------------------------------------------------------------- cclib mapping


@pytest.mark.parametrize("rel", ["cclib/Gaussian16/dvb_sp.out", "cclib/Gaussian16/dvb_un_sp.log",
                                 "cclib/ORCA5.0/dvb_ir.out"])
def test_cclib_eigenvalue_mapping_equals_the_own_readers(rel):
    pytest.importorskip("cclib")
    from compmattools import io
    from compmattools.adapters.cclib_codes import eigenvalues_cclib

    f = FIX / rel
    own, via = io.read_eigenvalues(f), eigenvalues_cclib(f)
    assert via.energies.shape == own.energies.shape
    assert np.array_equal(via.occupied_mask(), own.occupied_mask())
    assert np.allclose(via.energies, own.energies, atol=2e-3)           # Hartree -> eV constants differ in 1e-7
    assert via.edges()["gap_eV"] == pytest.approx(own.edges()["gap_eV"], abs=2e-3)


@pytest.mark.parametrize("rel", ["cclib/Gaussian16/dvb_raman.out", "cclib/ORCA5.0/dvb_ir.out"])
def test_cclib_spectrum_mapping_equals_the_own_readers(rel):
    pytest.importorskip("cclib")
    from compmattools import vibrations
    from compmattools.adapters.cclib_codes import spectrum_cclib

    f = FIX / rel
    own, via = vibrations.read_spectrum(f), spectrum_cclib(f)
    assert via.freqs_cm1 == pytest.approx(own.freqs_cm1, abs=1e-2)
    assert via.ir == pytest.approx(own.ir, rel=1e-4, abs=1e-4) and via.ir_unit == own.ir_unit
    if own.raman is not None:
        assert via.raman == pytest.approx(own.raman, rel=1e-4, abs=1e-4)


def test_cclib_does_not_read_orca6_so_the_own_reader_stays():
    """Recorded finding: cclib 1.8.1 stops on the ORCA 6.0 output; ORCA keeps its own reader."""
    cclib = pytest.importorskip("cclib")
    from compmattools.adapters.cclib_codes import eigenvalues_cclib

    assert registry.get("eigenvalues", "orca").parser == "own"
    if cclib.__version__ == "1.8.1":
        with pytest.raises(Exception):
            eigenvalues_cclib(FIX / "cclib" / "ORCA6.0" / "dvb_ir.out")


def test_readme_formats_table_is_current():
    """The README's adapter table is generated from the registry; regenerate it when adapters change."""
    text = (ROOT / "README.md").read_text()
    block = text.split("<!-- formats:start -->\n", 1)[1].split("\n<!-- formats:end -->", 1)[0]
    assert block == registry.formats_table(), "README formats table is stale: paste registry.formats_table()"


# ----------------------------------------------------------------------------- CASTEP and FHI-aims (ASE test data)


def test_castep_md_positions_reproduce_the_printed_kinetic_energy(tmp_path):
    """CASTEP 23.1 Si8 MD (dt = 1 fs): kinetic energy of frame 1 from the central difference of the positions
    (minimum image) equals the printed 0.269980 eV within 1e-4 relative; stress sign: printed pressure = -trace/3."""
    import shutil

    from ase.units import GPa, _amu, _e

    from compmattools import io

    src = ase_testdata() / "castep" / "md.castep"
    if not src.is_file():
        pytest.skip("castep/md.castep is in ASE's test data from ASE 3.24 on")
    f = tmp_path / "md.castep"
    shutil.copy(src, f)
    assert registry.detect(f) == "castep"
    fr = registry.read("trajectory", f)
    d = fr[2].positions - fr[0].positions
    fd = np.linalg.solve(fr[0].cell[:].T, d.T).T
    d = (fd - np.round(fd)) @ fr[0].cell[:]
    ke = 0.5 * fr[0].get_masses()[0] * _amu * ((d / 2.0) ** 2).sum() * 1e10 / _e
    printed = [float(x) for x in re.findall(r"Kinetic\s+Energy:\s*([-\d.]+)", f.read_text())]
    assert abs(ke / printed[1] - 1) < 1e-4
    s, _ = io.read_stress(f, "castep")
    P = float(re.findall(r"Pressure:\s*([-\d.]+)", f.read_text())[-1])
    assert abs(-s[:3].mean() - P) < 1e-3


def test_fhi_aims_stress_sign():
    """FHI-aims numerical stress (eV/A^3): the printed pressure equals -trace/3, ASE's sign, so read_stress
    returns the printed tensor converted to GPa."""
    from compmattools import io

    f = ase_testdata() / "aims" / "numerical_stress.out"
    try:
        s, _ = io.read_stress(f, "fhi-aims")
    except StopIteration:  # ASE 3.23's aims-output reader stops on this file; 3.29 reads it
        pytest.skip("this ASE version cannot read aims/numerical_stress.out (ASE 3.29 can)")
    t = f.read_text()
    P = float(re.search(r"Pressure:\s*([-\d.]+)\s*\[eV/A\*\*3\]", t).group(1)) * 160.21766208
    assert abs(-s[:3].mean() - P) < 1e-4
