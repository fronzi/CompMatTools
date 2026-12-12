"""Adapters for the five original codes: VASP, Quantum ESPRESSO, SIESTA, ORCA, Gaussian 16.

Parsing is delegated to pymatgen (VASP vasprun.xml, CHGCAR) and ASE (OUTCAR, pw.x output, SIESTA .EIG)
where those read the file; the rest is parsed in compmattools.io / compmattools.vibrations. The
evidence strings name the checks; 'realdata' tests need COMPMATTOOLS_VALIDATION_DATA (the PI's runs).
"""

from pathlib import Path

from .. import io, vibrations
from ..registry import adapter, detector
from ..structures import read_frames, read_structure

RD = "tests/test_realdata.py"


@detector(priority=20)
def _five_codes(path: Path, head: str):
    return io._detect_builtin(path, head)


# ----------------------------------------------------------------------------- eigenvalues
adapter("eigenvalues", "vasp", parser="pymatgen/ase", requires=("pymatgen",), extra="pymatgen", status="validated",
        evidence="gaps equal pymatgen's on ASE and pymatgen test vasprun.xml files; VASP 6.4.3 Si DOS run "
                 f"({RD})")(io._eig_vasp)
adapter("eigenvalues", "qe", parser="ase", status="validated",
        evidence="pymatgen's Si.pwscf.out (weights, E_F as printed); QE 7.4.1 scf and 'bands' runs: VBM equals "
                 f"the printed highest occupied level ({RD})")(io._eig_qe)
adapter("eigenvalues", "siesta", parser="ase", status="validated",
        evidence=f"ASE's siesta.EIG; SIESTA 5.4.2 .EIG: E_F and VBM equal those of the .bands file ({RD})")(io._eig_siesta)
adapter("eigenvalues", "orca", status="validated",
        evidence="cclib's ORCA 5.0/6.0 divinylbenzene outputs: occupied count = NEL; HOMO-LUMO gap equals "
                 "Gaussian 16's for the same molecule within 1 meV (tests/test_crosscode.py)")(io._eig_orca)
adapter("eigenvalues", "gaussian", status="validated",
        evidence="cclib's Gaussian 16 divinylbenzene outputs: occupied counts = alpha/beta electrons")(io._eig_gaussian)

# ----------------------------------------------------------------------------- band paths
adapter("bands", "vasp", parser="pymatgen", requires=("pymatgen",), extra="pymatgen", status="validated",
        evidence="pymatgen's vasprun_Si_bands.xml (line mode): gap equals pymatgen's")(io._bands_vasp)
adapter("bands", "qe", parser="ase", status="validated",
        evidence=f"QE 7.4.1 Si 'bands' run: gap, VBM at Gamma and CBM on Gamma-X equal an independent parse ({RD})")(io._bands_qe)
adapter("bands", "siesta", status="validated",
        evidence="closed-form ionic chain (tests/test_analyses.py); SIESTA 5.4.2 Si .bands: E_F and VBM equal "
                 f"the .EIG ({RD})")(io._bands_siesta)

# ----------------------------------------------------------------------------- projected DOS
adapter("pdos", "vasp", parser="pymatgen", requires=("pymatgen",), extra="pymatgen", status="validated",
        evidence="vasprun.xml projections equal the DOSCAR columns (LORBIT = 11, ISPIN = 2); VASP 6.4.3 ISPIN = 1: "
                 f"2 x integral = OUTCAR 'total charge' ({RD})")(io._pdos_vasp)
adapter("pdos", "qe", status="validated",
        evidence=f"QE 7.4.1 projwfc.x: 2 x integral to E_F = printed Loewdin charges within 1e-3 ({RD})")(io._pdos_qe)
adapter("pdos", "siesta", status="validated",
        evidence=f"SIESTA 5.4.2 .PDOS: 2 x integral to E_F = Mulliken populations of the .out ({RD})")(io._pdos_siesta)

# ----------------------------------------------------------------------------- vibrational spectra
adapter("spectrum", "orca", status="validated",
        evidence="cclib's ORCA 5.0/6.0 IR and Raman outputs; normal-mode convention checked (mass-weighted "
                 "vectors orthonormal)")(vibrations._orca)
adapter("spectrum", "gaussian", status="validated",
        evidence="cclib's Gaussian 16 divinylbenzene: 54 modes, frequencies and IR equal the file "
                 "(tests/test_analyses.py)")(vibrations._gaussian)
adapter("spectrum", "qe", status="validated",
        evidence=f"QE 7.4.1 c-BN dynmat.x: IR intensity = (Z*)^2/mu from the printed Born charges ({RD})")(vibrations._qe_dynmat)
adapter("spectrum", "vasp", status="validated",
        evidence="VASP 5.4.1 (pymatgen test file) and 6.4.3 c-BN DFPT: frequencies equal OUTCAR, IR = (Z*)^2/mu; "
                 f"the <dynmat> unit differs between versions and is checked ({RD})")(vibrations._vasp)


# ----------------------------------------------------------------------------- structures and trajectories
def _structure(path: Path, fmt=None):
    return read_structure(path, fmt)


def _trajectory(path: Path, cell_from=None, fmt=None):
    return read_frames(path, cell_from, fmt)


for _code, _st in (("vasp", "validated"), ("qe", "validated"), ("siesta", "validated"), ("orca", "validated"),
                   ("gaussian", "validated")):
    adapter("structure", _code, parser="ase", status=_st,
            evidence="written and read back for every code (tests/test_crosscode.py); real outputs of each code in "
                     "tests/test_fixtures.py")(_structure)
adapter("trajectory", "vasp", parser="ase", status="validated",
        evidence=f"VASP 6.4.3 Si8 MD XDATCAR: <v^2> reproduces the OSZICAR temperature with N_f = 3N - 3 ({RD})")(_trajectory)
adapter("trajectory", "siesta", parser="ase", status="validated",
        evidence=f"SIESTA 5.4.2 Si8 MD .ANI (cell from STRUCT_OUT): <v^2> reproduces Temp_ion ({RD})")(_trajectory)
adapter("trajectory", "qe", parser="ase", status="reads",
        evidence="ASE espresso-out reader; no real QE MD run checked here")(_trajectory)
adapter("trajectory", "orca", parser="ase", status="reads",
        evidence="xyz trajectory through ASE; no real ORCA MD run checked here")(_trajectory)
