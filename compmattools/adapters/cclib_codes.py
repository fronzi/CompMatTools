"""Molecular codes read through cclib: NWChem, Q-Chem, Turbomole, Molpro, GAMESS, MOPAC, ADF, DALTON, Jaguar,
Molcas. ORCA, Gaussian and Psi4 have their own readers (cclib 1.8.1 stops on ORCA 6 and Psi4 1.9.1 outputs).

cclib identifies the program and parses the file; this module maps the result onto Eigenvalues and
Spectrum. The mapping is validated on Gaussian 16 and ORCA 5.0 files against the library's own readers
(tests/test_adapters.py); each program's parsing is tested by cclib for the versions its documentation
lists. Needs `pip install 'compmattools[molecular]'` (cclib).
"""

from pathlib import Path

import numpy as np

from ..io import Eigenvalues
from ..registry import adapter, detector
from ..vibrations import Spectrum

# cclib parser class name -> code name used here
CCLIB_CODES = {"NWChem": "nwchem", "QChem": "qchem", "Turbomole": "turbomole", "Molpro": "molpro",
               "GAMESS": "gamess", "GAMESSUK": "gamess-uk", "MOPAC": "mopac", "ADF": "adf", "DALTON": "dalton",
               "Jaguar": "jaguar", "Molcas": "molcas"}
EVIDENCE = ("parsed by cclib (program versions tested upstream, see the cclib documentation); the mapping onto "
            "the library's objects is validated on Gaussian 16 and ORCA 5.0 against the own readers "
            "(tests/test_adapters.py). Not run on a real output of this program here.")


@detector(priority=90)
def _cclib(path: Path, head: str):
    if not head or path.is_dir():
        return None
    try:
        import logging

        from cclib.io import ccopen
    except ImportError:
        return None
    try:
        p = ccopen(str(path), loglevel=logging.CRITICAL)
    except Exception:
        return None
    return CCLIB_CODES.get(type(p).__name__) if p is not None else None


def _parse(path):
    import logging

    from cclib.io import ccopen

    p = ccopen(str(path), loglevel=logging.CRITICAL)
    if p is None:
        raise ValueError(f"cclib does not recognise {path}")
    return p.parse()


def eigenvalues_cclib(path: Path) -> Eigenvalues:
    d = _parse(path)
    if not hasattr(d, "moenergies") or not hasattr(d, "homos"):
        raise ValueError(f"no orbital energies in {path} (cclib)")
    # cclib fills orbitals the program does not print with NaN (NWChem leaves out core vectors in its final
    # analysis): drop them, keeping the occupation of the orbitals that remain
    chans, occs, dropped = [], [], 0
    for s, (m, h) in enumerate(zip(d.moenergies, d.homos)):
        m = np.asarray(m, float)
        o = np.arange(len(m)) <= int(h)
        keep = np.isfinite(m)
        dropped += int((~keep).sum())
        chans.append(m[keep])
        occs.append(o[keep].astype(float))
    nmo = min(len(c) for c in chans)
    e = np.array([c[:nmo] for c in chans])[:, None, :]                                  # eV, [spin, 1, mo]
    occ = np.array([o[:nmo] for o in occs])[:, None, :]
    ver = d.metadata.get("package_version", "?") if hasattr(d, "metadata") else "?"
    notes = [f"Read with cclib ({d.metadata.get('package', '?')} {ver}); occupied = orbitals up to the HOMO "
             "index cclib reports, per spin."]
    if dropped:
        notes.append(f"{dropped} orbital(s) not printed by the program (NaN in cclib) left out.")
    return Eigenvalues(e, occ, np.array([1.0]), None, None, molecular=True, notes=notes)


def spectrum_cclib(path: Path) -> Spectrum:
    d = _parse(path)
    if not hasattr(d, "vibfreqs"):
        raise ValueError(f"no vibrational frequencies in {path} (cclib)")
    ir = np.asarray(d.vibirs, float) if hasattr(d, "vibirs") else None
    raman = np.asarray(d.vibramans, float) if hasattr(d, "vibramans") else None
    return Spectrum(np.asarray(d.vibfreqs, float), ir, raman, "km/mol" if ir is not None else "",
                    "Å$^4$/amu" if raman is not None else "",
                    notes=["Read with cclib; negative frequencies stand for imaginary modes."])


def structure_cclib(path: Path, fmt=None):
    from ase import Atoms

    d = _parse(path)
    return Atoms(numbers=d.atomnos, positions=d.atomcoords[-1])


for _code in sorted(set(CCLIB_CODES.values())):
    adapter("eigenvalues", _code, parser="cclib", requires=("cclib",), status="delegated", evidence=EVIDENCE,
            extra="molecular")(eigenvalues_cclib)
    adapter("spectrum", _code, parser="cclib", requires=("cclib",), status="delegated", evidence=EVIDENCE,
            extra="molecular")(spectrum_cclib)
    adapter("structure", _code, parser="cclib", requires=("cclib",), status="delegated", evidence=EVIDENCE,
            extra="molecular")(structure_cclib)


# Codes checked on real outputs (gadi, 2026-12-13): the same water HF/6-31G optimisation + frequencies in
# NWChem 7.0.0, GAMESS 2024-R2, Psi4 1.9.1 (own reader) and Gaussian 16 (own reader) agree on orbital
# energies, frequencies and IR intensities to the printed precision (tests/test_realdata.py).
_QC = ("water HF/6-31G opt + freq ({prog}, gadi): orbital energies, frequencies and IR intensities equal those of "
       "Psi4 1.9.1 and Gaussian 16 (own readers) to the printed precision (tests/test_realdata.py); parsed by cclib 1.8.1")
for _code, _prog in (("nwchem", "NWChem 7.0.0"), ("gamess", "GAMESS 2024-R2")):
    adapter("eigenvalues", _code, parser="cclib", requires=("cclib",), status="validated",
            evidence=_QC.format(prog=_prog), extra="molecular", replace=True)(eigenvalues_cclib)
    adapter("spectrum", _code, parser="cclib", requires=("cclib",), status="validated",
            evidence=_QC.format(prog=_prog), extra="molecular", replace=True)(spectrum_cclib)
