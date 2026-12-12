"""GPAW text output (the .txt log) through ASE's gpaw-out reader."""

from pathlib import Path

from ..io import _from_ase_calc
from ..registry import adapter, detector


@detector(priority=30)
def _gpaw(path: Path, head: str):
    if "___ ___ ___ _ _ _" in head[:2000] and "gpaw" in head[:5000].lower():
        return "gpaw"
    return None


def eigenvalues_gpaw(path: Path):
    from ase.io import read

    atoms = read(str(path), format="gpaw-out", index=-1)
    ev = _from_ase_calc(atoms.calc)
    ev.molecular = not atoms.pbc.any()
    ev.notes.append("Read with ASE's gpaw-out reader (eigenvalues and occupations of the last step).")
    return ev


def _structure(path: Path, fmt=None):
    from ase.io import read

    return read(str(path), format="gpaw-out", index=-1)


adapter("eigenvalues", "gpaw", parser="ase", status="validated",
        evidence="ASE's GPAW 20.1 test output (H2): eigenvalues, occupations, E_F and gap equal the printed "
                 "'Band Eigenvalues Occupancy' table and 'Gap' line (tests/test_adapters.py)")(eigenvalues_gpaw)
adapter("structure", "gpaw", parser="ase", status="delegated", evidence="ASE gpaw-out reader")(_structure)
