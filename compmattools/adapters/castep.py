"""CASTEP: trajectories and structures through ASE; eigenvalues and band paths from the <seed>.bands file.

The .bands file holds every k-point, spin and band in Hartree, with the Fermi energy (for insulators CASTEP
writes the top of the valence band there) and the cell (Bohr). ASE's read_bands parses it; the cell is read
here to turn the fractional k-points of a spectral band-structure run into path distances.

Status: the trajectory reader is checked on a real CASTEP 23.1 MD output (ASE's test data). No CASTEP .bands
file was available to us (gadi's CASTEP binary is restricted to the NCI 'castep' group), so the eigenvalue
and band readers are marked 'reads': run them against a file you trust before relying on them.
"""

import re
from pathlib import Path

import numpy as np

from ..io import BOHR_ANG, HARTREE_EV, BandPath, Eigenvalues
from ..registry import adapter, detector


@detector(priority=30)
def _castep(path: Path, head: str):
    name = path.name.lower()
    if name.endswith((".castep", ".geom", ".md", ".cell")) and ("CASTEP" in head[:3000] or name.endswith((".cell", ".geom", ".md"))):
        return "castep"
    if name.endswith(".bands") and head.startswith("Number of k-points"):
        return "castep"
    if "CCC   AA    SSS  TTTTT  EEEEE  PPPP" in head[:3000]:
        return "castep"
    return None


def _bands_file(path: Path):
    p = Path(path)
    if p.suffix != ".bands":
        cand = p.with_suffix(".bands")
        if not cand.is_file():
            raise ValueError(f"CASTEP eigenvalues come from <seed>.bands; none next to {p}")
        p = cand
    return p


def _read_bands(p):
    from ase.io.castep import read_bands

    k, w, e, ef = read_bands(str(p))
    e = e / 27.21138386 * HARTREE_EV                 # ASE uses CODATA 2002 here; the library uses 2018
    ef = ef / 27.21138386 * HARTREE_EV
    lines = Path(p).read_text().splitlines()
    cell = np.array([[float(x) for x in lines[i].split()] for i in (6, 7, 8)]) * BOHR_ANG
    return k, w, e, ef, cell


def eigenvalues_castep(path: Path) -> Eigenvalues:
    p = _bands_file(path)
    k, w, e, ef, _ = _read_bands(p)
    # unpolarised: the "Fermi energy" line is E_F (top of the valence band for insulators)
    return Eigenvalues(e, None, w / w.sum(), ef, k,
                       notes=[f"CASTEP {p.name}: occupations from E <= E_F as written in the file."])


def bands_castep(path: Path, kpoints_file=None) -> BandPath:
    p = _bands_file(path)
    k, w, e, ef, cell = _read_bands(p)
    rec = 2 * np.pi * np.linalg.inv(cell).T
    kc = k @ rec
    dist = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kc, axis=0), axis=1))])
    return BandPath(dist, e, [], ef, "1/Angstrom", "castep", str(p))


def _structure(path: Path, fmt=None):
    from ase.io import read

    p = Path(path)
    fmt = fmt or {".castep": "castep-castep", ".cell": "castep-cell", ".geom": "castep-geom", ".md": "castep-md"}.get(p.suffix)
    return read(str(p), format=fmt, index=-1)


def trajectory_castep(path: Path, cell_from=None, fmt=None):
    from ase.io import read

    p = Path(path)
    fmt = fmt or {".md": "castep-md", ".geom": "castep-geom"}.get(p.suffix, "castep-castep")
    return read(str(p), format=fmt, index=":")


def timing_castep(text):
    m = re.findall(r"^Total time\s*=\s*([\d.]+)\s*s", text, re.M)
    c = re.search(r"Calculation parallelised over\s+(\d+)\s+process", text)
    cores = int(c.group(1)) if c else 1 if "Calculation not parallelised" in text else None
    return (float(m[-1]) if m else None), cores


adapter("trajectory", "castep", parser="ase", status="validated",
        evidence="CASTEP 23.1 Si8 MD (ASE test data md.castep): kinetic energy from the positions (central difference, "
                 "1 fs) 0.269976 eV against the printed 0.269980 eV (tests/test_adapters.py)")(trajectory_castep)
adapter("structure", "castep", parser="ase", status="delegated",
        evidence="ASE castep-castep / castep-cell / castep-geom readers")(_structure)
adapter("eigenvalues", "castep", parser="ase", status="reads",
        evidence="ASE read_bands on <seed>.bands; not checked on a real file (no CASTEP access)")(eigenvalues_castep)
adapter("bands", "castep", parser="ase", status="reads",
        evidence="ASE read_bands plus the cell of the .bands file; not checked on a real file (no CASTEP access)")(bands_castep)
