"""DMol3 (BIOVIA Materials Studio): structures from .car / .arc / .incoor through ASE; eigenvalues from the
.outmol file through the outmol parser of ASE's DMol3 calculator.

Status: no DMol3 output was available to us (gadi's DMol3 binary is restricted to the NCI 'dmol3' group), so
the eigenvalue reader is marked 'reads': check it against the levels DMol3 prints before relying on it.
DMol3 does not print every empty state, so the number of bands can differ between k-points; the arrays are
cut to the smallest count.
"""

from pathlib import Path

import numpy as np

from ..io import Eigenvalues
from ..registry import adapter, detector


@detector(priority=30)
def _dmol3(path: Path, head: str):
    name = path.name.lower()
    if name.endswith(".outmol") or ("DMol3" in head[:5000] and "outmol" in head[:20000]):
        return "dmol3"
    if name.endswith((".car", ".arc")) and head.lstrip().startswith("!BIOSYM archive"):
        return "dmol3"
    return None


def eigenvalues_dmol3(path: Path) -> Eigenvalues:
    from ase.calculators.dmol import DMol3

    p = Path(path)
    calc = DMol3(label=str(p.with_suffix("")))
    spin = 2 if calc.read_spin_polarized() else 1
    try:
        kpts = calc.read_kpts(mode="ibz_k_points")
        weights = calc.read_kpts(mode="k_point_weights")
    except Exception:  # Gamma-only (molecular) runs print no k-point list
        kpts, weights = None, None
    nk = 1 if kpts is None else len(kpts)
    e = [[np.asarray(calc.read_eigenvalues(k, s, "eigenvalues"), float) for k in range(nk)] for s in range(spin)]
    o = [[np.asarray(calc.read_eigenvalues(k, s, "occupations"), float) for k in range(nk)] for s in range(spin)]
    nb = min(len(x) for row in e for x in row)
    E = np.array([[x[:nb] for x in row] for row in e])
    O = np.array([[x[:nb] for x in row] for row in o]) / (2.0 if spin == 1 else 1.0)
    w = np.full(nk, 1.0 / nk) if weights is None else np.asarray(weights, float) / np.sum(weights)
    return Eigenvalues(E, O, w, None, None if kpts is None else np.asarray(kpts),
                       molecular=kpts is None, notes=["DMol3 .outmol, parsed by ASE's DMol3 calculator."])


def _structure(path: Path, fmt=None):
    from ase.io import read

    p = Path(path)
    fmt = fmt or {".car": "dmol-car", ".arc": "dmol-arc", ".incoor": "dmol-incoor"}.get(p.suffix)
    if fmt is None:
        from ase.calculators.dmol import DMol3

        return DMol3(label=str(p.with_suffix(""))).read_atoms_from_outmol()
    return read(str(p), format=fmt, index=-1)


adapter("structure", "dmol3", parser="ase", status="delegated",
        evidence="ASE dmol-car / dmol-arc / dmol-incoor readers (round-trip tested upstream)")(_structure)
adapter("eigenvalues", "dmol3", parser="ase", status="reads",
        evidence="ASE DMol3 outmol parser; not checked on a real file (no DMol3 access)")(eigenvalues_dmol3)
