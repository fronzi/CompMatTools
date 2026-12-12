"""FHI-aims: structures and trajectories through ASE; Kohn-Sham eigenvalues parsed here.

ASE's aims-output reader returns energies, forces and geometries, but not the eigenvalues of the
'Writing Kohn-Sham eigenvalues.' blocks. The last such block (the final SCF of the last geometry) is
read here, per k-point and spin channel. FHI-aims prints occupations including the spin degeneracy
(2 per state without spin polarisation); the library's convention is 0..1 per spin channel.
"""

import re
from pathlib import Path

import numpy as np

from ..io import Eigenvalues
from ..registry import adapter, detector

_ROW = re.compile(r"^\s*(\d+)\s+([-\d.]+)\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)\s*$")
_KPT = re.compile(r"^\s*K-point:\s+(\d+)\s+at\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)")
_END = ("Highest occupied state", "Current spin moment", "Begin self-consistency", "Total energy components",
        "Self-consistency cycle", "Writing Kohn-Sham eigenvalues")


@detector(priority=30)
def _aims(path: Path, head: str):
    if "Invoking FHI-aims" in head or "FHI-aims" in head[:20000]:
        return "fhi-aims"
    # output excerpts without the banner: aims names its two input files and prints these blocks
    if "geometry.in" in head and ("control.in" in head or "Writing Kohn-Sham eigenvalues" in head
                                  or "| Number of spin channels" in head):
        return "fhi-aims"
    return None


def eigenvalues_aims(path: Path) -> Eigenvalues:
    text = Path(path).read_text(errors="ignore")
    i = text.rfind("Writing Kohn-Sham eigenvalues.")
    if i < 0:
        raise ValueError(f"no 'Writing Kohn-Sham eigenvalues.' block in {path}")
    rows, kvec, spin, k = {}, {}, 0, 0
    for line in text[i:].splitlines()[1:]:
        if any(e in line for e in _END):
            break
        if "Spin-up eigenvalues" in line:
            spin = 0
            continue
        if "Spin-down eigenvalues" in line:
            spin = 1
            continue
        m = _KPT.match(line)
        if m:
            k = int(m.group(1)) - 1
            kvec[k] = [float(m.group(x)) for x in (2, 3, 4)]
            continue
        m = _ROW.match(line)
        if m:
            rows.setdefault((spin, k), []).append((float(m.group(2)), float(m.group(4))))
    if not rows:
        raise ValueError(f"empty Kohn-Sham eigenvalue block in {path}")
    nspin = 1 + max(s for s, _ in rows)
    ks = sorted({kk for _, kk in rows})
    nb = min(len(v) for v in rows.values())
    e = np.full((nspin, len(ks), nb), np.nan)
    occ = np.zeros_like(e)
    for (s, kk), v in rows.items():
        a = np.array(v[:nb])
        e[s, ks.index(kk)] = a[:, 1]
        occ[s, ks.index(kk)] = a[:, 0] / (2.0 if nspin == 1 else 1.0)
    ef = re.findall(r"Chemical potential \(Fermi level\):\s+([-\d.Ee+]+)\s*eV", text[:i + 1]) or \
        re.findall(r"Chemical potential is\s+([-\d.Ee+]+)", text[:i + 1])
    notes = ["Eigenvalues of the last 'Writing Kohn-Sham eigenvalues.' block (final SCF of the last geometry)."]
    warnings = []
    molecular = not kvec
    if not molecular:
        nk_total = re.findall(r"\|\s*Number of k-points\s*:\s*(\d+)", text)
        if nk_total and int(nk_total[-1]) != len(ks):
            warnings.append(f"Only {len(ks)} of {nk_total[-1]} k-points are printed in this block; edges and gaps "
                         "use those only (FHI-aims prints the first k-point by default; set 'output k_eigenvalue "
                         f"{nk_total[-1]}' in control.in to print all).")
        notes.append("k-point weights are not in this output: equal weights assumed (wrong for a "
                     "symmetry-reduced mesh, where DOS weights matter).")
    return Eigenvalues(e, occ, np.full(len(ks), 1.0 / len(ks)), float(ef[-1]) if ef else None,
                       np.array([kvec[kk] for kk in ks]) if not molecular else None,
                       molecular=molecular, notes=notes + warnings, warnings=warnings)


adapter("eigenvalues", "fhi-aims", status="validated",
        evidence="ASE's FHI-aims test outputs (H2O cluster, Si and MgO crystals): HOMO, LUMO and gap equal the "
                 "'Highest occupied / Lowest unoccupied state' lines; occupations sum to the electron count "
                 "(tests/test_adapters.py)")(eigenvalues_aims)


def _structure(path: Path, fmt=None):
    from ase.io import read

    return read(str(path), format="aims-output", index=-1)


def _trajectory(path: Path, cell_from=None, fmt=None):
    from ase.io import read

    return read(str(path), format="aims-output", index=":")


adapter("structure", "fhi-aims", parser="ase", status="delegated",
        evidence="ASE aims-output reader (tested upstream on these files)")(_structure)
adapter("trajectory", "fhi-aims", parser="ase", status="delegated",
        evidence="ASE aims-output reader, every geometry (tested upstream)")(_trajectory)
