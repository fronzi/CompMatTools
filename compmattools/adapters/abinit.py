"""ABINIT: eigenvalues, band paths, structures and stress parsed here from the .abo file.

ASE (3.23 and 3.29) returns energy, forces and stress from an .abo file but not the eigenvalues; it stops
on molecular outputs and drops acell on multi-dataset outputs, so the structure is read here from the
final outvars echo. The 'Eigenvalues (hartree) for nkpt=' blocks are read here, from the main output or
from the _EIG file (same format, every k-point). In SCF datasets the .abo prints only the first k-point
with prtvol = 0 or 1 ('do not print more k-points'): the reader warns, and the _EIG file has them all.
The dataset is the last one with eigenvalues unless `dataset` is given. Occupations: E <= the 'Fermi (or
HOMO) energy' printed in that dataset, else the lowest nelect/2 bands (non-SCF band datasets print none).
"""

import re
from pathlib import Path

import numpy as np

from ..io import BOHR_ANG, HARTREE_EV, BandPath, Eigenvalues
from ..registry import adapter, detector

_BLOCK = re.compile(r"Eigenvalues \(\s*(hartree|eV)\s*\) for nkpt=\s*(\d+)\s+k points(?:, SPIN (UP|DOWN))?:")
_KPT = re.compile(r"kpt#\s*(\d+), nband=\s*(\d+), wtk=\s*([\d.]+), kpt=\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)")


@detector(priority=30)
def _abinit(path: Path, head: str):
    if path.name.endswith("_EIG") and "for nkpt=" in head[:5000] and "Eigenvalues (" in head[:5000]:
        return "abinit"
    if (".Version" in head[:3000] and "ABINIT" in head[:3000]) or "ABINIT is a project of the Universite" in head[:5000]:
        return "abinit"
    return None


def _datasets(text):
    """[(dataset number, text of that dataset)]; one pseudo-dataset for files without markers (_EIG)."""
    marks = [(int(m.group(1)), m.start()) for m in re.finditer(r"== DATASET\s+(\d+) =+", text)]
    if not marks:
        return [(1, text)]
    out = []
    for i, (n, s) in enumerate(marks):
        e = marks[i + 1][1] if i + 1 < len(marks) else len(text)
        out.append((n, text[s:e]))
    return out


def _parse_block(text, start):
    """k-points, weights and eigenvalues (eV) of one block starting at `start`; complete flag."""
    m0 = _BLOCK.match(text, start)
    nk, scale = int(m0.group(2)), (HARTREE_EV if m0.group(1) == "hartree" else 1.0)
    lines = text[start:].splitlines()[1:]
    kpts, wts, eigs, cur, complete = [], [], [], None, True
    for ln in lines:
        m = _KPT.search(ln)
        if m:
            if cur is not None:
                eigs.append(cur)
            kpts.append([float(m.group(i)) for i in (4, 5, 6)])
            wts.append(float(m.group(3)))
            cur = []
            continue
        if "do not print more k-points" in ln:
            complete = False
            break
        vals = re.findall(r"-?\d+\.\d+", ln)
        if cur is not None and vals and not re.search(r"[A-DF-Za-df-z]", ln.replace("E", "")):
            cur += [float(v) for v in vals]
            continue
        if cur is not None and (not ln.strip() or re.search(r"[A-Za-z]{3}", ln)):
            break
    if cur is not None:
        eigs.append(cur)
    return nk, np.array(kpts), np.array(wts), [np.array(e) * scale for e in eigs], complete


def eigenvalues_abinit(path: Path, dataset=None) -> Eigenvalues:
    text = Path(path).read_text(errors="ignore")
    chosen = None
    for n, body in _datasets(text):
        if _BLOCK.search(body) and (dataset is None or n == dataset):
            chosen = (n, body)
    if chosen is None:
        raise ValueError(f"no 'Eigenvalues (...) for nkpt=' block in {path}" + (f" for dataset {dataset}" if dataset else ""))
    n, body = chosen
    blocks = list(_BLOCK.finditer(body))
    # one block per spin channel (SPIN UP / SPIN DOWN) or a single one
    chans, complete_all, kp, wt = [], True, None, None
    for b in blocks[-2:] if (len(blocks) >= 2 and blocks[-1].group(3) == "DOWN") else blocks[-1:]:
        nk, kp, wt, eigs, complete = _parse_block(body, b.start())
        complete_all &= complete
        nb = min(len(e) for e in eigs)
        chans.append(np.array([e[:nb] for e in eigs]))
    nb = min(c.shape[1] for c in chans)
    e = np.array([c[:, :nb] for c in chans])
    # a Fermi level counts only if this dataset printed it: a non-self-consistent band dataset (iscf < 0) does
    # not, and the SCF dataset's value refers to its own k-mesh (it can lie below the VBM of the path)
    ef = re.findall(r"Fermi \(or HOMO\) energy \(hartree\) =\s*([-\d.]+)", body[:blocks[-1].start()])
    nel = re.findall(r"nelect:\s*([-\d.E+]+)", body) or re.findall(r"nelect:\s*([-\d.E+]+)", text)
    notes, warnings = [f"ABINIT dataset {n}; eigenvalues in eV (Hartree blocks converted with CODATA 2018)."], []
    if not complete_all:
        warnings.append(f"Only {e.shape[1]} of {nk} k-points are printed in this output (prtvol = 0 or 1); edges and "
                        "gaps use those only. The _EIG file of the run has every k-point.")
    occ = None
    efermi = float(ef[-1]) * HARTREE_EV if ef else None
    if efermi is None and nel:
        nocc = int(round(float(nel[-1]) / (2 if e.shape[0] == 1 else 1)))
        occ = np.zeros_like(e)
        occ[..., :nocc] = 1.0
        notes.append(f"No Fermi level printed: the lowest {nocc} bands are occupied (insulator assumed).")
    molecular = e.shape[1] == 1 and kp is not None and np.allclose(kp, 0)
    w = wt / wt.sum() if wt is not None and wt.sum() > 0 else np.full(e.shape[1], 1.0 / e.shape[1])
    return Eigenvalues(e, occ, w, efermi, kp, molecular=bool(molecular), notes=notes + warnings, warnings=warnings)


def bands_abinit(path: Path, kpoints_file=None, dataset=None) -> BandPath:
    """A non-self-consistent band dataset (iscf < 0) as a path: distances from the reduced k-points and the
    reciprocal lattice (acell and rprim of the outvars echo)."""
    ev = eigenvalues_abinit(path, dataset)
    if ev.warnings:
        raise ValueError("this dataset does not print every k-point: " + ev.warnings[0])
    atoms = structure_abinit(path, dataset=dataset)
    k = np.asarray(ev.kpoints, float) @ (2 * np.pi * atoms.cell.reciprocal())
    dist = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(k, axis=0), axis=1))])
    if ev.efermi is None:
        occ = ev.occupied_mask()
        ef = float(ev.energies[occ].max())
    else:
        ef = ev.efermi
    # segment ends of the path (kptbounds is not echoed in the output): the first and last k-point and every
    # k-point where the path changes direction, labelled by their reduced coordinates
    kr = np.asarray(ev.kpoints, float)
    d = np.diff(kr, axis=0)
    u = d / np.maximum(np.linalg.norm(d, axis=1), 1e-12)[:, None]
    # (k-points are printed to 4 decimals, so directions jitter by ~1e-3 rad: corners need > ~2.6 degrees)
    corners = [0] + [i + 1 for i in range(len(u) - 1) if np.dot(u[i], u[i + 1]) < 1 - 1e-3] + [len(kr) - 1]
    ticks = [(float(dist[i]), "(" + ",".join(f"{x:g}" for x in np.round(kr[i], 4)) + ")") for i in corners]
    return BandPath(dist, ev.energies, ticks, ef, "1/Angstrom", "abinit", str(path))


_NUM = re.compile(r"^[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?$")


def outvars(text):
    """Variables of the final '-outvars: echo values of variables after computation' section of an .abo file:
    {name (with its dataset suffix, if any): [floats]}. Repeats such as '3*1.0' are expanded."""
    i = text.find("echo values of variables after computation")
    if i < 0:
        raise ValueError("no '-outvars: echo values of variables after computation' section (run incomplete?)")
    body = text[i:].split("\n", 1)[1]
    end = body.find("\n=====")
    body = body[:end] if end > 0 else body
    out, name = {}, None
    for line in body.splitlines():
        tok = line.split()
        if not tok:
            continue
        if re.match(r"^[a-z_][a-z_0-9]*$", tok[0]) and not _NUM.match(tok[0]):
            name, tok = tok[0], tok[1:]
            out[name] = []
        if name is None:
            continue
        for t in tok:
            m = re.match(r"^(\d+)\*(.+)$", t)
            if m and _NUM.match(m.group(2)):
                out[name] += [float(m.group(2).replace("D", "E"))] * int(m.group(1))
            elif _NUM.match(t):
                out[name].append(float(t.replace("D", "E").replace("d", "e")))
    return out


def _var(v, name, dataset):
    """Value of `name` for `dataset` (suffixed variable), else the common one."""
    if dataset is not None and f"{name}{dataset}" in v:
        return v[f"{name}{dataset}"]
    if name in v:
        return v[name]
    cands = sorted((k for k in v if re.fullmatch(rf"{name}\d+", k)), key=lambda k: int(k[len(name):]))
    if cands:
        return v[cands[-1]]
    raise KeyError(name)


def structure_abinit(path: Path, fmt=None, dataset=None):
    """Final structure of an ABINIT run from the outvars echo: cell = acell_i * rprim row i (Bohr), positions
    from xangst (Angstrom), species from znucl(typat). ASE 3.23-3.29's abinit-out reader drops acell on
    multi-dataset outputs (it returns rprim as the cell), so it is not used here."""
    from ase import Atoms

    v = outvars(Path(path).read_text(errors="ignore"))
    acell = np.array(_var(v, "acell", dataset)[:3])
    try:
        rprim = np.array(_var(v, "rprim", dataset)[:9]).reshape(3, 3)
    except KeyError:
        rprim = np.eye(3)
    cell = rprim * acell[:, None] * BOHR_ANG
    natom = int(_var(v, "natom", dataset)[0])
    try:
        xang = np.array(_var(v, "xangst", dataset)[:3 * natom]).reshape(natom, 3)
    except KeyError:  # ABINIT omits variables at their default (all atoms at the origin: xred = 0)
        xang = np.zeros((natom, 3))
    try:
        typat = [int(t) for t in _var(v, "typat", dataset)[:natom]]
    except KeyError:
        typat = [1] * natom
    znucl = [int(round(z)) for z in _var(v, "znucl", dataset)]
    return Atoms(numbers=[znucl[t - 1] for t in typat], positions=xang, cell=cell, pbc=True)


def stress_abinit(path: Path, dataset=None):
    """Stress (Voigt xx, yy, zz, yz, xz, xy; GPa) from strten (Hartree/Bohr^3) of the outvars echo. ABINIT's sign
    is ASE's (sigma = dE/d(strain) / V: tensile positive), so no sign change; pressure = -trace/3."""
    from ase.units import GPa, Bohr, Hartree

    v = outvars(Path(path).read_text(errors="ignore"))
    st = np.array(_var(v, "strten", dataset)[:6])
    return st * Hartree / Bohr ** 3 / GPa


def timing_abinit(text):
    m = re.findall(r"\+Overall time at end \(sec\) : cpu=\s*[\d.]+\s+wall=\s*([\d.]+)", text)
    c = re.search(r"mpi_nproc:\s*(\d+),\s*omp_nthreads:\s*(-?\d+)", text)
    cores = int(c.group(1)) * max(1, int(c.group(2))) if c else None
    return (float(m[-1]) if m else None), cores


adapter("eigenvalues", "abinit", status="validated",
        evidence="ABINIT test-suite reference outputs (tutorial tbase1_1 H2, tbase3_5 Si, tbase4_1 Al, commit 9be8702): "
                 "HOMO equals the printed 'Fermi (or HOMO) energy'; incomplete k-point lists are flagged "
                 "(tests/test_realdata.py)")(eigenvalues_abinit)
adapter("bands", "abinit", status="validated",
        evidence="tbase3_5 (Si, iscf = -2, 39 k-points): indirect gap, VBM at Gamma, CBM on Gamma-X "
                 "(tests/test_realdata.py)")(bands_abinit)
adapter("structure", "abinit", status="validated",
        evidence="tbase3_5 (Si), tbase4_1 (Al), tbase1_1 (H2): cell volume equals the printed ucvol and the cell "
                 "vectors the printed R(1..3) (tests/test_realdata.py)")(structure_abinit)
