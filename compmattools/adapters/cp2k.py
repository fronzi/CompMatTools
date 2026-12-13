"""CP2K: trajectories (xyz with the cell from the run's input), eigenvalues (MO ENERGIES print), projected DOS
(the -k<kind>-1.pdos files, broadened here), stress (STRESS| analytical tensor) and cube files (through the
library's cube readers).

The .xyz trajectory written by MOTION/PRINT/TRAJECTORY has no cell: it is read from the input file in the same
folder (&CELL ABC a b c, or A / B / C vectors). Eigenvalues come from the last 'MO|' energy print of the output
(FORCE_EVAL/DFT/PRINT/MO with ENERGIES and OCCUPATION_NUMBERS, the CP2K 2026 keywords). The .pdos files list
every MO with its eigenvalue (Hartree), occupation and projections; they are broadened with Gaussians.
"""

import re
from pathlib import Path

import numpy as np

from ..io import HARTREE_EV, Eigenvalues, ProjectedDOS
from ..registry import adapter, detector


@detector(priority=30)
def _cp2k(path: Path, head: str):
    name = path.name.lower()
    if re.search(r"-pos-\d+\.xyz$", name) or name.endswith(".pdos") or re.search(r"-\d+\.ener$", name):
        if any(f.suffix == ".inp" for f in path.parent.glob("*.inp")):
            return "cp2k"
    if name.endswith(".restart") and "&GLOBAL" in head[:5000] and "&FORCE_EVAL" in head:
        return "cp2k"
    if "CP2K| version string" in head[:20000] or ("PROGRAM STARTED AT" in head[:3000] and "CP2K" in head[:20000]):
        return "cp2k"
    return None


def cell_from_input(folder, project=None):
    """3x3 cell (Angstrom) from the &CELL section of a CP2K input in `folder` (ABC a b c, or A/B/C vectors)."""
    inps = sorted(Path(folder).glob("*.inp"))
    if project:
        inps = [p for p in inps if re.search(rf"PROJECT(?:_NAME)?\s+{re.escape(project)}\b", p.read_text(errors="ignore"), re.I)] or inps
    for inp in inps:
        t = inp.read_text(errors="ignore")
        m = re.search(r"&CELL\b(.*?)&END\s+CELL", t, re.S | re.I)
        if not m:
            continue
        body = m.group(1)
        abc = re.search(r"^\s*ABC(?:\s*\[angstrom\])?\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)", body, re.M | re.I)
        vec = [re.search(rf"^\s*{x}(?:\s*\[angstrom\])?\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)", body, re.M | re.I)
               for x in "ABC"]
        if all(vec):
            return np.array([[float(v.group(i)) for i in (1, 2, 3)] for v in vec])
        if abc:
            return np.diag([float(abc.group(i)) for i in (1, 2, 3)])
    raise ValueError(f"no &CELL section in the CP2K inputs of {folder}")


def trajectory_cp2k(path: Path, cell_from=None, fmt=None):
    from ase.io import read

    from ..structures import read_structure

    frames = read(str(path), index=":", format="xyz")
    project = re.sub(r"-pos-\d+\.xyz$", "", Path(path).name)
    cell = read_structure(cell_from).cell[:] if cell_from else cell_from_input(Path(path).parent, project)
    for f in frames:
        f.set_cell(cell)
        f.set_pbc(True)
    return frames


def kinetic_energies(ener_path):
    """Kinetic energy (eV) and temperature (K) per MD step from a CP2K .ener file."""
    a = np.loadtxt(ener_path, comments="#")
    return a[:, 2] * HARTREE_EV, a[:, 3]


_MO_HEAD = re.compile(r"^\s*MO\|\s+(?:(ALPHA|BETA)\s+)?EIGENVALUES AND OCCUPATION NUMBERS", re.M)
_MO_ROW = re.compile(r"^\s*MO\|\s+(\d+)\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)\s*$")


def _mo_block(text, start):
    rows = []
    for line in text[start:].splitlines()[1:]:
        m = _MO_ROW.match(line)
        if m:
            rows.append((float(m.group(2)), float(m.group(4))))
        elif rows and ("Sum:" in line or not line.strip().startswith("MO|")):
            break
    return rows


def eigenvalues_cp2k(path: Path) -> Eigenvalues:
    """Last MO print of a CP2K output (DFT/PRINT/MO with ENERGIES and OCCUPATION_NUMBERS): energies in
    Hartree (the eV column is ignored, the library converts with CODATA 2018), occupations per orbital
    (2 for closed shells, 1 per spin channel in UKS/ROKS)."""
    text = Path(path).read_text(errors="ignore")
    heads = list(_MO_HEAD.finditer(text))
    if not heads:
        raise ValueError(f"no 'MO| EIGENVALUES AND OCCUPATION NUMBERS' print in {path} "
                         "(add DFT/PRINT/MO with ENERGIES and OCCUPATION_NUMBERS)")
    last = heads[-1]
    if last.group(1) == "BETA" and len(heads) > 1 and heads[-2].group(1) == "ALPHA":
        blocks = [_mo_block(text, heads[-2].start()), _mo_block(text, last.start())]
    else:
        blocks = [_mo_block(text, last.start())]
    nb = min(len(b) for b in blocks)
    e = np.array([[r[0] for r in b[:nb]] for b in blocks])[:, None, :] * HARTREE_EV
    occ = np.array([[r[1] for r in b[:nb]] for b in blocks])[:, None, :] / (2.0 if len(blocks) == 1 else 1.0)
    tail = text[last.start():]
    notes = ["CP2K MO energies at the Gamma point (last MO print); only the MOs CP2K computed (occupied plus ADDED_MOS)."]
    gap = re.search(r"MO\|\s+Band gap:\s+([-\d.Ee+]+)\s+a\.u\.", tail)
    if gap:
        notes.append(f"CP2K prints a band gap of {float(gap.group(1)) * HARTREE_EV:.6f} eV for this block.")
    return Eigenvalues(e, occ, np.array([1.0]), None, np.zeros((1, 3)), notes=notes)


def _pdos_files(path: Path):
    """The .pdos files of one CP2K print: every kind (-k<N>-) and spin channel (ALPHA/BETA) of the same project
    and step suffix as `path`."""
    m = re.match(r"(.*?)-(?:(ALPHA|BETA)_)?(?:k\d+|list\d+)-(\d+)\.pdos$", path.name)
    if not m:
        return {None: [path]}
    proj, step = m.group(1), m.group(3)
    out = {}
    for f in sorted(path.parent.glob(f"{proj}-*-{step}.pdos")):
        mm = re.match(rf"{re.escape(proj)}-(?:(ALPHA|BETA)_)?(?:k\d+)-{step}\.pdos$", f.name)
        if mm:
            out.setdefault(mm.group(1), []).append(f)
    return out


def read_pdos_file(f):
    """One CP2K .pdos file: kind name, Fermi level (eV), columns [MO index, E (eV), occupation, weights...] and
    the weight labels (total and angular components as CP2K names them)."""
    lines = Path(f).read_text(errors="ignore").splitlines()
    kind = re.search(r"atomic kind\s+(\S+)", lines[0])
    ef = re.search(r"E\(Fermi\)\s*=\s*([-\d.Ee+]+)\s*a\.u\.", "\n".join(lines[:3]))
    head = next(l for l in lines if l.lstrip().startswith("#") and "Occupation" in l)
    labels = head.lstrip("# ").split()
    labels = labels[labels.index("Occupation") + 1:]
    data = np.loadtxt(f, comments="#", ndmin=2)
    data[:, 1] *= HARTREE_EV
    return (kind.group(1) if kind else Path(f).stem), (float(ef.group(1)) * HARTREE_EV if ef else None), data, labels


def pdos_cp2k(path: Path, sigma=0.05, npts=3000, emin=None, emax=None) -> ProjectedDOS:
    """Projected DOS from CP2K .pdos files (all kinds and spins of the print that `path` belongs to), each MO a
    Gaussian of area 1 (sigma in eV) split by CP2K's Mulliken projections. Units: states/eV per spin channel
    (one MO is one state of its channel), so the kinds' totals integrate to the number of MOs printed."""
    groups = _pdos_files(Path(path))
    spins = [k for k in (None, "ALPHA", "BETA") if k in groups]
    per = {s: [read_pdos_file(f) for f in groups[s]] for s in spins}
    allE = np.concatenate([d[:, 1] for s in spins for _, _, d, _ in per[s]])
    lo = allE.min() - 5 * sigma if emin is None else emin
    hi = allE.max() + 5 * sigma if emax is None else emax
    grid = np.linspace(lo, hi, npts)
    norm = 1.0 / (sigma * np.sqrt(2 * np.pi))
    ns = len(spins)
    total = np.zeros((ns, npts))
    proj, ef = {}, None
    for si, s in enumerate(spins):
        for kind, efk, d, labels in per[s]:
            ef = efk if ef is None else ef
            g = norm * np.exp(-0.5 * ((grid[:, None] - d[:, 1][None, :]) / sigma) ** 2)   # [npts, nMO]
            for j, lab in enumerate(labels):
                key = f"{kind} {lab}" if lab != "Total" else kind
                arr = proj.setdefault(key, np.zeros((ns, npts)))
                arr[si] += g @ d[:, 3 + j]
            if "Total" in labels:
                total[si] += g @ d[:, 3 + labels.index("Total")]
            else:
                total[si] += g @ d[:, 3:].sum(axis=1)
    pd = ProjectedDOS(grid, total, {k: v for k, v in proj.items()}, ef, "cp2k", str(path))
    pd.method = f"CP2K Mulliken projections per MO, Gaussian broadening sigma = {sigma} eV"
    return pd


def stress_cp2k(path: Path):
    """Last 'STRESS| Analytical (or Numerical) stress tensor [bar]' of a CP2K output, as Voigt (xx, yy, zz, yz, xz,
    xy) in GPa with ASE's sign (tensile positive). CP2K prints the stress with the opposite sign (positive under
    compression, its pressure = trace/3), so the printed tensor is negated."""
    text = Path(path).read_text(errors="ignore")
    starts = [m.end() for m in re.finditer(r"STRESS\|\s+(?:Analytical|Numerical) stress tensor \[bar\]", text)]
    if not starts:
        raise ValueError(f"no 'STRESS| ... stress tensor [bar]' in {path} (FORCE_EVAL/PRINT/STRESS_TENSOR)")
    rows = re.findall(r"STRESS\|\s+([xyz])\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)", text[starts[-1]:])[:3]
    s = np.array([[float(v) for v in r[1:]] for r in rows]) * 1e-4      # bar -> GPa
    s = -s
    return np.array([s[0, 0], s[1, 1], s[2, 2], s[1, 2], s[0, 2], s[0, 1]])


def timing_cp2k(text):
    """(wall seconds, processes x threads) from a CP2K output: the total of the 'CP2K' row of the timing report."""
    m = re.findall(r"^\s*CP2K\s+\d+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s*$", text, re.M)
    np_ = re.search(r"GLOBAL\| Total number of message passing processes\s+(\d+)", text)
    nt = re.search(r"GLOBAL\| Number of threads for this process\s+(\d+)", text)
    cores = int(np_.group(1)) * (int(nt.group(1)) if nt else 1) if np_ else None
    return (float(m[-1]) if m else None), cores


def _structure(path: Path, fmt=None):
    from ase.io import read

    p = Path(path)
    if p.suffix == ".restart" or fmt == "cp2k-restart":
        return read(str(p), format="cp2k-restart")
    if re.search(r"-pos-\d+\.xyz$", p.name):
        return trajectory_cp2k(p)[-1]
    return read(str(p), format=fmt)


adapter("trajectory", "cp2k", parser="ase", status="validated",
        evidence="CP2K 2026.2 Si64 NVT MD (gadi, 22 frames x 2 fs): <v^2> from finite differences of the positions equals "
                 "2 <K> / (N m) with the kinetic energies of the .ener file (tests/test_realdata.py); cell from the input")(trajectory_cp2k)
adapter("eigenvalues", "cp2k", status="validated",
        evidence="CP2K 2026.2 Si64 PBE Gamma point (gadi): 128 occupied MOs, HOMO-LUMO gap equal to CP2K's printed "
                 "'Band gap' (tests/test_realdata.py)")(eigenvalues_cp2k)
adapter("pdos", "cp2k", status="validated",
        evidence="CP2K 2026.2 Si64 (gadi): MO energies of the .pdos file equal the output's MO print; projections sum "
                 "to 1 per MO; the occupied DOS integrates to 128 states per spin (tests/test_realdata.py)")(pdos_cp2k)
adapter("structure", "cp2k", parser="ase", status="delegated",
        evidence="ASE cp2k-restart reader; trajectories as above")(_structure)
