"""Shared readers for VASP, Quantum ESPRESSO, SIESTA, ORCA and Gaussian 16 output.

Every reader returns the same objects, so that one tool works for every code:

    Eigenvalues   Kohn-Sham (or HF) eigenvalues [spin, k, band] in eV, with occupations,
                  k-point weights and the Fermi level when the file has them.
    BandPath      eigenvalues along a k-path with the path coordinate and labels.
    ProjectedDOS  energies and named projected densities (states/eV) per spin.

Established parsers are wrapped where they exist: pymatgen for VASP, ASE for QE
(pw.x output) and SIESTA (.EIG). Gaussian and ORCA orbital energies, SIESTA .bands
(BandLines), QE projwfc.x and SIESTA .PDOS files are parsed here, because neither
library reads them. The public read_* functions dispatch through compmattools.registry,
which also records how far each reader was checked (`compmattools formats`).

Energies are in eV throughout. Hartree -> eV uses CODATA 2018 (27.211386245988 eV);
the Gaussian tool keeps 27.2114 for continuity with the original script.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np

HARTREE_EV = 27.211386245988  # CODATA 2018
RY_EV = HARTREE_EV / 2

CODES = ("vasp", "qe", "siesta", "orca", "gaussian", "cp2k", "fhi-aims", "abinit", "castep", "dmol3")
PERIODIC_CODES = ("vasp", "qe", "siesta", "cp2k", "fhi-aims", "abinit", "castep", "dmol3")
BANDS_CODES = ("vasp", "qe", "siesta", "abinit", "castep")                  # codes with a band-path reader
STRESS_CODES = ("vasp", "qe", "siesta", "cp2k", "fhi-aims", "abinit", "castep")  # codes read_stress reads
MD_CODES = ("vasp", "qe", "siesta", "orca", "cp2k", "fhi-aims", "castep")      # trajectories for vacf_from_md

# ----------------------------------------------------------------------------- containers


@dataclass
class Eigenvalues:
    energies: np.ndarray                      # [nspin, nk, nb] eV
    occupations: Optional[np.ndarray] = None  # [nspin, nk, nb], 0..1 per spin channel
    weights: Optional[np.ndarray] = None      # [nk], sum 1
    efermi: Optional[float] = None            # eV
    kpoints: Optional[np.ndarray] = None      # [nk, 3] (fractional when the reader knows)
    code: str = ""
    source: str = ""
    molecular: bool = False                   # True for ORCA / Gaussian
    notes: list = field(default_factory=list)
    warnings: list = field(default_factory=list)  # notes that can change a result (tools print them)

    @property
    def nspin(self):
        return self.energies.shape[0]

    def occupied_mask(self):
        """Occupied states: from occupations (> 0.5) or, without them, E <= E_F."""
        if self.occupations is not None:
            return self.occupations > 0.5
        if self.efermi is None:
            raise ValueError("neither occupations nor a Fermi level in " + self.source)
        return self.energies <= self.efermi + 1e-6

    def edges(self):
        """Band edges per spin and overall: dict with HOMO/VBM, LUMO/CBM, gaps (eV).

        Gap = max(0, LUMO - HOMO). A spin channel whose occupied and empty states overlap
        in energy (a metal) gets gap 0. 'direct_gap_eV' is the smallest gap at a single k.
        """
        occ = self.occupied_mask()
        out = {"per_spin": []}
        homos, lumos = [], []
        for s in range(self.nspin):
            e, o = self.energies[s], occ[s]
            homo = float(e[o].max()) if o.any() else None
            lumo = float(e[~o].min()) if (~o).any() else None
            direct = None
            if homo is not None and lumo is not None:
                per_k = [e[k][~o[k]].min() - e[k][o[k]].max() for k in range(e.shape[0]) if o[k].any() and (~o[k]).any()]
                direct = float(max(0.0, min(per_k))) if per_k else None
            out["per_spin"].append({"HOMO_eV": homo, "LUMO_eV": lumo,
                                    "gap_eV": None if None in (homo, lumo) else max(0.0, lumo - homo),
                                    "direct_gap_eV": direct})
            if homo is not None:
                homos.append(homo)
            if lumo is not None:
                lumos.append(lumo)
        if homos:
            out["HOMO_eV"] = max(homos)
        if lumos:
            out["LUMO_eV"] = min(lumos)
        if homos and lumos:
            out["gap_eV"] = max(0.0, out["LUMO_eV"] - out["HOMO_eV"])
        else:
            out["gap_eV"] = None
            out["note"] = "no empty (or no occupied) states in the file, so no gap"
        return out


@dataclass
class BandPath:
    distance: np.ndarray                   # [nk] path coordinate (1/Angstrom, or the code's own unit)
    energies: np.ndarray                   # [nspin, nk, nb] eV
    ticks: list                            # [(distance, label), ...]
    efermi: Optional[float] = None
    distance_unit: str = "1/Angstrom"
    code: str = ""
    source: str = ""


@dataclass
class ProjectedDOS:
    """Projected DOS in states/eV PER SPIN CHANNEL for every code, the unit of broadened_dos().

    The programs differ: QE projwfc.x and VASP include the spin degeneracy in spin-unpolarised runs
    (the DOS integrates to the number of electrons), SIESTA does not (it integrates to half of it).
    The readers divide QE and VASP unpolarised data by 2, so the projections can be drawn on the total."""
    energies: np.ndarray                   # [ne] eV
    total: Optional[np.ndarray] = None     # [nspin, ne] states/eV per spin
    projections: dict = field(default_factory=dict)  # label -> [nspin, ne] states/eV per spin
    efermi: Optional[float] = None
    code: str = ""
    source: str = ""


# ----------------------------------------------------------------------------- detection


def detect_code(path) -> str:
    """The code that wrote `path`: the registry's detectors (file name, then the first part of the file),
    including codes added by adapters (FHI-aims, GPAW, the molecular codes read through cclib, plugins)."""
    from . import registry

    return registry.detect(path)


def _detect_builtin(p: Path, head: str):
    """Detector for the five original codes: file name first, then markers in the first part of the file."""
    name = p.name.lower()
    if "vasprun" in name or name in ("outcar", "eigenval", "doscar") or name.startswith(("outcar", "eigenval", "kpoints")):
        return "vasp"
    if name.endswith(".pdos") and "Projected DOS for atomic kind" in head[:300]:
        return "cp2k"
    if name.endswith((".eig", ".bands", ".pdos")):
        return "siesta"
    if ".pdos_atm#" in name or ".pdos_tot" in name:
        return "qe"
    if "Program PWSCF" in head or "PWSCF" in head[:5000]:
        return "qe"
    if "O   R   C   A" in head or "* O   R   C   A *" in head or "ORCA" in head[:3000] and "ORBITAL ENERGIES" in head:
        return "orca"
    if "Gaussian, Inc." in head or "Entering Gaussian System" in head:
        return "gaussian"
    if "Siesta Version" in head or "SIESTA" in head[:3000]:
        return "siesta"
    if "vasp." in head[:2000] or "<modeling>" in head[:2000]:
        return "vasp"
    return None


# ----------------------------------------------------------------------------- eigenvalues


def read_eigenvalues(path, code: str | None = None) -> Eigenvalues:
    """Eigenvalues from any output file a registered adapter reads (compmattools.registry)."""
    from . import registry

    return registry.read("eigenvalues", path, code)


def _eig_vasp(path: Path) -> Eigenvalues:
    if path.name.endswith((".xml", ".xml.gz", ".xml.bz2")) or "vasprun" in path.name:
        from pymatgen.io.vasp.outputs import Vasprun

        vr = Vasprun(str(path), parse_potcar_file=False)  # E_F is read with the DOS block
        spins = sorted(vr.eigenvalues, key=lambda s: -s.value)  # up first
        arr = np.array([vr.eigenvalues[s] for s in spins])      # [nspin, nk, nb, 2]
        occ = arr[..., 1]
        weights = np.asarray(vr.actual_kpoints_weights, float)
        return Eigenvalues(arr[..., 0], occ, weights / weights.sum(),
                           None if vr.efermi is None else float(vr.efermi), np.asarray(vr.actual_kpoints, float))
    if path.name.upper().startswith("EIGENVAL"):
        from pymatgen.io.vasp.outputs import Eigenval

        ev = Eigenval(str(path))
        spins = sorted(ev.eigenvalues, key=lambda s: -s.value)
        arr = np.array([ev.eigenvalues[s] for s in spins])
        w = np.asarray(ev.kpoints_weights, float)
        return Eigenvalues(arr[..., 0], arr[..., 1], w / w.sum(), None, np.asarray(ev.kpoints, float),
                           notes=["EIGENVAL has no Fermi level; occupations from the file are used."])
    from ase.io import read

    atoms = read(str(path), format="vasp-out", index=-1)
    return _from_ase_calc(atoms.calc)


def _from_ase_calc(calc) -> Eigenvalues:
    """Eigenvalues from an ASE single-point calculator. Its .kpts list holds one record per
    (spin, k-point), spin-major; the record's .k is the k-vector in some ASE versions and an
    index in others, so records are grouped by spin in list order."""
    nspin = calc.get_number_of_spins()
    kpts = list(getattr(calc, "kpts", None) or [])
    if not kpts:
        raise ValueError("no eigenvalues in this output")
    per_spin = [[kp for kp in kpts if int(kp.s) == s] for s in range(nspin)]
    nk = len(per_spin[0])
    if any(len(x) != nk for x in per_spin):
        raise ValueError("different numbers of k-points per spin")
    e = np.array([[np.asarray(kp.eps_n, float) for kp in recs] for recs in per_spin])
    w = np.array([kp.weight for kp in per_spin[0]], float)
    occ = None
    if all(kp.f_n is not None and len(kp.f_n) == len(kp.eps_n) for recs in per_spin for kp in recs):
        occ = np.array([[np.asarray(kp.f_n, float) for kp in recs] for recs in per_spin])
        # ASE stores f_n multiplied by the k-point weight (and by 2 without spin); undo both
        occ = occ / w[None, :, None] / (2.0 if nspin == 1 else 1.0)
    ibz = calc.get_ibz_k_points()
    return Eigenvalues(e, occ, w / w.sum(), calc.get_fermi_level(), None if ibz is None else np.asarray(ibz, float))


def _eig_qe(path: Path) -> Eigenvalues:
    from ase.io import read

    atoms = read(str(path), format="espresso-out", index=-1)
    ev = _from_ase_calc(atoms.calc)
    ev.occupations = None  # pw.x does not print occupations by default; use E_F
    if ev.efermi is None:
        # calculation = 'bands' prints neither line. Without smearing the system is treated as an
        # insulator: the lowest N_el / 2 bands (spin-unpolarised) are occupied at every k-point.
        m = re.search(r"number of electrons\s*=\s*([\d.]+)", Path(path).read_text(errors="ignore"))
        nel = float(m.group(1)) if m else None
        if nel is None or ev.nspin != 1 or abs(nel / 2 - round(nel / 2)) > 1e-6:
            raise ValueError(f"no Fermi energy or highest occupied level in {path}, and the band filling cannot be "
                             "inferred (needs a spin-unpolarised run with an even number of electrons)")
        nocc = int(round(nel / 2))
        occ = np.zeros_like(ev.energies)
        occ[..., :nocc] = 1.0
        ev.occupations = occ
        ev.efermi = float(ev.energies[..., nocc - 1].max())
        ev.notes.append(f"No Fermi level in this pw.x output (a 'bands' run): the lowest {nocc} bands "
                        f"(N_el = {nel:g}) are taken as occupied (insulator assumed); E_F set to their maximum.")
        return ev
    ev.notes.append("Occupied = E <= E_F (pw.x 'Fermi energy' or 'highest occupied level' line).")
    return ev


def _eig_siesta(path: Path) -> Eigenvalues:
    from ase.io.siesta_output import OutputReader

    prefix = path.name[:-len(".EIG")] if path.name.endswith(".EIG") else path.stem
    d = OutputReader(prefix=prefix, directory=path.parent).read_eigenvalues()
    if not d:
        raise ValueError(f"could not read {path}")
    kp, nk = None, d["eigenvalues"].shape[1]
    w = np.full(nk, 1.0 / nk)
    try:
        kd = OutputReader(prefix=prefix, directory=path.parent).read_kpoints()
    except (OSError, StopIteration, ValueError):
        kd = {}
    if kd.get("kpoints") is not None and len(kd["kpoints"]) == nk:
        kp, w = kd["kpoints"], kd["kpoint_weights"] / kd["kpoint_weights"].sum()
    notes = []
    if kp is None:
        notes.append("No .KP file next to the .EIG file: equal k-point weights assumed.")
    return Eigenvalues(np.asarray(d["eigenvalues"], float), None, w, float(d["fermi_energy"]), kp, notes=notes)


def _eig_orca(path: Path) -> Eigenvalues:
    """Last ORBITAL ENERGIES block. Columns: NO OCC E(Eh) E(eV); UKS prints a SPIN UP and a
    SPIN DOWN table. A table ends at the first line that is not an orbital row after rows began."""
    lines = path.read_text(errors="ignore").splitlines()
    starts = [i for i, l in enumerate(lines) if l.strip() == "ORBITAL ENERGIES"]
    if not starts:
        raise ValueError(f"no ORBITAL ENERGIES block in {path}")
    # NO OCC E(Eh) E(eV) [Irrep]; ORCA 6 adds the irrep label when symmetry is used
    row = re.compile(r"^\s*\d+\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)(?:\s+\S+)?\s*$")
    tables, current, unrestricted = [], [], False
    for l in lines[starts[-1] + 1:]:
        m = row.match(l)
        if m:
            current.append((float(m.group(1)), float(m.group(3))))
            continue
        if "SPIN UP ORBITALS" in l:
            unrestricted = True
            continue
        if current:  # first non-row line after a table
            tables.append(current)
            current = []
            if not unrestricted or len(tables) == 2:
                break
    if current:
        tables.append(current)
    if not tables or (unrestricted and len(tables) != 2):
        raise ValueError(f"could not read the ORBITAL ENERGIES table(s) in {path}")
    n = min(len(t) for t in tables)
    notes = ["Orbital energies E(eV) and occupations from the last ORBITAL ENERGIES block."]
    if len({len(t) for t in tables}) > 1:
        notes.append(f"Spin tables have {[len(t) for t in tables]} rows (ORCA prints a limited number of virtual "
                     f"orbitals); both are cut to the first {n}.")
    occ = np.array([[o for o, _ in t[:n]] for t in tables])[:, None, :]
    e = np.array([[x for _, x in t[:n]] for t in tables])[:, None, :]
    if not unrestricted:
        occ = occ / 2.0
    return Eigenvalues(e, occ, np.ones(1), None, molecular=True, notes=notes)


_G16_NUMBER = re.compile(r"-?\d+\.\d{5}")


def _eig_gaussian(path: Path) -> Eigenvalues:
    """Orbital energies in the first eigenvalue block after the last 'SCF Done'.
    Gaussian prints F10.5 values that can run together, so numbers are matched by their 5 decimals."""
    lines = path.read_text(errors="ignore").splitlines()
    scf = [i for i, l in enumerate(lines) if "SCF Done" in l]
    if not scf:
        raise ValueError(f"no 'SCF Done' line in {path}")
    block, started = [], False
    for l in lines[scf[-1] + 1:]:
        if " occ. eigenvalues" in l or " virt. eigenvalues" in l:
            block.append(l)
            started = True
        elif started:
            break
    spins = []
    for spin in ("Alpha", "Beta"):
        occ = [float(x) for l in block if l.lstrip().startswith(f"{spin}  occ.") for x in _G16_NUMBER.findall(l.split("--", 1)[1])]
        virt = [float(x) for l in block if l.lstrip().startswith(f"{spin} virt.") for x in _G16_NUMBER.findall(l.split("--", 1)[1])]
        if occ:
            spins.append((occ, virt))
    if not spins:
        raise ValueError(f"no orbital eigenvalues after the last SCF Done in {path}")
    if len(spins) == 2 and len(spins[0][0]) + len(spins[0][1]) != len(spins[1][0]) + len(spins[1][1]):
        raise ValueError("alpha and beta orbital counts differ")
    nb = len(spins[0][0]) + len(spins[0][1])
    e = np.zeros((len(spins), 1, nb))
    occ = np.zeros((len(spins), 1, nb))
    for s, (o, v) in enumerate(spins):
        e[s, 0] = np.array(o + v) * HARTREE_EV
        occ[s, 0, :len(o)] = 1.0
    return Eigenvalues(e, occ, np.ones(1), None, molecular=True,
                       notes=["Occupied = 'occ.' eigenvalues, empty = 'virt.' eigenvalues, first block after the last SCF Done; 1 Ha = 27.211386 eV."])


# ----------------------------------------------------------------------------- band structures


def read_band_path(path, code: str | None = None, kpoints_file: str | None = None) -> BandPath:
    """Band structure along a k-path from any file a registered adapter reads (compmattools.registry)."""
    from . import registry

    return registry.read("bands", path, code, kpoints_file=kpoints_file)


def _bands_vasp(path: Path, kpoints_file=None) -> BandPath:
    from pymatgen.io.vasp import BSVasprun

    vr = BSVasprun(str(path), parse_projected_eigen=False)
    bs = vr.get_band_structure(kpoints_filename=kpoints_file or str(path.parent / "KPOINTS"), line_mode=True)
    spins = sorted(bs.bands, key=lambda s: -s.value)
    e = np.array([np.asarray(bs.bands[s]).T for s in spins])  # [nspin, nk, nb]
    ticks = []
    for i, kp in enumerate(bs.kpoints):
        if kp.label is not None:
            lab = kp.label.replace("\\Gamma", "Γ").replace("GAMMA", "Γ")
            if ticks and abs(ticks[-1][0] - bs.distance[i]) < 1e-8:
                if ticks[-1][1] != lab:
                    ticks[-1] = (ticks[-1][0], f"{ticks[-1][1]}|{lab}")
            else:
                ticks.append((bs.distance[i], lab))
    return BandPath(np.asarray(bs.distance), e, ticks, float(bs.efermi), "1/Angstrom (pymatgen)", "vasp", str(path))


def _bands_qe(path: Path, kpoints_file=None) -> BandPath:
    ev = _eig_qe(path)
    from ase.io import read

    atoms = read(str(path), format="espresso-out", index=-1)
    # ASE returns k-points in Cartesian 1/Angstrom units without 2*pi
    k = np.asarray(atoms.calc.get_ibz_k_points(), float) @ atoms.cell.reciprocal()
    dist = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(k, axis=0), axis=1))]) * 2 * np.pi
    return BandPath(dist, ev.energies, [], ev.efermi, "1/Angstrom", "qe", str(path))


def _bands_siesta(path: Path, kpoints_file=None) -> BandPath:
    """SIESTA BandLines .bands file: E_F; k range; E range; nb nspin nk; then per k: k e(1..nb*nspin); then labels."""
    tokens = path.read_text().split("\n")
    it = iter(tokens)
    efermi = float(next(it).split()[0])
    next(it)
    next(it)
    nb, nspin, nk = (int(x) for x in next(it).split()[:3])
    rest = " ".join(it).split()
    need = nk * (1 + nb * nspin)
    vals = np.array(rest[:need], float).reshape(nk, 1 + nb * nspin)
    dist = vals[:, 0]
    e = vals[:, 1:].reshape(nk, nspin, nb).transpose(1, 0, 2)
    ticks = []
    tail = rest[need:]
    if tail:
        nlab = int(tail[0])
        lab_text = " ".join(tail[1:])
        for m in re.finditer(r"(-?\d+\.?\d*(?:[Ee][-+]?\d+)?)\s+'([^']*)'", lab_text):
            ticks.append((float(m.group(1)), m.group(2).strip().replace("Gamma", "Γ")))
        ticks = ticks[:nlab]
    return BandPath(dist, e, ticks, efermi, "1/Bohr (SIESTA)", "siesta", str(path))


# ----------------------------------------------------------------------------- projected DOS


def read_projected_dos(path, code: str | None = None, **kw) -> ProjectedDOS:
    """VASP vasprun.xml (element-resolved), QE projwfc.x prefix (directory of *.pdos_atm#* files),
    SIESTA .PDOS (element-resolved sums) or CP2K .pdos files (keywords such as sigma go to the reader)."""
    from . import registry

    path = Path(path)
    if code is None:
        if path.is_file() and path.name.endswith(".pdos") and "Projected DOS for atomic kind" in path.read_text(errors="ignore")[:300]:
            code = "cp2k"
        elif path.is_dir() or ".pdos" in path.name.lower() and not path.name.endswith(".PDOS"):
            code = "qe"
        else:
            code = detect_code(path)
    if code != "cp2k":  # the other readers return the program's own energy grid: no broadening to choose
        kw.pop("sigma", None)
    return registry.read("pdos", path, code, **kw)


def _pdos_vasp(path: Path) -> ProjectedDOS:
    from pymatgen.io.vasp.outputs import Vasprun

    vr = Vasprun(str(path), parse_potcar_file=False)
    cd = vr.complete_dos
    spins = sorted(cd.densities, key=lambda s: -s.value)
    total = np.array([cd.densities[s] for s in spins])
    proj = {str(el): np.array([d.densities[s] for s in spins]) for el, d in cd.get_element_dos().items()}
    if len(spins) == 1:  # ISPIN = 1: VASP's DOS counts both spins; the library's unit is per spin
        total = total / 2
        proj = {k: v / 2 for k, v in proj.items()}
    return ProjectedDOS(np.asarray(cd.energies), total, proj, float(cd.efermi), "vasp", str(path))


def _pdos_qe(path: Path) -> ProjectedDOS:
    """projwfc.x output files <prefix>.pdos_atm#N(El)_wfc#M(l); summed per element and l."""
    files = sorted(path.glob("*.pdos_atm#*")) if path.is_dir() else sorted(path.parent.glob(path.name + "*"))
    if not files:
        raise ValueError(f"no *.pdos_atm#* files for {path}")
    pat = re.compile(r"pdos_atm#\d+\((\w+)\)_wfc#\d+\((\w)\)")
    energies, proj, nspin = None, {}, 1
    for f in files:
        m = pat.search(f.name)
        if not m:
            continue
        with open(f) as fh:
            header = fh.readline()
        data = np.loadtxt(f, comments="#")
        e = data[:, 0]
        if energies is None:
            energies = e
        spin_pol = "ldosup" in header
        nspin = 2 if spin_pol else 1
        ld = data[:, 1:3] if spin_pol else data[:, 1:2]
        key = f"{m.group(1)} {m.group(2)}"
        dens = ld.T  # [nspin, ne]
        proj[key] = proj.get(key, 0) + dens
    tot_files = list(path.glob("*.pdos_tot")) if path.is_dir() else []
    total = None
    if tot_files:
        data = np.loadtxt(tot_files[0], comments="#")
        total = (data[:, 1:3] if nspin == 2 else data[:, 1:2]).T
    if nspin == 1:  # projwfc.x counts both spins in an unpolarised run; the library's unit is per spin
        proj = {k: v / 2 for k, v in proj.items()}
        total = None if total is None else total / 2
    return ProjectedDOS(energies, total, proj, None, "qe", str(path))


def _pdos_siesta(path: Path) -> ProjectedDOS:
    import xml.etree.ElementTree as ET

    root = ET.parse(path).getroot()
    nspin = int(root.findtext("nspin").strip())
    energies = np.array(root.findtext("energy_values").split(), float)
    efermi = root.findtext("fermi_energy")
    proj, total = {}, np.zeros((nspin, energies.size))
    lname = "spdfg"
    for orb in root.iter("orbital"):
        d = np.array(orb.findtext("data").split(), float).reshape(energies.size, nspin).T
        key = f"{orb.get('species').strip()} {lname[int(orb.get('l'))]}"
        proj[key] = proj.get(key, 0) + d
        total += d
    return ProjectedDOS(energies, total, proj, float(efermi) if efermi else None, "siesta", str(path))


# ----------------------------------------------------------------------------- broadening


def broadened_dos(ev: Eigenvalues, sigma=0.05, emin=None, emax=None, npts=2000):
    """Total DOS (states/eV per spin) from eigenvalues: sum_k w_k sum_n G(E - e_nk; sigma).

    For molecular codes each orbital counts once (w = 1). Returns (E, dos[nspin, npts]).
    """
    e = ev.energies
    lo = (np.nanmin(e) - 5 * sigma) if emin is None else emin
    hi = (np.nanmax(e) + 5 * sigma) if emax is None else emax
    grid = np.linspace(lo, hi, npts)
    w = ev.weights if ev.weights is not None else np.full(e.shape[1], 1.0 / e.shape[1])
    out = np.zeros((e.shape[0], npts))
    norm = 1.0 / (sigma * np.sqrt(2 * np.pi))
    for s in range(e.shape[0]):
        for k in range(e.shape[1]):
            x = (grid[:, None] - e[s, k][None, :]) / sigma
            out[s] += w[k] * norm * np.exp(-0.5 * x * x).sum(axis=1)
    return grid, out


# ----------------------------------------------------------------------------- per-code defaults


def default_code(choices=CODES):
    """Code preset by a per-code entry script (vasp/, qe/, ... set COMPMATTOOLS_CODE); None otherwise."""
    import os

    c = os.environ.get("COMPMATTOOLS_CODE")
    return c if c in choices else None


OUTPUT_PATTERNS = {
    "vasp": ["vasprun.xml", "vasprun.xml.gz"],
    "qe": ["*.out", "*.pwo", "*.log"],
    "siesta": ["*.EIG"],
    "orca": ["*.out", "*.log"],
    "gaussian": ["*.log", "*.out"],
    "cp2k": ["*.out", "*.log"],
    "fhi-aims": ["*.out", "*.log"],
    "abinit": ["*.abo", "*.out", "*.log"],
    "castep": ["*.bands"],
    "dmol3": ["*.outmol"],
}


def find_outputs(root, code):
    """Output files of `code` below `root` (name patterns, then content check for ambiguous names)."""
    root = Path(root)
    found = []
    for pat in OUTPUT_PATTERNS[code]:
        for p in sorted(root.rglob(pat)):
            if p in found:
                continue
            if code in ("vasp", "siesta", "castep", "dmol3"):
                found.append(p)
                continue
            try:
                if detect_code(p) == code:
                    found.append(p)
            except ValueError:
                pass
    return found


# ----------------------------------------------------------------------------- molecular projected DOS


def _orca_loewdin_per_mo(path: Path):
    """LOEWDIN REDUCED ORBITAL POPULATIONS PER MO (last block): {mo_index: {element: percent}}.
    ORCA prints contributions above a threshold (0.1 % by default), per atom and shell."""
    lines = path.read_text(errors="ignore").splitlines()
    starts = [i for i, l in enumerate(lines) if l.strip() == "LOEWDIN REDUCED ORBITAL POPULATIONS PER MO"]
    if not starts:
        raise ValueError(f"no LOEWDIN REDUCED ORBITAL POPULATIONS PER MO block in {path}")
    out, cols = {}, []
    row = re.compile(r"^\s*\d+\s+([A-Z][a-z]?)\s+\S+\s+((?:-?\d+\.\d+\s*)+)$")
    for l in lines[starts[-1] + 3:]:
        t = l.split()
        if not t:
            continue
        if all(x.isdigit() for x in t):
            cols = [int(x) for x in t]
            continue
        m = row.match(l)
        if m and cols:
            vals = [float(x) for x in m.group(2).split()]
            for mo, v in zip(cols, vals):
                d = out.setdefault(mo, {})
                d[m.group(1)] = d.get(m.group(1), 0.0) + v
        elif cols and re.match(r"^\s*[A-Z\-*]{4,}", l) and "-----" not in l:
            break  # next section
    return out


def _gaussian_scpa_per_mo(path: Path):
    """Element weights of each MO from the 'Molecular Orbital Coefficients' block (pop=full), by
    C-squared population analysis (SCPA): w_A(i) = sum_{mu in A} c_{mu i}^2 / sum_mu c_{mu i}^2.
    First (alpha) block only. Returns {mo_index (0-based): {element: fraction}}."""
    lines = path.read_text(errors="ignore").splitlines()
    starts = [i for i, l in enumerate(lines) if "Molecular Orbital Coefficients" in l]
    if not starts:
        raise ValueError(f"no 'Molecular Orbital Coefficients' block in {path} (needs pop=full)")
    atom_row = re.compile(r"^\s*\d+\s+(\d+)\s+([A-Z][a-z]?)\s+\S")
    coef = {}
    cols, element = [], None
    for l in lines[starts[0] + 1:]:
        s = l.strip()
        if not s:
            continue
        if re.fullmatch(r"(\d+\s*)+", s):
            cols = [int(x) - 1 for x in s.split()]
            continue
        if s.startswith("Eigenvalues") or re.match(r"^\(", s):
            continue
        if not re.match(r"^\s*\d+\s", l):
            break  # end of block
        m = atom_row.match(l)
        if m:
            element = m.group(2)
        vals = [float(x) for x in _G16_NUMBER.findall(l[21:])]
        if len(vals) != len(cols) or element is None:
            break
        for mo, v in zip(cols, vals):
            coef.setdefault(mo, {}).setdefault(element, 0.0)
            coef[mo][element] += v * v
    out = {}
    for mo, d in coef.items():
        tot = sum(d.values())
        out[mo] = {k: v / tot for k, v in d.items()} if tot > 0 else d
    return out


def molecular_projected_dos(ev: Eigenvalues, sigma=0.1, emin=None, emax=None, npts=3000):
    """Element-projected molecular DOS for ORCA (Loewdin populations per MO) and Gaussian (SCPA from
    MO coefficients). Each orbital is a Gaussian of area 1 split among elements by its weights.
    Spin-up (alpha) only. Returns ProjectedDOS on a uniform grid."""
    path = Path(ev.source)
    if ev.code == "orca":
        w = {mo: {k: v / 100.0 for k, v in d.items()} for mo, d in _orca_loewdin_per_mo(path).items()}
        method = "Loewdin reduced orbital populations per MO (ORCA)"
    elif ev.code == "gaussian":
        w = _gaussian_scpa_per_mo(path)
        method = "C-squared population analysis of the MO coefficients (SCPA)"
    else:
        raise ValueError("molecular projected DOS only for ORCA and Gaussian")
    e = ev.energies[0, 0]
    lo = (np.nanmin(e) - 5 * sigma) if emin is None else emin
    hi = (np.nanmax(e) + 5 * sigma) if emax is None else emax
    grid = np.linspace(lo, hi, npts)
    norm = 1.0 / (sigma * np.sqrt(2 * np.pi))
    proj, total = {}, np.zeros(npts)
    for i, ei in enumerate(e):
        g = norm * np.exp(-0.5 * ((grid - ei) / sigma) ** 2)
        total += g
        for el, f in w.get(i, {}).items():
            proj[el] = proj.get(el, 0.0) + f * g
    pd = ProjectedDOS(grid, total[None, :], {k: v[None, :] for k, v in sorted(proj.items())}, None, ev.code, str(path))
    pd.method = method
    return pd


# ----------------------------------------------------------------------------- densities and stress


BOHR_ANG = 0.529177210903  # CODATA 2018


_CUBE_NUM = re.compile(r"[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?")


def read_cube(path):
    """(data[nx, ny, nz], atoms) from a Gaussian cube file. ASE's reader first; for files whose numbers run
    together (CP2K writes 3-digit exponents with no separator before a minus sign, e.g. '-0.49E+001-0.42E+001')
    the volumetric data are re-read with a number pattern, with the header and atoms still from ASE."""
    from ase.io.cube import read_cube_data

    try:
        data, atoms = read_cube_data(str(path))
        return np.asarray(data), atoms
    except ValueError:
        pass
    lines = Path(path).read_text(errors="ignore").splitlines()
    natoms = abs(int(lines[2].split()[0]))
    shape = [abs(int(lines[i].split()[0])) for i in (3, 4, 5)]
    head = "\n".join(lines[:6 + natoms]) + "\n" + " 0.0" * int(np.prod(shape)) + "\n"
    import io as _io

    from ase.io.cube import read_cube

    d = read_cube(_io.StringIO(head), read_data=True)
    first = 6 + natoms + (1 if int(lines[2].split()[0]) < 0 else 0)
    vals = np.array([float(x.replace("D", "E").replace("d", "e")) for x in _CUBE_NUM.findall("\n".join(lines[first:]))])
    if vals.size != np.prod(shape):
        raise ValueError(f"{path}: {vals.size} values for a {shape} grid")
    return vals.reshape(shape), d["atoms"]


def read_density(path):
    """Electron density on a grid from a VASP CHGCAR (rho * V_cell per point) or a Gaussian-cube file
    (QE pp.x, SIESTA, ORCA orca_plot, Gaussian cubegen; density in e/Bohr^3).

    Returns (electrons_per_voxel[nx, ny, nz], atoms, kind). Summing the array gives electrons."""
    p = Path(path)
    if p.suffix.lower() == ".cube" or p.name.lower().endswith(".cub"):
        data, atoms = read_cube(p)
        dv_bohr3 = atoms.get_volume() / data.size / BOHR_ANG ** 3
        return np.asarray(data) * dv_bohr3, atoms, "cube"
    from pymatgen.io.ase import AseAtomsAdaptor
    from pymatgen.io.vasp import Chgcar

    ch = Chgcar.from_file(str(p))
    d = ch.data["total"]
    return d / d.size, AseAtomsAdaptor.get_atoms(ch.structure), "chgcar"


def read_stress(path, code=None):
    """Stress tensor (Voigt xx, yy, zz, yz, xz, xy; GPa; ASE sign: tensile positive) and the cell,
    from a VASP OUTCAR/vasprun.xml, QE pw.x output (tstress), SIESTA <label>.out, CP2K output (STRESS_TENSOR
    printed; cell from the .inp in the same folder), ABINIT .abo (strten), CASTEP .castep or FHI-aims output."""
    from ase.units import GPa

    from .structures import read_structure

    p = Path(path)
    code = code or detect_code(p)
    if code == "cp2k":
        from ase import Atoms

        from .adapters.cp2k import cell_from_input, stress_cp2k

        return stress_cp2k(p), Atoms(cell=cell_from_input(p.parent), pbc=True)
    if code == "abinit":
        from .adapters.abinit import stress_abinit, structure_abinit

        return stress_abinit(p), structure_abinit(p)
    if code == "siesta":
        from ase.io.siesta_output import OutputReader

        prefix = p.name[:-4] if p.name.endswith(".out") else p.stem
        r = OutputReader(prefix=prefix, directory=p.parent).read_forces_stress()
        stress = np.asarray(r["stress"], float)
        from ase.io import read

        atoms = read_structure(next(iter(sorted(p.parent.glob(prefix + ".XV"))), p))
    else:
        atoms = read_structure(p)
        stress = atoms.get_stress(voigt=True)
    return np.asarray(stress, float) / GPa, atoms


def bulk_like_vbm(ev: Eigenvalues, kpoint=0, exch_tol=0.02):
    """Highest band at `kpoint` that is occupied in both spin channels with an exchange splitting
    below exch_tol (eV): in a spin-polarised defect supercell this skips singly occupied in-gap
    levels and returns the host valence-band maximum (as plot_defect_levels.py did for VASP).
    Returns (band_index_0based, energy_eV) using the spin-down eigenvalue, or None."""
    if ev.nspin != 2:
        return None
    occ = ev.occupied_mask()[:, kpoint]
    e = ev.energies[:, kpoint]
    ok = occ[0] & occ[1] & (np.abs(e[0] - e[1]) < exch_tol)
    if not ok.any():
        return None
    b = int(np.where(ok)[0].max())
    return b, float(e[1, b])
