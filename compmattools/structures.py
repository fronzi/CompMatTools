"""Read and write atomic structures for VASP, Quantum ESPRESSO, SIESTA, ORCA and Gaussian 16.

    read_structure(path, fmt=None)  -> ase.Atoms (last geometry in output files)
    write_structure(atoms, path, code)

Reading uses ASE wherever it has a reader (VASP POSCAR/CONTCAR/OUTCAR/vasprun.xml/XDATCAR,
QE pw.x input and output, SIESTA .XV and .STRUCT_OUT, Gaussian input and log, CIF, xyz).
ORCA output (last 'CARTESIAN COORDINATES (ANGSTROEM)' block) is parsed here.
Writing: VASP POSCAR, QE pw.x input (ATOMIC_POSITIONS/CELL_PARAMETERS via ASE), SIESTA fdf
block, Gaussian input (via ASE), ORCA '* xyz' block, plus CIF and xyz.
Molecular codes (ORCA, Gaussian) carry no cell; reading them gives a non-periodic Atoms.
"""

from __future__ import annotations

import re
from pathlib import Path

WRITE_CODES = ("vasp", "qe", "siesta", "orca", "gaussian", "cp2k", "fhi-aims", "abinit", "castep", "dmol3", "cif", "xyz")


def guess_format(path) -> str | None:
    """ASE format name (or 'orca') from the file name and, if needed, its first lines."""
    p = Path(path)
    n = p.name.lower()
    if n.startswith(("poscar", "contcar")) or n.endswith((".vasp", ".poscar")):
        return "vasp"
    if n.startswith("outcar"):
        return "vasp-out"
    if "vasprun" in n:
        return "vasp-xml"
    if n.startswith("xdatcar"):
        return "vasp-xdatcar"
    if n.endswith(".xv"):
        return "siesta-xv"
    if n.endswith(".struct_out"):
        return "struct_out"
    if n.endswith((".cif",)):
        return "cif"
    if re.search(r"-pos-\d+\.xyz$", n) and any(p.parent.glob("*.inp")):
        return "cp2k-pos"
    if n.endswith(".xyz"):
        return "extxyz"
    if n == "geometry.in" or n.endswith(".geometry.in"):
        return "aims"
    if n.endswith(".castep"):
        return "castep-castep"
    if n.endswith(".cell"):
        return "castep-cell"
    if n.endswith(".geom"):
        return "castep-geom"
    if n.endswith(".car"):
        return "dmol-car"
    if n.endswith(".arc"):
        return "dmol-arc"
    if n.endswith(".abo"):
        return "abinit-out"
    if n.endswith(".restart") and "&FORCE_EVAL" in p.read_text(errors="ignore")[:200000]:
        return "cp2k-restart"
    if n.endswith((".gjf", ".com")):
        return "gaussian-in"
    if n.endswith((".pwi",)):
        return "espresso-in"
    if n.endswith((".pwo",)):
        return "espresso-out"
    try:
        head = p.read_text(errors="ignore")[:100000]
    except OSError:
        return None
    if "Program PWSCF" in head:
        return "espresso-out"
    if "&control" in head.lower() and "atomic_positions" in head.lower():
        return "espresso-in"
    if "Entering Gaussian System" in head or "Gaussian, Inc." in head:
        return "gaussian-out"
    if "O   R   C   A" in head or "CARTESIAN COORDINATES (ANGSTROEM)" in head:
        return "orca"
    if "Invoking FHI-aims" in head:
        return "aims-output"
    if ".Version" in head[:3000] and "ABINIT" in head[:3000]:
        return "abinit-out"
    if "CCC   AA    SSS  TTTTT  EEEEE  PPPP" in head[:3000]:
        return "castep-castep"
    return None


def read_orca(path):
    """Last 'CARTESIAN COORDINATES (ANGSTROEM)' block and last 'FINAL SINGLE POINT ENERGY' (Eh -> eV)."""
    from ase import Atoms
    from ase.calculators.singlepoint import SinglePointCalculator

    from .io import HARTREE_EV

    lines = Path(path).read_text(errors="ignore").splitlines()
    starts = [i for i, l in enumerate(lines) if l.strip() == "CARTESIAN COORDINATES (ANGSTROEM)"]
    if not starts:
        raise ValueError(f"no CARTESIAN COORDINATES (ANGSTROEM) block in {path}")
    syms, pos = [], []
    for l in lines[starts[-1] + 2:]:
        t = l.split()
        if len(t) != 4:
            break
        syms.append(t[0])
        pos.append([float(x) for x in t[1:]])
    atoms = Atoms(syms, positions=pos)
    e = [float(m.group(1)) for m in re.finditer(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", "\n".join(lines))]
    if e:
        atoms.calc = SinglePointCalculator(atoms, energy=e[-1] * HARTREE_EV)
    return atoms


def read_structure(path, fmt: str | None = None):
    """ase.Atoms from any supported file; output files give their last geometry."""
    from ase.io import read

    fmt = fmt or guess_format(path)
    if fmt == "orca":
        return read_orca(path)
    if fmt == "cp2k-pos":
        return read_frames(path)[-1]
    if fmt == "abinit-out":  # ASE's reader drops acell on multi-dataset outputs
        from .adapters.abinit import structure_abinit

        return structure_abinit(path)
    if fmt is None:
        return read(str(path), index=-1)
    if fmt == "vasp-xml":
        try:
            return read(str(path), format=fmt, index=-1)
        except Exception:  # some vasprun.xml files trip ASE's reader; pymatgen reads them
            from pymatgen.io.ase import AseAtomsAdaptor
            from pymatgen.io.vasp.outputs import Vasprun

            return AseAtomsAdaptor.get_atoms(Vasprun(str(path), parse_dos=False, parse_eigen=False,
                                                     parse_potcar_file=False).final_structure)
    return read(str(path), format=fmt, index=-1)


def to_pymatgen(atoms):
    """pymatgen Structure (periodic) or Molecule (no cell)."""
    from pymatgen.io.ase import AseAtomsAdaptor

    atoms = atoms.copy()  # without the calculator: its per-atom results confuse the adaptor
    atoms.calc = None
    if atoms.cell.rank == 3 and atoms.pbc.any():
        return AseAtomsAdaptor.get_structure(atoms)
    return AseAtomsAdaptor.get_molecule(atoms)


def write_structure(atoms, path, code: str, charge: int = 0, multiplicity: int = 1):
    """Write atoms for a code: 'vasp' (POSCAR), 'qe' (pw.x input skeleton), 'siesta' (fdf block),
    'orca' ('* xyz' block), 'gaussian' (input via ASE), 'cp2k' (&CELL/&COORD block), 'fhi-aims' (geometry.in),
    'abinit' (structure variables), 'castep' (.cell), 'dmol3' (.car), 'cif', 'xyz'."""
    from ase.io import write

    path = Path(path)
    if code == "vasp":
        write(str(path), atoms, format="vasp", direct=True, sort=True)
    elif code == "qe":
        write(str(path), atoms, format="espresso-in", pseudopotentials={s: f"{s}.UPF" for s in set(atoms.get_chemical_symbols())})
    elif code == "siesta":
        path.write_text(siesta_fdf_block(atoms))
    elif code == "orca":
        body = "\n".join(f"  {a.symbol:2s} {a.position[0]:14.8f} {a.position[1]:14.8f} {a.position[2]:14.8f}" for a in atoms)
        path.write_text(f"* xyz {charge} {multiplicity}\n{body}\n*\n")
    elif code == "gaussian":
        write(str(path), atoms, format="gaussian-in", charge=charge, mult=multiplicity)
    elif code == "cp2k":
        path.write_text(cp2k_subsys_block(atoms))
    elif code == "fhi-aims":
        write(str(path), atoms, format="aims")
    elif code == "abinit":
        path.write_text(abinit_structure_block(atoms))
    elif code == "castep":
        write(str(path), atoms, format="castep-cell")
    elif code == "dmol3":
        write(str(path), atoms, format="dmol-car")
    elif code == "cif":
        write(str(path), atoms, format="cif")
    elif code == "xyz":
        write(str(path), atoms, format="extxyz")
    else:
        raise ValueError(f"unknown code {code!r}; choose from {', '.join(WRITE_CODES)}")
    return path


FILE_EXT = {"vasp": "vasp", "qe": "pwi", "siesta": "fdf", "orca": "inp", "gaussian": "gjf", "cp2k": "cp2k.inc",
            "fhi-aims": "geometry.in", "abinit": "abi.inc", "castep": "cell", "dmol3": "car", "cif": "cif", "xyz": "xyz"}
PERIODIC_WRITE_CODES = ("vasp", "qe", "siesta", "cp2k", "fhi-aims", "abinit", "castep", "dmol3", "cif", "xyz")


def abinit_structure_block(atoms) -> str:
    """ABINIT structure variables (natom, ntypat, typat, znucl, acell, rprim, xangst) to include in an input."""
    nums = list(dict.fromkeys(atoms.numbers))
    typat = " ".join(str(nums.index(z) + 1) for z in atoms.numbers)
    lines = [f"natom {len(atoms)}", f"ntypat {len(nums)}", f"typat {typat}", "znucl " + " ".join(map(str, nums)),
             "acell 3*1.0 Angstrom", "rprim"]
    lines += [f"  {v[0]:.10f} {v[1]:.10f} {v[2]:.10f}" for v in atoms.cell]
    lines += ["xangst"] + [f"  {x:.10f} {y:.10f} {z:.10f}" for x, y, z in atoms.positions]
    return "\n".join(lines) + "\n"


def cp2k_subsys_block(atoms) -> str:
    """&CELL and &COORD sections (Angstrom) to paste into FORCE_EVAL/SUBSYS of a CP2K input."""
    out = []
    if atoms.cell.rank == 3:
        out.append("&CELL")
        for lab, v in zip("ABC", atoms.cell):
            out.append(f"  {lab} {v[0]:.10f} {v[1]:.10f} {v[2]:.10f}")
        out.append("  PERIODIC XYZ" if all(atoms.pbc) else "  PERIODIC NONE")
        out.append("&END CELL")
    out.append("&COORD")
    out += [f"  {a.symbol:2s} {a.position[0]:16.10f} {a.position[1]:16.10f} {a.position[2]:16.10f}" for a in atoms]
    out.append("&END COORD")
    return "\n".join(out) + "\n"


def siesta_fdf_block(atoms) -> str:
    """NumberOfAtoms/Species, ChemicalSpeciesLabel, LatticeVectors and Cartesian coordinates (Ang)."""
    from ase.data import atomic_numbers

    species = list(dict.fromkeys(atoms.get_chemical_symbols()))
    out = [f"NumberOfAtoms {len(atoms)}", f"NumberOfSpecies {len(species)}", "%block ChemicalSpeciesLabel"]
    out += [f"  {i + 1} {atomic_numbers[s]} {s}" for i, s in enumerate(species)]
    out.append("%endblock ChemicalSpeciesLabel")
    if atoms.cell.rank == 3:
        out += ["LatticeConstant 1.0 Ang", "%block LatticeVectors"]
        out += [f"  {v[0]:14.8f} {v[1]:14.8f} {v[2]:14.8f}" for v in atoms.cell]
        out.append("%endblock LatticeVectors")
    out += ["AtomicCoordinatesFormat Ang", "%block AtomicCoordinatesAndAtomicSpecies"]
    out += [f"  {a.position[0]:14.8f} {a.position[1]:14.8f} {a.position[2]:14.8f} {species.index(a.symbol) + 1}"
            for a in atoms]
    out.append("%endblock AtomicCoordinatesAndAtomicSpecies")
    return "\n".join(out) + "\n"


def add_structure_arguments(parser, out=True):
    parser.add_argument("--format", dest="in_format", help="input format (ASE name, or 'orca'); default: guessed")
    if out:
        parser.add_argument("--out-code", choices=WRITE_CODES, default=None,
                            help="write the result for this code (default: same family as the input, else vasp)")


def read_frames(path, cell_from=None, fmt=None):
    """Every frame of a trajectory (ase.Atoms list): VASP XDATCAR / vasprun.xml, QE pw.x MD output,
    SIESTA .ANI (xyz; give the cell with cell_from), ORCA MD xyz, extxyz, or any format ASE reads."""
    from ase.io import read

    p = Path(path)
    fmt = fmt or (guess_format(p) if not p.name.lower().endswith(".ani") else "xyz")
    if fmt == "cp2k-pos":  # CP2K MOTION/PRINT/TRAJECTORY xyz: no cell in the file, it comes from the input
        from .adapters.cp2k import trajectory_cp2k

        return trajectory_cp2k(p, cell_from)
    frames = read(str(p), index=":", format=fmt)
    if cell_from:
        ref = read_structure(cell_from)
        for f in frames:
            f.set_cell(ref.cell)
            f.set_pbc(ref.pbc)
    return frames
