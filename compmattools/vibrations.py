"""Vibrational frequencies with IR (and Raman) intensities from ORCA, Gaussian 16,
Quantum ESPRESSO (dynmat.x) and VASP (IBRION = 7/8 with LEPSILON, vasprun.xml).

    read_spectrum(path, code=None) -> Spectrum
    lorentzian_spectrum(freqs, intensities, x, fwhm)

Units are kept as each code prints them and recorded in Spectrum.ir_unit / raman_unit;
intensities from different codes are not on a common absolute scale.
SIESTA (vibra) does not print IR intensities and is not supported.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np

# 1 sqrt(eV / (Angstrom^2 amu)) as a wavenumber, from SI constants (CODATA 2018):
# sqrt(1.602176634e-19 J / (1e-20 m^2 * 1.66053906660e-27 kg)) / (2 pi c), c = 2.99792458e10 cm/s
EV_A2_AMU_TO_CM1 = np.sqrt(1.602176634e-19 / (1e-20 * 1.66053906660e-27)) / (2 * np.pi * 2.99792458e10)
THZ_TO_CM1 = 1e12 / 2.99792458e10


@dataclass
class Spectrum:
    freqs_cm1: np.ndarray
    ir: Optional[np.ndarray] = None
    raman: Optional[np.ndarray] = None
    ir_unit: str = ""
    raman_unit: str = ""
    code: str = ""
    source: str = ""
    notes: list = field(default_factory=list)


def read_spectrum(path, code: Optional[str] = None) -> Spectrum:
    from .io import detect_code

    path = Path(path)
    code = code or detect_code(path)
    reader = {"orca": _orca, "gaussian": _gaussian, "qe": _qe_dynmat, "vasp": _vasp}.get(code)
    if reader is None:
        raise ValueError(f"vibrational spectra are not available for {code}")
    sp = reader(path)
    sp.code, sp.source = code, str(path)
    return sp


def _orca(path: Path) -> Spectrum:
    """IR SPECTRUM / RAMAN SPECTRUM tables. The intensity column is chosen from the header:
    'Int' (km/mol, ORCA 5 and later) when present, otherwise 'T**2' (a.u.)."""
    text = path.read_text(errors="ignore").splitlines()

    def table(title, prefer):
        idx = [i for i, l in enumerate(text) if l.strip() == title]
        if not idx:
            return None, None, ""
        i = idx[-1]
        header, rows = None, []
        for l in text[i + 1:]:
            s = l.strip()
            if s.startswith("Mode") and header is None:
                header = s.replace("(cm**-1)", "").replace("freq.", "freq").split()
                continue
            if re.match(r"^\d+:", s):
                rows.append(s.split())
            elif rows and not s:
                break
            elif rows and not re.match(r"^\d+:", s):
                break
        if not rows or header is None:
            return None, None, ""
        col = next((header.index(p) for p in prefer if p in header), None)
        if col is None:
            return None, None, ""
        f = np.array([float(r[1]) for r in rows])
        v = np.array([float(r[col]) for r in rows])
        return f, v, header[col]

    f_ir, ir, ir_col = table("IR SPECTRUM", ["Int", "T**2"])
    f_r, ram, _ = table("RAMAN SPECTRUM", ["Activity"])
    if f_ir is None and f_r is None:
        raise ValueError(f"no IR or RAMAN SPECTRUM table in {path}")
    freqs = f_ir if f_ir is not None else f_r
    sp = Spectrum(freqs, ir, None, {"Int": "km/mol", "T**2": "a.u. (T**2)"}.get(ir_col, ""))
    if f_r is not None and f_ir is not None and len(f_r) == len(f_ir) and np.allclose(f_r, f_ir):
        sp.raman, sp.raman_unit = ram, "Å$^4$/amu"
    elif f_r is not None:
        sp.notes.append("Raman modes differ from IR modes; Raman ignored.")
    if ir_col == "T**2":
        sp.notes.append("IR column T**2 (a.u.): proportional to the intensity, not in km/mol.")
    return sp


def _gaussian(path: Path) -> Spectrum:
    """'Frequencies --', 'IR Inten --' and 'Raman Activ --' lines of a freq job (last set in the file)."""
    lines = path.read_text(errors="ignore").splitlines()
    starts = [i for i, l in enumerate(lines) if "Harmonic frequencies (cm**-1)" in l]
    block = lines[starts[-1]:] if starts else lines
    f, ir, ram = [], [], []
    for l in block:
        if l.strip().startswith("Frequencies --"):
            f += [float(x) for x in l.split("--")[1].split()]
        elif l.strip().startswith("IR Inten"):
            ir += [float(x) for x in l.split("--")[1].split()]
        elif l.strip().startswith("Raman Activ"):
            ram += [float(x) for x in l.split("--")[1].split()]
        elif f and ("Thermochemistry" in l or "- Thermochemistry -" in l):
            break
    if not f:
        raise ValueError(f"no 'Frequencies --' lines in {path}")
    sp = Spectrum(np.array(f), np.array(ir) if len(ir) == len(f) else None, None, "km/mol")
    if len(ram) == len(f):
        sp.raman, sp.raman_unit = np.array(ram), "Å$^4$/amu"
    return sp


def _qe_dynmat(path: Path) -> Spectrum:
    """dynmat.x output table '# mode [cm-1] [THz] IR [Raman]' (IR in (D/A)**2/amu)."""
    lines = path.read_text(errors="ignore").splitlines()
    hdr = [i for i, l in enumerate(lines) if l.strip().startswith("# mode") and "[cm-1]" in l]
    if not hdr:
        raise ValueError(f"no '# mode [cm-1] [THz] IR' table in {path} (is it dynmat.x output?)")
    h = lines[hdr[-1]]
    has_raman = "Raman" in h
    f, ir, ram = [], [], []
    for l in lines[hdr[-1] + 1:]:
        t = l.split()
        if len(t) < 4 or not t[0].isdigit():
            break
        f.append(float(t[1]))
        ir.append(float(t[3]))
        if has_raman and len(t) > 4:
            ram.append(float(t[4]))
    sp = Spectrum(np.array(f), np.array(ir), None, "(D/Å)$^2$/amu")
    if has_raman and len(ram) == len(f):
        sp.raman, sp.raman_unit = np.array(ram), "Å$^4$ (dynmat.x)"
    return sp


def _vasp(path: Path) -> Spectrum:
    """IR intensities from vasprun.xml: I_m = sum_a |sum_{s,b} Z*_{s,ab} e_{m,sb} / sqrt(M_s)|^2 (e^2/amu).

    Uses <dynmat> (mass-weighted Hessian eigenvalues and eigenvectors, IBRION = 7 or 8) and the
    Born effective charges (LEPSILON = .TRUE.). Frequencies from sqrt(-eigenvalue). The unit of the
    eigenvalues depends on the VASP version: eV/(A^2 amu) in VASP 5 (5.4.1 checked), THz^2 in VASP 6
    (6.4.3 checked: sqrt equals the OUTCAR frequency in THz to 7 digits). The version is read from
    <generator>; with an OUTCAR in the same directory the result is checked against its 'f =' lines."""
    import xml.etree.ElementTree as ET

    if path.suffix == ".gz":
        import gzip

        with gzip.open(path) as fh:
            root = ET.parse(fh).getroot()
    else:
        root = ET.parse(path).getroot()
    dyn = root.find(".//dynmat")
    if dyn is None:
        raise ValueError(f"no <dynmat> block in {path} (needs IBRION = 7 or 8)")
    ev = np.array(dyn.find("v[@name='eigenvalues']").text.split(), float)
    vecs = np.array([v.text.split() for v in dyn.find("varray[@name='eigenvectors']")], float)
    born = root.find(".//array[@name='born_charges']")
    # masses per atom from atominfo
    types = [rc.findall("c") for rc in root.find(".//array[@name='atomtypes']").find("set").findall("rc")]
    mass_of_type = [float(t[2].text) for t in types]
    atoms = [int(rc.findall("c")[1].text) - 1 for rc in root.find(".//array[@name='atoms']").find("set").findall("rc")]
    m = np.array([mass_of_type[t] for t in atoms])
    nat = len(m)
    ver = (root.findtext(".//generator/i[@name='version']") or "").strip()
    major = int(ver.split(".")[0]) if ver[:1].isdigit() else None
    units = {"THz^2": THZ_TO_CM1, "eV/(A^2 amu)": EV_A2_AMU_TO_CM1}
    unit = "THz^2" if (major or 0) >= 6 else "eV/(A^2 amu)"
    notes = [f"VASP {ver or '(version not found)'}: <dynmat> eigenvalues taken in {unit}."]
    outcar = path.parent / "OUTCAR"
    if outcar.is_file():
        ref = [float(x) for x in re.findall(r"f(?:/i)?\s*=\s*[\d.]+ THz\s+[\d.]+ 2PiTHz\s+([\d.]+) cm-1",
                                            outcar.read_text(errors="ignore"))]
        if ref:
            top = np.sqrt(np.abs(ev)).max()
            match = [u for u, k in units.items() if abs(top * k - max(ref)) <= 1e-3 * max(ref)]
            if not match:
                raise ValueError(f"<dynmat> eigenvalues of {path} match the OUTCAR frequencies in neither "
                                 f"{' nor '.join(units)} (largest {max(ref):.2f} cm^-1 in OUTCAR)")
            if match[0] != unit:
                notes.append(f"Unit corrected to {match[0]} by the OUTCAR frequencies next to the file.")
            unit = match[0]
            notes.append("Frequencies checked against the OUTCAR 'f =' lines (largest within 0.1 %).")
    freqs = np.sign(-ev) * np.sqrt(np.abs(ev)) * units[unit]  # negative = imaginary
    if born is None:
        return Spectrum(freqs, None, None, "",
                        notes=notes + ["No Born effective charges (LEPSILON = .FALSE.): frequencies only, no IR intensities.",
                                       "Negative frequencies stand for imaginary modes."])
    Z = np.array([[r.text.split() for r in s.findall("v")] for s in born.findall("set")], float)  # [nat,3,3]
    disp = vecs.reshape(len(ev), nat, 3) / np.sqrt(m)[None, :, None]
    dmu = np.einsum("sab,msb->ma", Z, disp)
    ir = (dmu ** 2).sum(axis=1)
    return Spectrum(freqs, ir, None, "e$^2$/amu",
                    notes=notes + ["IR intensities computed from Born charges and dynmat eigenvectors (Gamma point).",
                                   "Negative frequencies stand for imaginary modes."])


def lorentzian_spectrum(freqs, intensities, x, fwhm=15.0):
    g = fwhm / 2
    f = np.asarray(freqs)[None, :]
    return (np.asarray(intensities)[None, :] * (g / np.pi) / ((x[:, None] - f) ** 2 + g * g)).sum(axis=1)


def read_normal_modes(path, code: Optional[str] = None):
    """Harmonic frequencies (eV; negative = imaginary) and normal-mode vectors [nmodes, 3N] as Cartesian
    displacement patterns, from ORCA ('VIBRATIONAL FREQUENCIES' + 'NORMAL MODES'; the 6 or 5 zero modes
    are dropped) or Gaussian 16 ('Frequencies --' blocks with 'Atom AN X Y Z' rows; printed to 2 decimals
    unless freq=hpmodes, which is not parsed here)."""
    from .io import detect_code

    path = Path(path)
    code = code or detect_code(path)
    lines = path.read_text(errors="ignore").splitlines()
    cm1_to_eV = 1.0 / 8065.543937  # CODATA 2018: 1 eV = 8065.543937 cm^-1
    if code == "orca":
        i = max(k for k, l in enumerate(lines) if l.strip() == "VIBRATIONAL FREQUENCIES")
        freqs = []
        for l in lines[i + 1:]:
            m = re.match(r"^\s*(\d+):\s+(-?[\d.]+)\s+cm\*\*-1", l)
            if m:
                freqs.append(float(m.group(2)))
            elif freqs and not l.strip():
                break
        n3 = len(freqs)
        j = max(k for k, l in enumerate(lines) if l.strip() == "NORMAL MODES")
        modes = np.zeros((n3, n3))
        cols = []
        for l in lines[j + 1:]:
            t = l.split()
            if not t:
                continue
            if all(x.isdigit() for x in t):
                cols = [int(x) for x in t]
                continue
            if re.match(r"^\s*\d+\s+-?\d+\.\d+", l) and cols:
                r = int(t[0])
                for c, v in zip(cols, t[1:]):
                    modes[c, r] = float(v)
                if r == n3 - 1 and cols[-1] == n3 - 1:
                    break
            elif cols and re.match(r"^\s*[A-Z]{3,}", l.strip()) and "Point" not in l:
                break
        keep = np.abs(np.array(freqs)) > 1e-6
        return np.array(freqs)[keep] * cm1_to_eV, modes[keep]
    if code == "gaussian":
        starts = [k for k, l in enumerate(lines) if "Harmonic frequencies (cm**-1)" in l]
        block = lines[starts[-1]:] if starts else lines
        freqs, vecs, cur = [], [], None
        for l in block:
            s = l.strip()
            if s.startswith("Frequencies --"):
                f = [float(x) for x in s.split("--")[1].split()]
                freqs += f
                cur = [[] for _ in f]
                vecs.append(cur)
            elif cur is not None and re.match(r"^\d+\s+\d+\s+-?\d+\.\d+", s):
                t = s.split()[2:]
                for k in range(len(cur)):
                    cur[k] += [float(x) for x in t[3 * k:3 * k + 3]]
            elif "Thermochemistry" in s:
                break
        modes = np.array([m for block_ in vecs for m in block_])
        return np.array(freqs) * cm1_to_eV, modes
    raise ValueError(f"normal modes are read from ORCA or Gaussian output, not {code}")
