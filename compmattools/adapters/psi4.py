"""Psi4: orbital energies and harmonic frequencies parsed here (cclib 1.8.1 stops on Psi4 1.9.1 output).

Orbital energies: the last 'Orbital Energies [Eh]' block (Doubly Occupied / Singly Occupied / Virtual, or
Alpha and Beta lists for UHF). Frequencies and IR intensities: the 'Freq [cm^-1]' and 'IR activ [km/mol]'
rows of the last harmonic vibrational analysis (imaginary frequencies, printed with a trailing i, become
negative). Structures through cclib's or ASE's readers are not used: Psi4 output geometry is not read here.
"""

import re
from pathlib import Path

import numpy as np

from ..io import HARTREE_EV, Eigenvalues
from ..registry import adapter, detector
from ..vibrations import Spectrum

_ENTRY = re.compile(r"\b\d+[A-Za-z][A-Za-z0-9'\"]*\s+(-?\d+\.\d+)")


@detector(priority=30)
def _psi4(path: Path, head: str):
    if "Psi4: An Open-Source Ab Initio Electronic Structure Package" in head[:20000]:
        return "psi4"
    return None


def _sections(block):
    """{section title: [energies in Eh]} for one 'Orbital Energies' block."""
    out, cur = {}, None
    for line in block.splitlines():
        t = line.strip()
        if t.endswith(":") and ("Occupied" in t or "Virtual" in t):
            cur = t[:-1]
            out[cur] = []
            continue
        if cur and t:
            vals = _ENTRY.findall(line)
            if vals:
                out[cur] += [float(v) for v in vals]
            elif out[cur]:
                cur = None
    return out


def eigenvalues_psi4(path: Path) -> Eigenvalues:
    text = Path(path).read_text(errors="ignore")
    i = text.rfind("Orbital Energies [Eh]")
    if i < 0:
        raise ValueError(f"no 'Orbital Energies [Eh]' block in {path}")
    j = text.find("Final Occupation", i)
    sec = _sections(text[i:j if j > 0 else i + 200000])
    if "Alpha Occupied" in sec:                                   # UHF
        chans = [(sec.get("Alpha Occupied", []), sec.get("Alpha Virtual", [])),
                 (sec.get("Beta Occupied", []), sec.get("Beta Virtual", []))]
    else:                                                         # RHF / ROHF
        docc, socc, virt = sec.get("Doubly Occupied", []), sec.get("Singly Occupied", []), sec.get("Virtual", [])
        chans = [(docc + socc, virt)] if not socc else [(docc + socc, virt), (docc, socc + virt)]
    nmo = min(len(o) + len(v) for o, v in chans)
    e = np.zeros((len(chans), 1, nmo))
    occ = np.zeros_like(e)
    for s, (o, v) in enumerate(chans):
        allv = np.array(o + v) * HARTREE_EV
        flag = np.array([1.0] * len(o) + [0.0] * len(v))
        order = np.argsort(allv, kind="stable")
        e[s, 0] = allv[order][:nmo]
        occ[s, 0] = flag[order][:nmo]
    return Eigenvalues(e, occ, np.array([1.0]), None, None, molecular=True,
                       notes=["Psi4 'Orbital Energies [Eh]' block (last one in the file), converted with CODATA 2018."])


def spectrum_psi4(path: Path) -> Spectrum:
    text = Path(path).read_text(errors="ignore")
    i = text.rfind("Harmonic Vibrational Analysis")
    body = text[i:] if i >= 0 else text
    freqs, irs = [], []
    for line in body.splitlines():
        if line.strip().startswith("Freq [cm^-1]"):
            for tok in line.split("]", 1)[1].split():
                freqs.append(-float(tok[:-1]) if tok.endswith("i") else float(tok))
        elif line.strip().startswith("IR activ [km/mol]"):
            irs += [float(x) for x in line.split("]", 1)[1].split()]
    if not freqs:
        raise ValueError(f"no harmonic frequencies in {path}")
    ir = np.array(irs) if len(irs) == len(freqs) else None
    notes = ["Psi4 harmonic vibrational analysis (last one in the file); imaginary frequencies negative."]
    if ir is None and irs:
        notes.append("IR intensities not printed for every mode: left out.")
    return Spectrum(np.array(freqs), ir, None, "km/mol" if ir is not None else "", "", notes=notes)


adapter("eigenvalues", "psi4", status="validated",
        evidence="Psi4 1.9.1 water HF/6-31G (gadi): orbital energies equal Gaussian 16's and NWChem's for the same "
                 "method within 1e-5 Eh (tests/test_realdata.py)")(eigenvalues_psi4)
adapter("spectrum", "psi4", status="validated",
        evidence="Psi4 1.9.1 water HF/6-31G (gadi): frequencies and IR intensities equal Gaussian 16's and NWChem's "
                 "within 0.05 cm^-1 and 0.01 km/mol (tests/test_realdata.py)")(spectrum_psi4)
