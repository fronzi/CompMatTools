"""Extended FNV (Kumagai-Oba) finite-size correction for charged point defects with an anisotropic dielectric
tensor, from atomic-site potentials. No external defect package needed.

Point charge q in a dielectric tensor eps, periodic with a neutralising background (Gaussian units):

  V_PC(r) = q [ sum_R erfc(g d_R) / (sqrt(det eps) d_R)
               + (4 pi / Omega) sum_{G != 0} exp(-G.eps.G / 4 g^2) cos(G.r) / (G.eps.G) - pi / (Omega g^2 det?) ]

with d_R = sqrt((r - R)^T eps^-1 (r - R)). The background term is -pi / (Omega g^2) (it does not depend on eps).
The lattice energy of the point charge, E_PC = (q / 2) lim_{r->0} [V_PC(r) - q / (sqrt(det eps) d_0)], gives the
lattice correction E_lat = -E_PC. The transformation r' = eps^(-1/2) r maps the problem onto vacuum with lattice
eps^(-1/2) L: E_PC(L, eps) = E_PC,vac(eps^(-1/2) L) / sqrt(det eps), checked in tests/test_efnv.py against
pymatgen's Ewald summation (an independent code).

Alignment: atomic-site potentials of defect and bulk cells (electron potential energies, as VASP prints
'average (electrostatic) potential at core'), dV = V_def - V_bulk at each atom, compared with the model
electron potential energy -V_PC at that atom, averaged over the atoms outside a sphere around the defect
(radius: the Wigner-Seitz-like radius of the cell by default). The correction added to the charged-defect
energy is E_corr = E_lat + q C, C = <dV - (-V_PC)>, the convention of the library's FNV tools.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

BOHR = 0.529177210903
HA = 27.211386245988


def _lattice_sums(cell_b, eps, g, rcut, gcut):
    """Real-space vectors (Bohr) and reciprocal vectors within cut-offs for an Ewald sum in metric eps."""
    inv = np.linalg.inv(eps)
    rec = 2 * np.pi * np.linalg.inv(cell_b).T
    nr = [int(np.ceil(rcut * np.sqrt(np.max(np.linalg.eigvalsh(eps))) / np.linalg.norm(v))) + 1 for v in cell_b]
    ng = [int(np.ceil(gcut / np.sqrt(np.min(np.linalg.eigvalsh(eps))) / np.linalg.norm(v))) + 1 for v in rec]
    ir = np.array(np.meshgrid(*[np.arange(-n, n + 1) for n in nr], indexing="ij")).reshape(3, -1).T
    ig = np.array(np.meshgrid(*[np.arange(-n, n + 1) for n in ng], indexing="ij")).reshape(3, -1).T
    R = ir @ cell_b
    G = ig @ rec
    G = G[np.any(ig != 0, axis=1)]
    geg = np.einsum("ij,jk,ik->i", G, eps, G)
    keep = geg <= gcut ** 2
    return R, inv, G[keep], geg[keep]


def _ewald_params(cell_b, eps, g=None):
    omega = abs(np.linalg.det(cell_b))
    g = g if g is not None else 2.0 * np.sqrt(np.pi) / omega ** (1 / 3)
    return omega, g, 6.0 / g, 2 * g * 6.0


def point_charge_energy(cell, eps, q=1.0, g=None):
    """E_PC (eV): lattice energy of a point charge q with neutralising background in tensor eps, without the
    (divergent) self term. E_lat = -E_PC is the electrostatic part of the correction."""
    from scipy.special import erfc

    cell_b = np.asarray(cell, float) / BOHR
    eps = np.asarray(eps, float)
    if eps.shape != (3, 3):  # scalar (or 1-element) dielectric constant; float() of a 1x1 array fails in numpy >= 2.4
        eps = np.eye(3) * float(eps.reshape(-1)[0])
    omega, g, rcut, gcut = _ewald_params(cell_b, eps, g)
    R, inv, G, geg = _lattice_sums(cell_b, eps, g, rcut, gcut)
    sdet = np.sqrt(np.linalg.det(eps))
    d = np.sqrt(np.einsum("ij,jk,ik->i", R, inv, R))
    d = d[d > 1e-12]
    real = np.sum(erfc(g * d) / d) / sdet
    recip = (4 * np.pi / omega) * np.sum(np.exp(-geg / (4 * g ** 2)) / geg)
    self_ = -2 * g / (np.sqrt(np.pi) * sdet)
    bg = -np.pi / (omega * g ** 2)
    return 0.5 * q ** 2 * (real + recip + self_ + bg) * HA


def point_charge_potential(cell, eps, points, q=1.0, g=None):
    """V_PC (V, i.e. eV per unit positive charge) at Cartesian points (Angstrom) relative to the charge at the
    origin. Electrostatic potential: the electron potential energy is -V_PC."""
    from scipy.special import erfc

    cell_b = np.asarray(cell, float) / BOHR
    eps = np.eye(3) * float(eps) if np.ndim(eps) == 0 else np.asarray(eps, float)
    omega, g, rcut, gcut = _ewald_params(cell_b, eps, g)
    R, inv, G, geg = _lattice_sums(cell_b, eps, g, rcut + np.max(np.linalg.norm(cell_b, axis=1)), gcut)
    sdet = np.sqrt(np.linalg.det(eps))
    pts = np.atleast_2d(np.asarray(points, float)) / BOHR
    out = np.empty(len(pts))
    wG = np.exp(-geg / (4 * g ** 2)) / geg
    for i, r in enumerate(pts):
        dr = r - R
        d = np.sqrt(np.einsum("ij,jk,ik->i", dr, inv, dr))
        real = np.sum(erfc(g * d) / d) / sdet
        recip = (4 * np.pi / omega) * np.sum(wG * np.cos(G @ r))
        out[i] = real + recip - np.pi / (omega * g ** 2)
    return q * out * HA


def read_site_potentials_outcar(path):
    """'average (electrostatic) potential at core' of the last ionic step of a VASP OUTCAR (eV, electron
    potential energy as VASP prints it), one value per atom in POSCAR order."""
    text = Path(path).read_text(errors="ignore")
    i = text.rfind("average (electrostatic) potential at core")
    if i < 0:
        raise ValueError(f"no site potentials in {path}")
    block = text[i:].split("\n", 3)[3]
    vals = []
    for line in block.splitlines():
        toks = line.split()
        if not toks or not toks[0].isdigit():
            break
        pairs = re.findall(r"(\d+)\s*(-?\d+\.\d+)", line)
        vals += [float(v) for _, v in pairs]
    return np.array(vals)


def match_sites(def_frac, bulk_frac, cell):
    """Index of the nearest bulk atom (minimum image) for every defect-cell atom, and that distance (Angstrom)."""
    d = def_frac[:, None, :] - bulk_frac[None, :, :]
    d -= np.round(d)
    dist = np.linalg.norm(d @ np.asarray(cell, float), axis=2)
    j = np.argmin(dist, axis=1)
    return j, dist[np.arange(len(j)), j]


def efnv_correction(cell, eps, q, defect_frac, def_frac, def_pot, bulk_frac, bulk_pot, radius=None, exclude=None):
    """E_corr = E_lat + q C (eV) and the pieces. Positions fractional; potentials electron potential energies (eV).

    Atoms of the defect cell within `radius` (Angstrom) of the defect are left out of the alignment
    (default: radius of the sphere inscribed in the cell's Wigner-Seitz cell, i.e. half the shortest lattice
    vector). `exclude`: indices of defect-cell atoms not to use (the defect atom itself is always dropped)."""
    cell = np.asarray(cell, float)
    e_lat = -point_charge_energy(cell, eps, q)
    j, dmatch = match_sites(def_frac, bulk_frac, cell)
    rel = def_frac - np.asarray(defect_frac, float)
    rel -= np.round(rel)
    r_cart = rel @ cell
    dist = np.linalg.norm(r_cart, axis=1)
    if radius is None:
        radius = 0.5 * min(np.linalg.norm(v) for v in cell)
    use = (dist > radius) & (dmatch < 0.5)
    if exclude is not None:
        use[list(exclude)] = False
    dV = def_pot - bulk_pot[j]
    ok = dist > 1e-6                                               # the defect site itself has no model value
    vpc_e = np.full(len(dist), np.nan)
    vpc_e[ok] = -point_charge_potential(cell, eps, r_cart[ok], q)   # model electron potential energy
    diff = dV[use] - vpc_e[use]
    C = float(np.mean(diff))
    return {"E_corr_eV": e_lat + q * C, "E_lat_eV": e_lat, "alignment_C_eV": C, "q": q,
            "n_sites_used": int(use.sum()), "radius_A": float(radius), "spread_eV": float(np.std(diff)),
            "site_distance_A": dist.tolist(), "site_dV_eV": dV.tolist(), "site_model_eV": vpc_e.tolist(),
            "site_used": use.tolist()}
