"""Finite-size correction for charged defects in slabs and 2D materials (model-charge method).

Model: a Gaussian charge q, rho(r) = q / (pi^{3/2} s^3) exp(-|r - r0|^2 / s^2), in a dielectric with an
anisotropic profile along the slab normal z: tensor diag(eps_par(z), eps_par(z), eps_perp(z)). The
potential solves the generalised Poisson equation (Gaussian/atomic units, Hartree and Bohr)

    -div( eps(z) grad phi ) = 4 pi rho.

    E_per   energy of the model in the periodic supercell (with neutralising background), solved in
            Fourier space: for each in-plane G the out-of-plane Fourier components obey
            M phi = 4 pi rho, M = G_par^2 E_par + D E_perp D, with E_x[m, m'] = eps_x_hat(Gz_m - Gz_m')
            and D = diag(Gz). E = (Omega / 2) sum_G conj(rho(G)) phi(G), G = 0 excluded.
    E_iso   energy of the same charge alone in the infinite slab, computed directly (not extrapolated):
            in-plane Fourier-Bessel transform, and for each k the 1D problem
            -d/dz( eps_perp dG/dz ) + k^2 eps_par G = 4 pi delta(z - z') on a finite-difference grid,
            with the exact decay exp(-kappa |z|), kappa = k sqrt(eps_par / eps_perp), outside it;
            E_iso = (q^2 / 2) int_0^inf (k dk / 2 pi) exp(-k^2 s^2 / 2) int int g G g dz dz'.

The lattice term of the correction is E_iso - E_per. With the potential alignment C (DFT potential
difference minus model potential, as electron potential energies, far from the defect), the energy
added to the charged-defect total energy is E_corr = (E_iso - E_per) + q C, the convention of the
3D Freysoldt tool in this library. The two energies use different algorithms, so their agreement in
the limits checked by tests/test_defects2d.py is a validation of both.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

BOHR = 0.529177210903       # Angstrom
HA = 27.211386245988        # eV


@dataclass
class SlabDielectric:
    """eps_par / eps_perp inside the slab [z_lo, z_hi] (Angstrom), vacuum (eps = 1) outside, joined by
    error functions of width `smooth` (Angstrom). Uniform bulk: SlabDielectric.uniform(eps_par, eps_perp)."""
    eps_par: float
    eps_perp: float
    z_lo: float = -np.inf
    z_hi: float = np.inf
    smooth: float = 0.5
    eps_out: float = 1.0

    @classmethod
    def uniform(cls, eps_par, eps_perp=None):
        return cls(eps_par, eps_par if eps_perp is None else eps_perp, -np.inf, np.inf, 0.5, 1.0)

    def shape(self, z_ang):
        from scipy.special import erf

        z = np.asarray(z_ang, float)
        w = max(self.smooth, 1e-6)
        lo = np.ones_like(z) if np.isinf(self.z_lo) else 0.5 * (1 + erf((z - self.z_lo) / w))
        hi = np.ones_like(z) if np.isinf(self.z_hi) else 0.5 * (1 - erf((z - self.z_hi) / w))
        return lo * hi

    def __call__(self, z_ang):
        s = self.shape(z_ang)
        return (self.eps_out + (self.eps_par - self.eps_out) * s, self.eps_out + (self.eps_perp - self.eps_out) * s)


def _eps_fourier(dielectric, lz_ang, m):
    """Toeplitz matrices eps_hat(Gz_m - Gz_m') of eps_par and eps_perp, for a profile repeated with period
    lz along z (absolute z from 0, Angstrom). Fourier components from a grid 8x finer than the modes."""
    nfine = 8 * len(m)
    z = np.arange(nfine) * lz_ang / nfine
    if not (np.isinf(dielectric.z_lo) and np.isinf(dielectric.z_hi)):
        zc = 0.5 * (dielectric.z_lo + dielectric.z_hi)
        z = zc + (z - zc + lz_ang / 2) % lz_ang - lz_ang / 2          # nearest image of the slab
    ep, et = dielectric(z)
    fe_p = np.fft.fft(ep) / nfine
    fe_t = np.fft.fft(et) / nfine
    idx = (m[:, None] - m[None, :]) % nfine
    return fe_p[idx], fe_t[idx]


def _modes(cell_bohr, s, gmax):
    lz = cell_bohr[2, 2]
    mmax = int(np.ceil(gmax * lz / (2 * np.pi)))
    m = np.arange(-mmax, mmax + 1)
    return m, 2 * np.pi * m / lz


def periodic_energy(cell, q, z0, sigma, dielectric, gmax=None):
    """E_per (eV) of the Gaussian model charge in the supercell `cell` (3x3, Angstrom; c along z, a and b
    in the xy plane), charge centre at height z0 (Angstrom), Gaussian width sigma (Angstrom)."""
    cb = np.asarray(cell, float) / BOHR
    s = sigma / BOHR
    a2 = cb[:2, :2]
    omega = abs(np.linalg.det(a2)) * cb[2, 2]
    gmax = gmax if gmax is not None else 7.0 / s                    # exp(-gmax^2 s^2 / 4) ~ 5e-6
    m, gz = _modes(cb, s, gmax)
    E_par, E_perp = _eps_fourier(dielectric, cb[2, 2] * BOHR, m)
    D = np.diag(gz)
    DED = D @ E_perp @ D
    b2 = 2 * np.pi * np.linalg.inv(a2).T                            # rows: in-plane reciprocal vectors
    nmax = (np.ceil(gmax / np.linalg.norm(b2, axis=1)) + 1).astype(int)
    n1, n2 = np.meshgrid(np.arange(-nmax[0], nmax[0] + 1), np.arange(-nmax[1], nmax[1] + 1), indexing="ij")
    gp = n1.ravel()[:, None] * b2[0] + n2.ravel()[:, None] * b2[1]
    gp2 = (gp ** 2).sum(axis=1)
    g2u, counts = np.unique(np.round(gp2[gp2 <= gmax ** 2], 10), return_counts=True)
    rho_z = (q / omega) * np.exp(-gz ** 2 * s ** 2 / 4) * np.exp(-1j * gz * z0 / BOHR)
    # M(g2) = g2 E_par + DED. One generalised eigendecomposition DED w = lam E_par w (W^H E_par W = 1)
    # gives M^-1 = W (g2 + Lam)^-1 W^H for every in-plane G at once.
    from scipy.linalg import eigh

    lam, W = eigh(DED, E_par)
    y2 = np.abs(W.conj().T @ rho_z) ** 2
    pos = g2u > 0
    g2p, cp = g2u[pos], counts[pos]
    quad = (y2[None, :] / (g2p[:, None] + lam[None, :])).sum(axis=1)       # rho_z^H M^-1 rho_z
    e = np.sum(cp * 0.5 * omega * 4 * np.pi * np.exp(-g2p * s ** 2 / 2) * quad)
    sel = m != 0                                                          # G_par = 0: G = 0 excluded
    M0 = DED[np.ix_(sel, sel)]
    phi0 = 4 * np.pi * np.linalg.solve(M0, rho_z[sel])
    e += 0.5 * omega * np.real(np.vdot(rho_z[sel], phi0))
    return float(e) * HA


def _iso_grid(z0, sigma, dielectric, zpad=None, dz=None):
    s = sigma / BOHR
    zc = z0 / BOHR
    w = 4 * dielectric.smooth / BOHR
    # the grid holds the charge and every finite interface; beyond it eps is constant and the decay
    # exp(-kappa |z|) is exact
    fin = [x / BOHR for x in (dielectric.z_lo, dielectric.z_hi) if np.isfinite(x)]
    lo = min([zc - 6 * s] + [x - w for x in fin])
    hi = max([zc + 6 * s] + [x + w for x in fin])
    pad = zpad if zpad is not None else 2 * s
    dz = dz if dz is not None else min(s / 12, 0.05)
    z = np.arange(lo - pad, hi + pad + dz / 2, dz)
    ep, et = dielectric(z * BOHR)
    g = np.exp(-(z - zc) ** 2 / s ** 2) / (np.sqrt(np.pi) * s)
    return z, dz, ep, et, g


def _iso_kernel(k, grid):
    """int int g(z) G_k(z, z') g(z') dz dz' (Bohr units) for the isolated slab at in-plane wavevector k."""
    from scipy.linalg import solve_banded

    z, dz, ep, et, g = grid
    n = len(z)
    eh = 0.5 * (et[1:] + et[:-1])
    main = np.zeros(n)
    main[1:] += eh / dz ** 2
    main[:-1] += eh / dz ** 2
    main += k ** 2 * ep
    main[0] += et[0] * k * np.sqrt(ep[0] / et[0]) / dz          # exact decay outside the grid
    main[-1] += et[-1] * k * np.sqrt(ep[-1] / et[-1]) / dz
    ab = np.zeros((3, n))
    ab[0, 1:] = -eh / dz ** 2
    ab[1] = main
    ab[2, :-1] = -eh / dz ** 2
    u = solve_banded((1, 1), ab, 4 * np.pi * g)
    return float(np.sum(g * u) * dz)


def kernel_isolated(k_bohr, z0, sigma, dielectric, **kw):
    """Per-k kernel of the isolated model (Bohr units): the k-resolved interaction of the Gaussian with itself."""
    return _iso_kernel(k_bohr, _iso_grid(z0, sigma, dielectric, **kw))


def kernel_periodic(k_bohr, lz, z0, sigma, dielectric, gmax=None):
    """The same kernel with the slab repeated along z with period lz (Angstrom), from the Fourier-space
    operator of periodic_energy. Tends to kernel_isolated as lz grows: a check of both solvers."""
    lzb, s = lz / BOHR, sigma / BOHR
    gmax = gmax if gmax is not None else 7.0 / s
    m, gz = _modes(np.diag([1.0, 1.0, lzb]), s, gmax)
    E_par, E_perp = _eps_fourier(dielectric, lz, m)
    D = np.diag(gz)
    rho = np.exp(-gz ** 2 * s ** 2 / 4) * np.exp(-1j * gz * z0 / BOHR) / lzb
    phi = 4 * np.pi * np.linalg.solve(k_bohr ** 2 * E_par + D @ E_perp @ D, rho)
    return float(lzb * np.real(np.vdot(rho, phi)))


def isolated_energy(q, z0, sigma, dielectric, zpad=None, dz=None, nk=400):
    """E_iso (eV) of the Gaussian model charge alone in the infinite slab (no periodic images)."""
    s = sigma / BOHR
    grid = _iso_grid(z0, sigma, dielectric, zpad, dz)
    kmax = 7.0 / s * np.sqrt(2)                                     # exp(-k^2 s^2/2) ~ 5e-11
    # k = kmax t^2: dense at small k, where the long-range (image, slab) terms live (they decay as
    # exp(-2 k d) for a distance d), and still covering the Gaussian's cut-off
    t = np.linspace(0, 1, nk + 1)[1:]
    k = kmax * t ** 2
    integrand = np.array([kk * np.exp(-kk ** 2 * s ** 2 / 2) * _iso_kernel(kk, grid) / (2 * np.pi) for kk in k])
    # k -> 0: k * I(k) tends to a finite limit; extend the first point linearly to k = 0. Integrate in t
    # (dk = 2 kmax t dt) with the trapezoid rule.
    f0 = integrand[0] - (integrand[1] - integrand[0]) * k[0] / (k[1] - k[0])
    t_all = np.concatenate([[0.0], t])
    f_all = np.concatenate([[f0], integrand]) * 2 * kmax * t_all
    from .compat import trapezoid

    return 0.5 * q ** 2 * trapezoid(f_all, t_all) * HA


def model_potential_z(cell, q, z0, sigma, dielectric, nzgrid=None, gmax=None):
    """In-plane average of the periodic model potential as the potential energy of an electron (eV), on
    nzgrid points along c from z = 0 (Angstrom). For the alignment with the DFT potential."""
    cb = np.asarray(cell, float) / BOHR
    s = sigma / BOHR
    omega = abs(np.linalg.det(cb[:2, :2])) * cb[2, 2]
    gmax = gmax if gmax is not None else 7.0 / s
    m, gz = _modes(cb, s, gmax)
    _, E_perp = _eps_fourier(dielectric, cb[2, 2] * BOHR, m)
    D = np.diag(gz)
    rho = (q / omega) * np.exp(-gz ** 2 * s ** 2 / 4) * np.exp(-1j * gz * z0 / BOHR)
    sel = m != 0
    phi = np.zeros(len(m), complex)
    phi[sel] = 4 * np.pi * np.linalg.solve((D @ E_perp @ D)[np.ix_(sel, sel)], rho[sel])
    nzgrid = nzgrid or 8 * len(m)
    zg = np.arange(nzgrid) * cb[2, 2] / nzgrid
    phi_z = np.real(np.exp(1j * np.outer(zg, gz)) @ phi)            # electrostatic potential, Hartree / e
    return zg * BOHR, -phi_z * HA                                   # electron potential energy, eV


def lattice_correction(cell, q, z0, sigma, dielectric, **kw):
    """E_iso - E_per (eV) and the two energies."""
    e_per = periodic_energy(cell, q, z0, sigma, dielectric, **{k: v for k, v in kw.items() if k == "gmax"})
    e_iso = isolated_energy(q, z0, sigma, dielectric, **{k: v for k, v in kw.items() if k in ("zpad", "dz", "nk")})
    return {"E_lat_eV": e_iso - e_per, "E_iso_eV": e_iso, "E_per_eV": e_per}


def slab_eps_from_cell(eps_cell_par, eps_cell_perp, c, t):
    """Slab dielectric constants from cell-averaged ones (e.g. a DFPT run on the slab with vacuum), for an
    effective thickness t inside a cell of height c (Angstrom): parallel capacitors in-plane,
    series capacitors out of plane:
        eps_par  = 1 + (eps_cell_par - 1) c / t
        eps_perp = t / (c / eps_cell_perp - (c - t)).
    The thickness is a modelling choice; the out-of-plane value is very sensitive to it (it diverges when
    c / eps_cell_perp approaches c - t), so test more than one t."""
    eps_par = 1 + (eps_cell_par - 1) * c / t
    den = c / eps_cell_perp - (c - t)
    if den <= 0:
        raise ValueError(f"no positive eps_perp for t = {t} A: c/eps_cell_perp - (c - t) = {den:.3g} <= 0; "
                         "use a larger thickness")
    return eps_par, t / den
