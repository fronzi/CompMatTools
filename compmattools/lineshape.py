"""Vibronic line shape of an optical transition from partial Huang-Rhys factors (generating function).

Harmonic potential surfaces with equal frequencies in both states (Huang-Rhys/Lax). With partial factors
S_k at phonon energies hw_k and Bose occupations n_k = 1 / (exp(hw_k / kT) - 1), the generating function
of emission is

    G(t) = exp( sum_k S_k [ (n_k + 1)(exp(-i w_k t) - 1) + n_k (exp(i w_k t) - 1) ] )

and the normalised spectral function (phonon sideband below the zero-phonon line for emission)

    A(E) = (1 / 2 pi hbar) int G(t) exp(-i (E - E_ZPL) t / hbar - gamma |t| / hbar) dt.

The luminescence intensity is I(E) ~ E^3 A(E) (spontaneous emission); absorption mirrors the sideband
above the ZPL with I ~ E A. The zero-phonon weight (Debye-Waller factor) is exp(-sum_k S_k (2 n_k + 1)).
A Gaussian of width sigma on every mode (finite-supercell modes standing for a continuum) multiplies its
oscillating terms by exp(-sigma^2 t^2 / 2 hbar^2); gamma is a Lorentzian half-width on the whole line.

Closed forms checked in tests/test_lineshape.py: one mode at T = 0 gives Poisson replicas
exp(-S) S^n / n! at E_ZPL - n hw; at T > 0 the weights are
exp(-S (2 nb + 1)) ((nb + 1)/nb)^(n/2) I_n(2 S sqrt(nb (nb + 1))) for n = ..., -1, 0, 1, ...; the first
moment of A is E_ZPL - sum_k S_k hw_k.
"""

from __future__ import annotations

import numpy as np

KB_EV = 8.617333262e-5          # eV / K


def bose(hw, T):
    hw = np.asarray(hw, float)
    if T <= 0:
        return np.zeros_like(hw)
    with np.errstate(over="ignore"):
        return 1.0 / np.expm1(hw / (KB_EV * T))


def debye_waller(S_k, hw_k, T=0.0):
    """Weight of the zero-phonon line, exp(-sum S_k (2 n_k + 1))."""
    S_k = np.asarray(S_k, float)
    return float(np.exp(-np.sum(S_k * (2 * bose(hw_k, T) + 1))))


def spectral_function(S_k, hw_k, energies, sigma=0.006):
    """S(hw) = sum_k S_k delta(hw - hw_k), each delta a Gaussian of width sigma (eV). 1/eV."""
    e = np.asarray(energies, float)[:, None]
    hw = np.asarray(hw_k, float)[None, :]
    return (np.asarray(S_k, float)[None, :] * np.exp(-(e - hw) ** 2 / (2 * sigma ** 2))
            / (sigma * np.sqrt(2 * np.pi))).sum(axis=1)


def lineshape(S_k, hw_k, E_zpl, T=0.0, sigma=0.0, gamma=0.002, emission=True, de=0.0005, e_range=None):
    """A(E) on a uniform energy grid (eV): returns (E, A, info). A integrates to 1 over the grid.

    S_k, hw_k: partial Huang-Rhys factors and phonon energies (eV); modes with hw_k <= 0 are ignored.
    sigma: Gaussian width given to every mode (eV); gamma: Lorentzian half-width of the line (eV).
    """
    S_k, hw_k = np.asarray(S_k, float), np.asarray(hw_k, float)
    keep = hw_k > 1e-6
    S_k, hw_k = S_k[keep], hw_k[keep]
    n_k = bose(hw_k, T)
    S_eff = float(np.sum(S_k * (2 * n_k + 1)))
    wmax = float(hw_k.max()) if len(hw_k) else 0.0
    # energy window: enough replicas on the sideband side, a few widths on the other
    if e_range is None:
        span = wmax * (S_eff + 6 * np.sqrt(S_eff + 1) + 4) + 20 * (gamma + sigma) + 0.05
        e_range = (-span, span)
    n = int(np.ceil((e_range[1] - e_range[0]) / de))
    n += n % 2
    # time grid (hbar = 1 in eV * (hbar/eV) units: t in 1/eV): dt from the energy window, T_tot from de
    t = np.fft.fftfreq(n, d=de) * 2 * np.pi                         # 1/eV, FFT order
    sgn = -1.0 if emission else 1.0
    damp = np.exp(-0.5 * (sigma * t) ** 2)
    phase = np.exp(sgn * 1j * np.outer(t, hw_k))                    # emission: exp(-i w t) for phonon creation
    expo = ((S_k * (n_k + 1))[None, :] * (phase * damp[:, None] - 1)
            + (S_k * n_k)[None, :] * (np.conj(phase) * damp[:, None] - 1)).sum(axis=1)
    G = np.exp(expo) * np.exp(-gamma * np.abs(t))
    # A(E - E_zpl) = (1/2pi) int G(t) exp(-i x t) dt  with x on the grid e_range
    x = e_range[0] + de * np.arange(n)
    # A_j = (dt/2pi) sum_m G_m exp(-i x_j t_m); with t_m = 2 pi k_m / (n de) in FFT order and x_j = x_0 + j de
    # this is exactly an FFT of G_m exp(-i x_0 t_m)
    dt = 2 * np.pi / (n * de)
    A = np.real(np.fft.fft(G * np.exp(-1j * x[0] * t))) * dt / (2 * np.pi)
    A = np.clip(A, 0, None)
    A /= A.sum() * de
    info = {"S_total": float(S_k.sum()), "S_effective_T": S_eff, "debye_waller": float(np.exp(-S_eff)),
            "relaxation_energy_eV": float(np.sum(S_k * hw_k)), "T_K": T, "sigma_eV": sigma, "gamma_eV": gamma,
            "emission": emission}
    return E_zpl + x, A, info


def luminescence(E, A, emission=True):
    """Photon-number spectrum to intensity: E^3 A (emission) or E A (absorption), normalised to area 1."""
    E, A = np.asarray(E, float), np.asarray(A, float)
    I = A * (E ** 3 if emission else E)
    I = np.clip(I, 0, None)
    from .compat import trapezoid

    return I / trapezoid(I, E)


def replica_weights(S, nbar, nmax):
    """Closed-form weights of one mode, n = -nmax..nmax (positive n: phonons emitted, below the ZPL in
    emission). T = 0 (nbar = 0): Poisson exp(-S) S^n / n!."""
    from scipy.special import iv, factorial

    n = np.arange(-nmax, nmax + 1)
    if nbar == 0:
        w = np.where(n >= 0, np.exp(-S) * S ** np.abs(n) / factorial(np.abs(n)), 0.0)
    else:
        w = np.exp(-S * (2 * nbar + 1)) * ((nbar + 1) / nbar) ** (n / 2) * iv(n, 2 * S * np.sqrt(nbar * (nbar + 1)))
    return n, w
