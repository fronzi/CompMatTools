"""Diffusion coefficients from MD: Green-Kubo plateau, Einstein fit and block errors.

Pure numerics (numpy only), so it can be checked in seconds against analytic processes.

Units used throughout
    time            fs in the public functions (t_fs), seconds only inside the VACF integral
    positions       Angstrom; MSD in Angstrom^2
    VACF            m^2/s^2 (<v(0).v(t)>, summed over x, y, z)
    D               cm^2/s

    Green-Kubo   D = (1/3) int_0^t <v(0).v(t')> dt'                 (running integral D_GK(t))
    Einstein     D = lim MSD(t) / (6 t)                              (slope of a linear fit / 6)

The two estimators use the same trajectory. With velocities taken as finite differences of the
positions they are not statistically independent: agreement checks the numerical choices (plateau
window, fit window, finite differences, unwrapping), not the sampling. The sampling error comes
from the spread over independent blocks of the trajectory.
"""

from __future__ import annotations

import numpy as np

A2_PER_FS_TO_CM2_PER_S = 0.1          # 1 A^2/fs = 1e-20 m^2 / 1e-15 s = 1e-5 m^2/s = 0.1 cm^2/s
M2_PER_S_TO_CM2_PER_S = 1e4


def running_green_kubo(t_fs, vacf_m2_s2):
    """D_GK(t) in cm^2/s: cumulative trapezoid of the VACF divided by 3; same length as t (D_GK(0) = 0)."""
    t = np.asarray(t_fs, float) * 1e-15
    c = np.asarray(vacf_m2_s2, float)
    seg = 0.5 * (c[1:] + c[:-1]) * np.diff(t)
    return np.concatenate([[0.0], np.cumsum(seg)]) / 3 * M2_PER_S_TO_CM2_PER_S


def window_slice(n, window):
    """Indices [i0, i1) of the fractional window (f0, f1) of n samples; at least 2 samples."""
    f0, f1 = window
    if not 0 <= f0 < f1 <= 1:
        raise ValueError(f"window must satisfy 0 <= start < end <= 1, got {window}")
    i0, i1 = int(np.floor(f0 * (n - 1))), int(np.ceil(f1 * (n - 1))) + 1
    i1 = min(i1, n)
    if i1 - i0 < 2:
        raise ValueError(f"window {window} holds fewer than 2 of {n} samples")
    return slice(i0, i1)


def plateau(t_fs, d_running, window=(0.5, 1.0), drift_tol=0.10):
    """Plateau of a running D(t) over a fractional window of the lag range.

    D is the mean of D(t) in the window. 'drift' is the change of a straight-line fit across the
    window relative to |D|; the plateau is accepted ('ok') when |drift| <= drift_tol. A drifting
    running integral means the VACF has not decayed, or the tail is noisy: D is then unreliable.
    The check bounds the truncation bias only loosely: for an exponential VACF and a window of
    3-6 tau the drift is ~5 % and D is ~1.6 % low. Make the lag range many correlation times."""
    t = np.asarray(t_fs, float)
    d = np.asarray(d_running, float)
    s = window_slice(len(t), window)
    tw, dw = t[s], d[s]
    D = float(dw.mean())
    slope = float(np.polyfit(tw, dw, 1)[0])
    drift = slope * (tw[-1] - tw[0]) / abs(D) if D != 0 else float("inf")
    return {"D_cm2_s": D, "window_fs": [float(tw[0]), float(tw[-1])], "drift_rel": float(drift),
            "spread_cm2_s": float(dw.std()), "ok": bool(abs(drift) <= drift_tol)}


def msd(pos, max_lag):
    """MSD(lag) in Angstrom^2, averaged over atoms and all time origins, lags 0..max_lag-1.

    pos: [nt, nat, 3] unwrapped Cartesian positions (Angstrom). FFT algorithm:
    MSD(m) = S1(m) - 2 S2(m), with S2 the position autocorrelation and S1 from the recursion
    Q(m) = Q(m-1) - r^2(m-1) - r^2(N-m), S1(m) = Q(m) / (N - m)."""
    pos = np.asarray(pos, float)
    nt = pos.shape[0]
    if not 1 < max_lag <= nt:
        raise ValueError(f"max_lag must be in (1, {nt}], got {max_lag}")
    r2 = (pos ** 2).sum(axis=2)                                         # [nt, nat]
    f = np.fft.rfft(pos, n=2 * nt, axis=0)
    s2 = np.fft.irfft(f * np.conj(f), axis=0)[:max_lag].sum(axis=2)     # [lag, nat]
    s2 /= (nt - np.arange(max_lag))[:, None]
    q = 2 * r2.sum(axis=0)
    s1 = np.empty((max_lag, pos.shape[1]))
    r2_pad = np.vstack([r2, np.zeros((1, r2.shape[1]))])
    for m in range(max_lag):
        q = q - r2_pad[m - 1] - r2_pad[nt - m] if m > 0 else q
        s1[m] = q / (nt - m)
    return (s1 - 2 * s2).mean(axis=1)


def einstein(t_fs, msd_a2, window=(0.2, 0.8), linear_tol=0.10):
    """D from a straight-line fit MSD = 6 D t + b over a fractional window of the lag range.

    The window must skip the ballistic start (MSD ~ t^2) and the crossover to diffusion, which lasts
    a few velocity correlation times tau: for the Ornstein-Uhlenbeck process the local slope is
    6 D (1 - exp(-t / tau)), so a window starting at 1.2 tau underestimates D by ~8 %. Returns D in
    cm^2/s, the intercept (Angstrom^2), and 'curvature_rel', the change of the local slope between
    the first and last quarter of the window relative to the fit; 'ok' when |curvature_rel| <= linear_tol."""
    t = np.asarray(t_fs, float)
    m = np.asarray(msd_a2, float)
    s = window_slice(len(t), window)
    tw, mw = t[s], m[s]
    slope, b = np.polyfit(tw, mw, 1)
    h = max(len(tw) // 4, 2)
    s0 = np.polyfit(tw[:h], mw[:h], 1)[0]
    s1 = np.polyfit(tw[-h:], mw[-h:], 1)[0]
    return {"D_cm2_s": float(slope / 6 * A2_PER_FS_TO_CM2_PER_S), "intercept_A2": float(b),
            "window_fs": [float(tw[0]), float(tw[-1])],
            "curvature_rel": float((s1 - s0) / slope) if slope != 0 else float("inf"),
            "ok": bool(slope != 0 and abs((s1 - s0) / slope) <= linear_tol)}


def local_einstein(t_fs, msd_a2):
    """MSD(t) / (6 t) in cm^2/s (NaN at t = 0): tends to D where MSD is linear."""
    t = np.asarray(t_fs, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.asarray(msd_a2, float) / (6 * t) * A2_PER_FS_TO_CM2_PER_S
    d[t == 0] = np.nan
    return d


def mean_sem(values):
    """Mean and standard error of the mean (ddof = 1); sem is NaN for a single value."""
    v = np.asarray(values, float)
    if len(v) < 2:
        return float(v.mean()), float("nan")
    return float(v.mean()), float(v.std(ddof=1) / np.sqrt(len(v)))


def block_bounds(nt, nblocks):
    """[(start, stop)] of nblocks contiguous, equal blocks of nt frames (the remainder is dropped at the end)."""
    if nblocks < 1:
        raise ValueError("nblocks must be >= 1")
    L = nt // nblocks
    return [(i * L, (i + 1) * L) for i in range(nblocks)]


def agreement(d1, e1, d2, e2):
    """|d1 - d2| / sqrt(e1^2 + e2^2): the difference in combined standard errors (NaN if no errors)."""
    den = np.hypot(e1, e2)
    return float(abs(d1 - d2) / den) if np.isfinite(den) and den > 0 else float("nan")
