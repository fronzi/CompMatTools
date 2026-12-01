"""Diffusion from MD (compmattools.transport, vacf_from_md, diffusion_green_kubo): validation against
the Ornstein-Uhlenbeck process, where everything is known in closed form. Nothing is fitted.

OU velocities per Cartesian component: <v(0) v(t)> = C0 exp(-g t)  (C0 = kT/m), so
    VACF  <v(0).v(t)> = 3 C0 exp(-g t)
    D     = C0 / g
    MSD   = 6 D [t - (1 - exp(-g t)) / g]
"""

import json

import numpy as np
import pytest

from compmattools import transport as tr

C0, G = 1.0e4, 1.0e13               # m^2/s^2, 1/s  ->  tau = 100 fs
D_TRUE = C0 / G * 1e4               # cm^2/s = 1e-5


def ou_positions(n, nat, seed, dt_s=1e-15):
    """Exact OU update, positions integrated with the same step (Angstrom); [n, nat, 3]."""
    rng = np.random.default_rng(seed)
    a, b = np.exp(-G * dt_s), np.sqrt(C0 * (1 - np.exp(-2 * G * dt_s)))
    v = np.empty((n, nat, 3))
    v[0] = rng.normal(0, np.sqrt(C0), (nat, 3))
    xi = rng.normal(size=(n, nat, 3))
    for i in range(1, n):
        v[i] = a * v[i - 1] + b * xi[i]
    return np.cumsum(v, axis=0) * dt_s * 1e10


def test_msd_fft_equals_direct_sum():
    p = np.cumsum(np.random.default_rng(0).normal(size=(300, 5, 3)), axis=0)
    direct = np.array([((p[k:] - p[:len(p) - k]) ** 2).sum(2).mean() for k in range(120)])
    assert np.allclose(tr.msd(p, 120), direct, rtol=0, atol=1e-9)


def test_einstein_fit_on_the_exact_ou_msd():
    """Exact MSD over 50 tau: the fit returns D and the intercept -6 D / g (tail term exp(-g t) < e^-10)."""
    t = np.arange(0, 5000.0, 1.0)                                     # fs
    tau_fs = 1e15 / G
    D_A2_fs = D_TRUE / tr.A2_PER_FS_TO_CM2_PER_S
    m = 6 * D_A2_fs * (t - tau_fs * (1 - np.exp(-t / tau_fs)))
    e = tr.einstein(t, m, (0.2, 0.8))
    assert e["D_cm2_s"] == pytest.approx(D_TRUE, rel=1e-6)
    assert e["intercept_A2"] == pytest.approx(-6 * D_A2_fs * tau_fs, rel=1e-4)     # exp(-10) at the window start
    assert abs(e["curvature_rel"]) < 1e-4 and e["ok"]
    assert tr.local_einstein(t, m)[-1] == pytest.approx(D_TRUE * (1 - tau_fs / t[-1]), rel=1e-6)


def test_running_integral_plateau_and_drift_flag():
    t = np.arange(0, 2000.0, 0.5)                                      # 20 tau
    run = tr.running_green_kubo(t, 3 * C0 * np.exp(-G * t * 1e-15))
    pl = tr.plateau(t, run, (0.5, 1.0))
    assert pl["ok"] and pl["D_cm2_s"] == pytest.approx(D_TRUE, rel=1e-5)
    short = t[t <= 300]                                                # 3 tau: the integral is still rising
    pl_short = tr.plateau(short, run[:len(short)], (0.5, 1.0))
    assert not pl_short["ok"] and pl_short["D_cm2_s"] < 0.95 * D_TRUE


def test_window_validation():
    with pytest.raises(ValueError):
        tr.window_slice(100, (0.8, 0.2))
    with pytest.raises(ValueError):
        tr.window_slice(1, (0.0, 1.0))
    assert tr.block_bounds(10, 3) == [(0, 3), (3, 6), (6, 9)]


def test_short_lag_range_bias_is_flagged_for_einstein():
    """Exact OU curves with a lag range of 6 tau and the default windows: the Einstein fit (1.2-4.8 tau) is
    ~8 % low and is flagged; the Green-Kubo plateau (3-6 tau) is ~1.6 % low and is NOT flagged by the
    10 % drift check. Documents what the checks catch and what they do not."""
    t = np.arange(0, 600.0, 1.0)
    tau_fs = 1e15 / G
    D_A2_fs = D_TRUE / tr.A2_PER_FS_TO_CM2_PER_S
    e = tr.einstein(t, 6 * D_A2_fs * (t - tau_fs * (1 - np.exp(-t / tau_fs))), (0.2, 0.8))
    assert e["D_cm2_s"] < 0.95 * D_TRUE and not e["ok"]
    pl = tr.plateau(t, tr.running_green_kubo(t, 3 * C0 * np.exp(-G * t * 1e-15)), (0.5, 1.0))
    assert pl["ok"] and 0.98 * D_TRUE < pl["D_cm2_s"] < 0.99 * D_TRUE


def test_block_errors_cover_the_exact_value():
    """20 independent OU runs (16 atoms, 150 tau each, lag range 15 tau, 5 blocks): the block standard error must describe the
    scatter. With 5 blocks z = (D - D_true) / sem follows roughly a t distribution with 4 degrees of
    freedom, P(|z| < 2) ~ 0.88; at least 14 of 20 runs (binomial lower tail ~ 2 %) are required,
    and the mean z must be small (no bias)."""
    from compmattools.tools import vacf_from_md as vm

    win = dict(plateau_window=(0.5, 1.0), fit_window=(0.2, 0.8), drift_tol=0.10)
    z_gk, z_e = [], []
    for seed in range(20):
        pos = ou_positions(15000, 16, seed)
        r = vm.analyse(pos, 1.0, 1500, **win)
        bl = vm.block_errors(pos, 1.0, 1500, 5, **win)
        assert bl is not None and bl["block_frames"] == 3000
        fl = vm.flags(r, bl)
        assert not fl["gk_drift"] and not fl["einstein_curvature"], (seed, r["gk"]["drift_rel"], r["ein"]["curvature_rel"])
        z_gk.append((r["gk"]["D_cm2_s"] - D_TRUE) / bl["D_GK_sem_cm2_s"])
        z_e.append((r["ein"]["D_cm2_s"] - D_TRUE) / bl["D_Einstein_sem_cm2_s"])
    for z in (np.array(z_gk), np.array(z_e)):
        assert (np.abs(z) < 2).sum() >= 14, z
        assert abs(z.mean()) < 0.8, z


def test_noise_aware_flag_catches_the_short_window_einstein_bias():
    """Same OU runs with a lag range of only 6 tau: D_Einstein is biased low by ~7 % and its flag must fire in
    most runs (measured 17/20 when written; at least 14/20 required). The 15-tau runs above raise no flag."""
    from compmattools.tools import vacf_from_md as vm

    win = dict(plateau_window=(0.5, 1.0), fit_window=(0.2, 0.8), drift_tol=0.10)
    flagged, err = 0, []
    for seed in range(20):
        pos = ou_positions(6000, 16, seed)
        r = vm.analyse(pos, 1.0, 600, **win)
        flagged += vm.flags(r, vm.block_errors(pos, 1.0, 600, 5, **win))["einstein_curvature"]
        err.append(r["ein"]["D_cm2_s"] / D_TRUE - 1)
    assert flagged >= 14
    assert -0.10 < np.mean(err) < -0.04


def test_vacf_tool_end_to_end_then_green_kubo_reads_its_files(tmp_path):
    """vacf_from_md on an extxyz OU trajectory (lag range 10 tau; the fit window 4-9 tau, because the default
    2-8 tau still has ~7 % curvature and is rightly flagged): <v^2> = 3 C0, both estimates within 3 standard errors of
    D_true, figure and caveats written. diffusion_green_kubo then reads the VACF file from the same
    directory, where provenance JSON files also start with 'VACF' (regression: it used to read them)."""
    from ase import Atoms
    from ase.io import write

    from compmattools.tools import diffusion_green_kubo as dk
    from compmattools.tools import vacf_from_md as vm

    pos = ou_positions(10000, 16, seed=99)
    write(tmp_path / "ou.extxyz", [Atoms("Li16", positions=p) for p in pos], format="extxyz")
    out = tmp_path / "out"
    assert vm.main([str(tmp_path / "ou.extxyz"), "--timestep", "1", "--max-lag", "1000", "--fit-window", "0.4", "0.9",
                    "--out-dir", str(out),
                    "--json", str(tmp_path / "d.json")]) == 0
    li = json.loads((tmp_path / "d.json").read_text())["results"]["species"]["Li"]
    assert li["VACF0_m2_s2"] == pytest.approx(3 * C0, rel=0.05)
    for k in ("green_kubo", "einstein"):
        assert abs(li[k]["D_cm2_s"] - D_TRUE) < 3 * li[k]["sem_cm2_s"], (k, li[k])
    assert not any(li["flags"].values()) and li["blocks"]["n_blocks"] == 5
    for f in ("diffusion.pdf", "diffusion.png", "diffusion.caveats.txt", "MSD_Li", "VACF_Li"):
        assert (out / f).is_file(), f
    assert (out / "VACF_Li.provenance.json").is_file()
    assert dk.main([str(out), "--out", str(tmp_path / "D.csv"), "--json", str(tmp_path / "gk.json")]) == 0
    gk = json.loads((tmp_path / "gk.json").read_text())["results"]
    assert list(gk["D_plateau_cm2_s"]) == ["VACF_Li"]
    assert gk["D_plateau_cm2_s"]["VACF_Li"] == pytest.approx(li["green_kubo"]["D_cm2_s"], rel=1e-6)


def test_value_with_uncertainty_notation():
    from compmattools.tools.vacf_from_md import value_paren

    assert value_paren(9.4512, 0.4438) == "9.45(44)"
    assert value_paren(12.3, 1.7) == "12.3(17)"
    assert value_paren(5.0, float("nan")) == "5"
