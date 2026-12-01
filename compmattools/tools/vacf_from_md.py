"""Velocity autocorrelation function from an MD trajectory of any code, written in the format
that diffusion_green_kubo reads (column 1: time lag in fs; column 2: <v(0).v(t)> in m^2/s^2).

    python vacf_from_md.py TRAJECTORY --timestep 1.0 [--species Li] [--max-lag 2000] [--cell-from POSCAR]
                           [--out-dir .] [--json vacf.json]

Trajectories: VASP XDATCAR or vasprun.xml, QE pw.x output of an MD run, SIESTA <label>.ANI
(xyz; give the cell with --cell-from), ORCA MD trajectory (xyz), any extxyz file. Gaussian
ADMP/BOMD output is not read (no reader for it in ASE).

Velocities are central finite differences of unwrapped positions divided by the time between
frames (--timestep x --stride, fs). The VACF and the MSD are averaged over all atoms of the species
and all time origins (FFT, unbiased normalisation).

D is estimated two ways from the same run (compmattools.transport):
    Green-Kubo   mean of the running integral (1/3) int <v(0).v(t)> dt over --plateau-window,
                 with a drift check (a drifting integral means the VACF has not decayed);
    Einstein     slope / 6 of a straight-line fit to MSD(t) over --fit-window.
The statistical error is the standard error over --blocks contiguous blocks of the run. Files:
VACF_<species> (read by diffusion_green_kubo), MSD_<species>, and the figure <out-dir>/diffusion.
"""

import argparse
from pathlib import Path

import numpy as np

from .. import io, style
from .. import transport as tr
from ..provenance import add_json_argument, write_provenance, write_summary

TOOL_ID = "vacf_from_md"
CODES = ("vasp", "qe", "siesta", "orca")


def read_frames(path, cell_from=None, fmt=None):
    from ase.io import read

    from ..structures import guess_format, read_structure

    p = Path(path)
    fmt = fmt or (guess_format(p) if not p.name.lower().endswith(".ani") else "xyz")
    if fmt == "vasp-xml":
        fmt = "vasp-xml"
    frames = read(str(p), index=":", format=fmt)
    if cell_from:
        ref = read_structure(cell_from)
        for f in frames:
            f.set_cell(ref.cell)
            f.set_pbc(ref.pbc)
    return frames


def unwrapped_positions(frames):
    """[nframes, natoms, 3] Cartesian positions (Angstrom), unwrapped with the minimum-image step
    between consecutive frames (assumes no atom moves more than half a cell per frame)."""
    pos = np.array([f.get_positions() for f in frames])
    cell = np.asarray(frames[0].cell)
    if frames[0].cell.rank < 3 or not frames[0].pbc.any():
        return pos
    inv = np.linalg.inv(cell)
    frac = pos @ inv
    d = np.diff(frac, axis=0)
    d -= np.round(d)
    frac_u = np.concatenate([frac[:1], frac[0] + np.cumsum(d, axis=0)])
    return frac_u @ cell


def velocities(pos, dt_fs):
    """Central differences (one-sided at the ends), Angstrom/fs -> m/s."""
    v = np.gradient(pos, dt_fs, axis=0)
    return v * 1e-10 / 1e-15


def vacf(v, max_lag):
    """<v(0).v(t)> averaged over atoms and time origins, lags 0..max_lag-1 (unbiased). v: [nt, nat, 3]."""
    nt = v.shape[0]
    f = np.fft.rfft(v, n=2 * nt, axis=0)
    acf = np.fft.irfft(f * np.conj(f), axis=0)[:max_lag]          # [lag, nat, 3]
    acf = acf.sum(axis=2).mean(axis=1)                              # dot product, atom average
    return acf / (nt - np.arange(max_lag))


def analyse(pos, dt, max_lag, plateau_window, fit_window, drift_tol):
    """Green-Kubo and Einstein estimates for one set of unwrapped positions [nt, nat, 3] (Angstrom)."""
    v = velocities(pos, dt)
    c = vacf(v, max_lag)
    m = tr.msd(pos, max_lag)
    t = np.arange(max_lag) * dt
    run = tr.running_green_kubo(t, c)
    return {"t": t, "vacf": c, "msd": m, "D_run": run,
            "gk": tr.plateau(t, run, plateau_window, drift_tol), "ein": tr.einstein(t, m, fit_window, drift_tol)}


def block_errors(pos, dt, max_lag, nblocks, plateau_window, fit_window, drift_tol):
    """Standard errors of D_GK and D_Einstein over nblocks contiguous blocks (None if blocks are too short:
    each block must hold at least 2 x max_lag frames)."""
    bounds = tr.block_bounds(len(pos), nblocks)
    if nblocks < 2 or bounds[0][1] - bounds[0][0] < 2 * max_lag:
        return None
    gk, ein, drift, curv = [], [], [], []
    for i0, i1 in bounds:
        r = analyse(pos[i0:i1], dt, max_lag, plateau_window, fit_window, drift_tol)
        gk.append(r["gk"]["D_cm2_s"])
        ein.append(r["ein"]["D_cm2_s"])
        drift.append(r["gk"]["drift_rel"])
        curv.append(r["ein"]["curvature_rel"])
    return {"n_blocks": nblocks, "block_frames": bounds[0][1] - bounds[0][0],
            "D_GK_blocks_cm2_s": gk, "D_Einstein_blocks_cm2_s": ein,
            "D_GK_sem_cm2_s": tr.mean_sem(gk)[1], "D_Einstein_sem_cm2_s": tr.mean_sem(ein)[1],
            "drift_rel_sem": tr.mean_sem(drift)[1], "curvature_rel_sem": tr.mean_sem(curv)[1]}


def flags(r, bl):
    """Plateau drift and MSD curvature flags. Without blocks: the indicator exceeds the tolerance. With
    blocks: it also exceeds two standard errors of its block-to-block spread, so that sampling noise in a
    short run does not raise false alarms (it also means a small systematic bias can go unflagged)."""
    def significant(value, sem):
        return bl is None or not np.isfinite(sem) or abs(value) > 2 * sem
    return {"gk_drift": (not r["gk"]["ok"]) and significant(r["gk"]["drift_rel"], (bl or {}).get("drift_rel_sem")),
            "einstein_curvature": (not r["ein"]["ok"]) and significant(r["ein"]["curvature_rel"],
                                                                         (bl or {}).get("curvature_rel_sem"))}


def _fmt(x, e=None):
    return f"{x:.3g}" if e is None or not np.isfinite(e) else f"{x:.3g} +/- {e:.2g}"


def value_paren(x, e):
    """9.45(44) notation: the uncertainty in units of the last two digits shown."""
    if not np.isfinite(e) or e <= 0:
        return f"{x:.3g}"
    nd = max(0, 1 - int(np.floor(np.log10(e))))
    return f"{x:.{nd}f}({round(e * 10 ** nd):d})"


def plot(curves, stem_choice, out_stem, argv, inputs, caveats, plateau_window, fit_window):
    """(a) normalised VACF; (b) running Green-Kubo integral with the plateau value (solid) and the
    Einstein value (dashed), each with its block error band over its window; (c) MSD with the linear fit."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    Dmax = max(max(abs(r["gk"]["D_cm2_s"]), abs(r["ein"]["D_cm2_s"])) for r in curves.values()) or 1.0
    k = int(np.floor(np.log10(Dmax)))
    scale = 10.0 ** k
    paths = []
    for name, stem in style.variants(stem_choice, out_stem):
        with style.use(name):
            fig, (ax1, ax2, ax3) = style.figure("double", height=2.45, ncols=3)
            lines = []
            for i, (sp, r) in enumerate(curves.items()):
                col = style.PALETTE[i % len(style.PALETTE)]
                tp = r["t"] / 1000.0
                bl = r.get("blocks") or {}
                ax1.plot(tp, r["vacf"] / r["vacf"][0], color=col, lw=1.0, label=sp)
                ax2.plot(tp, r["D_run"] / scale, color=col, lw=1.0)
                vals = []
                for key, err, ls in (("gk", "D_GK_sem_cm2_s", "-"), ("ein", "D_Einstein_sem_cm2_s", (0, (4, 2)))):
                    D, e = r[key]["D_cm2_s"], bl.get(err, np.nan)
                    w0, w1 = (x / 1000.0 for x in r[key]["window_fs"])
                    if np.isfinite(e):
                        ax2.fill_between([w0, w1], (D - e) / scale, (D + e) / scale, color=col, alpha=0.18, lw=0)
                    ax2.plot([w0, w1], [D / scale] * 2, color=col, lw=1.8, ls=ls)
                    vals.append(value_paren(D / scale, e / scale))
                lines.append(f"{sp}  {vals[0]}  {vals[1]}")
                ax3.plot(tp, r["msd"], color=col, lw=1.0)
                b = r["ein"]["intercept_A2"]
                slope = r["ein"]["D_cm2_s"] / tr.A2_PER_FS_TO_CM2_PER_S * 6
                ax3.plot(tp, b + slope * r["t"], color=col, lw=0.9, ls=(0, (4, 2)))
            tmax = max(r["t"][-1] for r in curves.values()) / 1000.0
            ax1.axhline(0, color=style.FAINT, lw=0.6, zorder=0)
            ax1.set_ylabel(r"$C_{vv}(t)\,/\,C_{vv}(0)$")
            if len(curves) > 1:
                ax1.legend(loc="upper right", fontsize="small")
            ax2.axvspan(plateau_window[0] * tmax, plateau_window[1] * tmax, color=style.FILL, alpha=0.35, lw=0, zorder=0)
            ax3.axvspan(fit_window[0] * tmax, fit_window[1] * tmax, color=style.FILL, alpha=0.35, lw=0, zorder=0)
            ax2.set_ylabel(rf"$D$ ($10^{{{k}}}$ cm$^2$ s$^{{-1}}$)")
            top = max(np.nanmax(r["D_run"]) for r in curves.values()) / scale
            ax2.set_ylim(min(0, ax2.get_ylim()[0]), max(top, Dmax / scale) * 1.32)
            ax2.legend(handles=[Line2D([], [], color=style.INK, lw=1.8, label="Green\u2013Kubo"),
                                Line2D([], [], color=style.INK, lw=1.8, ls=(0, (4, 2)), label="Einstein")],
                       loc="lower right", fontsize="small", handlelength=2.6)
            ax2.text(0.97, 0.30, "\n".join(["GK | Einstein"] + lines) if len(curves) > 1 else
                     f"GK {lines[0].split()[1]}\nEinstein {lines[0].split()[2]}",
                     transform=ax2.transAxes, ha="right", va="bottom", fontsize="small")
            ax3.set_ylabel(r"MSD ($\mathrm{\AA}^2$)")
            ax3.set_ylim(bottom=0)
            for ax, lab in zip((ax1, ax2, ax3), "abc"):
                ax.set_xlabel("Time lag (ps)")
                ax.set_xlim(0, tmax)
                style.panel_label(ax, f"({lab})", "upper left")
            paths += style.save(fig, stem, TOOL_ID, __file__, argv, inputs, caveats)
            plt.close(fig)
    return paths


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("trajectory")
    p.add_argument("--code", choices=CODES, default=io.default_code(CODES), help="(informational; the format is detected)")
    p.add_argument("--format", dest="fmt", help="ASE format name, if detection fails")
    p.add_argument("--timestep", type=float, required=True, help="MD time step in fs")
    p.add_argument("--stride", type=int, default=1, help="MD steps between stored frames (default 1)")
    p.add_argument("--species", nargs="+", help="species to analyse (default: all, one file each)")
    p.add_argument("--max-lag", type=float, help="longest lag in fs (default: a quarter of the run, or of a block with --blocks)")
    p.add_argument("--skip", type=int, default=0, help="frames to discard at the start (equilibration)")
    p.add_argument("--cell-from", help="structure file giving the cell (needed for SIESTA .ANI and xyz)")
    p.add_argument("--blocks", type=int, default=5, help="contiguous blocks for the standard error (default 5; 1 = none)")
    p.add_argument("--plateau-window", type=float, nargs=2, default=(0.5, 1.0), metavar=("START", "END"),
                   help="fraction of the lag range averaged for the Green-Kubo plateau (default 0.5 1.0)")
    p.add_argument("--fit-window", type=float, nargs=2, default=(0.2, 0.8), metavar=("START", "END"),
                   help="fraction of the lag range of the linear MSD fit (default 0.2 0.8)")
    p.add_argument("--drift-tol", type=float, default=0.10,
                   help="largest relative drift of the running integral across the plateau window, and largest relative "
                        "change of the MSD slope across the fit window (default 0.10)")
    p.add_argument("--out-dir", default=".", help="where VACF_<species>, MSD_<species> and the figure go (default .)")
    style.add_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)

    frames = read_frames(a.trajectory, a.cell_from, a.fmt)[a.skip:]
    if len(frames) < 10:
        p.error(f"only {len(frames)} frames after --skip")
    dt = a.timestep * a.stride
    pos = unwrapped_positions(frames)
    syms = np.array(frames[0].get_chemical_symbols())
    species = a.species or sorted(set(syms))
    nb = max(a.blocks, 1)
    default_lag = (len(frames) // nb) // 4 if nb > 1 else len(frames) // 4
    max_lag = int((a.max_lag / dt) if a.max_lag else default_lag)
    if max_lag < 10:
        p.error(f"only {max_lag} lags: the run is too short for --blocks {nb}; use fewer blocks or a longer run")
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    win = dict(plateau_window=tuple(a.plateau_window), fit_window=tuple(a.fit_window), drift_tol=a.drift_tol)
    results, outputs, curves, warnings = {}, [], {}, []
    for sp in species:
        m = syms == sp
        if not m.any():
            p.error(f"no {sp} atoms in the trajectory")
        r = analyse(pos[:, m], dt, max_lag, **win)
        r["blocks"] = block_errors(pos[:, m], dt, max_lag, nb, **win)
        curves[sp] = r
        t, c = r["t"], r["vacf"]
        f = out_dir / f"VACF_{sp}"
        np.savetxt(f, np.c_[t, c], header=f"time_fs  VACF_m2_s2 ({sp}, {int(m.sum())} atoms, {len(frames)} frames, dt {dt} fs)")
        fm = out_dir / f"MSD_{sp}"
        np.savetxt(fm, np.c_[t, r["msd"]], header=f"time_fs  MSD_A2 ({sp}, {int(m.sum())} atoms, {len(frames)} frames, dt {dt} fs)")
        for x in (f, fm):
            write_provenance(x, TOOL_ID, __file__, argv, [a.trajectory])
            outputs.append(x)
        gk, ein, bl = r["gk"], r["ein"], r["blocks"]
        e_gk = bl["D_GK_sem_cm2_s"] if bl else float("nan")
        e_ein = bl["D_Einstein_sem_cm2_s"] if bl else float("nan")
        z = tr.agreement(gk["D_cm2_s"], e_gk, ein["D_cm2_s"], e_ein)
        fl = flags(r, bl)
        if fl["gk_drift"]:
            warnings.append(f"{sp}: the Green-Kubo integral drifts by {gk['drift_rel']:+.0%} across the plateau window "
                            "(VACF not decayed, or a noisy tail): D_GK is unreliable")
        if fl["einstein_curvature"]:
            warnings.append(f"{sp}: the MSD is not linear in the fit window (local slope changes by "
                            f"{ein['curvature_rel']:+.0%}): the window starts before the diffusive regime, D_Einstein "
                            "is biased; use a longer --max-lag or a later --fit-window")
        if bl is None and nb > 1:
            warnings.append(f"{sp}: blocks of {len(frames) // nb} frames are shorter than 2 x max_lag ({2 * max_lag}); "
                            "no statistical error")
        if np.isfinite(z) and z > 2:
            warnings.append(f"{sp}: Green-Kubo and Einstein differ by {z:.1f} combined standard errors")
        results[sp] = {"n_atoms": int(m.sum()), "VACF0_m2_s2": float(c[0]),
                       "D_running_integral_cm2_s": float(r["D_run"][-1]),
                       "green_kubo": {**gk, "sem_cm2_s": e_gk},
                       "einstein": {**ein, "sem_cm2_s": e_ein},
                       "agreement_sigma": z, "flags": fl, "blocks": bl}
        print(f"{sp}: {int(m.sum())} atoms, <v^2> = {c[0]:.4g} m^2/s^2; D (cm^2/s): Green-Kubo {_fmt(gk['D_cm2_s'], e_gk)} "
              f"(plateau drift {gk['drift_rel']:+.1%}), Einstein {_fmt(ein['D_cm2_s'], e_ein)} -> {f}, {fm}")
    for w in warnings:
        print("WARNING:", w)

    caveats = [
        f"Velocities are central finite differences of unwrapped positions (frame interval {dt:g} fs); it must be short "
        "compared with the velocity correlation time.",
        f"Green-Kubo D is the mean of the running integral over {a.plateau_window[0]:g}-{a.plateau_window[1]:g} of the lag "
        f"range (solid bar in b; window shaded); flagged when it drifts by more than {a.drift_tol:.0%} across the window "
        "and by more than two block standard errors.",
        f"Einstein D is the slope / 6 of a linear fit to the MSD over {a.fit_window[0]:g}-{a.fit_window[1]:g} of the lag "
        "range (dashed line in c, window shaded; dashed bar in b); flagged when the local slope changes by more than "
        f"{a.drift_tol:.0%} across the window and by more than two block standard errors. Values in b: D(error in the last digits).",
        "Both windows are fractions of the lag range: with a lag range of only a few velocity correlation times both "
        "estimates are biased low (exponential VACF, 6 tau: Green-Kubo ~2 %, Einstein ~8 %); the drift and linearity "
        "checks flag the large cases only.",
        (f"Error bands: standard error over {nb} contiguous blocks; blocks must be longer than the correlation time, "
         "otherwise the error is underestimated." if nb > 1 else "No block error (--blocks 1)."),
        "Both estimators use the same trajectory, so their agreement checks the numerical choices, not the sampling.",
        "No centre-of-mass drift correction; unwrapping assumes no atom moves more than half a cell per frame.",
    ] + warnings
    figs = []
    if not a.no_plot:
        figs = [str(x) for x in plot(curves, a.style, out_dir / "diffusion", argv, [a.trajectory], caveats,
                                     a.plateau_window, a.fit_window)]
        if a.show:
            import matplotlib.pyplot as plt
            plt.show()
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__,
                      results={"frames": len(frames), "dt_fs": dt, "max_lag_fs": max_lag * dt, "species": results,
                               "warnings": warnings},
                      inputs=[a.trajectory] + ([a.cell_from] if a.cell_from else []), argv=argv,
                      outputs=[str(x) for x in outputs] + figs, assumptions=caveats)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
