"""Velocity autocorrelation function from an MD trajectory of any code, written in the format
that diffusion_green_kubo reads (column 1: time lag in fs; column 2: <v(0).v(t)> in m^2/s^2).

    python vacf_from_md.py TRAJECTORY --timestep 1.0 [--species Li] [--max-lag 2000] [--cell-from POSCAR]
                           [--out-dir .] [--json vacf.json]

Trajectories: VASP XDATCAR or vasprun.xml, QE pw.x output of an MD run, SIESTA <label>.ANI
(xyz; give the cell with --cell-from), ORCA MD trajectory (xyz), any extxyz file. Gaussian
ADMP/BOMD output is not read (no reader for it in ASE).

Velocities are central finite differences of unwrapped positions divided by the time between
frames (--timestep x --stride, fs). The VACF is averaged over all atoms of the species and all
time origins (FFT, unbiased normalisation).
"""

import argparse
from pathlib import Path

import numpy as np

from .. import io
from ..compat import trapezoid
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


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("trajectory")
    p.add_argument("--code", choices=CODES, default=io.default_code(CODES), help="(informational; the format is detected)")
    p.add_argument("--format", dest="fmt", help="ASE format name, if detection fails")
    p.add_argument("--timestep", type=float, required=True, help="MD time step in fs")
    p.add_argument("--stride", type=int, default=1, help="MD steps between stored frames (default 1)")
    p.add_argument("--species", nargs="+", help="species to analyse (default: all, one file each)")
    p.add_argument("--max-lag", type=float, help="longest lag in fs (default: a quarter of the run)")
    p.add_argument("--skip", type=int, default=0, help="frames to discard at the start (equilibration)")
    p.add_argument("--cell-from", help="structure file giving the cell (needed for SIESTA .ANI and xyz)")
    p.add_argument("--out-dir", default=".", help="where VACF_<species> files go (default .)")
    add_json_argument(p)
    a = p.parse_args(argv)

    frames = read_frames(a.trajectory, a.cell_from, a.fmt)[a.skip:]
    if len(frames) < 10:
        p.error(f"only {len(frames)} frames after --skip")
    dt = a.timestep * a.stride
    pos = unwrapped_positions(frames)
    v = velocities(pos, dt)
    syms = np.array(frames[0].get_chemical_symbols())
    species = a.species or sorted(set(syms))
    max_lag = int((a.max_lag / dt) if a.max_lag else len(frames) // 4)
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    results, outputs = {}, []
    for sp in species:
        m = syms == sp
        if not m.any():
            p.error(f"no {sp} atoms in the trajectory")
        c = vacf(v[:, m], max_lag)
        t = np.arange(max_lag) * dt
        f = out_dir / f"VACF_{sp}"
        np.savetxt(f, np.c_[t, c], header=f"time_fs  VACF_m2_s2 ({sp}, {int(m.sum())} atoms, {len(frames)} frames, dt {dt} fs)")
        write_provenance(f, TOOL_ID, __file__, argv, [a.trajectory])
        outputs.append(f)
        D = float(trapezoid(c, dx=dt * 1e-15) / 3 * 1e4)
        results[sp] = {"n_atoms": int(m.sum()), "VACF0_m2_s2": float(c[0]), "D_running_integral_cm2_s": D}
        print(f"{sp}: {int(m.sum())} atoms, <v^2> = {c[0]:.4g} m^2/s^2, Green-Kubo integral to {t[-1]:g} fs: D = {D:.4g} cm^2/s -> {f}")
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results={"frames": len(frames), "dt_fs": dt, "species": results},
                      inputs=[a.trajectory] + ([a.cell_from] if a.cell_from else []), argv=argv, outputs=outputs,
                      assumptions=["Velocities by central finite differences of unwrapped positions; the frame interval must be "
                                   "short compared with the velocity correlation time.",
                                   "Average over atoms of each species and all time origins (unbiased).",
                                   "The D printed is the running integral to the last lag; check that the VACF has decayed "
                                   "(use diffusion_green_kubo on the VACF file and inspect the tail)."])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
