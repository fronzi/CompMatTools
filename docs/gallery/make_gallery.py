"""Regenerate the example figures shown in the README, with the library's own per-code scripts.

    python docs/gallery/make_gallery.py                      # figures from the public test files only
    COMPMATTOOLS_VALIDATION_DATA=... python docs/gallery/make_gallery.py   # also the QE / VASP ones

Sources: the cclib and pymatgen test files in tests/fixtures (public, licensed), the small validation
runs of tests/test_realdata.py (Si, c-BN, B in Si; not production settings), and one synthetic
benchmark (Ornstein-Uhlenbeck velocities, exact D). Only the PNG and the caveats are kept here; the
caveats list input files by name, not by local path. The Freysoldt figure needs pymatgen-analysis-defects.
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
FIX = ROOT / "tests" / "fixtures"
DATA = Path(os.environ.get("COMPMATTOOLS_VALIDATION_DATA", "/nonexistent"))
QE = DATA / "setonix_20261202" / "qe"
VASP = DATA / "setonix_20261202" / "vasp"
PY = os.environ.get("GALLERY_PYTHON", sys.executable)


def run(script, *args, tmp):
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONPATH": str(ROOT)}
    r = subprocess.run([PY, str(ROOT / script), *map(str, args)], cwd=tmp, env=env, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"{script} failed:\n{r.stderr[-2000:]}")


def keep(tmp_stem, name):
    """Copy <stem>.png and <stem>.caveats.txt into the gallery; local paths in the caveats become file names."""
    stem = Path(tmp_stem)
    shutil.copy(stem.with_suffix(".png"), OUT / f"{name}.png")
    cav = stem.with_name(stem.name + ".caveats.txt").read_text()
    cav = re.sub(r"(?m)^(\s+- )(/\S*/)([^/\s]+)$", r"\1\3", cav)            # input list: name only
    cav = re.sub(r"\(written [^)]*\)", "", cav).replace(" ;", ";")
    cav = re.sub(r"(/[\w.@-]+)+/([\w.-]+)", r"\2", cav)                     # any other absolute path
    (OUT / f"{name}.caveats.txt").write_text(cav)
    print("  ", name)


def ou_trajectory(path, n=10000, nat=16, seed=5):
    import numpy as np
    from ase import Atoms
    from ase.io import write

    rng = np.random.default_rng(seed)
    c0, g, dt = 1.0e4, 1.0e13, 1.0e-15              # m^2/s^2, 1/s, s: D = c0/g = 1e-5 cm^2/s
    a, b = np.exp(-g * dt), np.sqrt(c0 * (1 - np.exp(-2 * g * dt)))
    v = np.empty((n, nat, 3))
    v[0] = rng.normal(0, np.sqrt(c0), (nat, 3))
    xi = rng.normal(size=(n, nat, 3))
    for i in range(1, n):
        v[i] = a * v[i - 1] + b * xi[i]
    pos = np.cumsum(v, axis=0) * dt * 1e10
    write(path, [Atoms(f"Li{nat}", positions=p) for p in pos], format="extxyz")


def main():
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        g16 = FIX / "cclib" / "Gaussian16"
        run("gaussian/vibrations.py", g16 / "dvb_raman.out", "--out", t / "ir", tmp=t)
        keep(t / "ir", "ir_raman_divinylbenzene_g16")
        run("gaussian/levels.py", g16 / "dvb_sp.out", "--below", "5", "--above", "4", "--out", t / "lv", tmp=t)
        keep(t / "lv", "levels_divinylbenzene_g16")
        ou_trajectory(t / "ou.extxyz")
        run("vasp/vacf.py", t / "ou.extxyz", "--timestep", "1", "--max-lag", "1000", "--fit-window", "0.4", "0.9",
            "--out-dir", t / "md", tmp=t)
        keep(t / "md" / "diffusion", "diffusion_ornstein_uhlenbeck_synthetic")
        if QE.is_dir():
            run("qe/bands.py", QE / "si_bands.out", "--labels", "L", "G", "X", "--label-index", "0", "30", "60",
                "--dos", QE / "si_nscf.out", "--out", t / "bands", tmp=t)
            keep(t / "bands", "bands_dos_si_qe")
            run("qe/bands.py", QE / "si_bands.out", "--labels", "L", "G", "X", "--label-index", "0", "30", "60",
                "--style", "modern", "--out", t / "bands_modern", tmp=t)
            keep(t / "bands_modern", "bands_si_qe_modern_style")
            run("qe/dos.py", QE / "si_nscf.out", "--pdos", QE, "--window", "-13", "5", "--out", t / "dos", tmp=t)
            keep(t / "dos", "pdos_si_qe")
            run("qe/vibrations.py", QE / "bn_dynmat.out", "--code", "qe", "--out", t / "bn", tmp=t)
            keep(t / "bn", "ir_cubic_bn_qe")
        else:
            print("COMPMATTOOLS_VALIDATION_DATA not set: QE and VASP figures skipped")
        f = VASP / "fnv_si216"
        if (f / "B_qm1" / "LOCPOT").is_file():
            eps = re.search(r"MACROSCOPIC STATIC DIELECTRIC TENSOR \(including local field effects in DFT\)\s*-+\s*([\d.]+)",
                            (VASP / "si_eps" / "OUTCAR").read_text()).group(1)
            run("vasp/freysoldt.py", "--bulk-out", f / "bulk" / "OUTCAR", "--neutral-out", f / "B_q0" / "OUTCAR",
                "--charged-out", f / "B_qm1" / "OUTCAR", "--bulk-pot", f / "bulk" / "LOCPOT",
                "--charged-pot", f / "B_qm1" / "LOCPOT", "--vbm-from", f / "bulk" / "vasprun.xml", "--charge", "-1",
                "--dielectric", eps, "--defect-frac", "0", "0", "0", "--out", t / "fnv", tmp=t)
            keep(t / "fnv", "freysoldt_alignment_BSi_216_vasp")


if __name__ == "__main__":
    main()
