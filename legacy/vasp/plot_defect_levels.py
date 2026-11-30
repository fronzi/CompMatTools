"""Defect Kohn-Sham levels in the gap from a spin-polarised EIGENVAL, referenced to the
bulk-like VBM detected in the same supercell, in the shared library style.

    python plot_defect_levels.py [EIGENVAL] [--outcar OUTCAR] [--kpoint 1] [--bands LO HI]
                                 [--name NAME] [--style editorial|modern|both]

Writes <name>_shifted.pdf/.png (+ caveats and provenance). The same diagram for any code:
multicode/energy_levels.py.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import os


# ----------------------------------------------------------------------
# I/O
# ----------------------------------------------------------------------
def parse_eigenval_to_dataframe(file_path):
    """
    Parse a spin-polarised VASP EIGENVAL file.

    Columns: band number, spin-up energy, spin-down energy,
             spin-up occupancy, spin-down occupancy.
    """
    with open(file_path, 'r') as f:
        lines = f.readlines()

    # metadata is on line 6 (0-indexed line 5): NELECT, NKPTS, NBANDS
    num_electrons, num_kpoints, num_bands = map(int, lines[5].split())

    data = []
    cur = 7  # first k-point header line
    for kpt in range(1, num_kpoints + 1):
        if kpt > 1:
            cur += 1  # skip the blank line between k-point blocks
        cur += 1  # skip k-point header
        for _ in range(num_bands):
            parts = lines[cur].split()
            data.append([
                kpt,
                int(parts[0]),
                float(parts[1]),
                float(parts[2]),
                float(parts[3]),
                float(parts[4]),
            ])
            cur += 1

    df = pd.DataFrame(data, columns=[
        'k-point', 'band number',
        'spin-up energy', 'spin-down energy',
        'spin-up occupancy', 'spin-down occupancy',
    ])
    return df, num_electrons, num_bands


def get_fermi_energy_from_outcar(file_path='OUTCAR'):
    """Extract E-fermi from OUTCAR (last occurrence)."""
    ef = None
    with open(file_path, 'r') as f:
        for line in f:
            if 'E-fermi' in line:
                ef = float(line.split()[2])
    if ef is None:
        raise ValueError("Fermi energy not found in OUTCAR")
    return ef


# ----------------------------------------------------------------------
# Frontier / VBM detection (open-shell aware)
# ----------------------------------------------------------------------
def find_bulk_vbm_band(df, kpt=1, exch_tol=0.02, occ_tol=0.5):
    """
    Highest band that is bulk-like at the given k-point:
      - doubly occupied (occ_up > occ_tol AND occ_dn > occ_tol)
      - small exchange splitting |eps_up - eps_dn| < exch_tol  (eV)

    For a spin-polarised defect supercell this skips singly-occupied
    in-gap states (e.g. NV-like a1, e) and partially split defect levels,
    returning the highest genuinely bulk-like valence band.
    """
    g = df[df['k-point'] == kpt].copy()
    g['exch'] = (g['spin-up energy'] - g['spin-down energy']).abs()
    mask = ((g['spin-up occupancy']   > occ_tol) &
            (g['spin-down occupancy'] > occ_tol) &
            (g['exch'] < exch_tol))
    if not mask.any():
        raise RuntimeError("No bulk-like VBM band found; loosen exch_tol.")
    return int(g.loc[mask, 'band number'].max())


def find_homo_lumo(df, kpt=1, occ_tol=0.5):
    """
    HOMO/LUMO per spin channel, derived from occupations (open-shell safe).

    Returns (homo_up, lumo_up, homo_dn, lumo_dn) as band indices.
    """
    g = df[df['k-point'] == kpt]
    homo_up = int(g[g['spin-up occupancy']   > occ_tol]['band number'].max())
    lumo_up = int(g[g['spin-up occupancy']   < occ_tol]['band number'].min())
    homo_dn = int(g[g['spin-down occupancy'] > occ_tol]['band number'].max())
    lumo_dn = int(g[g['spin-down occupancy'] < occ_tol]['band number'].min())
    return homo_up, lumo_up, homo_dn, lumo_dn


def report_homo_lumo(df, kpt=1):
    hu, lu, hd, ld = find_homo_lumo(df, kpt=kpt)
    g = df[df['k-point'] == kpt].set_index('band number')
    print(f"HOMO (up)   = band {hu}, {g.loc[hu, 'spin-up energy']:.4f} eV   "
          f"LUMO (up)   = band {lu}, {g.loc[lu, 'spin-up energy']:.4f} eV")
    print(f"HOMO (down) = band {hd}, {g.loc[hd, 'spin-down energy']:.4f} eV   "
          f"LUMO (down) = band {ld}, {g.loc[ld, 'spin-down energy']:.4f} eV")
    return hu, lu, hd, ld


# ----------------------------------------------------------------------
# Plotting
# ----------------------------------------------------------------------
def plot_energy_levels(df, shift_energy, name, band_window, kpt=1, occ_tol=0.5, style_choice="editorial",
                       argv=None, inputs=(), vbm_band=None):
    """Level diagram of bands band_window (1-based, inclusive) at k-point kpt, both spins, energies
    minus shift_energy (the bulk-like VBM). Occupied: occupancy > occ_tol. Does not mutate df."""
    import matplotlib
    matplotlib.use('Agg')  # non-interactive backend (Gadi/Setonix safe)
    try:
        from compmattools import io, plotting, style
    except ImportError:  # running from a clone without `pip install`, or with an older install
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
            del sys.modules[_m]
        from compmattools import io, plotting, style

    bandINF, bandSUP = band_window
    sub = df[(df['k-point'] == kpt) & (df['band number'] >= bandINF) &
             (df['band number'] <= bandSUP)].sort_values('band number')
    e = np.array([sub['spin-up energy'].values, sub['spin-down energy'].values])[:, None, :]
    occ = (np.array([sub['spin-up occupancy'].values, sub['spin-down occupancy'].values]) > occ_tol)[:, None, :].astype(float)
    ev = io.Eigenvalues(e, occ, np.ones(1), None, code="vasp", source="EIGENVAL")
    caveats = [f"Bands {bandINF}-{bandSUP} at k-point {kpt}; energies relative to the bulk-like VBM "
               f"(band {vbm_band}, spin-down eigenvalue, {shift_energy:.4f} eV) detected in the same supercell.",
               f"Thick bars occupied (occupancy > {occ_tol}), thin bars empty; degenerate levels side by side.",
               "Kohn-Sham levels are not charge-transition levels."]
    out = []
    for sname, stem in style.variants(style_choice, f"{name}_shifted"):
        with style.use(sname):
            fig, ax = style.figure(3.0, height=3.6)
            plotting.levels(ax, ev, n_below=10 ** 6, n_above=10 ** 6, reference=shift_energy)
            ax.set_ylabel(style.energy_label("VBM"))
            out += style.save(fig, stem, "plot_defect_levels", __file__, argv, inputs, caveats)
    for f in out:
        print(f"Wrote {f}")
    return out


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("eigenval", nargs="?", default="EIGENVAL")
    p.add_argument("--outcar", default="OUTCAR", help="for the E-fermi printout only")
    p.add_argument("--kpoint", type=int, default=1, help="1-based k-point (default 1)")
    p.add_argument("--bands", nargs=2, type=int, metavar=("LO", "HI"),
                   help="band window (default: bulk VBM band - 1 to max(LUMO up, LUMO down) + 1)")
    p.add_argument("--name", help="figure prefix (default: current directory name)")
    p.add_argument("--style", choices=["editorial", "modern", "both"], default="editorial")
    a = p.parse_args(argv)
    name = a.name or os.path.basename(os.getcwd())

    # --- parse EIGENVAL ---
    df, nelec, nbands = parse_eigenval_to_dataframe(a.eigenval)
    print(f"NELECT = {nelec}, NBANDS = {nbands}")
    print(df.head())

    # --- Fermi energy (informational only) ---
    try:
        ef = get_fermi_energy_from_outcar(a.outcar)
        print(f"E-fermi (OUTCAR): {ef:.4f} eV")
    except FileNotFoundError:
        print("OUTCAR not found; skipping Fermi readout.")

    # --- locate the bulk VBM band automatically ---
    vbm_band = find_bulk_vbm_band(df, kpt=a.kpoint)
    vbm = df[(df['k-point'] == a.kpoint) &
             (df['band number'] == vbm_band)]['spin-down energy'].iloc[0]
    print(f"Bulk-like VBM: band {vbm_band}, E = {vbm:.4f} eV (spin-down)")

    # --- HOMO/LUMO per channel (occupation-based) ---
    hu, lu, hd, ld = report_homo_lumo(df, kpt=a.kpoint)

    # --- plot window: bracket VBM and the gap states ---
    bandINF, bandSUP = a.bands or (vbm_band - 1, max(lu, ld) + 1)
    print(f"Plot window: bands {bandINF}-{bandSUP}")
    plot_energy_levels(df, shift_energy=vbm, name=name, band_window=(bandINF, bandSUP), kpt=a.kpoint,
                       style_choice=a.style, argv=argv, inputs=[a.eigenval], vbm_band=vbm_band)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
