"""Spin-up and spin-down Kohn-Sham levels near the gap, from a spin-polarised EIGENVAL,
relative to the Fermi energy.

    python plot_energy_levels.py [EIGENVAL] [--outcar OUTCAR] [--efermi E] [--bands LO HI] [--name NAME]

The reference is E-fermi from OUTCAR unless --efermi is given. The original script always
used -1.46 eV (a value for one particular system); pass --efermi -1.46 to reproduce it.
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
try:
    from compmattools import io, plotting, style
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import io, plotting, style

TOOL_ID = "plot_energy_levels"


def parse_eigenval_to_dataframe(file_path):
    """
    Parses the EIGENVAL file formatted with columns: band number, spin-up energy, spin-down energy,
    spin-up occupancy, spin-down occupancy, and stores the data in a Pandas DataFrame.
    """
    with open(file_path, 'r') as file:
        lines = file.readlines()

    # Extract metadata from line 6
    metadata_line = lines[5]
    num_electrons, num_kpoints, num_bands = map(int, metadata_line.split())

    # Initialize an empty list to hold data for the DataFrame
    data = []

    # Skip the header and parse the k-point and band data
    current_line = 7  # Start after the header
    for kpoint_index in range(1, num_kpoints + 1):
        if kpoint_index > 1:
            current_line += 1  # Skip the blank line between k-point blocks
        current_line += 1  # Skip the k-point header line
        for band_index in range(1, num_bands + 1):
            split_line = lines[current_line].split()
            band_number = int(split_line[0])
            spin_up_energy = float(split_line[1])
            spin_down_energy = float(split_line[2])
            spin_up_occupancy = float(split_line[3])
            spin_down_occupancy = float(split_line[4])
            data.append([
                kpoint_index,
                band_number,
                spin_up_energy,
                spin_down_energy,
                spin_up_occupancy,
                spin_down_occupancy
            ])
            current_line += 1

    # Create a Pandas DataFrame
    df = pd.DataFrame(
        data,
        columns=[
            'k-point',
            'band number',
            'spin-up energy',
            'spin-down energy',
            'spin-up occupancy',
            'spin-down occupancy'
        ]
    )
    return df, num_electrons, num_bands


def get_fermi_energy_from_outcar(file_path='OUTCAR'):
    """
    Extracts the Fermi energy from the OUTCAR file (first E-fermi line, as in the original).
    """
    with open(file_path, 'r') as file:
        for line in file:
            if 'E-fermi' in line:
                return float(line.split()[2])  # Extract the third value
    raise ValueError("Fermi energy not found in OUTCAR")


def find_homo_lumo(df, num_electrons):
    """
    Finds the HOMO and LUMO indices and their energies from the spin-up channel.
    """
    homo_index = num_electrons // 2 - 1  # HOMO is the last occupied state
    lumo_index = homo_index + 1          # LUMO is the first unoccupied state

    spin_up_homo_energy = df[df['band number'] == homo_index + 1]['spin-up energy'].iloc[0]
    spin_up_lumo_energy = df[df['band number'] == lumo_index + 1]['spin-up energy'].iloc[0]

    print(f"HOMO index: {homo_index}, LUMO index: {lumo_index}")
    print(f"HOMO energy (spin-up): {spin_up_homo_energy:.4f}, LUMO energy (spin-up): {spin_up_lumo_energy:.4f}")

    return homo_index, lumo_index, spin_up_homo_energy, spin_up_lumo_energy


def plot_energy_levels(df, fermi_energy, band_window, kpoint=1):
    """Level diagram (shared style) of the bands in band_window (1-based, inclusive) at one k-point,
    spin up and spin down side by side, energies relative to fermi_energy. Occupied = occupancy > 0.5."""
    lo, hi = band_window
    sub = df[(df['k-point'] == kpoint) & (df['band number'] >= lo) & (df['band number'] <= hi)].sort_values('band number')
    if sub.empty:
        raise ValueError(f"no bands {lo}-{hi} at k-point {kpoint}")
    e = np.array([sub['spin-up energy'].values, sub['spin-down energy'].values])[:, None, :]
    occ = np.array([sub['spin-up occupancy'].values, sub['spin-down occupancy'].values])[:, None, :]
    ev = io.Eigenvalues(e, occ, np.ones(1), fermi_energy, code="vasp", source="EIGENVAL")
    fig, ax = style.figure(3.0, height=3.4)
    info = plotting.levels(ax, ev, n_below=10 ** 6, n_above=10 ** 6, reference=fermi_energy)
    ax.set_ylabel(style.energy_label("E_F"))
    return fig, info


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("eigenval", nargs="?", default="EIGENVAL")
    p.add_argument("--outcar", default="OUTCAR", help="read E-fermi from here unless --efermi is given")
    p.add_argument("--efermi", type=float, help="energy reference in eV (overrides OUTCAR)")
    p.add_argument("--bands", nargs=2, type=int, metavar=("LO", "HI"),
                   help="band-number window to plot (default: HOMO-2 to LUMO+2, 1-based)")
    p.add_argument("--kpoint", type=int, default=1, help="1-based k-point to draw (default 1)")
    p.add_argument("--name", help="figure name prefix (default: current directory name); writes <name>_vbm.pdf/.png")
    style.add_arguments(p)
    a = p.parse_args(argv)

    # Parse the EIGENVAL file into a DataFrame
    df, num_electrons, num_bands = parse_eigenval_to_dataframe(a.eigenval)
    print(df.head())

    # Extract Fermi energy
    inputs = [a.eigenval]
    if a.efermi is None:
        fermi_energy = get_fermi_energy_from_outcar(a.outcar)
        inputs.append(a.outcar)
    else:
        fermi_energy = a.efermi
    print(f"Energy reference: {fermi_energy:.4f} eV ({'--efermi' if a.efermi is not None else 'E-fermi from ' + a.outcar})")

    # Find HOMO and LUMO
    homo_index, lumo_index, homo_energy, lumo_energy = find_homo_lumo(df, num_electrons)
    window = a.bands or (homo_index + 1 - 2, lumo_index + 1 + 2)

    if a.no_plot:
        return 0
    import matplotlib
    if not a.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    name = a.name or os.path.basename(os.getcwd())
    caveats = [f"Bands {window[0]}-{window[1]} at k-point {a.kpoint} of {a.eigenval}; thick bars occupied (occupancy > 0.5), thin bars empty.",
               f"Energies relative to {fermi_energy:.4f} eV ({'--efermi' if a.efermi is not None else 'first E-fermi line of ' + a.outcar}).",
               "Levels within 0.01 eV are drawn side by side as one degenerate set."]
    for sname, stem in style.variants(a.style, f"{name}_vbm"):
        with style.use(sname):
            fig, _ = plot_energy_levels(df, fermi_energy, window, a.kpoint)
            for f in style.save(fig, stem, TOOL_ID, __file__, argv, inputs, caveats):
                print(f"Saved {f}")
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
