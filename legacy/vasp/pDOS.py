"""Total and element-projected DOS from a vasprun.xml, energies relative to E_F, in the
shared style. The same plot for QE and SIESTA: multicode/dos_plot.py.

    python pDOS.py [vasprun.xml] [--emin -10 --emax 10] [--sigma 0.05] [--out NAME_pdos] [--style both]
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np

try:
    from compmattools import io, plotting, style
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import io, plotting, style

TOOL_ID = "pdos_element"


def smear(energies, dens, sigma):
    """Gaussian smearing of [nspin, ne] densities on a uniform energy grid (sigma in eV); 0 = none."""
    if not sigma:
        return dens
    from scipy.ndimage import gaussian_filter1d

    de = float(np.mean(np.diff(energies)))
    return gaussian_filter1d(np.asarray(dens, float), sigma / de, axis=-1, mode="constant")


def element_dos_plot(vasprun_path, energy_range=(-10, 10), dos_sigma=0.05, title=None):
    pd = io.read_projected_dos(vasprun_path, "vasp")
    if not pd.projections:
        print(f"Note: no projected DOS in {vasprun_path} (needs LORBIT >= 10); plotting the total DOS only.")
    total = smear(pd.energies, pd.total, dos_sigma)
    proj = {k: smear(pd.energies, v, dos_sigma) for k, v in pd.projections.items()}
    fig, ax = style.figure("single", aspect=0.78)
    plotting.dos(ax, pd.energies, total, proj, reference=pd.efermi, window=energy_range,
                 total_label="total")
    ax.legend(loc="upper right", ncol=2 if len(proj) > 3 else 1)
    if title:
        ax.set_title(title, loc="left", fontsize="small", color=style.MUTED)
    return fig, pd


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("vasprun", nargs="?", default="vasprun.xml")
    p.add_argument("--emin", type=float, default=-10, help="eV relative to E_F (default -10)")
    p.add_argument("--emax", type=float, default=10, help="eV relative to E_F (default 10)")
    p.add_argument("--sigma", type=float, default=0.05, help="extra Gaussian smearing in eV (default 0.05; 0 = none)")
    p.add_argument("--title", default=None, help="small title above the plot (default: none)")
    p.add_argument("--out", help="figure stem (default: <current directory name>_pdos)")
    style.add_arguments(p)
    a = p.parse_args(argv)
    if a.no_plot:
        return 0
    import matplotlib
    if not a.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    stem0 = a.out or f"{os.path.basename(os.getcwd())}_pdos"
    for name, stem in style.variants(a.style, stem0):
        with style.use(name):
            fig, pd = element_dos_plot(a.vasprun, (a.emin, a.emax), a.sigma, a.title)
            caveats = [f"Energies relative to E_F = {pd.efermi:.4f} eV (vasprun.xml).",
                       f"Total and element-projected DOS as written by VASP, with an extra Gaussian smearing of {a.sigma} eV.",
                       "Element projections are inside the PAW spheres; they do not sum to the total DOS.",
                       "Spin down (if any) is drawn with negative sign."]
            for f in style.save(fig, stem, TOOL_ID, __file__, argv, [a.vasprun], caveats):
                print(f"Saved {f}")
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
