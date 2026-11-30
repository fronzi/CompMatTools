"""Compare Phonopy thermal properties (F, S, Cv, E versus T) of several phases.

    python multiple_phonopy.py bulk-alpha/phonons333 bulk-delta/phonons222 \
        --labels Alpha Delta [--out phonopy_thermal_properties] [--at-T 300 600] [--json thermal.json]

Each directory holds thermal_properties.yaml written by phonopy (-t).
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import yaml

try:
    from compmattools.provenance import add_json_argument, save_figure, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import add_json_argument, save_figure, write_summary

TOOL_ID = "phonopy_thermal_compare"

# -----------------------------
# Plot style (clean, Phonopy-like)
# -----------------------------
STYLE = {
    "font.family": "serif",
    "font.size": 11,
    "axes.linewidth": 1.1,
    "figure.dpi": 120,
}
COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e"]
LINESTYLES = ["-", "--", "-.", ":", (0, (3, 1, 1, 1))]


# -----------------------------
# Load Phonopy thermal data
# -----------------------------
def load_phonopy_thermal(filename):
    with open(filename, "r") as f:
        data = yaml.safe_load(f)
    tp = data["thermal_properties"]
    T  = np.array([x["temperature"] for x in tp])
    F  = np.array([x["free_energy"]  for x in tp])   # kJ/mol
    S  = np.array([x["entropy"]      for x in tp])   # J/K/mol
    Cv = np.array([x["heat_capacity"]for x in tp])   # J/K/mol
    E  = np.array([x["energy"]       for x in tp])   # kJ/mol
    return T, F, S, Cv, E


def values_at(T, arrays, temperatures):
    """Values at temperatures that are on the phonopy grid (no interpolation)."""
    out = {}
    for t in temperatures:
        idx = np.flatnonzero(np.isclose(T, t))
        if idx.size == 0:
            out[f"{t:g}"] = None
            continue
        i = idx[0]
        F, S, Cv, E = (a[i] for a in arrays)
        out[f"{t:g}"] = {"F_kJ_mol": F, "S_J_K_mol": S, "Cv_J_K_mol": Cv, "E_kJ_mol": E}
    return out


def plot_phases(phases, out, argv=None, show=False):
    import matplotlib
    if not show:
        matplotlib.use("Agg")   # HPC-safe
    import matplotlib.pyplot as plt

    plt.rcParams.update(STYLE)
    # -----------------------------
    # Figure (Phonopy layout)
    # -----------------------------
    fig, axes = plt.subplots(2, 2, figsize=(9, 7), sharex=True)
    (axF, axS), (axCv, axE) = axes

    for k, (label, (T, F, S, Cv, E)) in enumerate(phases.items()):
        c, ls = COLORS[k % len(COLORS)], LINESTYLES[k % len(LINESTYLES)]
        axF.plot(T, F,  color=c, linestyle=ls, linewidth=2.0, label=label)
        axS.plot(T, S,  color=c, linestyle=ls, linewidth=2.0)
        axCv.plot(T, Cv, color=c, linestyle=ls, linewidth=2.0)
        axE.plot(T, E,  color=c, linestyle=ls, linewidth=2.0)

    # -----------------------------
    # Labels
    # -----------------------------
    axF.set_ylabel("Free energy (kJ/mol)")
    axS.set_ylabel("Entropy (J/K/mol)")
    axCv.set_ylabel("Heat capacity (J/K/mol)")
    axE.set_ylabel("Energy (kJ/mol)")
    axCv.set_xlabel("Temperature (K)")
    axE.set_xlabel("Temperature (K)")

    # -----------------------------
    # Aesthetics
    # -----------------------------
    for ax in axes.flatten():
        ax.grid(True, linestyle=":", linewidth=0.6, alpha=0.7)
        ax.set_xlim(left=0)

    axF.legend(loc="best", fontsize=10)
    plt.tight_layout()
    plt.subplots_adjust(hspace=0.18, wspace=0.25)
    return fig


ASSUMPTIONS = [
    "Values are as stored in thermal_properties.yaml: kJ/mol and J/K/mol per mole of the unit cell given to phonopy; cells of different size are not normalised to a common formula unit.",
    "Values in the JSON summary are reported only at temperatures present on the phonopy grid; no interpolation.",
]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dirs", nargs="+", help="directories containing thermal_properties.yaml")
    p.add_argument("--labels", nargs="+", help="one label per directory (default: the directory paths)")
    p.add_argument("--out", default="phonopy_thermal_properties", help="figure stem (PDF and PNG)")
    p.add_argument("--at-T", nargs="+", type=float, default=[300.0], metavar="K",
                   help="temperatures reported in the JSON summary (default 300)")
    p.add_argument("--no-plot", action="store_true")
    p.add_argument("--show", action="store_true")
    add_json_argument(p)
    a = p.parse_args(argv)
    labels = a.labels or a.dirs
    if len(labels) != len(a.dirs):
        p.error("--labels needs one label per directory")

    phases, inputs, results = {}, [], {}
    for d, label in zip(a.dirs, labels):
        file = Path(d) / "thermal_properties.yaml"
        if not file.exists():
            print(f"WARNING: {file} not found — skipping {label}")
            results[label] = {"error": "thermal_properties.yaml not found", "path": str(file)}
            continue
        try:
            arrays = load_phonopy_thermal(file)
        except Exception as e:
            print(f"WARNING: Could not load {file}: {e} — skipping {label}")
            results[label] = {"error": f"could not load: {e}", "path": str(file)}
            continue
        phases[label] = arrays
        inputs.append(str(file))
        results[label] = {"path": str(file), "at_T_K": values_at(arrays[0], arrays[1:], a.at_T)}

    outputs = []
    if phases and not a.no_plot:
        fig = plot_phases(phases, a.out, argv, show=a.show)
        outputs = save_figure(fig, a.out, TOOL_ID, __file__, argv, inputs, dpi=300)
        print(f"Saved {', '.join(str(o) for o in outputs)}")
        if a.show:
            import matplotlib.pyplot as plt
            plt.show()
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=results, inputs=inputs,
                      assumptions=ASSUMPTIONS, argv=argv, outputs=outputs)
    return 0 if phases else 1


if __name__ == "__main__":
    raise SystemExit(main())
