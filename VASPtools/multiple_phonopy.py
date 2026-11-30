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
    from compmattools import style
    from compmattools.provenance import add_json_argument, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import style
    from compmattools.provenance import add_json_argument, write_summary

TOOL_ID = "phonopy_thermal_compare"

LINESTYLES = ["-", (0, (4, 1.6)), (0, (1.2, 1.4)), (0, (5, 1.5, 1.2, 1.5)), (0, (3, 1, 1, 1))]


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


def plot_phases(phases):
    """2x2 panel: F, S, Cv, E versus T, one colour and dash pattern per phase."""
    fig, axes = style.figure("double", aspect=0.62, nrows=2, ncols=2, sharex=True)
    (axF, axS), (axCv, axE) = axes
    for k, (label, (T, F, S, Cv, E)) in enumerate(phases.items()):
        c, ls = style.PALETTE[k % len(style.PALETTE)], LINESTYLES[k % len(LINESTYLES)]
        axF.plot(T, F, color=c, ls=ls, label=label)
        axS.plot(T, S, color=c, ls=ls)
        axCv.plot(T, Cv, color=c, ls=ls)
        axE.plot(T, E, color=c, ls=ls)
    axF.set_ylabel(r"Free energy $F$ (kJ mol$^{-1}$)")
    axS.set_ylabel(r"Entropy $S$ (J K$^{-1}$ mol$^{-1}$)")
    axCv.set_ylabel(r"Heat capacity $C_V$ (J K$^{-1}$ mol$^{-1}$)")
    axE.set_ylabel(r"Energy $E$ (kJ mol$^{-1}$)")
    for ax in (axCv, axE):
        ax.set_xlabel("Temperature (K)")
    for ax, lab in zip(axes.flat, "abcd"):
        ax.set_xlim(left=0)
        style.panel_label(ax, f"({lab})", "upper left" if lab != "a" else "lower left")
    axF.legend(loc="upper right" if len(phases) < 6 else "best", fontsize="x-small")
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
    style.add_arguments(p)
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
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for name, stem in style.variants(a.style, a.out):
            with style.use(name):
                fig = plot_phases(phases)
                outputs += style.save(fig, stem, TOOL_ID, __file__, argv, inputs, ASSUMPTIONS)
        print(f"Saved {', '.join(str(o) for o in outputs)}")
        if a.show:
            plt.show()
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=results, inputs=inputs,
                      assumptions=ASSUMPTIONS, argv=argv, outputs=outputs)
    return 0 if phases else 1


if __name__ == "__main__":
    raise SystemExit(main())
