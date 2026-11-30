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

from .. import style
from ..provenance import add_json_argument, write_summary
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


# ----------------------------------------------------------------------------- molecules (ORCA, Gaussian)


def molecular_thermochemistry(path):
    """Ideal-gas / rigid-rotor / harmonic thermochemistry printed by Gaussian 16 or ORCA (last block).
    Returns energies in eV (and the temperature in K): E_el, ZPE, H_corr (H - E_el), G_corr (G - E_el),
    TS (= H - G), H, G."""
    import re

    from .. import io as cio

    text = Path(path).read_text(errors="ignore")
    code = cio.detect_code(path)
    E = cio.HARTREE_EV

    def last(pattern):
        m = re.findall(pattern, text)
        if not m:
            raise ValueError(f"'{pattern}' not found in {path}")
        return float(m[-1])

    if code == "gaussian":
        T = last(r"Temperature\s+([\d.]+)\s+Kelvin")
        zpe = last(r"Zero-point correction=\s+(-?[\d.]+)")
        h_corr = last(r"Thermal correction to Enthalpy=\s+(-?[\d.]+)")
        g_corr = last(r"Thermal correction to Gibbs Free Energy=\s+(-?[\d.]+)")
        H = last(r"Sum of electronic and thermal Enthalpies=\s+(-?[\d.]+)")
        G = last(r"Sum of electronic and thermal Free Energies=\s+(-?[\d.]+)")
        e_el = H - h_corr
    elif code == "orca":
        T = last(r"Temperature\s+\.\.\.\s+([\d.]+)\s+K")
        e_el = last(r"Electronic energy\s+\.\.\.\s+(-?[\d.]+)\s+Eh")
        zpe = last(r"Zero point energy\s+\.\.\.\s+(-?[\d.]+)\s+Eh")
        H = last(r"Total Enthalpy\s+\.\.\.\s+(-?[\d.]+)\s+Eh")
        G = last(r"Final Gibbs free energy\s+\.\.\.\s+(-?[\d.]+)\s+Eh")
        h_corr, g_corr = H - e_el, G - e_el
    else:
        raise ValueError(f"molecular thermochemistry is read from ORCA or Gaussian output, not {code}")
    return {"code": code, "T_K": T, "E_el_eV": e_el * E, "ZPE_eV": zpe * E, "H_corr_eV": h_corr * E,
            "G_corr_eV": g_corr * E, "TS_eV": (H - G) * E, "H_eV": H * E, "G_eV": G * E}


def plot_molecular(rows):
    import matplotlib.pyplot as plt

    labels = list(rows)
    keys = [("ZPE_eV", "ZPE"), ("H_corr_eV", r"$H - E_\mathrm{el}$"), ("TS_eV", r"$TS$"), ("G_corr_eV", r"$G - E_\mathrm{el}$")]
    fig, ax = style.figure("single", aspect=0.75)
    w = 0.8 / len(labels)
    x = np.arange(len(keys))
    for i, lab in enumerate(labels):
        vals = [rows[lab][k] for k, _ in keys]
        bars = ax.bar(x + (i - (len(labels) - 1) / 2) * w, vals, w * 0.92, label=lab, color=style.PALETTE[i % len(style.PALETTE)])
        ax.bar_label(bars, fmt="%.3f", fontsize="xx-small", padding=1)
    ax.set_xticks(x, [k for _, k in keys])
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.set_ylabel(f"Energy (eV) at {next(iter(rows.values()))['T_K']:g} K")
    ax.axhline(0, color=style.INK, lw=0.6)
    ax.legend(loc="upper right", fontsize="x-small")
    return fig


ASSUMPTIONS = [
    "Values are as stored in thermal_properties.yaml: kJ/mol and J/K/mol per mole of the unit cell given to phonopy; cells of different size are not normalised to a common formula unit.",
    "Values in the JSON summary are reported only at temperatures present on the phonopy grid; no interpolation.",
]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dirs", nargs="+", help="directories with phonopy's thermal_properties.yaml (VASP, QE, SIESTA "
                   "via phonopy), or ORCA / Gaussian 16 frequency outputs (molecular thermochemistry)")
    p.add_argument("--code", default=None, help="(informational; inputs are detected)")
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
    if all(Path(d).is_file() for d in a.dirs):
        return molecular_main(a, labels, argv)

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


def molecular_main(a, labels, argv):
    rows = {}
    for f, lab in zip(a.dirs, labels):
        rows[lab] = molecular_thermochemistry(f)
        r = rows[lab]
        print(f"{lab} [{r['code']}] T = {r['T_K']:g} K: ZPE {r['ZPE_eV']:.4f} eV, H-E_el {r['H_corr_eV']:.4f} eV, "
              f"TS {r['TS_eV']:.4f} eV, G-E_el {r['G_corr_eV']:.4f} eV")
    caveats = ["Thermochemistry as printed by each program: ideal gas, rigid rotor, harmonic oscillator, no frequency scaling, "
               "standard pressure of that program; low-frequency modes dominate S and carry the largest error.",
               "Energies converted from Hartree with CODATA 2018 (27.211386 eV)."]
    outputs = []
    if not a.no_plot:
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        for name, stem in style.variants(a.style, a.out):
            with style.use(name):
                outputs += style.save(plot_molecular(rows), stem, TOOL_ID, __file__, argv, a.dirs, caveats)
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=rows, inputs=a.dirs, assumptions=caveats, argv=argv,
                      outputs=outputs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
