"""Photoluminescence (or absorption) line shape of a defect from Huang-Rhys factors.

    python pl_lineshape.py --hr-json hr.json [--T 0] [--sigma 0.006] [--gamma 0.002] [--out pl] [--json pl.json]
    python pl_lineshape.py --S 2.5 --hw 0.065 --zpl 1.945          # one effective mode

--hr-json is the JSON summary of huang_rhys (any code): the mode-resolved factors S_k and phonon energies,
and the ZPL from the Delta-SCF energies (or give --zpl). With --S/--hw a single effective mode is used.
The line shape comes from the generating function (compmattools.lineshape): equal phonon frequencies in
both states, harmonic surfaces. Output: spectrum and spectral function S(hw), Debye-Waller factor,
relaxation energy, peak and mean emission energies.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import lineshape as L
from .. import style
from ..provenance import add_json_argument, write_summary

TOOL_ID = "pl_lineshape"


def load_hr(path):
    r = json.loads(Path(path).read_text())
    r = r.get("results", r)
    S, hw = r.get("S_modes"), r.get("hbar_omega_modes_eV")
    if S is None or hw is None:
        raise SystemExit(f"{path} has no mode-resolved factors (S_modes, hbar_omega_modes_eV): run huang_rhys with "
                         "phonon modes, or use --S and --hw for one effective mode")
    return np.asarray(S, float), np.asarray(hw, float), r.get("ZPL_eV")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--hr-json", help="JSON summary written by huang_rhys --json")
    p.add_argument("--S", type=float, help="total Huang-Rhys factor of one effective mode")
    p.add_argument("--hw", type=float, help="phonon energy of the effective mode, eV")
    p.add_argument("--zpl", type=float, help="zero-phonon line, eV (default: ZPL_eV from --hr-json)")
    p.add_argument("--T", type=float, default=0.0, help="temperature, K (default 0)")
    p.add_argument("--sigma", type=float, default=0.006, help="Gaussian width of every mode, eV (default 0.006)")
    p.add_argument("--gamma", type=float, default=0.002, help="Lorentzian half-width of the whole line, eV (default 0.002)")
    p.add_argument("--absorption", action="store_true", help="absorption instead of emission")
    p.add_argument("--out", default="pl_lineshape")
    style.add_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)

    if a.hr_json:
        S_k, hw_k, zpl = load_hr(a.hr_json)
        source = f"mode-resolved factors from {Path(a.hr_json).name} ({int((np.asarray(hw_k) > 1e-6).sum())} modes)"
    elif a.S is not None and a.hw is not None:
        S_k, hw_k, zpl = np.array([a.S]), np.array([a.hw]), None
        source = f"one effective mode, S = {a.S:g}, hw = {a.hw:g} eV"
    else:
        p.error("give --hr-json, or --S and --hw")
    zpl = a.zpl if a.zpl is not None else zpl
    if zpl is None:
        p.error("no ZPL: give --zpl (the HR summary has no ZPL_eV)")
    emission = not a.absorption
    E, A, info = L.lineshape(S_k, hw_k, zpl, T=a.T, sigma=a.sigma, gamma=a.gamma, emission=emission)
    I = L.luminescence(E, A, emission)
    from ..compat import trapezoid

    peak = float(E[np.argmax(I)])
    mean = float(trapezoid(E * I, E))
    # maximum of the phonon sideband, away from the zero-phonon line (more than 5 widths from it)
    away = np.abs(E - zpl) > 5 * (a.gamma + a.sigma)
    side = float(E[away][np.argmax(I[away])]) if away.any() else None
    res = {**info, "ZPL_eV": float(zpl), "peak_eV": peak, "sideband_peak_eV": side, "mean_eV": mean, "source": source}
    print(f"{source}: ZPL {zpl:.4f} eV, S = {info['S_total']:.3f} (S(T) = {info['S_effective_T']:.3f}), "
          f"Debye-Waller {info['debye_waller']:.4f}, relaxation {info['relaxation_energy_eV']:.4f} eV, "
          f"sideband peak {side:.4f} eV, mean {mean:.4f} eV")
    caveats = [
        "Huang-Rhys generating function: harmonic surfaces with the same phonon frequencies in both states (no "
        "Duschinsky rotation, no frequency change); one electronic transition.",
        f"Source: {source}. Delta-SCF excited states and Gamma-point supercell phonons inherit their own errors.",
        f"Every mode broadened by a Gaussian of {a.sigma * 1000:g} meV (finite-supercell modes standing for a "
        f"continuum); the whole line by a Lorentzian of half-width {a.gamma * 1000:g} meV.",
        f"T = {a.T:g} K (Bose occupations of the ground-state phonons).",
        ("Emission: intensity ~ E^3 A(E), sideband below the ZPL." if emission else
         "Absorption: intensity ~ E A(E), sideband above the ZPL, same factors as emission (mirror symmetry)."),
    ]
    outputs = []
    if not a.no_plot:
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for name, stem in style.variants(a.style, a.out):
            with style.use(name):
                fig, (ax1, ax2) = style.figure("double", height=2.6, ncols=2, gridspec_kw={"width_ratios": [1.6, 1]})
                ax1.fill_between(E, 0, I / I.max(), color=style.VERMILLION, alpha=0.15, lw=0)
                ax1.plot(E, I / I.max(), color=style.VERMILLION)
                style.reference_line(ax1, zpl, orientation="v")
                ax1.annotate(f"ZPL {zpl:.3f} eV\nDebye-Waller {info['debye_waller']:.3f}", xy=(zpl, 0.98),
                             xycoords=("data", "axes fraction"), xytext=(-4 if emission else 4, 0),
                             textcoords="offset points", ha="right" if emission else "left", va="top",
                             fontsize="small", color=style.MUTED)
                span = max(info["relaxation_energy_eV"] * 3, 6 * float(np.max(hw_k)), 0.15)
                ax1.set_xlim((zpl - span, zpl + 0.05) if emission else (zpl - 0.05, zpl + span))
                ax1.set_ylim(0, 1.08)
                ax1.set_xlabel("Photon energy (eV)")
                ax1.set_ylabel("Intensity (normalised)")
                w = np.linspace(0, float(np.max(hw_k)) * 1.25 + 4 * a.sigma, 600)
                ax2.fill_between(w * 1000, 0, L.spectral_function(S_k, hw_k, w, max(a.sigma, 1e-4)), color=style.BLUE,
                                 alpha=0.2, lw=0)
                ax2.plot(w * 1000, L.spectral_function(S_k, hw_k, w, max(a.sigma, 1e-4)), color=style.BLUE)
                ax2.set_xlabel("Phonon energy (meV)")
                ax2.set_ylabel(r"$S(\hbar\omega)$ (eV$^{-1}$)")
                ax2.set_xlim(0, w[-1] * 1000)
                ax2.set_ylim(bottom=0)
                ax2.text(0.97, 0.95, f"S = {info['S_total']:.2f}", transform=ax2.transAxes, ha="right", va="top")
                style.panel_label(ax1, "(a)", "upper left")
                style.panel_label(ax2, "(b)", "upper left")
                outputs += style.save(fig, stem, TOOL_ID, __file__, argv, [a.hr_json] if a.hr_json else [], caveats)
                if not a.show:
                    plt.close(fig)
        if a.show:
            plt.show()
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results=res, inputs=[a.hr_json] if a.hr_json else [],
                      assumptions=caveats, argv=argv, outputs=[str(x) for x in outputs])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
