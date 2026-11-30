"""IR (and Raman, when available) spectrum from ORCA, Gaussian 16, Quantum ESPRESSO (dynmat.x)
or VASP (vasprun.xml of an IBRION = 7/8 run with LEPSILON).

    python vibrational_spectrum.py OUTPUT [--fwhm 15] [--xmin 0 --xmax 4000] [--label-peaks 6]
                                   [--out spectrum] [--style editorial|modern|both] [--json vib.json]

Lorentzian broadening of FWHM --fwhm (cm^-1) on the stick spectrum; the strongest peaks are
labelled with their wavenumber. Imaginary modes (negative frequencies) are listed, not drawn.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

try:
    import compmattools  # noqa: F401
    from compmattools import io, style, vibrations
    from compmattools.provenance import add_json_argument, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import io, style, vibrations
    from compmattools.provenance import add_json_argument, write_summary

TOOL_ID = "vibrational_spectrum"


def draw_panel(ax, x, freqs, values, fwhm, color, ylabel, n_labels):
    from compmattools.plotting import spread_labels

    y = vibrations.lorentzian_spectrum(freqs, values, x, fwhm)
    top = y.max() if y.max() > 0 else 1.0
    ax.fill_between(x, 0, y / top, color=color, alpha=0.15, lw=0)
    ax.plot(x, y / top, color=color)
    if values.max() > 0:
        ax.vlines(freqs, 0, values / values.max() * 0.18, color=style.INK, lw=0.6, alpha=0.7)
    ax.set_ylabel(ylabel)
    ax.set_ylim(0, 1.22)
    ax.set_yticks([0, 0.5, 1])
    order = np.argsort(values)[::-1][:n_labels]
    order = [i for i in order if values[i] > 0.02 * values.max() and x[0] <= freqs[i] <= x[-1]]
    if order:
        peak_y = [np.interp(freqs[i], x, y / top) for i in order]
        xs = spread_labels([freqs[i] for i in order], 0.07 * (x[-1] - x[0]))
        for i, py, xl in zip(order, peak_y, xs):
            ax.annotate(f"{freqs[i]:.0f}", xy=(freqs[i], py), xytext=(xl, min(py + 0.12, 1.12)),
                        ha="center", va="bottom", fontsize="x-small", color=style.MUTED,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color=style.FAINT, shrinkA=0, shrinkB=1))
    return y


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("output")
    p.add_argument("--code", choices=("orca", "gaussian", "qe", "vasp"))
    p.add_argument("--fwhm", type=float, default=15.0, help="Lorentzian FWHM, cm^-1 (default 15)")
    p.add_argument("--xmin", type=float)
    p.add_argument("--xmax", type=float)
    p.add_argument("--label-peaks", type=int, default=6, help="number of strongest peaks labelled (default 6)")
    p.add_argument("--out", default="spectrum")
    style.add_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)

    sp = vibrations.read_spectrum(a.output, a.code)
    real = sp.freqs_cm1 > 0
    imag = sp.freqs_cm1[~real]
    if imag.size:
        print(f"Imaginary modes (cm^-1, shown negative): {', '.join(f'{v:.1f}' for v in imag)}")
    f = sp.freqs_cm1[real]
    xmin = a.xmin if a.xmin is not None else max(0.0, f.min() - 100)
    xmax = a.xmax if a.xmax is not None else f.max() + 100
    x = np.linspace(xmin, xmax, 4000)
    panels = [("IR", sp.ir, sp.ir_unit, style.VERMILLION)] if sp.ir is not None else []
    if sp.raman is not None:
        panels.append(("Raman", sp.raman, sp.raman_unit, style.BLUE))
    caveats = [f"Stick intensities from {Path(a.output).name} ({sp.code}); IR in {sp.ir_unit}"
               + (f", Raman activity in {sp.raman_unit}" if sp.raman is not None else "") + ".",
               f"Lorentzian broadening, FWHM = {a.fwhm} cm^-1; each panel normalised to its maximum.",
               "Harmonic frequencies, no scaling factor applied.",
               "Raman activities are not Raman intensities (no laser-frequency or temperature factor)."] + sp.notes
    if imag.size:
        caveats.append(f"{imag.size} imaginary mode(s) not drawn: {', '.join(f'{v:.1f}' for v in imag)} cm^-1.")

    outputs = []
    if not a.no_plot and panels:
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for name, stem in style.variants(a.style, a.out):
            with style.use(name):
                fig, axes = style.figure("onehalf", aspect=0.32 * len(panels) + 0.12, nrows=len(panels), sharex=True,
                                         squeeze=False)
                for ax, (lab, vals, unit, col) in zip(axes[:, 0], panels):
                    vmax = np.asarray(vals)[real].max()
                    draw_panel(ax, x, f, np.asarray(vals)[real], a.fwhm, col,
                               f"{lab}, normalised\n(1 = {vmax:.3g} {unit})", a.label_peaks)
                axes[-1, 0].set_xlim(xmin, xmax)
                axes[-1, 0].set_xlabel(r"Wavenumber (cm$^{-1}$)")
                axes[0, 0].set_title(f"{Path(a.output).name} ({sp.code}); FWHM {a.fwhm:g} cm$^{{-1}}$",
                                     loc="left", fontsize="x-small", color=style.MUTED)
                outputs += style.save(fig, stem, TOOL_ID, __file__, argv, [a.output], caveats)
                if not a.show:
                    plt.close(fig)
        if a.show:
            plt.show()
    modes = [{"freq_cm1": float(v), **({"IR": float(sp.ir[i])} if sp.ir is not None else {}),
              **({"Raman": float(sp.raman[i])} if sp.raman is not None else {})} for i, v in enumerate(sp.freqs_cm1)]
    print(f"{len(modes)} modes; IR unit {sp.ir_unit}" + (f", Raman unit {sp.raman_unit}" if sp.raman is not None else ""))
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__,
                      results={"code": sp.code, "ir_unit": sp.ir_unit, "raman_unit": sp.raman_unit, "modes": modes,
                               "imaginary_modes_cm1": imag.tolist()},
                      inputs=[a.output], assumptions=caveats, argv=argv, outputs=outputs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
