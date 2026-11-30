"""One figure style for the whole library, in two variants drawn from the same data.

    editorial  journal figure: serif text (STIX, shipped with matplotlib), ticks inside on
               all four sides, no grid, thin lines; sized for a 3.4 in column.
    modern     slide / web figure: sans-serif text, open axes (no top/right spines),
               light horizontal grid, slightly heavier lines.

Both use the Okabe-Ito colour-blind-safe palette, spin up blue and spin down vermillion,
and save vector PDF plus 300 dpi PNG. Every figure gets <stem>.caveats.txt (the
assumptions a reader needs) and a provenance record per file.

    from compmattools import style
    style.add_arguments(parser)                      # --style, --no-plot, --show
    for name, stem in style.variants(args.style, args.out):
        with style.use(name):
            fig, ax = style.figure("single")
            ...
            style.save(fig, stem, tool_id, __file__, argv, inputs, caveats)
"""

from __future__ import annotations

import contextlib
import datetime as _dt
from pathlib import Path

# Okabe & Ito (2008) colour-blind-safe palette, ordered for line plots
BLUE, VERMILLION, GREEN, PURPLE = "#0072B2", "#D55E00", "#009E73", "#CC79A7"
ORANGE, SKY, YELLOW, BLACK = "#E69F00", "#56B4E9", "#F0E442", "#000000"
PALETTE = [BLUE, VERMILLION, GREEN, PURPLE, ORANGE, SKY, BLACK, YELLOW]
SPIN_UP, SPIN_DOWN = BLUE, VERMILLION
INK, MUTED, FAINT, GRID = "#1A1A1A", "#5A5A5A", "#9A9A9A", "#E6E6E6"
FILL = "#D9D9D9"  # total DOS, shaded regions

WIDTH_IN = {"single": 3.4, "onehalf": 5.0, "double": 7.0}
STYLES = ("editorial", "modern")

_COMMON = {
    "axes.prop_cycle": None,  # set below
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "axes.titlesize": "medium",
    "axes.titleweight": "normal",
    "axes.formatter.use_mathtext": True,
    "axes.unicode_minus": True,
    "xtick.color": INK,
    "ytick.color": INK,
    "text.color": INK,
    "legend.frameon": False,
    "legend.handlelength": 1.6,
    "legend.borderaxespad": 0.4,
    "figure.dpi": 150,
    "figure.constrained_layout.use": True,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.03,
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,   # TrueType: editable text in the PDF
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "lines.solid_capstyle": "round",
    "image.cmap": "cividis",
}

_EDITORIAL = {
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8,
    "axes.linewidth": 0.7,
    "lines.linewidth": 1.1,
    "lines.markersize": 4,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 3.5,
    "ytick.major.size": 3.5,
    "xtick.minor.size": 2,
    "ytick.minor.size": 2,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "axes.grid": False,
}

_MODERN = {
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "axes.linewidth": 0.8,
    "axes.edgecolor": "#4D4D4D",
    "lines.linewidth": 1.5,
    "lines.markersize": 5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.size": 3.5,
    "ytick.major.size": 3.5,
    "xtick.color": "#4D4D4D",
    "ytick.color": "#4D4D4D",
    "axes.grid": True,
    "axes.grid.axis": "y",
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "axes.axisbelow": True,
}


def rc(name: str = "editorial") -> dict:
    from cycler import cycler

    if name not in STYLES:
        raise ValueError(f"style must be one of {STYLES}")
    d = dict(_COMMON)
    d["axes.prop_cycle"] = cycler(color=PALETTE)
    d.update(_EDITORIAL if name == "editorial" else _MODERN)
    return d


@contextlib.contextmanager
def use(name: str = "editorial"):
    """Context manager that applies a style (and restores the previous settings)."""
    import matplotlib.pyplot as plt

    with plt.rc_context(rc(name)):
        yield


def figure(width="single", aspect=0.72, nrows=1, ncols=1, height=None, **kw):
    """Figure sized for print: width 'single' (3.4 in), 'onehalf' (5 in), 'double' (7 in) or inches."""
    import matplotlib.pyplot as plt

    w = WIDTH_IN.get(width, width)
    h = height if height is not None else w * aspect
    return plt.subplots(nrows, ncols, figsize=(w, h), **kw)


def energy_label(reference="E_F"):
    names = {"E_F": r"E_\mathrm{F}", "VBM": r"E_\mathrm{VBM}", "HOMO": r"E_\mathrm{HOMO}", "vacuum": r"E_\mathrm{vac}"}
    ref = names.get(reference, reference)
    return rf"$E - {ref}$ (eV)"


def reference_line(ax, y=0.0, label=None, orientation="h"):
    kw = dict(color=MUTED, lw=0.7, ls=(0, (4, 3)), zorder=1)
    if orientation == "h":
        ax.axhline(y, **kw)
    else:
        ax.axvline(y, **kw)
    if label:
        if orientation == "h":
            ax.annotate(label, xy=(1, y), xycoords=("axes fraction", "data"), xytext=(-2, 2),
                        textcoords="offset points", ha="right", va="bottom", fontsize="x-small", color=MUTED)
        else:
            ax.annotate(label, xy=(y, 1), xycoords=("data", "axes fraction"), xytext=(2, -2),
                        textcoords="offset points", ha="left", va="top", fontsize="x-small", color=MUTED)


def panel_label(ax, text, loc="upper left"):
    """(a), (b), ... in the corner of a panel."""
    x, ha = (0.02, "left") if "left" in loc else (0.98, "right")
    y, va = (0.97, "top") if "upper" in loc else (0.03, "bottom")
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontweight="bold")


def add_arguments(parser, default="editorial"):
    """--style {editorial,modern,both}, --no-plot, --show."""
    parser.add_argument("--style", choices=[*STYLES, "both"], default=default,
                        help=f"figure style (default {default}); 'both' writes <stem>_editorial and <stem>_modern")
    parser.add_argument("--no-plot", action="store_true", help="do not make figures")
    parser.add_argument("--show", action="store_true", help="also open the figures in a window")


def variants(choice, stem):
    """[(style name, output stem)] for --style; 'both' appends the style name to the stem."""
    stem = Path(stem)
    if stem.suffix.lower() in (".png", ".pdf", ".svg", ".eps"):
        stem = stem.with_suffix("")
    if choice == "both":
        return [(s, stem.with_name(f"{stem.name}_{s}")) for s in STYLES]
    return [(choice, stem)]


def write_caveats(stem, tool_id, caveats, inputs=()):
    stem = Path(stem)
    path = stem.with_name(stem.name + ".caveats.txt")
    lines = [f"Caveats for {stem.name}.pdf / .png (tool: {tool_id}; "
             f"written {_dt.datetime.now(_dt.timezone.utc).isoformat(timespec='seconds')})", ""]
    if inputs:
        lines += ["Inputs:"] + [f"  - {p}" for p in inputs] + [""]
    lines += ["Read before using the figure:"] + [f"  - {c}" for c in caveats] if caveats else ["No caveats recorded."]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def save(fig, stem, tool_id, script, argv=None, inputs=(), caveats=(), dpi=300):
    """PDF + PNG + caveats.txt, with a provenance record for each image. Returns the image paths."""
    from .provenance import write_provenance

    stem = Path(stem)
    if stem.suffix.lower() in (".png", ".pdf", ".svg", ".eps"):
        stem = stem.with_suffix("")
    if stem.parent and not stem.parent.exists():
        stem.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for ext in (".pdf", ".png"):
        p = stem.with_name(stem.name + ext)
        fig.savefig(p, dpi=dpi)
        write_provenance(p, tool_id, script, argv, [str(i) for i in inputs])
        out.append(p)
    write_caveats(stem, tool_id, list(caveats), [str(i) for i in inputs])
    return out
