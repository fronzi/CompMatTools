"""Plot functions shared by all codes. They draw on an Axes you pass in and return what
they drew; styling comes from compmattools.style (call inside `with style.use(...)`).

    band_structure(ax, bandpath, reference)    lines per spin, gap shaded and labelled
    dos(ax, energies, total, projections)      total shaded, projections as lines, spin down mirrored
    levels(ax, eigenvalues, ...)               Kohn-Sham levels near the gap, per spin, filled = occupied
    spectrum(ax, x, y, sticks)                 broadened spectrum with stick intensities
"""

from __future__ import annotations

import numpy as np

from . import style


def _edges_from(energies, efermi):
    """VBM/CBM from energies [nspin, nk, nb] and a Fermi level: (vbm, cbm, k_vbm, k_cbm, spin_vbm, spin_cbm)."""
    occ = energies <= efermi + 1e-6
    if not occ.any() or occ.all():
        return None
    vbm = energies[occ].max()
    cbm = energies[~occ].min()
    iv = np.argwhere((energies == vbm) & occ)[0]
    ic = np.argwhere((energies == cbm) & ~occ)[0]
    return vbm, cbm, iv[1], ic[1], iv[0], ic[0]


def band_info(bp, reference="auto"):
    """Reference and gap of a BandPath without drawing it (the numbers band_structure() reports):
    {'reference', 'reference_eV', and when gapped 'gap_eV', 'gap_kind', 'VBM_eV', 'CBM_eV'}."""
    e = bp.energies
    if e.shape[0] == 2 and np.allclose(e[0], e[1], atol=1e-4):
        e = e[:1]
    ef = bp.efermi if bp.efermi is not None else 0.0
    edges = _edges_from(e, ef)
    gapped = edges is not None and edges[1] - edges[0] > 1e-3
    if reference == "auto":
        reference = "VBM" if gapped else "E_F"
    e0 = {"E_F": ef, "VBM": edges[0] if edges else ef}.get(reference, reference)
    if not isinstance(e0, (int, float, np.floating)):
        raise ValueError(f"reference {reference!r} not available")
    info = {"reference": reference if isinstance(reference, str) else "user", "reference_eV": float(e0)}
    if gapped:
        vbm, cbm, kv, kc, *_ = edges
        info.update(gap_eV=float(cbm - vbm), gap_kind="direct" if kv == kc else "indirect",
                    VBM_eV=float(vbm), CBM_eV=float(cbm))
    else:
        info.update(gap_eV=0.0 if edges is None or not gapped else None)
    return info


def band_structure(ax, bp, reference="auto", window=(-4, 4), show_gap=True, color=None, label=None, linestyle=None):
    """Draw a BandPath. reference: 'auto' (VBM if gapped, else E_F), 'E_F', 'VBM' or a number (eV).

    Returns a dict with the reference used and the gap found (eV), for captions and JSON.
    """
    e = bp.energies
    if e.shape[0] == 2 and np.allclose(e[0], e[1], atol=1e-4):
        e = e[:1]  # spin-polarised run without magnetisation: draw the identical channels once
    ef = bp.efermi if bp.efermi is not None else 0.0
    edges = _edges_from(e, ef)
    gapped = edges is not None and edges[1] - edges[0] > 1e-3
    if reference == "auto":
        reference = "VBM" if gapped else "E_F"
    e0 = {"E_F": ef, "VBM": edges[0] if edges else ef}.get(reference, reference)
    if not isinstance(e0, (int, float, np.floating)):
        raise ValueError(f"reference {reference!r} not available")
    x = bp.distance
    for s in range(e.shape[0]):
        c = color or (style.SPIN_UP if s == 0 else style.SPIN_DOWN)
        ls = (linestyle or "-") if s == 0 else (0, (3, 1.5))
        for b in range(e.shape[2]):
            ax.plot(x, e[s, :, b] - e0, color=c, ls=ls, lw=None,
                    label=(label or ("spin up" if e.shape[0] == 2 else None)) if (b == 0 and s == 0) else
                    ("spin down" if (b == 0 and s == 1 and label is None) else None))
    for pos, _ in bp.ticks:
        ax.axvline(pos, color=style.FAINT, lw=0.5, zorder=0)
    if bp.ticks:
        ax.set_xticks([p for p, _ in bp.ticks], [t for _, t in bp.ticks])
        ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    else:
        ax.set_xlabel(f"Path coordinate ({bp.distance_unit})")
    ax.set_xlim(x.min(), x.max())
    ax.set_ylim(*window)
    ax.set_ylabel(style.energy_label(reference if isinstance(reference, str) else "E_\\mathrm{ref}"))
    info = {"reference": reference if isinstance(reference, str) else "user", "reference_eV": float(e0)}
    if gapped and show_gap:
        vbm, cbm, kv, kc, *_ = edges
        ax.axhspan(vbm - e0, cbm - e0, color=style.FILL, alpha=0.35, lw=0, zorder=0)
        ax.plot([x[kv]], [vbm - e0], "o", ms=3.5, mfc="white", mec=style.INK, mew=0.8, zorder=5, clip_on=False)
        ax.plot([x[kc]], [cbm - e0], "o", ms=3.5, mfc="white", mec=style.INK, mew=0.8, zorder=5, clip_on=False)
        kind = "direct" if kv == kc else "indirect"
        # No band enters the gap, so only the two edge markers can collide with the label. The box is
        # measured (its size depends on the style's font); the first variant that fits beside the markers is
        # used: full label, smaller font, short label (the gap kind is also in the JSON and the caveats).
        r = ax.figure.canvas.get_renderer()
        axw = ax.get_window_extent(r)
        span = float(x.max() - x.min()) or 1.0
        marks = [(x[kv] - x.min()) / span, (x[kc] - x.min()) / span]
        ylo, yhi = ax.get_ylim()
        gap_h = (cbm - vbm) / (yhi - ylo)                        # gap height, axes fraction
        mark_h = 4.0 / axw.height                                # marker radius (3.5 pt) plus a margin
        y = (vbm + cbm) / 2 - e0
        variants = [("small", rf"$E_\mathrm{{g}}$ = {cbm - vbm:.2f} eV ({kind})"),
                    ("x-small", rf"$E_\mathrm{{g}}$ = {cbm - vbm:.2f} eV ({kind})"),
                    ("x-small", rf"$E_\mathrm{{g}}$ = {cbm - vbm:.2f} eV")]
        for k, (size, label) in enumerate(variants):
            txt = ax.text(0.5, y, label, transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=size,
                          bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85), zorder=6)
            ax.figure.draw_without_rendering() if hasattr(ax.figure, "draw_without_rendering") else None
            box = txt.get_bbox_patch().get_window_extent(r)
            w, h = box.width / axw.width, box.height / axw.height
            lo, hi = w / 2 + 0.01, 1 - w / 2 - 0.01
            cands = np.linspace(lo, hi, 61) if hi > lo else np.array([0.5])
            clear = np.array([min(abs(c - m) - w / 2 - mark_h * axw.height / axw.width for m in marks) for c in cands])
            fits_vertically = h + 2 * mark_h <= gap_h
            best = int(np.argmax(clear))
            if fits_vertically or clear[best] > 0 or k == len(variants) - 1:
                txt.set_x(float(cands[best]))
                break
            txt.remove()
        info.update(gap_eV=float(cbm - vbm), gap_kind=kind, VBM_eV=float(vbm), CBM_eV=float(cbm))
    else:
        info.update(gap_eV=0.0 if edges is None or not gapped else None)
    return info


def dos(ax, energies, total=None, projections=None, reference=0.0, window=(-6, 6), horizontal=False,
        reference_name="E_F", max_lines=8, total_energies=None, total_label="total", proj_reference=None,
        gap=None):
    """Total DOS shaded grey, projections as coloured lines; spin down (index 1) drawn negative.

    energies: grid of the projections (and of the total unless total_energies is given).
    Arrays are [nspin, ne] in states/eV. Energies are shifted by `reference`
    (projections by `proj_reference` if given, e.g. when they come from another file).
    gap: (lower edge, upper edge) relative to the reference, shaded and labelled with its width.
    """
    E = np.asarray(energies) - (reference if proj_reference is None else proj_reference)
    Et = (np.asarray(total_energies) if total_energies is not None else np.asarray(energies)) - reference
    proj = list((projections or {}).items())[:max_lines]
    nspin = total.shape[0] if total is not None else (np.asarray(proj[0][1]).shape[0] if proj else 1)
    sign = [1, -1]
    m = (E >= window[0]) & (E <= window[1])
    mt = (Et >= window[0]) & (Et <= window[1])

    def draw(x, y, **kw):
        return ax.plot(y, x, **kw) if horizontal else ax.plot(x, y, **kw)

    def fill(x, y, **kw):
        return ax.fill_betweenx(x, 0, y, **kw) if horizontal else ax.fill_between(x, 0, y, **kw)

    for s in range(nspin):
        if total is not None:
            fill(Et[mt], sign[s] * total[s][mt], color=style.FILL, lw=0, zorder=0, label=total_label if s == 0 else None)
            draw(Et[mt], sign[s] * total[s][mt], color=style.MUTED, lw=0.5, zorder=1)
        for i, (lab, d) in enumerate(proj):
            d = np.asarray(d)
            if s < d.shape[0]:
                draw(E[m], sign[s] * d[s][m], color=style.PALETTE[i % len(style.PALETTE)], label=lab if s == 0 else None)
    if gap is not None and gap[1] - gap[0] > 1e-3:
        span = ax.axhspan if horizontal else ax.axvspan
        span(gap[0], gap[1], color=style.FILL, alpha=0.35, lw=0, zorder=0)
        mid = 0.5 * (gap[0] + gap[1])
        txt = rf"$E_\mathrm{{g}}$ = {gap[1] - gap[0]:.2f} eV"
        if horizontal:
            ax.text(0.5, mid, txt, transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize="x-small")
        else:
            ax.annotate(txt, xy=(mid, 1.0), xycoords=("data", "axes fraction"), xytext=(0, 2),
                        textcoords="offset points", ha="center", va="bottom", fontsize="x-small", color=style.MUTED)
    if horizontal:
        ax.set_ylim(*window)
        ax.axhline(0, color=style.MUTED, lw=0.7, ls=(0, (4, 3)))
        ax.set_xlabel("DOS (states/eV)")
        if nspin == 2:
            ax.axvline(0, color=style.INK, lw=0.5)
        else:
            ax.set_xlim(left=0)
    else:
        ax.set_xlim(*window)
        ax.axvline(0, color=style.MUTED, lw=0.7, ls=(0, (4, 3)))
        ax.set_xlabel(style.energy_label(reference_name))
        ax.set_ylabel("DOS (states/eV)" + (r"  ($\uparrow$ / $\downarrow$)" if nspin == 2 else ""))
        if nspin == 2:
            ax.axhline(0, color=style.INK, lw=0.5)
        else:
            ax.set_ylim(bottom=0)
    return {"reference_eV": float(reference), "projections_shown": [p for p, _ in proj],
            "projections_omitted": [p for p in list((projections or {}).keys())[max_lines:]]}


def _fmt_e(y):
    y = 0.0 if abs(y) < 0.005 else y
    return f"{y:+.2f}".replace("-", "\u2212")


def spread_labels(y, min_sep, iterations=200):
    """Label positions close to y but at least min_sep apart (1D relaxation, order preserved)."""
    y = np.asarray(y, float)
    order = np.argsort(y)
    t = y[order].copy()
    for _ in range(iterations):
        moved = False
        for i in range(len(t) - 1):
            d = t[i + 1] - t[i]
            if d < min_sep - 1e-12:
                push = 0.5 * (min_sep - d)
                t[i] -= push
                t[i + 1] += push
                moved = True
        if not moved:
            break
    out = np.empty_like(t)
    out[order] = t
    return out


def level_table(ev, n_below=4, n_above=4, kpoint=0, reference="HOMO", deg_tol=0.01, emin=None):
    """Levels near the gap at one k-point, grouped into (near-)degenerate sets.

    n_below / n_above count groups (a degenerate pair is one group); groups below emin (eV relative to the
    reference; None = no limit) are left out, so core states of all-electron codes do not take the
    place of valence levels. Returns the reference and
    'levels': [{spin, band_index_1based, E_minus_ref_eV, occupied, group}] and 'groups':
    [{spin, E_minus_ref_eV (mean), degeneracy, occupied (number of occupied members), bands}].
    """
    occ = ev.occupied_mask()
    e0 = {"HOMO": ev.edges().get("HOMO_eV"), "E_F": ev.efermi}.get(reference, reference)
    if e0 is None or isinstance(e0, str):
        raise ValueError(f"reference {reference!r} not available")
    rows, groups = [], []
    for s in range(ev.nspin):
        e = ev.energies[s, kpoint] - e0
        o = occ[s, kpoint]
        order = np.argsort(e)
        clusters = []
        for b in order:
            if clusters and abs(e[b] - e[clusters[-1][-1]]) < deg_tol and o[b] == o[clusters[-1][-1]]:
                clusters[-1].append(b)
            else:
                clusters.append([b])
        if emin is not None:
            clusters = [c for c in clusters if np.mean(e[c]) >= emin]
        occ_cl = [c for c in clusters if o[c[0]]]
        emp_cl = [c for c in clusters if not o[c[0]]]
        for c in occ_cl[-n_below:] + emp_cl[:n_above]:
            gi = len(groups)
            groups.append({"spin": s, "E_minus_ref_eV": float(np.mean(e[c])), "degeneracy": len(c),
                           "occupied": int(sum(bool(o[b]) for b in c)), "bands_1based": [int(b) + 1 for b in c]})
            for b in c:
                rows.append({"spin": s, "band_index_1based": int(b) + 1, "E_minus_ref_eV": float(e[b]),
                             "occupied": bool(o[b]), "group": gi})
    return {"reference": reference if isinstance(reference, str) else "user", "reference_eV": float(e0),
            "kpoint_index": kpoint, "degeneracy_tolerance_eV": deg_tol, "emin_eV": emin, "levels": rows, "groups": groups}


def levels(ax, ev, n_below=4, n_above=4, kpoint=0, reference="HOMO", annotate=True, deg_tol=0.01, emin=None):
    """Kohn-Sham level diagram at one k-point: one column per spin; solid bars occupied, dashed
    empty; degenerate levels drawn side by side. Periodic codes: grey regions are the continua
    beyond the levels shown."""
    import matplotlib.patheffects as pe

    info = level_table(ev, n_below, n_above, kpoint, reference, deg_tol, emin)
    nspin = ev.nspin
    width, gap, sub = 0.8, 0.95, 0.10
    ys = [g["E_minus_ref_eV"] for g in info["groups"]]
    lo_all, hi_all = min(ys), max(ys)
    span = max(hi_all - lo_all, 0.5)
    min_sep = 0.05 * span
    halo = [pe.withStroke(linewidth=2.5, foreground="white")]
    label_top, label_bottom = hi_all, lo_all
    for s in range(nspin):
        gs = [g for g in info["groups"] if g["spin"] == s]
        x0 = s * (width + gap)
        col = (style.SPIN_UP if s == 0 else style.SPIN_DOWN) if nspin == 2 else style.INK
        for g in gs:
            y, n = g["E_minus_ref_eV"], g["degeneracy"]
            w = (width - (n - 1) * sub) / n
            for i in range(n):
                filled = i < g["occupied"]
                xa = x0 + i * (w + sub)
                # occupied: thick solid bar; empty: thin bar, lighter
                ax.plot([xa, xa + w], [y, y], color=col, lw=2.6 if filled else 1.4, alpha=1.0 if filled else 0.55,
                        solid_capstyle="butt", zorder=3)
        if annotate and gs:
            ys_g = [g["E_minus_ref_eV"] for g in gs]
            yt = spread_labels(ys_g, min_sep)
            for g, y, t in zip(gs, ys_g, yt):
                lab = _fmt_e(y) + (f"  (\u00d7{g['degeneracy']})" if g["degeneracy"] > 1 else "")
                ax.annotate(lab, xy=(x0 + width, y), xytext=(x0 + width + 0.08, t), va="center", ha="left",
                            fontsize="x-small", color=style.MUTED, path_effects=halo, zorder=4,
                            arrowprops=dict(arrowstyle="-", lw=0.4, color=style.FAINT, shrinkA=0, shrinkB=1)
                            if abs(t - y) > 0.2 * min_sep else None)
            label_top, label_bottom = max(label_top, yt.max()), min(label_bottom, yt.min())
        if nspin == 2:
            ax.text(x0 + width / 2, 1.01, "spin up" if s == 0 else "spin down", transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", color=col, fontsize="small")
    lo_all, hi_all = min(lo_all, label_bottom), max(hi_all, label_top)
    pad = 0.12 * span
    if not ev.molecular:
        ax.axhspan(lo_all - 10 * span, lo_all - pad / 2, color=style.FILL, alpha=0.5, lw=0, zorder=0)
        ax.axhspan(hi_all + pad / 2, hi_all + 10 * span, color=style.FILL, alpha=0.5, lw=0, zorder=0)
    ax.set_ylim(lo_all - pad, hi_all + pad)
    ax.set_xlim(-0.25, nspin * (width + gap) - gap + 0.95)
    ax.set_xticks([])
    ax.tick_params(axis="x", which="both", bottom=False, top=False)
    for side in ("top", "bottom"):
        ax.spines[side].set_visible(False)
    name = info["reference"] if info["reference"] != "user" else "E_\\mathrm{ref}"
    ax.set_ylabel(style.energy_label(name))
    ax.axhline(0, color=style.FAINT, lw=0.6, ls=(0, (4, 3)), zorder=1)
    return info


def spectrum(ax, x, y, sticks=None, xlabel="Wavenumber (cm$^{-1}$)", ylabel="Intensity (arb. units)",
             color=None, label=None, invert_x=False, normalise=True):
    y = np.asarray(y, float)
    scale = y.max() if (normalise and y.max() > 0) else 1.0
    c = color or style.BLUE
    ax.plot(x, y / scale, color=c, label=label)
    ax.fill_between(x, 0, y / scale, color=c, alpha=0.12, lw=0)
    if sticks is not None:
        sx, sy = np.asarray(sticks[0]), np.asarray(sticks[1], float)
        if sy.max() > 0:
            ax.vlines(sx, 0, sy / sy.max() * 0.25, color=style.INK, lw=0.6, alpha=0.8)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel if not normalise else "Intensity (normalised)")
    ax.set_ylim(bottom=0)
    if invert_x:
        ax.invert_xaxis()


def group_degenerate(freqs, values, tol=0.5):
    """Merge modes within tol (cm^-1): [(mean frequency, summed intensity, multiplicity)], sorted by frequency."""
    f = np.asarray(freqs, float)
    v = np.asarray(values, float)
    order = np.argsort(f)
    groups = []
    for i in order:
        if groups and f[i] - groups[-1][0][-1] <= tol:
            groups[-1][0].append(f[i])
            groups[-1][1].append(v[i])
        else:
            groups.append(([f[i]], [v[i]]))
    return [(float(np.mean(a)), float(np.sum(b)), len(a)) for a, b in groups]


def vib_panel(ax, x, freqs, values, fwhm, color, ylabel, n_labels=6, deg_tol=0.5):
    """Lorentzian-broadened stick spectrum normalised to its maximum, sticks at the bottom, strongest bands
    labelled. Degenerate modes (within deg_tol cm^-1) are one band: summed stick, one label 'f (xN)'."""
    from .vibrations import lorentzian_spectrum as lorentzian

    y = lorentzian(freqs, values, x, fwhm)
    top = y.max() if y.max() > 0 else 1.0
    ax.fill_between(x, 0, y / top, color=color, alpha=0.15, lw=0)
    ax.plot(x, y / top, color=color)
    bands = group_degenerate(freqs, values, deg_tol)
    bf = np.array([b[0] for b in bands])
    bv = np.array([b[1] for b in bands])
    if bv.max() > 0:
        ax.vlines(bf, 0, bv / bv.max() * 0.18, color=style.INK, lw=0.6, alpha=0.7)
    ax.set_ylabel(ylabel)
    ax.set_ylim(0, 1.22)
    ax.set_yticks([0, 0.5, 1])
    order = np.argsort(bv)[::-1][:n_labels]
    order = [i for i in order if bv[i] > 0.02 * bv.max() and x[0] <= bf[i] <= x[-1]]
    if order:
        peak_y = [np.interp(bf[i], x, y / top) for i in order]
        xs = spread_labels([bf[i] for i in order], 0.07 * (x[-1] - x[0]))
        # keep the (centred) labels inside the axes: about 5 % of the range on each side
        xs = np.clip(xs, x[0] + 0.05 * (x[-1] - x[0]), x[-1] - 0.05 * (x[-1] - x[0]))
        for i, py, xl in zip(order, peak_y, xs):
            mult = bands[i][2]
            ax.annotate(f"{bf[i]:.0f}" + (f" (\u00d7{mult})" if mult > 1 else ""), xy=(bf[i], py),
                        xytext=(xl, min(py + 0.12, 1.12)), ha="center", va="bottom", fontsize="x-small",
                        color=style.MUTED,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color=style.FAINT, shrinkA=0, shrinkB=1))
    return y
