#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed May 10 09:20:06 2023

@author: marco

Elastic moduli from the TOTAL ELASTIC MODULI block of a VASP OUTCAR (IBRION = 6, ISIF >= 3).

    python ElasticProperties.py [OUTCAR] [--outdir DIR] [--json elastic.json] [--directional]

Writes Cij.csv (GPa) and output.csv (Voigt, Reuss and Hill bulk and shear moduli in GPa,
isotropic Poisson ratio). --directional also makes the directional Young's modulus,
linear compressibility and shear modulus maps; see the caveat printed with them.
"""

import argparse
import numpy as np
import sys
import pandas as pd
import os
from pathlib import Path

from .. import style
from ..provenance import add_json_argument, write_provenance, write_summary
TOOL_ID = "elastic_properties"

def get_elastic_tensor(filename):
    ''' Reads the elastic tensor from the OUTCAR. 
    Args:
        filename : the name of the vasp OUTCAR
    Returns:
        elastic_tensor : 6x6 tensor of the elastic moduli
    '''
    f = open(filename,"r")
    lines = f.readlines()
    f.close()
    copy = False
    elastic_tensor = []
    for line in lines:
        inp = line.split()
        if inp == []:
            continue 
        if len(inp) < 4 or len(inp) > 7:
            continue
        if len(inp) == 4 and inp[0] == 'TOTAL':
            copy = True
        if copy:
            if len(inp) == 7 and len(inp[0]) == 2:
                elastic_tensor.append(inp[1:])
    return np.asarray(elastic_tensor).astype(float)


# Voigt index of each Cartesian pair: xx yy zz yz xz xy -> 0..5 (symmetric pairs share an index)
VOIGT_INDEX = {"XX": 0, "YY": 1, "ZZ": 2, "YZ": 3, "ZY": 3, "XZ": 4, "ZX": 4, "XY": 5, "YX": 5}


def read_elastic_tensor_voigt(filename):
    """Elastic tensor in Voigt order (xx, yy, zz, yz, xz, xy), in the units of the file.

    The component order is taken from the file itself: the column labels of the
    'Direction' line under 'TOTAL ELASTIC MODULI' and the label at the start of each row.
    Returns (tensor, labels_in_file_order).
    """
    with open(filename) as f:
        lines = f.readlines()
    start = max((i for i, l in enumerate(lines) if l.split()[:3] == ["TOTAL", "ELASTIC", "MODULI"]), default=None)
    if start is None:
        raise ValueError(f"no 'TOTAL ELASTIC MODULI' block in {filename}")
    cols, rows, data = None, [], []
    for line in lines[start + 1:]:
        inp = line.split()
        if not inp or set(line.strip()) == {"-"}:
            if data and len(data) == 6:
                break
            continue
        if inp[0] == "Direction":
            cols = inp[1:]
        elif len(inp) == 7 and inp[0] in VOIGT_INDEX:
            rows.append(inp[0])
            data.append([float(x) for x in inp[1:]])
        if len(data) == 6:
            break
    if cols is None or len(data) != 6:
        raise ValueError(f"could not read the 6x6 TOTAL ELASTIC MODULI block with its 'Direction' header in {filename}")
    ri = [VOIGT_INDEX[r] for r in rows]
    ci = [VOIGT_INDEX[c] for c in cols]
    if sorted(ri) != list(range(6)) or sorted(ci) != list(range(6)):
        raise ValueError(f"unexpected component labels: rows {rows}, columns {cols}")
    C = np.zeros((6, 6))
    C[np.ix_(ri, ci)] = np.asarray(data)
    return C, cols




def VoigtMat():
    a = np.asarray([[0, 5, 4], [5, 1, 3], [4, 3, 2]])
    return a
def SVoigtCoeff(p,q):
    return 1/(np.ceil((p+1.)/3.)*np.ceil((q+1.)/3.))
def Smat(SVoigt):
    VM = VoigtMat()
    SM = np.zeros(shape=(3,3,3,3))
    for i in 0,1,2:
        for j in 0,1,2:
            for k in 0,1,2:
                for l in 0,1,2:
                    SM[i,j,k,l] = SVoigtCoeff(VM[i, j], VM[k, l]) \
                    *SVoigt[VM[i, j], VM[k, l]]
    return SM
def dirVector(theta,phi):
    a =  [np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi), np.cos(theta)]
    return a
    
def dirVector2(theta,phi,chi):
    a = [ np.cos(theta)*np.cos(phi)*np.cos(chi) - np.sin(phi)*np.sin(chi), \
    np.cos(theta)*np.sin(phi)*np.cos(chi) + \
    np.cos(phi)*np.sin(chi), - np.sin(theta)*np.cos(chi)]
    return a
def YoungModulus(theta,phi,Sij):
    a = dirVector(theta, phi)
    denom = 0
    SM = Smat(Sij)
    for i in 0,1,2:
        for j in 0,1,2:
            for k in 0,1,2:
                for l in 0,1,2:
                    denom = denom + a[i]*a[j]*a[k]*a[l]*SM[i,j,k,l]
    mod = 1/denom
    return mod

def ShearModulus(theta,phi,chi,Sij):
    a = dirVector(theta, phi)
    b = dirVector2(theta,phi,chi)
    denom = 0
    SM = Smat(Sij)
    for i in 0,1,2:
        for j in 0,1,2:
            for k in 0,1,2:
                for l in 0,1,2:
                    denom = denom + a[i]*b[j]*a[k]*b[l]*SM[i,j,k,l]
    mod = 1/(4*denom)
    return mod
def linearCompressibility(theta, phi, Sij):
    a = dirVector(theta, phi)
    comp = 0
    SM = Smat(Sij)
    for i in 0,1,2:
        for j in 0,1,2:
            for k in 0,1,2:
                    comp = comp + a[i]*a[j]*SM[i,j,k,k]
    return comp
def moduli(Cij):
    """Voigt, Reuss and Hill bulk and shear moduli and the isotropic Poisson ratio.

    Cij: 6x6 stiffness matrix. Returns a dict in the units of Cij.
    """
    Sij = np.linalg.inv(Cij)

    Kv = ((Cij[0,0] + Cij[1,1] + Cij[2,2]) + 2 * (Cij[0,1] + Cij[1,2] + Cij[2,0])) / 9

    Kr = 1/((Sij[0,0] + Sij[1,1] + Sij[2,2]) + 2 * (Sij[0,1] + Sij[1,2] + Sij[2,0]))

    # Voigt shear modulus (Hill 1952). Before stage 2A the first two sums carried a factor 4,
    # which gave G_V = 110 GPa for an isotropic tensor with G = 50 GPa (tests/test_elastic_moduli.py).
    Gv = ((Cij[0,0] + Cij[1,1] + Cij[2,2]) - (Cij[0,1] + Cij[1,2] + Cij[2,0]) + 3 * (Cij[3,3] + Cij[4,4] + Cij[5,5]))/15

    Gr = 15 / (4 * (Sij[0,0] + Sij[1,1] + Sij[2,2]) - 4 * (Sij[0,1] + Sij[1,2] + Sij[2,0]) + 3 * (Sij[3,3] + Sij[4,4] + Sij[5,5]))

    Kvrh = (Kv + Kr)/2

    Gvrh = (Gv + Gr)/2

    mu = (3 * Kvrh - 2 * Gvrh) / (6 * Kvrh + 2 * Gvrh )

    return {'Voigt bulk modulus': Kv, 'Reuss bulk modulus ': Kr, 'Voigt shear modulus': Gv,
            'Reuss shear modulus': Gr, 'Voigt-Reuss-Hill bulk modulus': Kvrh,
            'Voigt-Reuss-Hill shear modulus': Gvrh, 'Isotropic Poisson ratio': mu}


def directional_maps(Sij, n_theta=91, n_phi=181):
    """E(theta, phi) and linear compressibility beta(theta, phi) on theta in [0, pi], phi in [0, 2 pi];
    shear modulus G(theta, phi, chi) for chi = 0, pi/4, pi/2, 3pi/4. Units follow Sij (1/GPa -> GPa)."""
    theta = np.linspace(0, np.pi, n_theta)
    phi = np.linspace(0, 2 * np.pi, n_phi)
    P, T = np.meshgrid(phi, theta)
    E = YoungModulus(T, P, Sij)
    beta = linearCompressibility(T, P, Sij)
    G = {chi: ShearModulus(T, P, chi, Sij) for chi in (0, np.pi / 4, np.pi / 2, 3 * np.pi / 4)}
    return theta, phi, E, beta, G


def _angle_axes(ax):
    ax.set_xticks(np.arange(0, 2 * np.pi + 1e-9, np.pi / 2), ["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    ax.set_yticks(np.arange(0, np.pi + 1e-9, np.pi / 4), ["0", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$"])
    ax.set_xlabel(r"Azimuth $\phi$")
    ax.set_ylabel(r"Polar angle $\theta$")
    ax.tick_params(which="minor", left=False, right=False, bottom=False, top=False)


def _map(ax, phi, theta, Z, cbar_label, fig):
    pcm = ax.pcolormesh(phi, theta, Z, shading="gouraud", cmap="cividis")
    if np.ptp(Z) > 1e-9 * max(1.0, abs(Z).max()):
        levels = np.linspace(Z.min(), Z.max(), 8)[1:-1]  # avoid contours on flat extrema
        cs = ax.contour(phi, theta, Z, levels=levels, colors="white", linewidths=0.5, alpha=0.8)
        ax.clabel(cs, fmt="%.3g", fontsize="xx-small")
    cb = fig.colorbar(pcm, ax=ax, pad=0.02)
    cb.set_label(cbar_label)
    _angle_axes(ax)
    return pcm


def directional_plots(Sij, outdir, style_choice="editorial", argv=None, inputs=()):
    """Directional maps (unreachable after sys.exit in the original script).

    Sij must be in Voigt order (xx, yy, zz, yz, xz, xy) in 1/GPa, as returned by
    read_elastic_tensor_voigt and inverted in main().
    """
    theta, phi, E, beta, G = directional_maps(Sij)
    outdir = Path(outdir)
    caveats = ["Directional quantities from the single-crystal compliance S = C^-1 in Voigt order, with the direction "
               "n = (sin(theta) cos(phi), sin(theta) sin(phi), cos(theta)) in the Cartesian frame of the OUTCAR.",
               "Shear modulus G(n, m) for shear plane normal n and shear direction m rotated by chi about n.",
               "Linear compressibility beta(n) = S_ijkk n_i n_j, in 1/TPa."]
    out = []
    for name, stem in style.variants(style_choice, outdir / "YoungsModulus"):
        with style.use(name):
            fig, ax = style.figure("single", aspect=0.62)
            _map(ax, phi, theta, E, r"Young's modulus $E$ (GPa)", fig)
            ax.set_title(f"min {E.min():.1f}, max {E.max():.1f} GPa", loc="left", fontsize="x-small", color=style.MUTED)
            out += style.save(fig, stem, TOOL_ID, __file__, argv, inputs, caveats)
    for name, stem in style.variants(style_choice, outdir / "LinearCompress"):
        with style.use(name):
            fig, ax = style.figure("single", aspect=0.62)
            _map(ax, phi, theta, beta * 1000, r"Linear compressibility $\beta$ (TPa$^{-1}$)", fig)
            out += style.save(fig, stem, TOOL_ID, __file__, argv, inputs, caveats)
    for name, stem in style.variants(style_choice, outdir / "ShearModulus"):
        with style.use(name):
            fig, axes = style.figure("double", aspect=0.55, nrows=2, ncols=2, sharex=True, sharey=True)
            for ax, (chi, Z), lab in zip(axes.flat, G.items(), "abcd"):
                _map(ax, phi, theta, Z, r"$G$ (GPa)", fig)
                ax.set_title(rf"({lab}) $\chi$ = {chi / np.pi:.2g}$\pi$", loc="left", fontsize="small")
            for ax in axes[0]:
                ax.set_xlabel("")
            for ax in axes[:, 1]:
                ax.set_ylabel("")
            out += style.save(fig, stem, TOOL_ID, __file__, argv, inputs, caveats)
    return out


# ----------------------------------------------------------------------------- any periodic code: stress-strain


def voigt_strain(cell_ref, cell):
    """Small-strain Voigt vector (exx, eyy, ezz, 2eyz, 2exz, 2exy) taking cell_ref to cell (rows = lattice vectors)."""
    D = (np.linalg.solve(np.asarray(cell_ref, float), np.asarray(cell, float))).T - np.eye(3)
    e = 0.5 * (D + D.T)
    return np.array([e[0, 0], e[1, 1], e[2, 2], 2 * e[1, 2], 2 * e[0, 2], 2 * e[0, 1]])


def fit_stiffness(strains, stresses):
    """Least-squares C (6x6, units of the stresses) from sigma_i = C e_i; needs >= 6 independent strains.
    Returns (C symmetrised, relative asymmetry of the raw fit, rms residual)."""
    E = np.asarray(strains, float)   # [n, 6]
    S = np.asarray(stresses, float)  # [n, 6]
    if np.linalg.matrix_rank(E) < 6:
        raise ValueError("the strains do not span all six Voigt components (need at least 6 independent strains)")
    X, *_ = np.linalg.lstsq(E, S, rcond=None)  # S = E X  ->  C = X^T
    C = X.T
    Cs = 0.5 * (C + C.T)
    asym = float(np.abs(C - C.T).max() / max(np.abs(Cs).max(), 1e-30))
    rms = float(np.sqrt(np.mean((E @ Cs.T - S) ** 2)))
    return Cs, asym, rms


def make_strained_cells(atoms, delta=0.01):
    """+-delta for each of the six Voigt strains (engineering shear 2e = delta); atoms scaled with the cell."""
    out = []
    for i in range(6):
        for sgn in (+1, -1):
            v = np.zeros(6)
            v[i] = sgn * delta
            e = np.array([[v[0], v[5] / 2, v[4] / 2], [v[5] / 2, v[1], v[3] / 2], [v[4] / 2, v[3] / 2, v[2]]])
            a = atoms.copy()
            a.set_cell(np.asarray(atoms.cell) @ (np.eye(3) + e).T, scale_atoms=True)
            out.append((f"strain_{i + 1}_{'p' if sgn > 0 else 'm'}", v, a))
    return out


def stiffness_from_outputs(reference, strained, code=None):
    """C (GPa) from a reference output and strained outputs of any periodic code the library reads
    (VASP OUTCAR/vasprun.xml, QE pw.x with tstress, SIESTA .out). The reference stress is subtracted."""
    from .. import io as cio

    s0, a0 = cio.read_stress(reference, code)
    E, S = [], []
    for f in strained:
        s, a = cio.read_stress(f, code)
        E.append(voigt_strain(a0.cell, a.cell))
        S.append(s - s0)
    return fit_stiffness(E, S) + (np.array(E), np.array(S))


ASSUMPTIONS = [
    "The TOTAL ELASTIC MODULI block of OUTCAR is in kBar; Cij = value / 10 gives GPa.",
    "Voigt-Reuss-Hill averages of a single-crystal tensor; the Poisson ratio is the isotropic one from K_VRH and G_VRH.",
    "The tensor is reordered to Voigt order (xx, yy, zz, yz, xz, xy) using the component labels printed in the OUTCAR block.",
]
KEYS = {'Voigt bulk modulus': 'K_Voigt_GPa', 'Reuss bulk modulus ': 'K_Reuss_GPa', 'Voigt shear modulus': 'G_Voigt_GPa',
        'Reuss shear modulus': 'G_Reuss_GPa', 'Voigt-Reuss-Hill bulk modulus': 'K_VRH_GPa',
        'Voigt-Reuss-Hill shear modulus': 'G_VRH_GPa', 'Isotropic Poisson ratio': 'poisson_ratio_isotropic'}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("outcar", nargs="?", default="OUTCAR",
                   help="VASP OUTCAR with TOTAL ELASTIC MODULI (IBRION = 6); for other codes use --from-stress")
    p.add_argument("--from-stress", nargs="+", metavar=("REFERENCE", "STRAINED"),
                   help="any periodic code: reference output then >= 6 strained outputs (VASP, QE pw.x with "
                        "tstress, SIESTA .out, CP2K output with STRESS_TENSOR (one run per folder, cell from its "
                        ".inp), ABINIT .abo, CASTEP .castep, FHI-aims output); C is fitted to sigma = C e")
    p.add_argument("--make-strains", metavar="STRUCTURE",
                   help="write +-delta strained cells of STRUCTURE for --code (then run them and use --from-stress)")
    p.add_argument("--delta", type=float, default=0.01, help="strain amplitude for --make-strains (default 0.01)")
    p.add_argument("--code", choices=["vasp", "qe", "siesta", "cp2k", "fhi-aims", "abinit", "castep"], default=None,
                   help="code of the outputs / of the strained inputs")
    p.add_argument("--outdir", help="where to write Cij.csv and output.csv (default: the OUTCAR's directory, as before)")
    p.add_argument("--directional", action="store_true",
                   help="also make the directional Young's modulus, linear compressibility and shear maps")
    p.add_argument("--show", action="store_true", help="open the directional maps in a window")
    p.add_argument("--style", choices=[*style.STYLES, "both"], default="editorial", help="figure style of the maps")
    add_json_argument(p)
    a = p.parse_args(argv)
    from .. import io as cio
    a.code = a.code or cio.default_code(cio.STRESS_CODES)
    if a.make_strains:
        from ..structures import read_structure, write_structure

        if not a.code:
            p.error("--make-strains needs --code")
        base = read_structure(a.make_strains)
        outdir = Path(a.outdir or ".")
        outdir.mkdir(parents=True, exist_ok=True)
        from ..structures import FILE_EXT

        ext = FILE_EXT[a.code]
        for name, v, at in make_strained_cells(base, a.delta):
            f = outdir / (f"{name}.{ext}" if a.code != "vasp" else f"POSCAR_{name}")
            write_structure(at, f, a.code)
            print(f"{f}: Voigt strain {np.round(v, 6).tolist()}")
        print("Run each with fixed cell (relax ions only, stress printed), then: --from-stress REFERENCE STRAINED...")
        return 0
    if a.from_stress:
        if len(a.from_stress) < 7:
            p.error("--from-stress needs the reference and at least 6 strained outputs")
        Cij, asym, rms, E_, S_ = stiffness_from_outputs(a.from_stress[0], a.from_stress[1:], a.code)
        source_inputs = list(a.from_stress)
        outdir = Path(a.outdir) if a.outdir else Path(a.from_stress[0]).resolve().parent
        print(f"Fitted C from {len(E_)} strained runs: asymmetry of the raw fit {asym:.2%}, rms residual {rms:.3g} GPa")
        fit_note = (f"C fitted by least squares to sigma = C e over {len(E_)} strained runs (a fit, not a direct "
                    f"reading): raw asymmetry {asym:.2%}, rms residual {rms:.3g} GPa; reference stress subtracted.")
    else:
        outdir = Path(a.outdir) if a.outdir else Path(a.outcar).resolve().parent
        source_inputs = [a.outcar]
        fit_note = None
    outdir.mkdir(parents=True, exist_ok=True)

    if not a.from_stress:
        elastic_tensor, file_order = read_elastic_tensor_voigt(a.outcar)
        print(f"Component order in {a.outcar}: {' '.join(file_order)}; reordered to Voigt order xx yy zz yz xz xy")
        Cij = elastic_tensor/10

    voigt_labels = ["xx", "yy", "zz", "yz", "xz", "xy"]
    df = pd.DataFrame(Cij, index=voigt_labels, columns=voigt_labels)
    df.to_csv(outdir / 'Cij.csv', index_label="C_ij (GPa)")
    write_provenance(outdir / 'Cij.csv', TOOL_ID, __file__, argv, source_inputs)

    m = moduli(Cij)
    df2 = pd.DataFrame(list(m.values()), index=list(m.keys()))
    df2.to_csv(outdir / 'output.csv')
    write_provenance(outdir / 'output.csv', TOOL_ID, __file__, argv, source_inputs)

    print(outdir, df)
    print(df2)

    outputs = [outdir / 'Cij.csv', outdir / 'output.csv']
    if a.directional:
        import matplotlib
        if not a.show:
            matplotlib.use("Agg")
        outputs += directional_plots(np.linalg.inv(Cij), outdir, a.style, argv, source_inputs)
        if a.show:
            import matplotlib.pyplot as plt
            plt.show()

    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__,
                      results={**{KEYS[k]: v for k, v in m.items()}, "Cij_GPa": Cij},
                      inputs=source_inputs, argv=argv, outputs=outputs,
                      assumptions=(ASSUMPTIONS[1:] + [fit_note, "Stress from the outputs as read by ASE (VASP, QE) or ASE's "
                                   "SIESTA output reader; tensile positive."]) if fit_note else ASSUMPTIONS)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
