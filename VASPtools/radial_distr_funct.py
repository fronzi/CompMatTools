#!/usr/bin/env python
# -*- coding=utf-8 -*-
"""
script aStruc
----------------
The goal of this script is to calculate all angles and all bonds from a vasprun.xml or POSCAR/CONTCAR file.

Bond-length histograms are Gaussian-broadened counts of interatomic distances per element
pair (not a normalised radial distribution function g(r)). Distances use the minimum-image
convention. Bond-angle histograms are for ligand-centre-ligand triplets within a cutoff.

    python radial_distr_funct.py CONTCAR [--xmin 0.9 --xmax 2.0 --sigma 0.05]
    python radial_distr_funct.py CONTCAR --angles --central Au --ligand Au --cutoff 3.0
"""

from __future__ import print_function, division

import argparse
import os
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm
from pymatgen.core import Element, Structure
import matplotlib.pyplot as plt

try:
    from compmattools import style
    from compmattools.provenance import write_provenance
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import style
    from compmattools.provenance import write_provenance

TOOL_ID = "bond_angle_histograms"


def anaStruct(poscar, calcDistance=True, calcAngle=True, plot=True, sigma=.05, npts=500, xmin=.9, xmax=2.,
              amin=80., amax=100., cutoff=3.0, centralAtom="Au", ligandAtom="Au", asigma=.5, anpts=200,
              outdir=".", show=False, argv=None, style_choice="editorial"):
    """ main program """

    # load data
    if not os.path.exists(poscar):
        raise FileNotFoundError("file %s does not exist" % poscar)
    print("Read file ", poscar)
    struct = Structure.from_file(poscar)
    outdir = Path(outdir)

    # distance analysis
    if calcDistance:
        x, data = getDistances(struct, sigma, npts, xmin, xmax, outfile=outdir / "anaDistances.dat")
        write_provenance(outdir / "anaDistances.dat", TOOL_ID, __file__, argv, [poscar])

        if plot:
            caveats = [f"Sum of normalised Gaussians (sigma = {sigma} A) at each interatomic distance <= {xmax} A, "
                       "per element pair; units are pairs per Angstrom. Not a radial distribution function g(r).",
                       "Minimum-image distances: pairs beyond half the cell length are missed in small cells."]
            for name, stem in style.variants(style_choice, outdir / "anaDistances"):
                with style.use(name):
                    fig, ax = style.figure("single", aspect=0.7)
                    for bond, h in data.items():
                        ax.plot(x, h, label=bond)
                    ax.set_xlabel(r"Interatomic distance ($\mathrm{\AA}$)")
                    ax.set_ylabel(r"Pairs per $\mathrm{\AA}$ (broadened)")
                    ax.set_xlim(xmin, xmax)
                    ax.set_ylim(bottom=0)
                    ax.legend(loc="upper left")
                    style.save(fig, stem, TOOL_ID, __file__, argv, [poscar], caveats)
            if show:
                plt.show()

    # angle analysis
    if calcAngle:
        x, h = getAngles(struct, asigma, anpts, amin, amax, cutoff, centralAtom, ligandAtom,
                         outfile=outdir / "anaAngles.dat")
        write_provenance(outdir / "anaAngles.dat", TOOL_ID, __file__, argv, [poscar])

        if plot:
            caveats = [f"{ligandAtom}-{centralAtom}-{ligandAtom} angles for ligands within {cutoff} A of each central atom, "
                       f"broadened with Gaussians of sigma = {asigma} degrees; units are angles per degree."]
            for name, stem in style.variants(style_choice, outdir / "anaAngles"):
                with style.use(name):
                    fig, ax = style.figure("single", aspect=0.7)
                    ax.plot(x, h, color=style.INK)
                    ax.fill_between(x, 0, h, color=style.FILL, lw=0)
                    ax.set_xlabel("Bond angle (degrees)")
                    ax.set_ylabel("Angles per degree (broadened)")
                    ax.set_xlim(amin, amax)
                    ax.set_ylim(bottom=0)
                    ax.set_title(f"{ligandAtom}–{centralAtom}–{ligandAtom}, cutoff {cutoff} Å", loc="left",
                                 fontsize="small", color=style.MUTED)
                    style.save(fig, stem, TOOL_ID, __file__, argv, [poscar], caveats)
            if show:
                plt.show()


def getAngles(struct, sigma, npts, amin, amax, cutoff, centralAtom, ligandAtom, outfile="anaAngles.dat"):
    """ compute all angles  """

    # info
    print("\nBending angles analyses :")
    print("-------------------------")
    print("Central atom : %s" % centralAtom)
    print("Ligand atom  : %s" % ligandAtom)
    print("cutoff       : %f" % cutoff)

    # central sites
    central_sites = [site for site in struct
                     if site.specie == Element(centralAtom)]

    # x values for histogram
    aval = np.linspace(amin, amax, npts)

    # data
    data = np.zeros(npts)

    print("\nCoordinence")
    for csite in central_sites:
        # pymatgen returns Neighbor objects (older versions returned (site, distance) tuples)
        neighbors = [(nb, nb.nn_distance) for nb in struct.get_neighbors(csite, cutoff)
                     if nb.specie == Element(ligandAtom)]
        iat = struct.index(csite)
        print("%5s(%2d)  : %d" % (csite.specie.symbol, iat, len(neighbors)))

        #neighbors.append((distance, xij))

        # compute bending angles and build histogram
        for i in range(len(neighbors)):
            isite, di = neighbors[i]
            xic = isite.coords - csite.coords
            for j in range(i + 1, len(neighbors)):
                jsite, dj = neighbors[j]
                xjc = jsite.coords - csite.coords
                scal = np.dot(xic, xjc) / di / dj
                if np.fabs(scal) > 1.:
                    print("Dot product error : %f" % scal)
                    raise ValueError
                angle = np.degrees(np.arccos(scal))

                # add a gaussian function
                data += norm.pdf(aval, loc=angle, scale=sigma)

    # print data
    line = "# structural analysis\n"
    line += "# column 1 : angle (degree)\n"
    line += "# column 2 : histogram of angle %s-%s-%s\n" % (ligandAtom, centralAtom, ligandAtom)
    for a, h in zip(aval, data):
        line += "%12.4f %12.4f\n" % (a, h)

    print("\n=> Print file %s\n" % outfile)
    with open(outfile, "w") as f:
        f.write(line)

    return aval, data


def getDistances(struct, sigma, npts, xmin, xmax, outfile="anaDistances.dat"):
    """ compute all distances """

    # system composition
    atomTypes = [e.symbol for e in struct.composition.elements]
    NAtomsType = len(struct.composition.elements)

    print("\nBond length analyses :")
    print("----------------------")
    print("Atoms   : ", " ; ".join(atomTypes))
    print("N atoms : ", NAtomsType)

    # bond types
    bondsList = list()
    for ityp in range(NAtomsType):
        for jtyp in range(ityp, NAtomsType):
            if atomTypes[ityp] > atomTypes[jtyp]:
                bondsList.append(atomTypes[ityp] + "-" + atomTypes[jtyp])
            else:
                bondsList.append(atomTypes[jtyp] + "-" + atomTypes[ityp])

    NBondsType = len(bondsList)
    print("N bonds : ", (NBondsType))
    print("Bonds   : " + " ; ".join(bondsList))

    # x values for histogram
    xval = np.linspace(xmin, xmax, npts)

    # histogram
    data = dict()

    # compute all distances
    Natoms = len(struct)

    for iat in range(Natoms):
        for jat in range(iat + 1, Natoms):

            # compute the cartesian coordinate and the distance
            distance = struct.get_distance(iat, jat)

            # xmax act as a cutoff
            if distance > xmax:
                continue
            # select the relevant bond
            if struct[iat].specie.symbol > struct[jat].specie.symbol:
                selectedBond = struct[iat].specie.symbol + "-" + struct[jat].specie.symbol
            else:
                selectedBond = struct[jat].specie.symbol + "-" + struct[iat].specie.symbol

            # add a gaussian
            if selectedBond in data:
                data[selectedBond] += norm.pdf(xval, loc=distance, scale=sigma)
            else:
                data[selectedBond] = norm.pdf(xval, loc=distance, scale=sigma)

    # print data
    line = "# structural analysis \n"
    line += "# column 1 : x (A)\n"
    for i, bond in enumerate(data.keys()):
        line += "# column %d : bond %s \n" % (i + 2, bond)
    for i, x in enumerate(xval):
        line += "%10.4f" % x
        for key in data.keys():
            line += " %10.4f" % data[key][i]
        line += "\n"

    print("\n=> Print file %s\n" % outfile)
    with open(outfile, "w") as f:
        f.write(line)

    return xval, data


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("poscar", nargs="?", default="CONTCAR.txt",
                   help="POSCAR/CONTCAR or any file pymatgen reads (default CONTCAR.txt, as in the original)")
    p.add_argument("--sigma", type=float, default=.05, help="Gaussian width for distances, Angstrom (default 0.05)")
    p.add_argument("--npts", type=int, default=500)
    p.add_argument("--xmin", type=float, default=.9, help="Angstrom (default 0.9)")
    p.add_argument("--xmax", type=float, default=2., help="distance cutoff and upper plot limit, Angstrom (default 2.0)")
    p.add_argument("--angles", action="store_true", help="also compute the bond-angle histogram")
    p.add_argument("--no-distances", action="store_true", help="skip the bond-length histogram")
    p.add_argument("--central", default="Au", help="central atom for angles (default Au)")
    p.add_argument("--ligand", default="Au", help="ligand atom for angles (default Au)")
    p.add_argument("--cutoff", type=float, default=3.0, help="neighbour cutoff for angles, Angstrom (default 3.0)")
    p.add_argument("--amin", type=float, default=80.)
    p.add_argument("--amax", type=float, default=100.)
    p.add_argument("--asigma", type=float, default=.5, help="Gaussian width for angles, degrees (default 0.5)")
    p.add_argument("--anpts", type=int, default=200)
    p.add_argument("--outdir", default=".", help="where to write the .dat files and figures")
    style.add_arguments(p)
    a = p.parse_args(argv)
    if not a.show:
        import matplotlib
        matplotlib.use("Agg")
    anaStruct(a.poscar, calcDistance=not a.no_distances, calcAngle=a.angles, plot=not a.no_plot,
              sigma=a.sigma, npts=a.npts, xmin=a.xmin, xmax=a.xmax, amin=a.amin, amax=a.amax,
              cutoff=a.cutoff, centralAtom=a.central, ligandAtom=a.ligand, asigma=a.asigma, anpts=a.anpts,
              outdir=a.outdir, show=a.show, argv=argv, style_choice=a.style)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
