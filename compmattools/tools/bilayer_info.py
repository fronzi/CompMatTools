#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Mar 14 15:03:41 2022

@author: marco

Vacuum thickness, bilayer thickness and interlayer distance of a bilayer slab.

    python get_bilayer_info.py [CONTCAR] [--cut 0.9]

The z coordinates are split into two layers with k-means; the interlayer distance is the
separation of the two cluster centres. Fractional z above --cut are wrapped down by 1.
"""

import argparse

import numpy as np
import pymatgen.core
from sklearn.cluster import KMeans
from sklearn.metrics.pairwise import euclidean_distances


def bilayer_info(filename='CONTCAR', cut=0.9, fmt=None):
    """Returns (vacuum, bilayer thickness, interlayer distance), in Angstrom, for a slab with c along z.

    Any structure file the library reads (POSCAR/CONTCAR, QE, SIESTA, CIF, ...). Fractional z above
    `cut` are wrapped down by 1; the two layers are k-means clusters of z; the interlayer distance is
    the separation of the cluster centres."""
    from ..structures import read_structure

    atoms = read_structure(filename, fmt)
    if atoms.cell.rank != 3:
        raise ValueError("needs a periodic slab with a cell")
    km = KMeans(n_clusters=2, random_state=None)
    c_z = abs(float(atoms.cell[2, 2]))  # the original used the z component of c times the scale factor
    z_coords = [z - 1 if z > cut else z for z in atoms.get_scaled_positions(wrap=False)[:, 2]]
    max_height = max(z_coords)
    min_height = min(z_coords)
    spacing = ((1.0 + min_height) - max_height) * c_z

    slab = c_z - spacing

    km.fit(np.array(z_coords).reshape(-1,1))
    dists = euclidean_distances(km.cluster_centers_)

    InterlayerDistance = c_z*abs(dists[1]-dists[0])
    return spacing, slab, InterlayerDistance[0]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("contcar", nargs="?", default="CONTCAR", help="slab structure, any supported format (default CONTCAR)")
    p.add_argument("--format", dest="in_format", help="input format (ASE name); default: guessed")
    p.add_argument("--cut", type=float, default=0.9, help="fractional z above which atoms are wrapped down (default 0.9)")
    a = p.parse_args(argv)
    spacing, slab, interlayer = bilayer_info(a.contcar, a.cut, a.in_format)
    print('Vacuum',spacing)
    print('Double layer thickness',slab)
    print('Interlayer distance',interlayer)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
