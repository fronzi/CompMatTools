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


def bilayer_info(filename='CONTCAR', cut=0.9):
    """Returns (vacuum, bilayer thickness, interlayer distance), in Angstrom."""
    structure = pymatgen.core.Structure.from_file(filename)
    km = KMeans(n_clusters=2, random_state=None)

    lines = open(filename).readlines()
    c_axis = lines[4].split()
    lattice_parameter = lines[1].split()
    split_coords = [line.split() for line in lines[8:8+structure.num_sites]]
    z_coords = list()
    for coord in split_coords:
        z_coord = float(coord[2])
        if z_coord > cut:
            z_coord -= 1
        z_coords.append(z_coord)
    max_height = max([z_height for z_height in z_coords])
    min_height = min([z_height for z_height in z_coords])
    spacing = ((1.0 + min_height) - max_height) * abs(float(c_axis[2]))\
        * float(lattice_parameter[0])

    slab = abs(float(c_axis[2]))* float(lattice_parameter[0]) - spacing

    km.fit(np.array(z_coords).reshape(-1,1))
    dists = euclidean_distances(km.cluster_centers_)

    InterlayerDistance = abs(float(c_axis[2]))* float(lattice_parameter[0])*abs(dists[1]-dists[0])
    return spacing, slab, InterlayerDistance[0]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("contcar", nargs="?", default="CONTCAR")
    p.add_argument("--cut", type=float, default=0.9, help="fractional z above which atoms are wrapped down (default 0.9)")
    a = p.parse_args(argv)
    spacing, slab, interlayer = bilayer_info(a.contcar, a.cut)
    print('Vacuum',spacing)
    print('Double layer thickness',slab)
    print('Interlayer distance',interlayer)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
