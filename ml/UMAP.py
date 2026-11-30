#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Mar 31 10:40:19 2021

@author: Marco

2D UMAP embedding of standardised feature columns, coloured by a discrete class.

    python UMAP.py ALMAP_test.csv [--drop "Unnamed: 0" Bilayer] [--n-features 49] \
        [--target HSE --classes L AL1 AL2 AL3] [--out umap]

Defaults reproduce the original script (file ALMAP_test.csv, first 49 columns after
dropping 'Unnamed: 0' and 'Bilayer', classes L, AL1, AL2, AL3 in column HSE).
"""

import argparse
import sys
from pathlib import Path

import pandas as pd
from sklearn.preprocessing import StandardScaler
import matplotlib.pyplot as plt

try:
    from compmattools import style
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools import style

TOOL_ID = "umap_projection"


def embed(df, n_features=49, seed=42):
    import umap.umap_ as umap

    reducer = umap.UMAP(random_state=seed)
    umap_com = df[df.columns[0:n_features]].values
    scaled_umap_com = StandardScaler().fit_transform(umap_com)
    return reducer.fit_transform(scaled_umap_com)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csv", nargs="?", default="ALMAP_test.csv")
    p.add_argument("--drop", nargs="*", default=["Unnamed: 0", "Bilayer"], help="columns to drop first")
    p.add_argument("--n-features", type=int, default=49, help="use the first N remaining columns as features (default 49)")
    p.add_argument("--target", default="HSE", help="class column for the colours (default HSE)")
    p.add_argument("--classes", nargs="+", default=["L", "AL1", "AL2", "AL3"],
                   help="class labels, mapped to 0, 1, 2, ... in this order")
    p.add_argument("--seed", type=int, default=42, help="UMAP random_state (default 42)")
    p.add_argument("--out", default="umap", help="figure stem (PDF and PNG)")
    style.add_arguments(p)
    a = p.parse_args(argv)

    umap_test = pd.read_csv(a.csv)
    umap_test.info()
    umap_test = umap_test.drop(columns=[c for c in a.drop if c in umap_test.columns])
    umap_test = umap_test.dropna(axis=0)

    embedding = embed(umap_test, a.n_features, a.seed)
    print(f"embedding shape: {embedding.shape}")
    if a.no_plot:
        return 0

    classes = umap_test[a.target].replace({c: str(i) for i, c in enumerate(a.classes)}).astype(int)
    caveats = [f"UMAP of the first {a.n_features} standardised feature columns of {a.csv} (random_state {a.seed}); "
               "axes are dimensionless and distances between clusters are not quantitative.",
               f"Colours: classes of column {a.target}: " + ", ".join(a.classes) + "."]
    for name, stem in style.variants(a.style, a.out):
        with style.use(name):
            fig, ax = style.figure("onehalf", aspect=0.7)
            for i, c in enumerate(a.classes):
                m = (classes == i).values
                ax.scatter(embedding[m, 0], embedding[m, 1], s=4, alpha=0.75, lw=0,
                           color=style.PALETTE[i % len(style.PALETTE)], label=f"{c} (n = {m.sum()})")
            ax.set_xlabel("UMAP 1")
            ax.set_ylabel("UMAP 2")
            ax.legend(title=a.target, markerscale=3, loc="best")
            style.save(fig, stem, TOOL_ID, __file__, argv, [a.csv], caveats)
    if a.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
