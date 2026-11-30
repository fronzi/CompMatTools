#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May  3 16:57:02 2024

@author: marco

Bar chart of SCF time for several OpenMP settings, annotated with the time normalised
to a reference run.

    python omp_parallelism.py --labels 4-OMP 8-OMP 16-OMP --times 8.03225 7.35925 7.41075 \\
        --ref-time 7.403 [--out OMP] [--json omp.json]

The example numbers are the original script's data (there typed in as times divided by 4).
They illustrate the call; use your own timings.
"""
import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

try:
    from compmattools.provenance import add_json_argument, add_plot_arguments, save_figure, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import add_json_argument, add_plot_arguments, save_figure, write_summary

TOOL_ID = "omp_parallelism"


def normalised(scf_times, ref_time):
    # Calculate normalized SCF times
    return np.array([time / ref_time for time in scf_times])


def plot(omp_levels, scf_times, normalized_times, ref_time):
    # Colors
    colors = ['blue', 'darkred', 'green']

    # Plot
    fig = plt.figure(figsize=(10, 8))

    # Plot 1: Bar Plot
    plt.subplot(1, 1, 1)
    plt.bar(omp_levels, scf_times, color=[colors[i % len(colors)] for i in range(len(omp_levels))])
    plt.xlabel('OMP Parallelism', fontsize=12, fontweight='bold')
    plt.ylabel('SCF Time (seconds)', fontsize=12, fontweight='bold')
    plt.title('Impact of OMP Parallelism on Calculation Time', fontsize=14, fontweight='bold')
    plt.xticks(fontsize=10, fontweight='bold')
    plt.yticks(fontsize=10, fontweight='bold')
    plt.grid(axis='y', linestyle='--', alpha=0.7)

    # Reference time: where the normalised time equals 1
    plt.axhline(y=ref_time, color='gray', linestyle='--', linewidth=1, label='reference time')
    plt.legend()

    # Annotate each bar, at its top, with the normalised time
    for i, txt in enumerate(normalized_times):
        plt.annotate(f'{txt:.3f}', (omp_levels[i], scf_times[i]), textcoords="offset points", xytext=(0,10), ha='center', fontsize=10, fontweight='bold')

    # Adjust layout
    plt.tight_layout()
    return fig


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--labels", nargs="+", required=True, help="one label per run, e.g. 4-OMP 8-OMP 16-OMP")
    p.add_argument("--times", nargs="+", type=float, required=True, help="SCF time of each run, seconds")
    p.add_argument("--ref-time", type=float, required=True, help="SCF time of the reference run, seconds")
    p.add_argument("--out", default="OMP", help="figure stem (default OMP; PDF and PNG)")
    add_plot_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)
    if len(a.labels) != len(a.times):
        p.error("--labels and --times need the same number of values")

    normalized_times = normalised(a.times, a.ref_time)
    for label, t, n in zip(a.labels, a.times, normalized_times):
        print(f"{label}: {t:.4f} s, normalised {n:.4f}")
    outputs = []
    if not a.no_plot:
        fig = plot(a.labels, a.times, normalized_times, a.ref_time)
        outputs = save_figure(fig, a.out, TOOL_ID, __file__, argv, [], dpi=300)
        if a.show:
            plt.show()
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__,
                      results={"reference_time_s": a.ref_time,
                               "runs": [{"label": l, "time_s": t, "time_over_reference": n}
                                        for l, t, n in zip(a.labels, a.times, normalized_times)]},
                      inputs=[], assumptions=["Times are given on the command line; there is no input file."],
                      argv=argv, outputs=outputs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
