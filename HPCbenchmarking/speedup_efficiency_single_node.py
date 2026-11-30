"""Speed-up and parallel efficiency versus number of CPUs on one node.

    python speedup_efficiency_single_node.py [SCF_222_111kp.csv] [--ref-cpus 1] [--out metrics_1cpu_test] [--json s.json]

S(N) = T(N_ref) / T(N);  efficiency(N) = S(N) * N_ref / N * 100 %  (N_ref = 1 by default,
which is the original definition S(N)/N * 100). The CSV needs columns 'Number of CPUs'
and 'SCF Time' (seconds) and a row with N_ref CPUs.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt

try:
    from compmattools.provenance import add_json_argument, add_plot_arguments, save_figure, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import add_json_argument, add_plot_arguments, save_figure, write_summary

TOOL_ID = "speedup_efficiency_single_node"

# Parameters
markers = ['o', 's', '^']
colors = ['darkred', 'navy', 'green']
marker_size = 10
line_width = 2
line_styles = ['--', '-.', '-.']
label_fontsize = 22
tick_label_fontsize = 20


def metrics(df, ref_cpus=1, cpus_col='Number of CPUs', time_col='SCF Time'):
    df = df.copy()
    # Ensure data types are correct, especially for numbers
    df[time_col] = pd.to_numeric(df[time_col], errors='coerce')
    df[cpus_col] = pd.to_numeric(df[cpus_col], errors='coerce')

    # Sorting by the number of CPUs to make the plot easier to understand
    df.sort_values(cpus_col, inplace=True)

    ref = df.loc[df[cpus_col] == ref_cpus, time_col]
    if ref.empty:
        raise ValueError(f"no row with {ref_cpus} CPUs to use as the reference")
    base_time = ref.values[0]

    # Calculate speedup and efficiency based on the provided definitions
    df['Speedup'] = base_time / df[time_col]
    df['Normalized Speedup'] = df['Speedup']
    df['Efficiency'] = (df['Speedup'] * ref_cpus / df[cpus_col]) * 100
    return df, base_time


def plot(df, cpus_col='Number of CPUs', time_col='SCF Time', time_ylim=None):
    # Plotting
    fig, (ax1, ax3) = plt.subplots(2, 1, figsize=(10, 12))  # creating two subplots

    # Speedup and Efficiency plot
    ax1.set_xlabel('Number of CPUs', fontsize=label_fontsize, fontweight='bold')
    ax1.set_ylabel('Speedup', color=colors[0], fontsize=label_fontsize, fontweight='bold')
    ax1.plot(df[cpus_col], df['Normalized Speedup'], marker=markers[0], color=colors[0], markersize=marker_size, linewidth=line_width, linestyle=line_styles[0])
    ax1.tick_params(axis='y', labelcolor=colors[0], labelsize=tick_label_fontsize)
    ax1.set_xscale('log')  # Logarithmic scale for better visualization of wide range data
    ax1.grid(True, which="both", linestyle='--', linewidth=0.5)

    ax2 = ax1.twinx()
    ax2.set_ylabel('Efficiency (%)', color=colors[1], fontsize=label_fontsize, fontweight='bold')
    ax2.plot(df[cpus_col], df['Efficiency'], marker=markers[1], color=colors[1], markersize=marker_size, linewidth=line_width, linestyle=line_styles[1])
    ax2.tick_params(axis='y', labelcolor=colors[1], labelsize=tick_label_fontsize)
    ax2.grid(True, which="both", linestyle=':', linewidth=0.5)

    # Time vs Number of CPUs plot
    ax3.set_xlabel('Number of CPUs', fontsize=label_fontsize, fontweight='bold')
    ax3.set_ylabel('SCF Time (seconds)', color=colors[2], fontsize=label_fontsize, fontweight='bold')
    ax3.plot(df[cpus_col], df[time_col], marker=markers[2], color=colors[2], markersize=marker_size, linewidth=line_width, linestyle=line_styles[2])
    ax3.tick_params(axis='y', labelcolor=colors[2], labelsize=tick_label_fontsize)
    ax3.set_xscale('log')  # Logarithmic scale for better visualization of wide range data
    if time_ylim:
        ax3.set_ylim(*time_ylim)
    else:
        ax3.set_ylim(bottom=0)
    ax3.grid(True, which="both", linestyle=':', linewidth=0.5)

    plt.title('Performance Metrics at 1 Node Across Various CPUs', fontsize=16, fontweight='bold', pad=20)
    plt.tight_layout()  # Adjust layout to make room for plot
    return fig


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csv", nargs="?", default="SCF_222_111kp.csv")
    p.add_argument("--ref-cpus", type=int, default=1, help="reference CPU count (default 1)")
    p.add_argument("--cpus-col", default="Number of CPUs")
    p.add_argument("--time-col", default="SCF Time")
    p.add_argument("--time-ylim", nargs=2, type=float, metavar=("LO", "HI"),
                   help="y range of the time panel in seconds (default: from 0, automatic top)")
    p.add_argument("--out", default="metrics_1cpu_test", help="figure stem (PDF and PNG)")
    add_plot_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)

    df, base_time = metrics(pd.read_csv(a.csv), a.ref_cpus, a.cpus_col, a.time_col)
    print(df[[a.cpus_col, a.time_col, 'Speedup', 'Efficiency']].to_string(index=False))
    outputs = []
    if not a.no_plot:
        fig = plot(df, a.cpus_col, a.time_col, a.time_ylim)
        outputs = save_figure(fig, a.out, TOOL_ID, __file__, argv, [a.csv], dpi=500)
        if a.show:
            plt.show()
    if a.json_out:
        rows = [{"n_cpus": int(r[a.cpus_col]), "time_s": r[a.time_col], "speedup": r['Speedup'],
                 "efficiency_percent": r['Efficiency']} for _, r in df.iterrows()]
        write_summary(a.json_out, TOOL_ID, __file__,
                      results={"reference_n_cpus": a.ref_cpus, "reference_time_s": base_time, "runs": rows},
                      inputs=[a.csv],
                      assumptions=["Speed-up is relative to the run with --ref-cpus CPUs; efficiency = speed-up x N_ref / N x 100.",
                                   "One timing per CPU count; if the reference count repeats, its first row (after sorting) is used."],
                      argv=argv, outputs=outputs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
