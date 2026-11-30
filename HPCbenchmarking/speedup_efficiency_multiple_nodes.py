"""Speed-up, efficiency and SCF time versus number of CPUs, one curve per node count.

    python speedup_efficiency_multiple_nodes.py [SCF_222_222kp.csv] [--ref-nodes 4] [--out metrics_Ncpu] [--json m.json]

As in the original script: the reference time T_ref is the largest SCF time among the rows
with --ref-nodes nodes (default 4); S = T_ref / T; efficiency = T_ref / (N_cpus x T) x 100,
then renormalised to its maximum within each node group (plotted as 'Normalized Efficiency').
The CSV needs columns 'Number of CPUs', 'Number of Nodes' and 'SCF Time' (seconds).
"""
import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

try:
    from compmattools.provenance import add_json_argument, add_plot_arguments, save_figure, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.provenance import add_json_argument, add_plot_arguments, save_figure, write_summary

TOOL_ID = "speedup_efficiency_multiple_nodes"

# Marker setup for different metrics
metrics_markers = {'Speedup': 'o', 'Efficiency': 's', 'SCF Time': '^'}
marker_size = 10
# Define colors for different node numbers to visually differentiate them
node_colors = {1: 'blue', 2: 'green', 4: 'red'}


def metrics(df, ref_nodes=4):
    df = df.copy()
    # Convert columns to numeric, ensuring all data is correctly typed
    df['SCF Time'] = pd.to_numeric(df['SCF Time'], errors='coerce')
    df['Number of CPUs'] = pd.to_numeric(df['Number of CPUs'], errors='coerce')
    df['Number of Nodes'] = pd.to_numeric(df['Number of Nodes'], errors='coerce')

    # Sort the dataframe by the number of CPUs and Nodes to make the plot easier to understand
    df.sort_values(['Number of Nodes', 'Number of CPUs'], inplace=True)

    ref = df[df['Number of Nodes'] == ref_nodes]['SCF Time'].dropna()
    if ref.empty:
        raise ValueError(f"no rows with {ref_nodes} nodes to define the reference time")
    base_time = ref.max()

    groups = {}
    # Group the data by Number of Nodes
    for node, group in df.groupby('Number of Nodes'):
        group = group.dropna(subset=['SCF Time']).copy()
        if group.empty:
            continue
        # Calculate Speedup and Efficiency
        group['Speedup'] = base_time / group['SCF Time']
        group['Efficiency'] = (base_time / (group['Number of CPUs'] * group['SCF Time'])) * 100
        # Normalize to maximum values
        max_efficiency = group['Efficiency'].max()
        group['Normalized Speedup'] = group['Speedup']
        group['Normalized Efficiency'] = (group['Efficiency'] / max_efficiency) * 100
        groups[node] = group
    return groups, base_time


def plot(groups):
    # Plotting setup
    fig, (ax1, ax3) = plt.subplots(2, 1, figsize=(10, 12))
    ax2 = ax1.twinx()
    for k, (node, group) in enumerate(groups.items()):
        color = node_colors.get(node, f"C{k}")
        # Plotting each metric with specific marker
        ax1.plot(group['Number of CPUs'], group['Normalized Speedup'], marker=metrics_markers['Speedup'], linestyle='--', linewidth=2, color=color, label=f'{node} Nodes',markersize=marker_size)
        # Efficiency on twin axis
        ax2.plot(group['Number of CPUs'], group['Normalized Efficiency'], marker=metrics_markers['Efficiency'], linestyle='-.', linewidth=2, color=color, label=f'{node} Nodes',markersize=marker_size)
        # SCF Time on a separate axis
        ax3.plot(group['Number of CPUs'], group['SCF Time'], marker=metrics_markers['SCF Time'], linestyle='-.', linewidth=2, color=color, label=f'{node} Nodes',markersize=marker_size)

    ax1.set_xlabel('Number of CPUs', fontsize=20, fontweight='bold')
    ax1.set_ylabel('Speedup', color='darkred', fontsize=22, fontweight='bold')
    ax1.tick_params(axis='y', labelcolor='darkred', labelsize=20)
    ax1.set_xscale('log')
    ax1.grid(True, which="both", linestyle='--', linewidth=0.5)

    ax2.set_ylabel('Normalized Efficiency (%)', color='navy', fontsize=22, fontweight='bold')
    ax2.tick_params(axis='y', labelcolor='navy', labelsize=20)
    ax2.set_ylim(0, 105)
    ax2.grid(False)

    ax3.set_xlabel('Number of CPUs', fontsize=22, fontweight='bold')
    ax3.set_ylabel('SCF Time (seconds)', color='green', fontsize=20, fontweight='bold')
    ax3.set_xscale('log')
    ax3.set_ylim(bottom=0)
    ax3.tick_params(axis='y', labelcolor='green', labelsize=20)
    ax3.grid(True, which="both", linestyle='--', linewidth=0.5)

    # Adding legends
    # Legends outside the axes so that they never cover data points
    ax1.legend(title='Speedup', loc='upper left', bbox_to_anchor=(1.18, 1.0))
    ax2.legend(title='Norm. Efficiency', loc='lower left', bbox_to_anchor=(1.18, 0.0))
    ax3.legend(title='SCF Time', loc='upper right')
    plt.title('Performance Metrics Across Various Node Configurations', fontsize=16, fontweight='bold', pad=20)

    plt.tight_layout()  # Adjust layout to make room for plot
    return fig


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csv", nargs="?", default="SCF_222_222kp.csv")
    p.add_argument("--ref-nodes", type=int, default=4,
                   help="node count whose largest SCF time is the reference (default 4, as in the original)")
    p.add_argument("--out", default="metrics_Ncpu", help="figure stem (PDF and PNG)")
    add_plot_arguments(p)
    add_json_argument(p)
    a = p.parse_args(argv)

    groups, base_time = metrics(pd.read_csv(a.csv), a.ref_nodes)
    print(f"Reference time: {base_time} s (largest SCF time with {a.ref_nodes} nodes)")
    for node, g in groups.items():
        print(f"--- {node} node(s)")
        print(g[['Number of CPUs', 'SCF Time', 'Speedup', 'Efficiency', 'Normalized Efficiency']].to_string(index=False))
    outputs = []
    if not a.no_plot:
        fig = plot(groups)
        outputs = save_figure(fig, a.out, TOOL_ID, __file__, argv, [a.csv], dpi=300)
        if a.show:
            plt.show()
    if a.json_out:
        results = {"reference_time_s": base_time, "reference_nodes": a.ref_nodes, "by_nodes": {
            str(int(node)): [{"n_cpus": int(r['Number of CPUs']), "time_s": r['SCF Time'], "speedup": r['Speedup'],
                              "efficiency_percent": r['Efficiency'],
                              "efficiency_normalised_to_group_max_percent": r['Normalized Efficiency']}
                             for _, r in g.iterrows()] for node, g in groups.items()}}
        write_summary(a.json_out, TOOL_ID, __file__, results=results, inputs=[a.csv],
                      assumptions=["The reference time is the largest SCF time among the --ref-nodes rows, not a serial run; speed-up is relative to that run.",
                                   "efficiency_percent = T_ref / (N_cpus x T) x 100 with T_ref from a run that need not use 1 CPU, so it is not a parallel efficiency in the usual sense.",
                                   "The normalised efficiency is divided by its maximum within each node group, so groups are not on a common scale."],
                      argv=argv, outputs=outputs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
