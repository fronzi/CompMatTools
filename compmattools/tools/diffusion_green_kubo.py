#!/usr/bin/env python
# coding: utf-8
"""Diffusion coefficient from velocity autocorrelation functions (Green-Kubo).

    python DiffusionCoeff.py [DIR] [--prefix VACF] [--time-unit-s 1e-15] [--out diffusion_coefficients.csv] [--json D.json]

D = (1/3) * integral_0^t <v(0).v(t')> dt' (trapezoid rule), converted from m^2/s to cm^2/s.
Each file starting with PREFIX has two columns: time lag (in units of --time-unit-s,
default femtoseconds) and the VACF, which must be in m^2/s^2 for the result to be in cm^2/s.

Two values per file: the integral to the last lag (the original output) and the plateau, the mean
of the running integral over --plateau-window of the lag range, with its relative drift across the
window. A drift above --drift-tol means the VACF has not decayed or the tail is noisy. One VACF
file carries no statistical error: use vacf_from_md --blocks on the trajectory for that.
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from .. import transport as tr
from ..compat import trapezoid
from ..provenance import add_json_argument, write_provenance, write_summary
TOOL_ID = "diffusion_green_kubo"


def diffusion_coefficient(time_lags_s, vacf_m2_s2):
    """D in cm^2/s from a VACF in m^2/s^2 sampled at uniform time lags in seconds."""
    # Calculate the diffusion coefficient using the Green-Kubo relation
    dt = time_lags_s[1] - time_lags_s[0]
    diff_coeff = trapezoid(vacf_m2_s2, dx=dt)
    diff_coeff *= 1 / 3
    diff_coeff *= 1e+4
    return diff_coeff


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("directory", nargs="?", default="./", help="where the VACF files are (default: current directory)")
    p.add_argument("--prefix", default="VACF", help="file name prefix (default VACF)")
    p.add_argument("--strip", default="VACF_CUSTOMIZED_", help="text removed from file names to make the label")
    p.add_argument("--time-unit-s", type=float, default=1e-15, help="time unit of column 1 in seconds (default 1e-15, fs)")
    p.add_argument("--plateau-window", type=float, nargs=2, default=(0.5, 1.0), metavar=("START", "END"),
                   help="fraction of the lag range averaged for the plateau (default 0.5 1.0)")
    p.add_argument("--drift-tol", type=float, default=0.10, help="largest accepted relative drift (default 0.10)")
    p.add_argument("--out", default="diffusion_coefficients.csv")
    add_json_argument(p)
    a = p.parse_args(argv)

    # Get a list of files starting with the prefix in the directory
    # provenance records (<file>.provenance.json) and JSON summaries sit next to the VACF files: skip them
    file_list = sorted(f for f in os.listdir(a.directory)
                       if f.startswith(a.prefix) and not f.endswith((".json", ".caveats.txt")))
    if not file_list:
        print(f"No files starting with {a.prefix!r} in {a.directory}")
        return 1

    results, error_files, inputs, non_uniform, drifting = [], [], [], [], []
    for filename in file_list:
        filepath = os.path.join(a.directory, filename)
        inputs.append(filepath)
        # Load the data from the text file
        vacf_data = np.loadtxt(filepath)

        # Extract time lags and velocity autocorrelation function from the data
        time_lags = vacf_data[:, 0] * a.time_unit_s
        vel_auto_corr = vacf_data[:, 1]
        steps = np.diff(time_lags)
        if not np.allclose(steps, steps[0], rtol=1e-6, atol=0):
            non_uniform.append(filename)

        diff_coeff = diffusion_coefficient(time_lags, vel_auto_corr)

        label = filename.replace(a.strip, '')
        pl = tr.plateau(time_lags / 1e-15, tr.running_green_kubo(time_lags / 1e-15, vel_auto_corr),
                        tuple(a.plateau_window), a.drift_tol)
        if not pl["ok"]:
            drifting.append(filename)
        results.append({'Crystal': label, 'Diffusion Coefficient (cm^2/s)': diff_coeff,
                        'D_plateau (cm^2/s)': pl["D_cm2_s"], 'plateau_drift_rel': pl["drift_rel"], 'plateau_ok': pl["ok"]})
        # Check if diff_coeff is null (NaN)
        if np.isnan(diff_coeff):
            error_files.append(filename)

    df = pd.DataFrame(results)
    df.to_csv(a.out, index=False)
    write_provenance(a.out, TOOL_ID, __file__, argv, inputs)
    print(df.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    if error_files:
        print(f"WARNING: NaN result for {', '.join(error_files)}")
    if non_uniform:
        print(f"WARNING: non-uniform time steps in {', '.join(non_uniform)}; the first step was used")
    if drifting:
        print(f"WARNING: the running integral drifts by more than {a.drift_tol:.0%} across the plateau window in "
              f"{', '.join(drifting)}: the VACF has not decayed or the tail is noisy; D is unreliable")

    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__,
                      results={"D_cm2_s": {r['Crystal']: r['Diffusion Coefficient (cm^2/s)'] for r in results},
                               "D_plateau_cm2_s": {r['Crystal']: r['D_plateau (cm^2/s)'] for r in results},
                               "plateau_drift_rel": {r['Crystal']: r['plateau_drift_rel'] for r in results},
                               "plateau_window_fraction": list(a.plateau_window), "drifting": drifting,
                               "nan_results": error_files, "non_uniform_time_step": non_uniform},
                      inputs=inputs,
                      assumptions=["Column 2 is the VACF in m^2/s^2 (3D, <v(0).v(t)> summed over x, y, z); D = (1/3) integral dt, x 1e4 for cm^2/s.",
                                   f"Column 1 is the time lag in units of {a.time_unit_s} s; the step is taken from the first two rows.",
                                   "D_cm2_s integrates to the last time lag; D_plateau_cm2_s is the mean of the running integral "
                                   f"over {a.plateau_window[0]:g}-{a.plateau_window[1]:g} of the lag range, accepted if it drifts "
                                   f"by less than {a.drift_tol:.0%}.",
                                   "No statistical error from a single VACF; vacf_from_md --blocks gives one."],
                      argv=argv, outputs=[a.out])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
