#!/usr/bin/env python
# coding: utf-8
"""Diffusion coefficient from velocity autocorrelation functions (Green-Kubo).

    python DiffusionCoeff.py [DIR] [--prefix VACF] [--time-unit-s 1e-15] [--out diffusion_coefficients.csv] [--json D.json]

D = (1/3) * integral_0^t_max <v(0).v(t)> dt (trapezoid rule), converted from m^2/s to cm^2/s.
Each file starting with PREFIX has two columns: time lag (in units of --time-unit-s,
default femtoseconds) and the VACF, which must be in m^2/s^2 for the result to be in cm^2/s.
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from compmattools.compat import trapezoid
    from compmattools.provenance import add_json_argument, write_provenance, write_summary
except ImportError:  # running from a clone without `pip install`, or with an older install
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
        del sys.modules[_m]
    from compmattools.compat import trapezoid
    from compmattools.provenance import add_json_argument, write_provenance, write_summary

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
    p.add_argument("--out", default="diffusion_coefficients.csv")
    add_json_argument(p)
    a = p.parse_args(argv)

    # Get a list of files starting with the prefix in the directory
    file_list = sorted(f for f in os.listdir(a.directory) if f.startswith(a.prefix))
    if not file_list:
        print(f"No files starting with {a.prefix!r} in {a.directory}")
        return 1

    results, error_files, inputs, non_uniform = [], [], [], []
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
        results.append({'Crystal': label, 'Diffusion Coefficient (cm^2/s)': diff_coeff})
        # Check if diff_coeff is null (NaN)
        if np.isnan(diff_coeff):
            error_files.append(filename)

    df = pd.DataFrame(results)
    df.to_csv(a.out, index=False)
    write_provenance(a.out, TOOL_ID, __file__, argv, inputs)
    print(df.to_string(index=False))
    if error_files:
        print(f"WARNING: NaN result for {', '.join(error_files)}")
    if non_uniform:
        print(f"WARNING: non-uniform time steps in {', '.join(non_uniform)}; the first step was used")

    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__,
                      results={"D_cm2_s": {r['Crystal']: r['Diffusion Coefficient (cm^2/s)'] for r in results},
                               "nan_results": error_files, "non_uniform_time_step": non_uniform},
                      inputs=inputs,
                      assumptions=["Column 2 is the VACF in m^2/s^2 (3D, <v(0).v(t)> summed over x, y, z); D = (1/3) integral dt, x 1e4 for cm^2/s.",
                                   f"Column 1 is the time lag in units of {a.time_unit_s} s; the step is taken from the first two rows.",
                                   "The integral runs to the last time lag in the file; no plateau detection or error estimate."],
                      argv=argv, outputs=[a.out])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
