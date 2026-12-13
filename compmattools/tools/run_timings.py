"""Wall time and core count of runs of any code, collected into a CSV for the HPC speed-up scripts.

    python run_timings.py OUTPUT [OUTPUT ...] [--nodes 1 ...] [--csv timings.csv] [--column-name "Wall Time"]

Reads the total wall time each program prints at the end of a run:
  VASP OUTCAR      'Elapsed time (sec):'           cores: 'running on N total cores'
  QE pw.x          'PWSCF : ... WALL'              cores: 'Number of MPI processes:' / 'running on N processors'
  SIESTA .out      'Elapsed wall time (sec) ='     cores: 'Running on N nodes in parallel'
  ORCA             'TOTAL RUN TIME: d days h hours m minutes s seconds ms msec'   cores: 'nprocs N' in the input echo
  Gaussian 16      last 'Elapsed time:' (d days h hours m minutes s seconds)       cores: 'Will use up to N processors'
  CP2K             total of the 'CP2K' row of the timing report                    cores: MPI processes x threads (GLOBAL|)
  ABINIT .abo      '+Overall time at end (sec) : cpu= ... wall='                   cores: 'mpi_nproc: N, omp_nthreads: M'
  CASTEP .castep   'Total time = ... s'                                            cores: 'parallelised over N processes'
FHI-aims and DMol3 are not read: no output with the timing lines was available to check them.
The CSV has 'Number of CPUs', 'Number of Nodes' and the time column, so that
hpc/speedup_efficiency_single_node.py can read it with --time-col.
"""

import argparse
import csv
import re
from pathlib import Path

from .. import io
from ..provenance import add_json_argument, write_provenance, write_summary

TOOL_ID = "run_timings"


def _qe_seconds(s):
    """pw.x times like '3.35s', '1m23.45s', '2h 3m', '1d 2h'."""
    total = 0.0
    for val, unit in re.findall(r"([\d.]+)\s*([dhms])", s):
        total += float(val) * {"d": 86400, "h": 3600, "m": 60, "s": 1}[unit]
    return total


def run_timing(path, code=None):
    text = Path(path).read_text(errors="ignore")
    code = code or io.detect_code(path)
    secs = cores = None
    if code == "vasp":
        m = re.findall(r"Elapsed time \(sec\):\s*([\d.]+)", text)
        secs = float(m[-1]) if m else None
        c = re.search(r"running on\s+(\d+)\s+total cores", text)
        cores = int(c.group(1)) if c else None
    elif code == "qe":
        m = re.findall(r"PWSCF\s*:.*?CPU\s+(.*?)\s*WALL", text)
        secs = _qe_seconds(m[-1]) if m else None
        c = re.search(r"Number of MPI processes:\s*(\d+)", text) or re.search(r"running on\s+(\d+)\s+processors", text)
        cores = int(c.group(1)) if c else None
    elif code == "siesta":
        m = re.findall(r"Elapsed wall time \(sec\)\s*=\s*([\d.]+)", text)
        secs = float(m[-1]) if m else None
        if secs is None:
            # SIESTA 5 writes the total to <label>.times ("Total elapsed wall-clock time (sec) = ...")
            lab = re.search(r"^\s*SystemLabel\s+(\S+)", text, re.M | re.I)
            cands = [Path(path).with_name(f"{lab.group(1)}.times")] if lab else []
            cands.append(Path(path).with_suffix(".times"))
            for t in cands:
                if t.is_file():
                    m = re.findall(r"Total elapsed wall-clock time \(sec\)\s*=\s*([\d.]+)", t.read_text(errors="ignore"))
                    if m:
                        secs = float(m[-1])
                        break
        c = re.search(r"Running on\s+(\d+)\s+nodes in parallel", text)
        cores = int(c.group(1)) if c else 1 if "Running in serial mode" in text else None
    elif code == "orca":
        m = re.findall(r"TOTAL RUN TIME:\s*(\d+) days (\d+) hours (\d+) minutes (\d+) seconds (\d+) msec", text)
        if m:
            d, h, mi, s, ms = (int(x) for x in m[-1])
            secs = d * 86400 + h * 3600 + mi * 60 + s + ms / 1000
        c = re.search(r"nprocs\s+(\d+)", text, re.I)
        cores = int(c.group(1)) if c else None
    elif code == "gaussian":
        m = re.findall(r"Elapsed time:\s*(\d+) days\s+(\d+) hours\s+(\d+) minutes\s+([\d.]+) seconds", text)
        if m:
            d, h, mi, s = m[-1]
            secs = int(d) * 86400 + int(h) * 3600 + int(mi) * 60 + float(s)
        c = re.search(r"Will use up to\s+(\d+)\s+processors", text)
        cores = int(c.group(1)) if c else None
    elif code in ("cp2k", "abinit", "castep"):
        from importlib import import_module

        secs, cores = getattr(import_module(f"compmattools.adapters.{code}"), f"timing_{code}")(text)
    else:
        raise ValueError(f"no wall-time reader for {code} (read: vasp, qe, siesta, orca, gaussian, cp2k, abinit, castep)")
    if secs is None:
        raise ValueError(f"no total wall time found in {path} ({code}); did the run finish?")
    return {"file": str(path), "code": code, "wall_time_s": secs, "n_cores": cores}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("outputs", nargs="+")
    p.add_argument("--code", choices=io.CODES, default=io.default_code())
    p.add_argument("--nodes", nargs="+", type=int, help="number of nodes of each run (default 1 for all)")
    p.add_argument("--cores", nargs="+", type=int, help="override the core counts read from the files")
    p.add_argument("--csv", default="timings.csv")
    p.add_argument("--column-name", default="Wall Time", help="name of the time column (default 'Wall Time')")
    add_json_argument(p)
    a = p.parse_args(argv)
    rows = [run_timing(f, a.code) for f in a.outputs]
    for i, r in enumerate(rows):
        if a.cores:
            r["n_cores"] = a.cores[i]
        r["n_nodes"] = a.nodes[i] if a.nodes else 1
        print(f"{r['file']} [{r['code']}]: {r['wall_time_s']:.2f} s on {r['n_cores']} cores, {r['n_nodes']} node(s)")
    missing = [r["file"] for r in rows if r["n_cores"] is None]
    with open(a.csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["File", "Code", "Number of CPUs", "Number of Nodes", a.column_name])
        for r in rows:
            w.writerow([r["file"], r["code"], r["n_cores"] if r["n_cores"] is not None else "", r["n_nodes"], r["wall_time_s"]])
    write_provenance(a.csv, TOOL_ID, __file__, argv, a.outputs)
    if missing:
        print("Core count not found (give --cores): " + ", ".join(missing))
    print(f"-> {a.csv}; e.g. python hpc/speedup_efficiency_single_node.py {a.csv} --time-col \"{a.column_name}\"")
    if a.json_out:
        write_summary(a.json_out, TOOL_ID, __file__, results={"runs": rows}, inputs=a.outputs, argv=argv,
                      assumptions=["Total wall time of the whole run as printed by the program (not only the SCF part).",
                                   "Core counts as printed; MPI x OpenMP layouts are not resolved."], outputs=[a.csv])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
