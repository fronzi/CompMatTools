"""End-to-end check of --json and provenance on the benchmark CSVs shipped in the repository.

These CSVs are real timings committed by the author (HPCbenchmarking/). The check is on
the bookkeeping (definitions, files, hashes), not on the timings themselves.
"""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "HPCbenchmarking" / "SCF_222_111kp.csv"


def env():
    # the package from this checkout, whether or not it is installed
    return {**os.environ, "MPLBACKEND": "Agg",
            "PYTHONPATH": os.pathsep.join(filter(None, [str(ROOT), os.environ.get("PYTHONPATH")]))}


def run(args, cwd):
    r = subprocess.run([sys.executable, "-m", "compmattools", "run", *args], cwd=cwd,
                       capture_output=True, text=True, env=env(), timeout=300)
    assert r.returncode == 0, r.stderr[-2000:]
    return r


def test_speedup_json_and_provenance(tmp_path):
    pytest.importorskip("pandas")
    run(["speedup_efficiency_single_node", "--", str(CSV), "--no-plot", "--json", "s.json"], tmp_path)
    summary = json.loads((tmp_path / "s.json").read_text())
    assert summary["tool"] == "speedup_efficiency_single_node"
    rows = {r["n_cpus"]: r for r in summary["results"]["runs"]}
    assert rows[1]["speedup"] == pytest.approx(1.0)
    for n, r in rows.items():
        assert r["speedup"] == pytest.approx(summary["results"]["reference_time_s"] / r["time_s"])
        assert r["efficiency_percent"] == pytest.approx(r["speedup"] / n * 100)
    prov = json.loads((tmp_path / summary["provenance"]).read_text())
    assert prov["inputs"][0]["sha256"] == hashlib.sha256(CSV.read_bytes()).hexdigest()
    assert prov["argv"][-1] == "s.json" and prov["timestamp_utc"].endswith("+00:00")


def test_run_refuses_unknown_tool(tmp_path):
    r = subprocess.run([sys.executable, "-m", "compmattools", "run", "no_such_tool"], cwd=tmp_path,
                       capture_output=True, text=True, env=env())
    assert r.returncode == 2 and "no tool" in r.stderr
