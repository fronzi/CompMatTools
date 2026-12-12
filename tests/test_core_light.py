"""The light core: without pymatgen and cclib the package imports, the ASE-based and own readers work,
and the adapters that need an extra name it. Runs in a subprocess that blocks those packages, so it
checks the same thing in every environment (and the CI 'core-only' job installs no extras at all)."""

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / "tests" / "fixtures"

BLOCK = r'''
import sys, importlib.abc
class Block(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] in ("pymatgen", "cclib"):
            raise ImportError(f"{name} blocked for the light-core test")
        return None
sys.meta_path.insert(0, Block())
'''

PROBE = BLOCK + r'''
import json
out = {}
import compmattools
from compmattools import registry, io, vibrations
out["codes"] = registry.codes()
ev = io.read_eigenvalues(sys.argv[1])                       # QE pw.x output: ASE + own code
out["qe_gap"] = ev.edges()["gap_eV"]
out["orca_modes"] = len(vibrations.read_spectrum(sys.argv[2]).freqs_cm1)
try:
    io.read_eigenvalues(sys.argv[3])                        # vasprun.xml needs pymatgen
except ImportError as e:
    out["vasp_error"] = str(e)
print("JSON" + json.dumps(out))
'''


def run_probe():
    r = subprocess.run([sys.executable, "-c", PROBE, str(FIX / "pymatgen" / "Si.pwscf.out"),
                        str(FIX / "cclib" / "ORCA6.0" / "dvb_ir.out"), str(FIX / "pymatgen" / "vasprun_Si_bands.xml.gz")],
                       cwd=ROOT, capture_output=True, text=True, env={"PYTHONPATH": str(ROOT), "MPLBACKEND": "Agg",
                                                                       "PATH": "/usr/bin:/bin"})
    assert r.returncode == 0, r.stderr[-2000:]
    return json.loads(r.stdout.split("JSON", 1)[1])


def test_core_reads_without_pymatgen_and_cclib():
    out = run_probe()
    assert {"vasp", "qe", "siesta", "orca", "gaussian", "fhi-aims", "gpaw"} <= set(out["codes"])
    assert out["qe_gap"] is None or out["qe_gap"] >= 0          # read, with or without a gap in that run
    assert out["orca_modes"] > 0
    assert "compmattools[pymatgen]" in out["vasp_error"]
