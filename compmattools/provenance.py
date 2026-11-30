"""Machine-readable results and provenance records for tool runs.

A tool that produces numbers offers ``--json out.json``. The file holds:

    {"tool": id, "compmattools_version": ..., "results": {...}, "inputs": [...],
     "assumptions": [...], "provenance": "out.json.provenance.json"}

Units are part of the key names in ``results`` (``gap_eV``, ``D_cm2_s``). Every
output a tool writes (the JSON summary, a CSV, a figure) gets a companion
``<output>.provenance.json`` with the tool id, package version, git commit of the
checkout the script was run from (if any), the command-line arguments, the SHA-256
of every input file, and a UTC timestamp.

Scripts import this module with a fallback for a plain clone that was not installed:

    try:
        from compmattools.provenance import add_json_argument, write_summary
    except ImportError:  # running from a clone without `pip install`, or with an older install
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        for _m in [m for m in sys.modules if m.split(".")[0] == "compmattools"]:
            del sys.modules[_m]
        from compmattools.provenance import add_json_argument, write_summary
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import math
import platform
import subprocess
import sys
from pathlib import Path
from typing import Iterable, Mapping

SCHEMA_VERSION = 1


def _version() -> str:
    from . import __version__

    return __version__


def sha256(path: str | Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def git_state(start: str | Path) -> dict | None:
    """Commit and dirty flag of the git checkout containing ``start``; None outside git."""
    start = Path(start).resolve()
    where = start if start.is_dir() else start.parent
    try:
        commit = subprocess.run(
            ["git", "-C", str(where), "rev-parse", "HEAD"], capture_output=True, text=True, timeout=10
        )
        if commit.returncode != 0:
            return None
        dirty = subprocess.run(
            ["git", "-C", str(where), "status", "--porcelain", "--untracked-files=no"],
            capture_output=True, text=True, timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return {"commit": commit.stdout.strip(), "dirty": bool(dirty.stdout.strip())}


def to_jsonable(obj):
    """Convert numpy scalars/arrays, paths and sets so that json.dump accepts them.

    Non-finite floats become None (JSON has no NaN); callers that need to distinguish
    them should report the reason in ``assumptions``.
    """
    try:
        import numpy as np
    except ImportError:  # pragma: no cover
        np = None
    if isinstance(obj, Mapping):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, Path):
        return str(obj)
    if np is not None:
        if isinstance(obj, np.ndarray):
            return to_jsonable(obj.tolist())
        if isinstance(obj, np.bool_):
            return bool(obj)
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            obj = float(obj)
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return obj


def provenance_record(
    tool_id: str,
    script: str | Path,
    argv: Iterable[str] | None,
    inputs: Iterable[str | Path] = (),
) -> dict:
    files = []
    for p in inputs:
        p = Path(p)
        entry = {"path": str(p)}
        if p.is_file():
            entry["sha256"] = sha256(p)
        else:
            entry["sha256"] = None
            entry["note"] = "not a regular file at the time of the run"
        files.append(entry)
    return {
        "schema_version": SCHEMA_VERSION,
        "tool": tool_id,
        "script": str(Path(script).resolve()),
        "compmattools_version": _version(),
        "git": git_state(script),
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "inputs": files,
        "timestamp_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
    }


def provenance_path(output: str | Path) -> Path:
    output = Path(output)
    return output.with_name(output.name + ".provenance.json")


def write_provenance(
    output: str | Path,
    tool_id: str,
    script: str | Path,
    argv: Iterable[str] | None = None,
    inputs: Iterable[str | Path] = (),
) -> Path:
    """Write ``<output>.provenance.json`` next to ``output`` and return its path."""
    path = provenance_path(output)
    record = provenance_record(tool_id, script, argv, inputs)
    record["output"] = str(Path(output))
    path.write_text(json.dumps(to_jsonable(record), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return path


def write_summary(
    json_path: str | Path,
    tool_id: str,
    script: str | Path,
    results: Mapping,
    inputs: Iterable[str | Path] = (),
    assumptions: Iterable[str] = (),
    argv: Iterable[str] | None = None,
    outputs: Iterable[str | Path] = (),
) -> Path:
    """Write the JSON summary and its provenance record. Returns the summary path."""
    json_path = Path(json_path)
    inputs = [str(p) for p in inputs]
    prov = write_provenance(json_path, tool_id, script, argv, inputs)
    summary = {
        "schema_version": SCHEMA_VERSION,
        "tool": tool_id,
        "compmattools_version": _version(),
        "results": results,
        "inputs": inputs,
        "outputs": [str(p) for p in outputs],
        "assumptions": list(assumptions),
        "provenance": prov.name,
    }
    json_path.write_text(json.dumps(to_jsonable(summary), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return json_path


def add_json_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--json", metavar="FILE", dest="json_out",
        help="write a machine-readable summary (numbers with units in the key names, inputs, "
        "assumptions) to FILE, plus FILE.provenance.json",
    )


def add_plot_arguments(parser: argparse.ArgumentParser) -> None:
    """--no-plot for callers that only need numbers; --show to open a window as well."""
    parser.add_argument("--no-plot", action="store_true", help="do not make figures")
    parser.add_argument("--show", action="store_true", help="also open the figures in a window")


def save_figure(fig, stem: str | Path, tool_id: str, script, argv=None, inputs=(), dpi: int = 300) -> list[Path]:
    """Save ``fig`` as ``stem.pdf`` and ``stem.png`` with a provenance record for each."""
    stem = Path(stem)
    if stem.suffix.lower() in (".png", ".pdf", ".eps", ".svg"):
        stem = stem.with_suffix("")
    out = []
    for ext in (".pdf", ".png"):
        path = stem.with_name(stem.name + ext)
        fig.savefig(path, dpi=dpi, bbox_inches="tight")
        write_provenance(path, tool_id, script, argv, inputs)
        out.append(path)
    return out
