"""Read catalog.json and locate the scripts it describes.

Two layouts are supported:
  * installed wheel: catalog.json and the tool folders are copied into compmattools/data/;
  * source checkout or editable install: they sit in the repository root, one level up.
"""

from __future__ import annotations

import json
import sys
from functools import lru_cache
from pathlib import Path

_PKG = Path(__file__).resolve().parent

STATUS_LABELS = {
    "validated": "validated",
    "ok": "ok",
    "hardcoded_paths": "fixed paths: edit before use",
    "broken": "NOT WORKING",
}


def data_root() -> Path:
    """Directory that holds catalog.json and the tool folders."""
    for candidate in (_PKG / "data", _PKG.parent):
        if (candidate / "catalog.json").is_file():
            return candidate
    raise FileNotFoundError("catalog.json not found next to the compmattools package")


@lru_cache(maxsize=1)
def load_catalog() -> dict:
    with open(data_root() / "catalog.json", encoding="utf-8") as f:
        return json.load(f)


def tools(status: str | None = None, code: str | None = None, category: str | None = None) -> list[dict]:
    """Catalogue entries, optionally filtered (code and category match case-insensitively)."""
    out = []
    for t in load_catalog()["tools"]:
        if status and t["status"] != status:
            continue
        if code and code.lower() not in (c.lower() for c in t["codes"]):
            continue
        if category and t["category"].lower() != category.lower():
            continue
        out.append(t)
    return out


def tool(tool_id: str) -> dict:
    for t in load_catalog()["tools"]:
        if t["id"] == tool_id:
            return t
    raise KeyError(f"no tool with id {tool_id!r}; run 'compmattools list'")


def tool_path(tool_id: str) -> Path:
    """Absolute path of the script file for a catalogue id (the module file for package tools)."""
    t = tool(tool_id)
    if t.get("module"):
        import importlib.util

        return Path(importlib.util.find_spec(t["module"]).origin)
    return data_root() / t["path"]


def load_tool(tool_id: str):
    """Import a Python tool as a module, so that its functions can be called directly.

    Only tools marked import_safe are allowed: loading them runs nothing but definitions.
    """
    t = tool(tool_id)
    if t["language"] != "python" or not t.get("import_safe"):
        raise ValueError(f"{tool_id!r} is not an import-safe Python tool")
    import importlib
    import importlib.util
    import sys

    if t.get("module"):
        return importlib.import_module(t["module"])

    name = "compmattools_tool_" + tool_id
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, tool_path(tool_id))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    try:
        spec.loader.exec_module(module)
    except BaseException:
        del sys.modules[name]
        raise
    return module


def run_command(tool_id: str, args: list[str] | tuple[str, ...] = ()) -> list[str]:
    """Command line that runs a tool with the current Python (or bash for shell scripts)."""
    import sys

    t = tool(tool_id)
    path = str(tool_path(tool_id))
    if t.get("module"):
        return [sys.executable, "-m", t["module"], *args]
    if t["language"] == "python":
        return [sys.executable, path, *args]
    if t["language"] == "bash":
        return ["bash", path, *args]
    raise ValueError(f"{tool_id!r} is a {t['language']} file and cannot be run from the command line")


def _cell(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ")


def render_markdown(catalog: dict | None = None) -> str:
    """TOOLS.md, generated from catalog.json. Regenerate with: compmattools markdown > TOOLS.md"""
    c = catalog or load_catalog()
    prov = c["provenance"]
    lines = [
        "# CompMatTools: tool catalogue",
        "",
        "<!-- Generated from catalog.json by `compmattools markdown > TOOLS.md`. Edit catalog.json, not this file. -->",
        "",
        c["description"],
        "",
        f"*How this was built ({prov['built']}).* {prov['method']} {prov['known_issues']}",
        "",
        "**Status values**",
        "",
    ]
    lines += [f"- `{k}`: {v}" for k, v in prov["status_values"].items()]
    try:
        from .layout import CODES, matrix
    except ImportError:  # pragma: no cover
        matrix = None
    if matrix is not None:
        lines += ["", "## Same analyses for every code", "",
                  "One implementation per analysis (`compmattools/tools/`), one entry script per code folder. "
                  "n/a = the analysis does not exist for that code; the reason is in the code folder's README.", "",
                  "| Analysis | " + " | ".join(CODES.values()) + " |", "|---|" + "---|" * len(CODES)]
        for title, cells in matrix().items():
            lines.append(f"| {title} | " + " | ".join(f"`{v}`" if not v.startswith("n/a") else "n/a" for v in cells.values()) + " |")
    lines += ["", "## Summary", "", "| Tool | Script | Codes | Status | Purpose |", "|---|---|---|---|---|"]
    for t in c["tools"]:
        purpose = t["purpose"].split(". ")[0].rstrip(".") + "."
        lines.append(
            f"| [`{t['id']}`](#{t['id'].replace('_', '-')}) | `{t['path']}` | {', '.join(t['codes']) or '-'} "
            f"| {STATUS_LABELS[t['status']]} | {_cell(purpose)} |"
        )
    lines.append("")
    for t in c["tools"]:
        deps = t["dependencies"]
        lines += [
            f"## {t['id']}",
            "",
            f"`{t['path']}` · {t['language']} · {t['category']} · status: **{STATUS_LABELS[t['status']]}**",
            "",
            t["purpose"],
            "",
            f"- **Run:** `{t['usage']}`",
            f"- **Inputs:** {'; '.join(t['inputs']) or '-'}",
            f"- **Outputs:** {'; '.join(t['outputs']) or '-'}",
            f"- **Python packages:** {', '.join(deps['python']) or '-'}",
            f"- **External programs:** {', '.join(deps['external']) or '-'}",
        ]
        if t["status_detail"]:
            lines.append(f"- **Status detail:** {t['status_detail']}")
        if t["edit_before_use"]:
            lines.append("- **Edit before use:** " + " ".join(t["edit_before_use"]))
        if t["version_constraints"]:
            lines.append("- **Needs:** " + ", ".join(f"{k}{v}" for k, v in t["version_constraints"].items()))
        if t.get("per_code_scripts"):
            lines.append("- **Per code:** " + ", ".join(f"`{v}`" for v in t["per_code_scripts"].values()))
        if t.get("not_available"):
            lines.append("- **Not available for:** " + "; ".join(f"{k}: {v}" for k, v in t["not_available"].items()))
        if t.get("superseded_by"):
            lines.append(f"- **Superseded by:** [`{t['superseded_by']}`](#{t['superseded_by'].replace('_', '-')}) "
                         "(kept unchanged in legacy/)")
        if t.get("former_paths"):
            lines.append("- **Former paths:** " + ", ".join(f"`{x}`" for x in t["former_paths"]))
        if t.get("json_output"):
            lines.append("- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)")
        if t.get("wrappers"):
            lines.append("- **Old paths kept as wrappers:** " + ", ".join(f"`{w}`" for w in t["wrappers"]))
        if t.get("validation"):
            v = t["validation"]
            lines.append(f"- **Validation ({v['kind']}):** {v['checks']} Not covered: {v['not_covered']} "
                         f"Tests: {', '.join('`' + x + '`' for x in v['tests'])}")
        if t["known_issues"]:
            lines.append("- **Known issues:**")
            lines += [f"  - {i}" for i in t["known_issues"]]
        if t.get("changes"):
            lines.append("- **Changed from the original script:**")
            lines += [f"  - {i}" for i in t["changes"]]
        lines.append("")
    return "\n".join(lines)
