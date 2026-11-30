"""Read catalog.json and locate the scripts it describes.

Two layouts are supported:
  * installed wheel: catalog.json and the tool folders are copied into compmattools/data/;
  * source checkout or editable install: they sit in the repository root, one level up.
"""

from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

_PKG = Path(__file__).resolve().parent

STATUS_LABELS = {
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
    """Absolute path of the script file for a catalogue id."""
    return data_root() / tool(tool_id)["path"]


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
        if t["known_issues"]:
            lines.append("- **Known issues (not fixed):**")
            lines += [f"  - {i}" for i in t["known_issues"]]
        lines.append("")
    return "\n".join(lines)
