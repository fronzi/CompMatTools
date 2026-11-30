"""Command line: compmattools list | show ID | path ID | markdown"""

from __future__ import annotations

import argparse
import json
import sys

from .catalog import STATUS_LABELS, render_markdown, tool, tool_path, tools


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="compmattools", description="Find scripts in the CompMatTools catalogue.")
    sub = p.add_subparsers(dest="cmd", required=True)
    ls = sub.add_parser("list", help="list tools (filters combine)")
    ls.add_argument("--status", choices=sorted(STATUS_LABELS))
    ls.add_argument("--code", help="e.g. VASP, ORCA, Gaussian16")
    ls.add_argument("--category")
    ls.add_argument("--json", action="store_true", help="print the matching entries as JSON")
    sub.add_parser("show", help="print one catalogue entry as JSON").add_argument("id")
    sub.add_parser("path", help="print the absolute path of a script").add_argument("id")
    sub.add_parser("markdown", help="print TOOLS.md generated from catalog.json")
    a = p.parse_args(argv)

    try:
        if a.cmd == "list":
            found = tools(status=a.status, code=a.code, category=a.category)
            if a.json:
                print(json.dumps(found, indent=2, ensure_ascii=False))
            else:
                for t in found:
                    print(f"{t['id']:34s} {t['status']:16s} {t['path']}")
        elif a.cmd == "show":
            print(json.dumps(tool(a.id), indent=2, ensure_ascii=False))
        elif a.cmd == "path":
            print(tool_path(a.id))
        elif a.cmd == "markdown":
            sys.stdout.write(render_markdown())
    except KeyError as e:
        print(e.args[0], file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
