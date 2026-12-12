"""Command line: compmattools list | show ID | path ID | run ID -- ARGS | markdown"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys

from .catalog import STATUS_LABELS, render_markdown, run_command, tool, tool_path, tools


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="compmattools", description="Find and run scripts in the CompMatTools catalogue.")
    sub = p.add_subparsers(dest="cmd", required=True)
    ls = sub.add_parser("list", help="list tools (filters combine)")
    ls.add_argument("--status", choices=sorted(STATUS_LABELS))
    ls.add_argument("--code", help="e.g. VASP, ORCA, Gaussian16")
    ls.add_argument("--category")
    ls.add_argument("--json", action="store_true", help="print the matching entries as JSON")
    sub.add_parser("show", help="print one catalogue entry as JSON").add_argument("id")
    sub.add_parser("path", help="print the absolute path of a script").add_argument("id")
    run = sub.add_parser(
        "run",
        help="run a tool with the current Python (bash for shell scripts); "
        "arguments after the id (optionally after --) are passed to the tool",
    )
    run.add_argument("id")
    run.add_argument("args", nargs=argparse.REMAINDER, help="arguments for the tool, e.g. -- --help")
    sub.add_parser("markdown", help="print TOOLS.md generated from catalog.json")
    fm = sub.add_parser("formats", help="which codes and data the readers support, and how well (registry)")
    fm.add_argument("--json", action="store_true", help="every adapter with its status, parser and evidence")
    dt = sub.add_parser("detect", help="which code wrote a file, and which data can be read from it")
    dt.add_argument("file")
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
        elif a.cmd == "run":
            args = a.args[1:] if a.args[:1] == ["--"] else a.args
            if tool(a.id)["status"] == "broken":
                print(f"{a.id} is marked broken in the catalogue: {tool(a.id)['status_detail']}", file=sys.stderr)
                return 2
            sys.stdout.flush()
            return subprocess.call(run_command(a.id, args))
        elif a.cmd == "markdown":
            sys.stdout.write(render_markdown())
        elif a.cmd == "formats":
            from . import registry

            if a.json:
                print(json.dumps([{"kind": x.kind, "code": x.code, "status": x.status, "parser": x.parser,
                                   "requires": list(x.requires), "extra": x.extra, "evidence": x.evidence}
                                  for x in registry.adapters()], indent=2, ensure_ascii=False))
            else:
                print(registry.formats_table(markdown=False))
                print("\nvalidated: checked on a real output of the program; delegated: parsed by the named library, "
                      "which tests that program; reads: not yet checked on a real file.")
        elif a.cmd == "detect":
            from . import registry

            code = registry.detect(a.file)
            kinds = [x.kind for x in registry.adapters() if x.code == code]
            print(f"{code}: {', '.join(kinds)}")
    except KeyError as e:
        print(e.args[0], file=sys.stderr)
        return 2
    except ValueError as e:
        print(e, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
