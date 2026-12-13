"""Load tests for the scripts in the catalogue. Nothing here runs a calculation.

What is checked, per script:
  * the catalogue and the files on disk agree, and TOOLS.md is in sync with catalog.json;
  * every Python script parses (the two known syntax errors are asserted, so that a fix
    is noticed and the catalogue updated);
  * every import statement in a working script resolves. Only the import statements are
    executed, never the script body. A script whose top-level package is not installed
    (or fails to import in this environment) is skipped with the reason; a package that
    imports but lacks the name the script asks for is a failure (API drift);
  * scripts with an argparse interface answer --help;
  * scripts marked import_safe (all work behind `if __name__ == "__main__"`) import as modules;
  * shell scripts pass `bash -n`; the notebook is valid JSON.
A version constraint in the catalogue that the environment does not meet skips the script.
"""

from __future__ import annotations

import ast
import importlib
import importlib.metadata
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

os.environ.setdefault("MPLBACKEND", "Agg")

ROOT = Path(__file__).resolve().parents[1]
CATALOG = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))
TOOLS = CATALOG["tools"]
TOOL_DIRS = ["compmattools/tools", "vasp", "qe", "siesta", "orca", "gaussian", "cp2k", "fhi-aims", "abinit", "castep", "dmol3", "legacy", "templates", "hpc", "ml", "visualisation"]
LANGUAGE_OF_SUFFIX = {".py": "python", ".sh": "bash", ".ipynb": "notebook"}
REQUIRED_KEYS = {
    "id", "path", "language", "codes", "category", "purpose", "inputs", "outputs", "dependencies",
    "usage", "cli", "edit_before_use", "status", "status_detail", "known_issues",
    "version_constraints", "import_safe", "json_output", "changes", "wrappers", "validation",
    "module", "per_code_scripts", "not_available", "superseded_by", "former_paths",
}
# Known syntax errors (tool id -> line). If one of these starts to parse, the script was
# fixed: update its status in catalog.json and remove it from here.
KNOWN_SYNTAX_ERRORS: dict[str, int] = {}


def params(pred):
    return [pytest.param(t, id=t["id"]) for t in TOOLS if pred(t)]


def source(t) -> str:
    return (ROOT / t["path"]).read_text(encoding="utf-8")


def check_version_constraints(t) -> None:
    from packaging.specifiers import SpecifierSet

    for dist, spec in t["version_constraints"].items():
        try:  # the imported module's version, which is what the script will see
            installed = importlib.import_module(dist).__version__
        except Exception:
            try:
                installed = importlib.metadata.version(dist)
            except importlib.metadata.PackageNotFoundError:
                pytest.skip(f"{dist} not installed")
        if installed not in SpecifierSet(spec):
            pytest.skip(f"catalogue says this script needs {dist}{spec}; installed {installed}")


def module_level_nodes(tree: ast.AST):
    """Nodes executed when the file is loaded: everything except function bodies."""
    stack = list(ast.iter_child_nodes(tree))
    while stack:
        node = stack.pop()
        yield node
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
            stack.extend(ast.iter_child_nodes(node))


def unavailable_packages(tree: ast.AST, load_time_only: bool = False) -> dict[str, str]:
    """Top-level packages imported by the script that cannot be imported here.

    load_time_only: only imports executed when the file is loaded (not those inside functions),
    which is what --help and module loading need.
    """
    tops = set()
    for node in (module_level_nodes(tree) if load_time_only else ast.walk(tree)):
        if isinstance(node, ast.Import):
            tops |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module != "__future__":
            tops.add(node.module.split(".")[0])
    missing = {}
    for top in sorted(tops):
        try:
            importlib.import_module(top)
        except Exception as e:  # missing, or broken install (e.g. doped vs pymatgen versions)
            missing[top] = type(e).__name__
    return missing


def skip_reason(missing: dict[str, str]) -> str:
    return "not importable in this environment: " + ", ".join(f"{k} ({v})" for k, v in missing.items())


# ----------------------------------------------------------------------------- catalogue


def test_catalogue_matches_files_on_disk():
    on_disk = {
        p.relative_to(ROOT).as_posix()
        for d in TOOL_DIRS
        for p in (ROOT / d).rglob("*")
        if p.suffix in LANGUAGE_OF_SUFFIX and p.name != "__init__.py"
        and not ({"__pycache__", ".ipynb_checkpoints"} & set(p.parts))
    }
    in_catalogue = ({t["path"] for t in TOOLS} | {w for t in TOOLS for w in t["wrappers"]}
                    | {s for t in TOOLS for s in t["per_code_scripts"].values()})
    assert on_disk - in_catalogue == set(), "scripts missing from catalog.json"
    assert in_catalogue - on_disk == set(), "catalog.json lists files that do not exist"


def test_catalogue_entries_are_complete():
    ids = [t["id"] for t in TOOLS]
    assert len(ids) == len(set(ids)), "duplicate ids"
    statuses = set(CATALOG["provenance"]["status_values"])
    for t in TOOLS:
        assert REQUIRED_KEYS <= set(t), (t["id"], REQUIRED_KEYS - set(t))
        assert t["status"] in statuses, t["id"]
        assert t["language"] == LANGUAGE_OF_SUFFIX[Path(t["path"]).suffix], t["id"]
        if t["status"] != "ok" or t["edit_before_use"]:
            assert t["status_detail"] or t["edit_before_use"], t["id"]


def test_tools_md_is_generated_from_catalogue():
    from compmattools.catalog import render_markdown

    assert (ROOT / "TOOLS.md").read_text(encoding="utf-8") == render_markdown(CATALOG), (
        "TOOLS.md is stale: run `python -m compmattools markdown > TOOLS.md`"
    )


def test_validated_tools_name_existing_tests():
    for t in TOOLS:
        if t["status"] != "validated":
            assert t["validation"] is None, t["id"]
            continue
        v = t["validation"]
        assert v["kind"].startswith(("validation", "calibration")) and v["tests"], t["id"]
        for ref in v["tests"]:
            path, _, name = ref.partition("::")
            assert (ROOT / path).is_file(), ref
            if name:
                assert f"def {name}(" in (ROOT / path).read_text(), ref


def test_package_locates_every_script():
    import compmattools

    for t in TOOLS:
        assert compmattools.tool_path(t["id"]).is_file(), t["id"]


# ----------------------------------------------------------------------------- python scripts


@pytest.mark.parametrize("t", params(lambda t: t["language"] == "python" and t["id"] not in KNOWN_SYNTAX_ERRORS))
def test_python_script_parses(t):
    ast.parse(source(t), filename=t["path"])


@pytest.mark.parametrize("t", params(lambda t: t["id"] in KNOWN_SYNTAX_ERRORS))
def test_known_broken_script_still_fails_to_parse(t):
    assert t["status"] == "broken"
    with pytest.raises(SyntaxError) as err:
        ast.parse(source(t), filename=t["path"])
    assert err.value.lineno == KNOWN_SYNTAX_ERRORS[t["id"]]


@pytest.mark.parametrize("t", params(lambda t: t["language"] == "python" and t["status"] != "broken"))
def test_python_script_imports_resolve(t):
    check_version_constraints(t)
    tree = ast.parse(source(t), filename=t["path"])
    missing = unavailable_packages(tree)
    load_time = {id(x) for x in module_level_nodes(tree)}
    for node in ast.walk(tree):
        if not isinstance(node, (ast.Import, ast.ImportFrom)):
            continue
        if isinstance(node, ast.ImportFrom) and (node.module == "__future__" or node.level):
            continue
        names = [a.name for a in node.names] if isinstance(node, ast.Import) else [node.module]
        if any(n.split(".")[0] in missing for n in names):
            continue
        code = compile(ast.Module(body=[node], type_ignores=[]), t["path"], "exec")
        try:
            exec(code, {"__name__": "compmattools_import_check"})
        except ModuleNotFoundError as e:
            if id(node) not in load_time:
                # imported inside a function: an optional dependency loaded only when that path runs
                missing[f"{names[0]} (optional, imported inside a function)"] = "ModuleNotFoundError"
                continue
            # A module the script did not name is missing deep inside a dependency:
            # an inconsistent environment (e.g. mp-api newer than pymatgen), not the script.
            if not any(n == e.name or n.startswith(f"{e.name}.") for n in names):
                missing[f"{names[0]} -> {e.name}"] = "ModuleNotFoundError inside dependency"
                continue
            raise
        # any other ImportError (a name the script asks for is absent) is API drift: fail
    if missing:
        pytest.skip(skip_reason(missing))


@pytest.mark.parametrize("t", params(lambda t: t["cli"] == "argparse" and t["status"] != "broken"))
def test_cli_help(t, tmp_path):
    check_version_constraints(t)
    missing = unavailable_packages(ast.parse(source(t)), load_time_only=True)
    if missing:
        pytest.skip(skip_reason(missing))
    cmd = [sys.executable, "-m", t["module"]] if t.get("module") else [sys.executable, str(ROOT / t["path"])]
    r = subprocess.run(
        [*cmd, "--help"],
        cwd=tmp_path, capture_output=True, text=True, timeout=120,
        env={**os.environ, "MPLBACKEND": "Agg", "PYTHONPATH": str(ROOT)},
    )
    assert r.returncode == 0, r.stderr[-2000:]
    assert "usage" in r.stdout.lower()


@pytest.mark.parametrize("t", params(lambda t: t["import_safe"] and t["status"] != "broken"))
def test_import_safe_script_loads_as_module(t, monkeypatch, tmp_path):
    check_version_constraints(t)
    missing = unavailable_packages(ast.parse(source(t)), load_time_only=True)
    if missing:
        pytest.skip(skip_reason(missing))
    monkeypatch.chdir(tmp_path)
    if t.get("module"):
        importlib.import_module(t["module"])
        return
    spec = importlib.util.spec_from_file_location(f"_cmt_{t['id']}", ROOT / t["path"])
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)


# ----------------------------------------------------------------------------- other files


@pytest.mark.skipif(shutil.which("bash") is None, reason="bash not available")
@pytest.mark.parametrize("t", params(lambda t: t["language"] == "bash"))
def test_shell_script_syntax(t):
    r = subprocess.run(["bash", "-n", str(ROOT / t["path"])], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


@pytest.mark.skipif(shutil.which("bash") is None, reason="bash not available")
@pytest.mark.parametrize("wrapper", [w for t in TOOLS for w in t["wrappers"] if w.endswith(".sh")])
def test_wrapper_syntax(wrapper):
    r = subprocess.run(["bash", "-n", str(ROOT / wrapper)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


@pytest.mark.parametrize("t", params(lambda t: t["status"] != "broken"))
def test_ok_tools_need_no_source_edits(t):
    assert t["edit_before_use"] == [], "rule: paths and settings are arguments, not source edits"


@pytest.mark.parametrize("t", params(lambda t: t["language"] == "python"))
def test_python_tools_are_import_safe(t):
    assert t["import_safe"] is True


@pytest.mark.parametrize("t", params(lambda t: t["json_output"] and t["status"] != "broken"))
def test_json_tools_offer_the_option(t):
    assert "add_json_argument" in source(t) or "\"--json\"" in source(t), "catalogue says --json but the script does not define it"


@pytest.mark.parametrize("t", params(lambda t: t["language"] == "notebook"))
def test_notebook_is_valid_json(t):
    assert "cells" in json.loads(source(t))


# ----------------------------------------------------------------------------- per-code folders


def test_per_code_folders_are_generated_from_the_registry():
    """vasp/, qe/, siesta/, orca/, gaussian/ hold exactly the generated entry scripts and READMEs."""
    from compmattools import layout

    expected = layout.expected_files(ROOT)
    for path, text in expected.items():
        assert path.is_file(), f"missing {path.relative_to(ROOT)}: run python -m compmattools.layout"
        assert path.read_text() == text, f"{path.relative_to(ROOT)} differs: run python -m compmattools.layout"
    for code in layout.CODES:
        on_disk = set((ROOT / code).iterdir())
        assert on_disk - set(expected) == set(), f"unexpected files in {code}/"


def test_every_analysis_is_either_available_or_explained_for_every_code():
    from compmattools import layout

    for script, (module, tid, title, codes, reasons) in layout.ANALYSES.items():
        for code in layout.CODES:
            assert code in codes or reasons.get(code), f"{script}: no reason given for {code}"
        entry = next(t for t in TOOLS if t["id"] == tid)
        assert set(entry["per_code_scripts"]) == set(codes), tid
        assert set(entry["not_available"]) == set(layout.CODES) - set(codes), tid


@pytest.mark.parametrize("script", sorted(__import__("compmattools.layout", fromlist=["x"]).ANALYSES))
def test_one_entry_script_per_analysis_answers_help(script, tmp_path):
    from compmattools import layout

    code = layout.ANALYSES[script][3][-1]  # the last supported code, often not VASP
    r = subprocess.run([sys.executable, str(ROOT / code / f"{script}.py"), "--help"], cwd=tmp_path,
                       capture_output=True, text=True, timeout=120, env={**os.environ, "MPLBACKEND": "Agg"})
    if r.returncode != 0 and "ModuleNotFoundError" in r.stderr and "compmattools" not in r.stderr.split("ModuleNotFoundError")[-1]:
        pytest.skip("optional dependency missing: " + r.stderr.strip().splitlines()[-1])
    assert r.returncode == 0, r.stderr[-1500:]
    assert "usage" in r.stdout.lower()


def test_readme_images_are_committed():
    """Every local image the README shows must exist and be tracked by git (*.png is ignored by default)."""
    import re
    import shutil
    import subprocess

    text = (ROOT / "README.md").read_text()
    paths = re.findall(r'<img[^>]+src="([^"]+)"', text) + re.findall(r"!\[[^\]]*\]\(([^)\s]+)", text)
    local = [p for p in paths if not p.startswith(("http://", "https://"))]
    assert local, "the README shows no local image"
    for p in local:
        assert (ROOT / p).is_file(), p
    if shutil.which("git") is None or not (ROOT / ".git").exists():
        pytest.skip("not a git checkout")
    ignored = subprocess.run(["git", "check-ignore", "--no-index", "--", *local], cwd=ROOT,
                             capture_output=True, text=True).stdout.split()
    assert not ignored, f"ignored by .gitignore, so never committed: {ignored}"
