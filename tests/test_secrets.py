"""Fail if a key-like string is committed. A complement to the gitleaks pre-commit hook
(.pre-commit-config.yaml), which is not installed by default.

Two Materials Project API keys were once committed in VASPtools/GenerateStructuresMLAnalysis.py (now ml/).
Keys now come only from the environment (MP_API_KEY).
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

PATTERNS = {
    "Materials Project key passed to MPRester": re.compile(r"MPRester\(\s*[\"'][A-Za-z0-9]{12,}[\"']"),
    "assignment of a long literal to a key/token/secret variable": re.compile(
        r"(?i)\b[\w-]*(api[_-]?key|token|secret|passw(or)?d)\w*\s*[:=]\s*[\"'][A-Za-z0-9_\-/+=]{16,}[\"']"
    ),
    "AWS access key id": re.compile(r"\bAKIA[0-9A-Z]{16}\b"),
    "GitHub token": re.compile(r"\bgh[pousr]_[A-Za-z0-9]{30,}\b"),
    "private key block": re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----"),
}
TEXT_SUFFIXES = {".py", ".sh", ".md", ".json", ".toml", ".yaml", ".yml", ".ipynb", ".txt", ".cfg", ".csv"}


def tracked_files() -> list[Path]:
    try:
        out = subprocess.run(["git", "-C", str(ROOT), "ls-files"], capture_output=True, text=True, check=True)
        files = [ROOT / f for f in out.stdout.splitlines()]
    except (OSError, subprocess.CalledProcessError):
        files = [p for p in ROOT.rglob("*") if p.is_file() and ".git" not in p.parts]
    return [f for f in files if f.suffix in TEXT_SUFFIXES and f.is_file() and f.name != "test_secrets.py"]


def test_no_key_like_strings_in_tracked_files():
    hits = []
    for f in tracked_files():
        text = f.read_text(encoding="utf-8", errors="ignore")
        for name, pat in PATTERNS.items():
            for m in pat.finditer(text):
                line = text.count("\n", 0, m.start()) + 1
                hits.append(f"{f.relative_to(ROOT)}:{line}: {name}")
    assert not hits, "key-like strings found:\n" + "\n".join(hits)


def test_patterns_catch_the_kind_of_key_that_leaked():
    # A made-up string of the same shape as a legacy Materials Project key, not a real key.
    assert PATTERNS["Materials Project key passed to MPRester"].search('MPRester("abcdEFGH12345678")')
    assert not PATTERNS["Materials Project key passed to MPRester"].search("MPRester(api_key)")
