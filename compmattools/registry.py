"""Adapter registry: which reader turns which program's file into which data object.

The analyses never parse files. They take data objects with fixed units, and adapters fill them:

    kind         object                         units
    eigenvalues  io.Eigenvalues                 eV; occupations 0..1 per spin channel
    bands        io.BandPath                    eV along a k-path
    pdos         io.ProjectedDOS                states/eV per spin channel
    spectrum     vibrations.Spectrum            cm^-1 (negative = imaginary)
    structure    ase.Atoms                      Angstrom
    trajectory   list of ase.Atoms              Angstrom

An adapter is a function registered for (kind, code). Most delegate the parsing to an established
library (ASE, pymatgen, cclib) and only map the result onto the object; a few parse files that no
library reads. Each adapter states how far it has been checked:

    validated   run on a real output of that program, and its numbers compared with values the
                program prints elsewhere or with a closed-form relation (the evidence names the test)
    delegated   parsing done by the library, which tests that program upstream; the mapping onto the
                object is validated on other programs read by the same library
    reads       runs, but not yet checked on a real file

    from compmattools import registry
    ev = registry.read("eigenvalues", "run.out")         # the code is detected from the file
    print(registry.formats_table())                      # what is supported, and how well

Other packages add adapters through the entry-point group "compmattools.adapters": each entry
point names a module that registers adapters (and detectors) when imported.
"""

from __future__ import annotations

import importlib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

KINDS = {
    "eigenvalues": "Eigenvalues: Kohn-Sham/orbital energies [spin, k, band] in eV",
    "bands": "BandPath: eigenvalues along a k-path, eV",
    "pdos": "ProjectedDOS: total and projected DOS, states/eV per spin channel",
    "spectrum": "Spectrum: vibrational frequencies (cm^-1), IR (and Raman) intensities",
    "structure": "ase.Atoms: last geometry in the file",
    "trajectory": "list of ase.Atoms: every frame",
}
STATUSES = ("validated", "delegated", "reads")
ENTRY_POINT_GROUP = "compmattools.adapters"


@dataclass
class Adapter:
    kind: str
    code: str
    func: Callable
    parser: str = "own"                 # own | ase | pymatgen | cclib | <package>
    requires: tuple = ()                # importable modules the adapter needs
    status: str = "reads"
    evidence: str = ""                  # what was checked, on which file and version
    extra: Optional[str] = None         # pip extra that installs `requires`
    notes: list = field(default_factory=list)

    def missing(self):
        out = []
        for m in self.requires:
            try:
                importlib.import_module(m)
            except ImportError:
                out.append(m)
        return out


@dataclass
class Detector:
    func: Callable                      # (path: Path, head: str) -> code name or None
    priority: int = 50                  # lower runs first
    name: str = ""


_ADAPTERS: dict = {}
_DETECTORS: list = []
_LOADED = {"builtin": False, "plugins": False}


def adapter(kind, code, *, parser="own", requires=(), status="reads", evidence="", extra=None, replace=False):
    """Decorator: register func as the reader of `kind` for `code`."""
    if kind not in KINDS:
        raise ValueError(f"unknown kind {kind!r}; known: {', '.join(KINDS)}")
    if status not in STATUSES:
        raise ValueError(f"status must be one of {STATUSES}")

    def deco(func):
        key = (kind, code)
        if key in _ADAPTERS and not replace:
            raise ValueError(f"an adapter for {key} is already registered ({_ADAPTERS[key].func.__module__}); "
                             "pass replace=True to override it")
        _ADAPTERS[key] = Adapter(kind, code, func, parser, tuple(requires), status, evidence, extra)
        return func

    return deco


def detector(priority=50):
    """Decorator: register func(path, head) -> code name or None. `head` is the first 200 kB of the file
    ("" for a directory). Detectors run in priority order (lower first); the first answer wins."""
    def deco(func):
        _DETECTORS.append(Detector(func, priority, f"{func.__module__}.{func.__name__}"))
        _DETECTORS.sort(key=lambda d: d.priority)
        return func

    return deco


def _ensure_loaded():
    if not _LOADED["builtin"]:
        _LOADED["builtin"] = True
        importlib.import_module("compmattools.adapters")
    if not _LOADED["plugins"]:
        _LOADED["plugins"] = True
        load_plugins()


def load_plugins():
    """Import every module named in the 'compmattools.adapters' entry-point group. Returns their names."""
    from importlib import metadata

    eps = metadata.entry_points()
    group = eps.select(group=ENTRY_POINT_GROUP) if hasattr(eps, "select") else eps.get(ENTRY_POINT_GROUP, [])
    loaded = []
    for ep in group:
        ep.load()
        loaded.append(ep.name)
    return loaded


def _head(path: Path, n=200000):
    try:
        return path.read_text(errors="ignore")[:n]
    except (OSError, IsADirectoryError, UnicodeError):
        return ""


def detect(path) -> str:
    """The code that wrote `path`: registered detectors in priority order (file name first, then the
    first part of the file). Raises ValueError when none matches."""
    _ensure_loaded()
    p = Path(path)
    head = _head(p)
    for d in _DETECTORS:
        code = d.func(p, head)
        if code:
            return code
    codes = sorted({c for _, c in _ADAPTERS})
    raise ValueError(f"cannot tell which code wrote {path}; pass the code explicitly ({', '.join(codes)})")


def get(kind, code) -> Adapter:
    _ensure_loaded()
    try:
        return _ADAPTERS[(kind, code)]
    except KeyError:
        have = sorted(c for k, c in _ADAPTERS if k == kind)
        raise ValueError(f"no {kind} reader for {code!r}; available: {', '.join(have) or 'none'}") from None


def read(kind, path, code=None, **kw):
    """Read `kind` from `path` (code detected when not given). Extra keywords go to the adapter."""
    code = code or detect(path)
    ad = get(kind, code)
    miss = ad.missing()
    if miss:
        hint = f"pip install 'compmattools[{ad.extra}]'" if ad.extra else "pip install " + " ".join(miss)
        raise ImportError(f"the {kind} reader for {code} needs {', '.join(miss)}: {hint}")
    obj = ad.func(Path(path), **kw)
    for attr, val in (("code", code), ("source", str(path))):
        if hasattr(obj, attr) and not getattr(obj, attr):
            setattr(obj, attr, val)
    if ad.status == "reads" and isinstance(getattr(obj, "warnings", None), list):
        obj.warnings.append(f"The {kind} reader for {code} has not been checked on a real output of the program "
                            f"({ad.evidence}); compare with values the program prints before relying on it.")
    return obj


def adapters(kind=None):
    _ensure_loaded()
    return sorted((a for a in _ADAPTERS.values() if kind in (None, a.kind)), key=lambda a: (a.kind, a.code))


def codes():
    _ensure_loaded()
    return sorted({a.code for a in _ADAPTERS.values()})


def formats_table(markdown=True):
    """Kind x code matrix: status and parser of every registered adapter."""
    _ensure_loaded()
    kinds = [k for k in KINDS if any(a.kind == k for a in _ADAPTERS.values())]
    cs = codes()
    short = {"validated": "validated", "delegated": "delegated", "reads": "reads"}
    rows = []
    for c in cs:
        cells = []
        for k in kinds:
            a = _ADAPTERS.get((k, c))
            cells.append(f"{short[a.status]} ({a.parser})" if a else "-")
        rows.append([c, *cells])
    if not markdown:
        w = [max(len(r[i]) for r in rows + [["code", *kinds]]) for i in range(len(kinds) + 1)]
        line = lambda r: "  ".join(x.ljust(w[i]) for i, x in enumerate(r))  # noqa: E731
        return "\n".join([line(["code", *kinds]), *map(line, rows)])
    out = ["| code | " + " | ".join(kinds) + " |", "|---|" + "---|" * len(kinds)]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)
