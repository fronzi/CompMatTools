"""Any file ASE reads, as code 'ase': structures and trajectories (CASTEP, CP2K, ABINIT, LAMMPS dumps, CIF,
extxyz, ... see `ase info --formats`). Use registry.read('structure', path, code='ase', fmt=...) when no
code-specific adapter exists; the format is guessed by ASE when fmt is not given."""

from pathlib import Path

from ..registry import adapter


def _structure(path: Path, fmt=None):
    from ase.io import read

    return read(str(path), format=fmt, index=-1)


def _trajectory(path: Path, cell_from=None, fmt=None):
    from ..structures import read_frames

    return read_frames(path, cell_from, fmt)


adapter("structure", "ase", parser="ase", status="delegated",
        evidence="ASE readers (tested upstream for each format)")(_structure)
adapter("trajectory", "ase", parser="ase", status="delegated",
        evidence="ASE readers (tested upstream for each format)")(_trajectory)
