"""Built-in adapters. compmattools.registry imports this package on first use; each module registers
its detectors and readers. Third-party packages add their own through the entry-point group
'compmattools.adapters' (see compmattools.registry)."""

from . import abinit, aims, builtin, castep, cclib_codes, cp2k, dmol3, generic_ase, gpaw, psi4  # noqa: F401
