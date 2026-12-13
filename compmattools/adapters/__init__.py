"""Built-in adapters. compmattools.registry imports this package on first use; each module registers
its detectors and readers. Third-party packages add their own through the entry-point group
'compmattools.adapters' (see compmattools.registry)."""

from . import aims, builtin, cclib_codes, generic_ase, gpaw, psi4  # noqa: F401
