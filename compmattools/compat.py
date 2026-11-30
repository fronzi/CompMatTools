"""Small shims for library API changes, shared by the scripts."""

from __future__ import annotations


def plot_axes(result):
    """Axes from a pymatgen plotter's get_plot().

    pymatgen up to 2023 returned the matplotlib.pyplot module; later versions return
    an Axes. Scripts call this instead of assuming either.
    """
    if hasattr(result, "get_lines"):  # an Axes
        return result
    return result.gca()


def simpson(y, x):
    """scipy.integrate.simpson(y, x=x); falls back to simps on old SciPy.

    Note: SciPy 1.11 changed how simpson treats an even number of samples (the old
    default averaged two variants), so results on an even-length grid can differ
    slightly between SciPy versions.
    """
    try:
        from scipy.integrate import simpson as _simpson
    except ImportError:  # SciPy < 1.6
        from scipy.integrate import simps as _simpson
    return _simpson(y, x=x)


def trapezoid(y, x=None, dx=1.0):
    """numpy.trapezoid (NumPy >= 2.0) or numpy.trapz (older NumPy)."""
    import numpy as np

    f = getattr(np, "trapezoid", None) or np.trapz
    return f(y, x=x, dx=dx)
