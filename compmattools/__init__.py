"""CompMatTools: catalogue of research scripts for VASP, ORCA, Gaussian and HPC benchmarking.

The scripts themselves are standalone files, not importable modules. This package only
locates them and reads catalog.json, so that people and agents can find the right tool:

    >>> import compmattools
    >>> [t["id"] for t in compmattools.tools(status="ok", code="VASP")][:3]
    >>> compmattools.tool_path("plot_pdos_template")
"""

from .catalog import data_root, load_catalog, render_markdown, tool, tool_path, tools

__all__ = ["data_root", "load_catalog", "render_markdown", "tool", "tool_path", "tools"]
__version__ = "0.1.0"
